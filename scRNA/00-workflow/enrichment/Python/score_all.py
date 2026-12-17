"""Run complementary single-cell and sample-level GMT scores on one annotation."""
import argparse
from pathlib import Path
import subprocess
import tempfile
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import sparse, io, stats
from statsmodels.stats.multitest import multipletests
import yaml

R_SCRIPT = Path(__file__).resolve().parents[1] / "R" / "scores.R"
PYTHON = ("Mean", "MeanZ", "VISION", "SCSE", "JASMINE", "Scanpy")
R_CELL = ("AddModuleScore", "AUCell", "UCell", "singscore", "ssGSEA_cell", "VIPER")
PROFILE = ("GSVA", "ssGSEA", "Zscore", "PLAGE")
METHODS = PYTHON + R_CELL + PROFILE
KEYS = ["sample", "group", "cell_type"]


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--gmt", type=Path, required=True)
    p.add_argument("--output", type=Path, default=Path("23-Gene_set_scoring"))
    p.add_argument("--methods", nargs="+", choices=METHODS, default=METHODS)
    p.add_argument("--sample-col", default="sample")
    p.add_argument("--group-col", default="group")
    p.add_argument("--celltype-col", default="cell_type")
    p.add_argument("--assay", default="RNA")
    p.add_argument("--layer", help="Default: Seurat data or AnnData raw.X (full log-normalized genes)")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--seed", type=int, default=1001)
    p.add_argument("--block", type=int, default=256)
    p.add_argument("--min-genes", type=int, default=3)
    p.add_argument("--no-plots", action="store_true")
    args = p.parse_args()
    if args.block < 2 or args.min_genes < 1:
        p.error("Use --block >= 2 and --min-genes >= 1")
    args.methods = list(dict.fromkeys(args.methods))
    return args


def expression(args, work):
    columns = [args.sample_col, args.group_col, args.celltype_col]
    ext = args.input.suffix.lower()
    if ext == ".h5ad":
        import anndata as ad
        obj = ad.read_h5ad(args.input)
        meta = obj.obs[columns].copy()
        meta.columns = KEYS
        if "X_umap" in obj.obsm:
            meta[["u1", "u2"]] = np.asarray(obj.obsm["X_umap"])[:, :2]
        layer = args.layer or "raw"
        if layer == "raw":
            if obj.raw is None:
                raise ValueError("No .raw. Specify --layer X or a full log-normalized layer.")
            mat, genes = obj.raw.X, obj.raw.var_names
        else:
            mat, genes = obj.X if layer == "X" else obj.layers[layer], obj.var_names
        x = sparse.csr_matrix(mat, dtype=np.float64)
    elif ext in {".qs2", ".rds"}:
        layer = args.layer or "data"
        subprocess.run([args.rscript, R_SCRIPT, "export", work, args.input,
                        args.assay, layer, *columns], check=True)
        meta = pd.read_csv(work / "cells.tsv", sep="\t", dtype=str, keep_default_na=False).set_index("cell_id")
        if "u1" in meta:
            meta[["u1", "u2"]] = meta[["u1", "u2"]].astype(float)
        genes = pd.Index((work / "genes.txt").read_text(encoding="utf-8").splitlines())
        x = sparse.csr_matrix(io.mmread(work / "expr.mtx").T, dtype=np.float64)
    else:
        raise ValueError("Expected .h5ad, .rds or .qs2")
    x.sum_duplicates()
    x.eliminate_zeros()
    if x.shape != (len(meta), len(genes)) or not genes.is_unique or not meta.index.is_unique:
        raise ValueError("Invalid dimensions or duplicate cell/gene IDs")
    if not np.isfinite(x.data).all() or (x.data < 0).any() or not x.nnz or (x.getnnz(axis=1) == 0).any():
        raise ValueError("Use nonnegative full log-normalized RNA and exclude empty cells")
    for k in KEYS:
        if meta[k].isna().any() or meta[k].astype(str).str.strip().eq("").any():
            raise ValueError(f"Incomplete {k} metadata")
        meta[k] = meta[k].astype(str)
    if meta.groupby("sample")["group"].nunique().max() != 1:
        raise ValueError("Each sample must belong to exactly one group")
    if layer.lower() in {"counts", "scale.data"}:
        raise ValueError("Provide log1p-normalized RNA, not raw counts or scaled residuals")
    meta.index.name = "cell_id"
    return x, genes, meta, layer


def read_sets(args, genes):
    seen, records, sets = set(), [], {}
    for num, line in enumerate(args.gmt.read_text(encoding="utf-8-sig").splitlines(), 1):
        if not line.strip() or line.startswith("#"):
            continue
        parts = [s.strip() for s in line.split("\t")]
        name = parts[0]
        if len(parts) < 3 or not name or name in seen:
            raise ValueError(f"Malformed or duplicate GMT entry at line {num}")
        seen.add(name)
        members = list(dict.fromkeys(g for g in parts[2:] if g))
        hit = [g for g in members if g in genes]
        key = f"S{num:04d}"
        keep = args.min_genes <= len(hit) < len(genes)
        records.append(dict(id=key, gene_set=name, input_genes=len(members), matched=len(hit),
                            included=keep, matched_genes=";".join(hit),
                            unmatched_genes=";".join(g for g in members if g not in genes)))
        if keep:
            sets[key] = hit
    hits = pd.DataFrame(records)
    hits.to_csv(args.output / "gene_sets.csv", index=False)
    if not sets:
        raise ValueError("No usable gene sets. Check species, identifiers, size and gene universe.")
    return sets, hits.set_index("id").gene_set.to_dict()


def python_scores(method, x, genes, sets, args):
    if method == "Scanpy":
        import anndata as ad
        from module_score import calculate_scores
        obj = ad.AnnData(X=x, var=pd.DataFrame(index=genes))
        cols, _ = calculate_scores(obj, sets, 50, max(2, min(25, len(genes) // 10)), args.seed,
                                   min_genes=args.min_genes)
        result = obj.obs[cols].copy()
        result.columns = result.columns.str.removeprefix("score_")
        return result.reset_index(drop=True)

    # 基因 × 基因集的稀疏隶属矩阵。细胞 × 全基因表达保持稀疏。
    sizes = np.array([len(g) for g in sets.values()])
    row = genes.get_indexer([g for group in sets.values() for g in group])
    membership = sparse.csr_matrix((np.ones(len(row)), (row, np.repeat(np.arange(len(sets)), sizes))),
                                   shape=(len(genes), len(sets)))
    if method == "Mean":
        values = (x @ membership).toarray() / sizes
    elif method == "MeanZ":
        mu = np.asarray(x.mean(axis=0)).ravel()
        var = np.asarray(x.power(2).mean(axis=0)).ravel() - mu**2
        scale = np.sqrt(np.maximum(var, 0))
        weights = membership.multiply(np.divide(1, scale, out=np.zeros_like(scale),
                                                 where=scale > 1e-8)[:, None]).tocsr()
        values = ((x @ weights).toarray() - mu @ weights) / sizes
    elif method == "VISION":
        # VISION 默认列标准化的正向 GMT 分数，按细胞标准化全基因。
        mu = np.asarray(x.mean(axis=1))
        var = (np.asarray(x.power(2).sum(axis=1)) - len(genes) * mu**2) / (len(genes) - 1)
        sd = np.sqrt(np.maximum(var, 0))
        values = ((x @ membership).toarray() / sizes - mu) / np.where(sd > 1e-8, sd, 1)
    elif method == "SCSE":
        # 还原 log1p 前的相对表达量，计算集合表达占比。
        linear = x.expm1()
        values = (linear @ membership).toarray() / np.asarray(linear.sum(axis=1))
    elif method == "JASMINE":
        # JASMINE-OR，非零表达平均秩与检出优势比各自按集合缩放。
        ranked = x.copy()
        for lo, hi in zip(x.indptr[:-1], x.indptr[1:]):
            ranked.data[lo:hi] = stats.rankdata(x.data[lo:hi]) / (hi - lo)
        hits = ((x > 0) @ membership).toarray()
        mean_rank = (ranked @ membership).toarray() / np.maximum(hits, 1)
        outside = np.diff(x.indptr)[:, None] - hits
        odds = hits * (len(genes) - sizes - outside) / (np.maximum(sizes - hits, 1) * np.maximum(outside, 1))

        def rescale(v):
            span = np.ptp(v, axis=0)
            return (v - v.min(axis=0)) / np.where(span > 0, span, 1)
        values = (rescale(mean_rank) + rescale(odds)) / 2
    return pd.DataFrame(values, columns=list(sets))


def run_r(args, work, x, genes, sets, idx, methods):
    if not (work / "expr.mtx").exists():
        io.mmwrite(work / "expr.mtx", x.T, symmetry="general")
        (work / "genes.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
    (work / "sets.tsv").write_text("".join("\t".join([k, *v]) + "\n" for k, v in sets.items()), encoding="utf-8")
    np.savetxt(work / "sample_index.txt", idx + 1, fmt="%d")
    subprocess.run([args.rscript, R_SCRIPT, "score", work, ",".join(methods),
                    str(args.seed), str(args.block), str(args.min_genes)], check=True)


def compare(sample, cols):
    tests = []
    for ct, part in sample.groupby("cell_type", observed=True):
        for name in cols:
            a, b = (part.loc[part.group == g, name].dropna() for g in ("CON", "EXP"))
            if min(len(a), len(b)) < 2:
                continue
            tests.append(dict(cell_type=ct, gene_set=name, n_CON=len(a), n_EXP=len(b),
                              delta_EXP_minus_CON=b.mean() - a.mean(),
                              pvalue=stats.mannwhitneyu(b, a, alternative="two-sided").pvalue))
    df = pd.DataFrame(tests)
    if not df.empty:
        df["p_adjust_BH"] = multipletests(df.pvalue, method="fdr_bh")[1]
    return df


def save(fig, stem):
    try:
        fig.tight_layout()
        for ext in (".png", ".pdf"):
            fig.savefig(str(stem) + ext, dpi=300, bbox_inches="tight", facecolor="white")
    finally:
        plt.close(fig)


def plots(folder, method, sample, cell, meta, labels, palette):
    groups = sorted(sample.group.unique(), key=lambda g: (g != "CON", g != "EXP", g))
    colors = {g: palette["groups"].get(g, palette["categorical"][i % len(palette["categorical"])])
              for i, g in enumerate(groups)}
    cmap = LinearSegmentedColormap.from_list("scores", palette["sequential"])
    for key, title in labels.items():
        title = "\n".join(textwrap.wrap(f"{method} · {title}", width=45))
        fig, ax = plt.subplots(figsize=(max(5, sample.cell_type.nunique() * 0.95 + 1), 4.6))
        kw = dict(data=sample, x="cell_type", y=key, hue="group", hue_order=groups, ax=ax)
        sns.boxplot(**kw, palette=colors, showfliers=False, linewidth=0.8, dodge=True, saturation=1)
        sns.stripplot(**kw, palette=colors, dodge=True, edgecolor="black", linewidth=0.4, legend=False)
        ax.set(title=title, xlabel="", ylabel="Sample score")
        ax.tick_params(axis="x", rotation=75)
        ax.legend(frameon=False, title=None, loc="upper left", bbox_to_anchor=(1, 1))
        ax.grid(False)
        sns.despine(ax=ax)
        save(fig, folder / f"{key}_sample")
        if cell is not None and "u1" in meta:
            fig, ax = plt.subplots(figsize=(6.2, 5.2))
            values = cell[key].to_numpy()
            lo, hi = np.quantile(values, [0.05, 0.95])
            if lo == hi:
                lo, hi = values.min(), values.max()
            points = ax.scatter(meta.u1, meta.u2, c=values, s=np.clip(30000 / len(meta), 1, 18), cmap=cmap,
                                vmin=lo, vmax=hi, linewidths=0)
            ax.set_title(title)
            ax.set_aspect("equal")
            ax.set_axis_off()
            fig.colorbar(points, ax=ax, fraction=0.04)
            save(fig, folder / f"{key}_UMAP")


def main():
    args = arguments()
    out = args.output
    out.mkdir(exist_ok=True, parents=True)
    palette = yaml.safe_load(Path("config/palette.yaml").read_text(encoding="utf-8"))
    with tempfile.TemporaryDirectory(prefix="codons-scores-") as tmp:
        work = Path(tmp)
        x, genes, meta, layer = expression(args, work)
        sets, names = read_sets(args, genes)
        meta.to_csv(out / "cells.csv.gz")
        grouped = meta.groupby(KEYS, observed=True, sort=False)
        idx = grouped.ngroup().to_numpy()
        samples = grouped.size().reset_index(name="n_cells")
        r_methods = [m for m in args.methods if m not in PYTHON]
        r_failure = ""
        if r_methods:
            try:
                run_r(args, work, x, genes, sets, idx, r_methods)
            except (OSError, subprocess.CalledProcessError) as exc:
                r_failure = str(exc)
        status = []
        for method in args.methods:
            is_profile = method in PROFILE
            record = dict(method=method, level="sample_cell_type" if is_profile else "cell",
                          layer=layer, seed=args.seed, block=args.block, n_cells=x.shape[0], n_profiles=len(samples),
                          n_sets=0, tests=0, plots=False, umap=False, status="failed", detail="")
            try:
                if method in PYTHON:
                    scores = python_scores(method, x, genes, sets, args)
                else:
                    result = work / f"{method}.tsv"
                    if not result.exists():
                        error = work / f"{method}.error"
                        raise RuntimeError(error.read_text(encoding="utf-8") if error.exists() else
                                           r_failure or "Missing R output")
                    scores = pd.read_csv(result, sep="\t")
                if len(scores) != (len(samples) if is_profile else len(meta)):
                    raise ValueError("Score row count mismatch")
                keys = [k for k in sets if k in scores and np.isfinite(scores[k]).all()]
                if not keys:
                    raise ValueError("No complete finite scores")
                record["n_sets"] = len(keys)
                missing = [names[k] for k in sets if k not in keys]
                labels = {k: names[k] for k in keys}
                folder = out / method
                folder.mkdir(exist_ok=True)
                cell = None if is_profile else scores[keys]
                if cell is not None:
                    cell.set_axis(meta.index).to_csv(folder / "cell_scores.csv.gz")
                    summary = cell.groupby(idx, sort=True).mean().reset_index(drop=True)
                else:
                    summary = scores[keys]
                sample = pd.concat([samples, summary], axis=1)
                sample.to_csv(folder / "sample_scores.csv", index=False)
                tests = compare(sample, keys)
                if not tests.empty:
                    tests["gene_set"] = tests["gene_set"].map(labels)
                    tests.to_csv(folder / "CON_EXP.csv", index=False)
                    record["tests"] = len(tests)
                if not args.no_plots:
                    plots(folder, method, sample, cell, meta, labels, palette)
                    record.update(plots=True, umap=cell is not None and "u1" in meta)
                record.update(status="partial" if missing else "ok", detail=", ".join(missing))
            except Exception as exc:
                record["detail"] = f"{type(exc).__name__}: {exc}".strip()
            status.append(record)
            pd.DataFrame(status).to_csv(out / "methods.csv", index=False)
            print(method, record["status"], record["detail"], flush=True)
        if any(r["status"] != "ok" for r in status):
            raise SystemExit("Incomplete scoring. See methods.csv for failed methods or omitted sets.")


if __name__ == "__main__":
    main()
