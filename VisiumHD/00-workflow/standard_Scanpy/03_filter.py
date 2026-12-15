from pathlib import Path
import scanpy as sc
from settings import cfg, processed, results, qc_thresholds

import pandas as pd

from qc_plots import plot_qc_review
from settings import write_result_readme


# 按样本阈值过滤，并保留过滤前后数量用于审计。
def filter_bins(
    adata_qc,
    threshold_file,
    out_dir,
    plot_cells_per_sample=50000,
    seed=10,
):
    import anndata as ad

    thresholds = pd.read_csv(threshold_file, sep="\t", dtype={"sample": str})
    if thresholds["sample"].duplicated().any() or set(thresholds["sample"]) != set(adata_qc.obs["sample"]):
        raise ValueError("请核对阈值表，每个样本应恰好出现一次。")
    objects = []
    rows = []
    for row in thresholds.itertuples(index=False):
        tmp = adata_qc[adata_qc.obs["sample"].astype(str) == str(row.sample)]
        keep = (
            (tmp.obs["n_genes_by_counts"] >= row.min_genes)
            & (tmp.obs["n_genes_by_counts"] <= row.max_genes)
            & (tmp.obs["pct_counts_mt"] <= row.max_pct_counts_mt)
            & (tmp.obs["log10GenesPerUMI"] >= row.min_log10GenesPerUMI)
        )
        if not keep.any():
            raise ValueError(f"{row.sample} 过滤后为空，请检查阈值。")
        objects.append(tmp[keep].copy())
        rows.append({"sample": row.sample, "before": tmp.n_obs, "after": int(keep.sum())})

    adata = ad.concat(objects, join="inner", merge="same", index_unique=None)
    adata.uns["visium_hd_samples"] = adata_qc.uns.get("visium_hd_samples", {})
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    plot_qc_review(
        adata,
        out_dir,
        "filtered",
        plot_cells_per_sample,
        seed,
        references=thresholds,
    )
    if cfg.get("export_full_metadata", False):
        adata.obs.to_csv(out_dir / "all_bin_features_filtered.tsv", sep="\t")
    pd.DataFrame(rows).to_csv(
        out_dir / "filter_summary_by_sample.tsv", sep="\t", index=False
    )
    write_result_readme(
        out_dir,
        "02 Bin filter",
        "按 config/qc_thresholds_Scanpy.tsv 对每个样本分别过滤，并输出过滤后的全样本与逐样本标准 QC 面板。"
        "只设置线粒体比例上限，低线粒体比例的 bin 仍可保留。",
    )
    return adata


if __name__ == "__main__":
    adata = sc.read_h5ad(processed / "01_adata_qc.h5ad")
    adata = filter_bins(
        adata,
        qc_thresholds,
        results / "02_Bin_filter",
        plot_cells_per_sample=cfg["qc_plot_cells_per_sample"],
        seed=cfg["random_seed"],
    )
    adata.write(processed / "02_adata_filtered.h5ad")
