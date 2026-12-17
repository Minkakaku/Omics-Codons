"""两套 marker 都在相同的 cluster 和表达层上绘制。"""
from pathlib import Path

import pandas as pd
import scanpy as sc
from matplotlib.colors import LinearSegmentedColormap
from settings import palette, save_figure


def marker_dotplots(adata, cluster_key, positive, out_dir, *, logfc=False):
    """positive 为本步骤通过筛选的正向 marker，含 cluster、gene 和 logfoldchanges。"""
    order = adata.obs[cluster_key].astype("category").cat.categories.astype(str)
    top = (positive.sort_values(["logfoldchanges", "gene"], ascending=[False, True])
           .drop_duplicates(["cluster", "gene"]).groupby("cluster", observed=True).head(3))
    top = top.sort_values("cluster", key=lambda s: s.map(dict(zip(order, range(len(order))))), kind="stable")
    by_cluster = top.groupby("cluster", observed=True, sort=False)["gene"].agg(list).to_dict()
    draw_panel(adata, cluster_key, by_cluster, out_dir / "dotplot_top3_marker_gene", ranked=True, logfc=logfc)

    panel = pd.read_csv(Path("config/annotation_markers.tsv"), sep="\t", dtype=str, keep_default_na=False)
    if panel.empty:
        print("未填写 config/annotation_markers.tsv，跳过注释参考 DotPlot。")
        return
    if panel["label"].duplicated().any() or panel["label"].str.strip().eq("").any():
        raise ValueError("annotation_markers.tsv 需要非空且唯一的 label")
    reference = dict(zip(panel["label"], panel["genes"].str.split(";")))
    draw_panel(adata, cluster_key, reference, out_dir / "dotplot_annotation_markers")


def draw_panel(adata, cluster_key, groups, stem, *, ranked=False, logfc=False):
    use_raw = adata.raw is not None
    available = adata.raw.var_names if use_raw else adata.var_names
    selected, seen, rows = {}, set(), []
    for label, genes in groups.items():
        for rank, gene in enumerate(dict.fromkeys(g.strip() for g in genes if g.strip()), 1):
            matched = gene in available
            rows.append((label, rank, gene, matched))
            if matched and gene not in seen:
                selected.setdefault(str(label), []).append(gene)
                seen.add(gene)
    pd.DataFrame(rows, columns=["label", "rank", "gene", "matched"]).to_csv(
        f"{stem}_genes.tsv", sep="\t", index=False)
    if not selected:
        print(f"{stem.name} 没有可绘制的基因，检查 marker 阈值、物种和基因名。")
        return
    height = max(4, 0.32 * adata.obs[cluster_key].nunique() + 2.8)
    plot = sc.pl.rank_genes_groups_dotplot if ranked else sc.pl.dotplot
    options = (dict(values_to_plot="logfoldchanges", vmin=-3, vmax=3)
               if logfc else dict(standard_scale="var"))
    dot = plot(
        adata, var_names=selected, groupby=cluster_key, use_raw=use_raw, dendrogram=False, **options,
        figsize=(max(6, 0.29 * len(seen) + 3), height), return_fig=True,
        var_group_rotation=45, show=False,
    )
    cmap = LinearSegmentedColormap.from_list("npg_marker", palette["diverging" if logfc else "sequential"])
    dot.style(cmap=cmap, grid=False, dot_edge_lw=0, smallest_dot=0 if logfc else 18)
    dot.legend(colorbar_title="log fold change" if logfc else "Scaled mean\nexpression")
    dot.make_figure()
    ax = dot.get_axes()["mainplot_ax"]
    ax.set_facecolor("white")
    ax.tick_params(axis="x", rotation=90)
    ax.tick_params(length=0)
    ax.grid(False, which="both")
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#444444")
        spine.set_linewidth(0.6)
    pd.DataFrame({
        "cluster": dot.dot_color_df.index.repeat(len(seen)),
        "gene": list(dot.dot_color_df.columns) * len(dot.dot_color_df),
        "fraction": dot.dot_size_df.to_numpy().ravel(),
        ("logfoldchanges" if logfc else "scaled_expression"): dot.dot_color_df.to_numpy().ravel(),
    }).to_csv(f"{stem}_data.tsv", sep="\t", index=False)
    save_figure(stem, ax.figure)
