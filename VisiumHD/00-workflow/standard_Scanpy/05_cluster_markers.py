from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

import scanpy as sc
from settings import (
    cfg, processed, results, annotation_file, _fix_embedding_axes,
    NPG_SEQUENTIAL,
    categorical_palette,
    embedding_limits,
    save_figure,
    set_adata_palette,
    spatial_scatter,
    style_dotplot,
    write_result_readme,
)


# 绘制全对象、分组和逐样本空间 cluster 图，并输出样本级比例。
def cluster_plots(adata, cluster_key, out_dir):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    xlim, ylim = embedding_limits(adata)
    set_adata_palette(adata, cluster_key)

    sc.pl.umap(
        adata,
        color=cluster_key,
        title="Visium HD cluster",
        legend_loc="on data",
        legend_fontoutline=2,
        show=False,
    )
    _fix_embedding_axes(plt.gca(), xlim, ylim)
    save_figure(out_dir / "umap_cluster")

    groups = adata.obs["group"].drop_duplicates().tolist()
    if len(groups) > 1:
        fig, axes = plt.subplots(1, len(groups), figsize=(5 * len(groups), 5), squeeze=False)
        for ax, group in zip(axes.ravel(), groups):
            sc.pl.umap(
                adata[adata.obs["group"] == group],
                color=cluster_key,
                title=str(group),
                legend_loc="on data",
                legend_fontoutline=2,
                ax=ax,
                show=False,
            )
        _fix_embedding_axes(axes, xlim, ylim)
        fig.tight_layout()
        save_figure(out_dir / "umap_cluster_by_group", fig)

    cluster_levels = adata.obs[cluster_key].astype("category").cat.categories
    palette = categorical_palette(cluster_levels)
    for sample in adata.obs["sample"].drop_duplicates():
        tmp = adata[adata.obs["sample"] == sample]
        fig, ax = plt.subplots(figsize=(7, 7))
        spatial_scatter(tmp, cluster_key, ax=ax, size=2, title=str(sample), palette=palette)
        save_figure(out_dir / f"spatial_{sample}_cluster", fig)

    counts = pd.crosstab(adata.obs["sample"], adata.obs[cluster_key])
    proportions = counts.div(counts.sum(axis=1), axis=0)
    long = counts.reset_index().melt(id_vars="sample", var_name="cluster", value_name="bins")
    long["total_bins"] = long.groupby("sample", observed=True)["bins"].transform("sum")
    long["proportion"] = long["bins"] / long["total_bins"]
    long.to_csv(out_dir / "cluster_proportions_by_sample.tsv", sep="\t", index=False)
    pd.DataFrame(adata.obsm["X_umap"], index=adata.obs_names, columns=["UMAP_1", "UMAP_2"]).to_csv(
        out_dir / "umap_coordinates.tsv", sep="\t"
    )
    ax = proportions.plot(
        kind="bar",
        stacked=True,
        figsize=(max(6, len(proportions) * 0.8), 4.5),
        width=0.9,
        color=[palette.get(x) for x in proportions.columns],
    )
    ax.set(xlabel="", ylabel="Bin proportion", title="Cluster proportions by sample")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    ax.grid(False)
    save_figure(out_dir / "cluster_proportions_by_sample", ax.figure)
    write_result_readme(
        out_dir,
        "03 Dimension reduction and clustering",
        "在过滤后对象上完成标准化、HVG、PCA 自动拐点、可选 Harmony、邻接图、UMAP 与 Leiden。空间图逐切片绘制；比例以样本汇总。",
    )
    return adata


# 用 Wilcoxon 计算每个 cluster 的正向 marker，并保存 top marker 图与完整表。
def marker_genes(adata, cluster_key, out_dir, method="wilcoxon", top_n=5):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    sc.tl.rank_genes_groups(
        adata,
        groupby=cluster_key,
        use_raw=adata.raw is not None,
        method=method,
        pts=True,
    )
    sc.pl.rank_genes_groups_dotplot(
        adata,
        groupby=cluster_key,
        n_genes=top_n,
        standard_scale="var",
        cmap=LinearSegmentedColormap.from_list("npg_dotplot", NPG_SEQUENTIAL),
        smallest_dot=18,
        show=False,
    )
    style_dotplot()
    save_figure(out_dir / f"dotplot_top{top_n}_markers")

    categories = adata.obs[cluster_key].astype("category").cat.categories
    tables = []
    for cluster in categories:
        table = sc.get.rank_genes_groups_df(adata, group=cluster)
        table = table[(table["logfoldchanges"] > 0) & (table["pvals_adj"] < 0.05)].copy()
        table["cluster"] = str(cluster)
        if cfg.get("export_cluster_markers", False):
            table.to_csv(out_dir / f"cluster_{cluster}_positive_markers.tsv", sep="\t", index=False)
        tables.append(table)
    all_markers = pd.concat(tables, ignore_index=True)
    all_markers.to_csv(out_dir / "all_cluster_positive_markers.tsv", sep="\t", index=False)
    write_result_readme(
        out_dir,
        "04 Marker gene analysis",
        "使用 log-normalized 全基因 raw 表达和 Wilcoxon 检验计算 cluster marker。这里是 bin/分割单元层面的描述性 marker，不代表样本间差异表达。",
    )
    return all_markers


if __name__ == "__main__":
    adata = sc.read_h5ad(processed / "03_adata_clustered.h5ad")
    cluster_plots(adata, cfg["resolution_key"], results / "03_Dimension_reduction_cluster")
    marker_genes(adata, cfg["resolution_key"], results / "04_Marker_gene_analysis")
    clusters = adata.obs[cfg["resolution_key"]].astype("category").cat.categories.astype(str)
    sheet = pd.DataFrame({"cluster": clusters, "celltype": ""})
    if annotation_file.exists():
        old = pd.read_csv(annotation_file, sep="\t", dtype=str).set_index("cluster", verify_integrity=True)
        sheet["celltype"] = sheet["cluster"].map(old["celltype"])
    sheet.to_csv(annotation_file, sep="\t", index=False)
    print("请核对 marker 并填写", annotation_file)
