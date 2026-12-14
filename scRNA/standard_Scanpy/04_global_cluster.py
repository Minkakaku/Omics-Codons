"""归一化、高变基因、PCA、可选批次校正、聚类和 UMAP。"""
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
import scanpy.external as sce
from settings import processed, results, colors, sequential, fix_umap_axes, save_figure, umap_limits

method = "leiden"       # leiden 或 louvain
batch_method = "none"   # none、harmony 或 bbknn
n_pcs, n_neighbors, resolution = 30, 15, 0.8
n_top_genes = 2000
regress_covariates = ["total_counts", "pct_counts_mt"]
seed = 1234


def _split_umap(adata, split_col, color, out_path):
    levels = adata.obs[split_col].drop_duplicates().tolist()
    if len(levels) < 2:
        return

    xlim, ylim = umap_limits(adata)
    fig, axes = plt.subplots(1, len(levels), figsize=(len(levels) * 5, 5), squeeze=False)
    for ax, level in zip(axes.ravel(), levels):
        sc.pl.umap(
            adata[adata.obs[split_col] == level],
            color=color,
            title=str(level),
            ax=ax,
            legend_loc="on data",
            legend_fontsize=10,
            legend_fontoutline=2,
            show=False,
        )
    fix_umap_axes(axes, xlim, ylim)
    save_figure(out_path, fig)


adata = sc.read_h5ad(processed / "02_adata_filtered.h5ad")
out_dir = results / "04-Dimension_reduction_cluster"
out_dir.mkdir(parents=True, exist_ok=True)
# .raw 保存全基因 log 表达，.X 随后会变为缩放后的高变基因矩阵。
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata)
sc.pp.log1p(adata)
adata.raw = adata.copy()

hvg_kwargs = {
    "min_mean": 0.0125,
    "max_mean": 3,
    "min_disp": 0.5,
    "n_top_genes": n_top_genes,
    "flavor": "seurat",
}
if adata.obs["sample"].nunique() > 1:
    hvg_kwargs["batch_key"] = "sample"
sc.pp.highly_variable_genes(adata, **hvg_kwargs)
sc.pl.highly_variable_genes(adata, show=False)
save_figure(
    out_dir / "highly_variable_genes",
    fig_size={"width": 16, "height": 8},
)

adata = adata[:, adata.var["highly_variable"]].copy()
covariates = [x for x in regress_covariates if x in adata.obs]
if covariates:
    sc.pp.regress_out(adata, covariates)
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver="arpack", random_state=seed)

sc.pl.pca(adata, color="sample", show=False)
save_figure(out_dir / "pca_sample")
sc.pl.pca(adata, color="group", show=False)
save_figure(out_dir / "pca_group")
sc.pl.pca_variance_ratio(adata, log=True, show=False)
save_figure(out_dir / "pca_variance_ratio")

if batch_method not in ("none", "harmony", "bbknn"):
    raise ValueError("请检查 batch_method。")
if batch_method == "harmony":
    sce.pp.harmony_integrate(
        adata,
        key="sample",
        basis="X_pca",
        adjusted_basis="X_pca_harmony",
    )
    sc.pp.neighbors(
        adata,
        n_neighbors=n_neighbors,
        n_pcs=n_pcs,
        use_rep="X_pca_harmony",
        random_state=seed,
    )
elif batch_method == "bbknn":
    sce.pp.bbknn(adata, batch_key="sample", n_pcs=n_pcs)
else:
    sc.pp.neighbors(
        adata,
        n_neighbors=n_neighbors,
        n_pcs=n_pcs,
        random_state=seed,
    )

sc.tl.umap(adata, random_state=seed)
method = method.lower()
if method == "leiden":
    sc.tl.leiden(
        adata,
        resolution=resolution,
        key_added="cluster",
        random_state=seed,
    )
elif method == "louvain":
    sc.tl.louvain(
        adata,
        resolution=resolution,
        key_added="cluster",
        random_state=seed,
    )
else:
    raise ValueError("method must be leiden or louvain")

adata.uns["cluster_colors"] = colors(adata.obs["cluster"].cat.categories)
xlim, ylim = umap_limits(adata)
for color, name, title in (
    ("cluster", "umap_dimplot", "Cluster"),
    ("sample", "umap_sample_dimplot", ""),
    ("group", "umap_group_dimplot", ""),
):
    sc.pl.umap(
        adata,
        color=color,
        title=title,
        legend_loc="on data" if color == "cluster" else "right margin",
        legend_fontsize=10,
        legend_fontoutline=2,
        show=False,
    )
    fix_umap_axes(plt.gca(), xlim, ylim)
    save_figure(out_dir / name)

metrics = [
    x
    for x in ("cluster", "total_counts", "n_genes_by_counts", "total_counts_mt")
    if x == "cluster" or x in adata.obs
]
sc.pl.umap(
    adata,
    color=metrics,
    ncols=2,
    cmap=sequential,
    use_raw=False,
    show=False,
)
for ax in plt.gcf().axes:
    if ax.get_xlabel().startswith("UMAP"):
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_aspect("equal")
save_figure(
    out_dir / "cluster_total_counts_n_genes_by_counts",
    fig_size={"width": 8, "height": 8},
)

_split_umap(adata, "group", "cluster", out_dir / "umap_split_group_cluster")
_split_umap(adata, "sample", "cluster", out_dir / "umap_split_sample_cluster")

adata.obs.to_csv(out_dir / "all_cells_features.csv")
pd.crosstab(adata.obs["cluster"], adata.obs["sample"]).to_csv(
    out_dir / "cluster_cells_statistics.csv"
)
proportions = pd.crosstab(
    adata.obs["sample"],
    adata.obs["cluster"],
    normalize="index",
)
long = proportions.reset_index().melt(
    id_vars="sample",
    var_name="cluster",
    value_name="proportion",
)
groups = adata.obs[["sample", "group"]].drop_duplicates("sample")
long.merge(groups, on="sample", how="left").to_csv(
    out_dir / "cluster_proportion_by_sample.csv",
    index=False,
)
pd.DataFrame(
    adata.obsm["X_umap"],
    index=adata.obs_names,
    columns=["UMAP_1", "UMAP_2"],
).to_csv(out_dir / "data_umap.csv")

if adata.obs["cluster"].nunique() > 1:
    sc.pl.correlation_matrix(adata, "cluster", show=False)
    save_figure(out_dir / "cluster_correlation")
adata.write_h5ad(processed / "03_adata_clustered.h5ad")
