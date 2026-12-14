"""按基因画 UMAP 和小提琴图。修改 genes 后可单独重跑。"""
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
from scipy.sparse import issparse
from settings import processed, results, sequential, save_figure, umap_limits

genes = ["CD3D", "MS4A1", "EPCAM"]
groupby = "cell_type"
point_size = 0.0001
vmin, vmax = "p05", "p95"
adata = sc.read_h5ad(processed / "04_adata_annotated.h5ad")
out_dir = results / "08-Gene_visualization"
out_dir.mkdir(parents=True, exist_ok=True)
xlim, ylim = umap_limits(adata)
use_raw = adata.raw is not None
sc.pl.umap(
    adata,
    color=genes,
    size=point_size,
    ncols=3,
    cmap=sequential,
    use_raw=use_raw,
    vmin=vmin,
    vmax=vmax,
    show=False,
)
for ax in plt.gcf().axes:
    if ax.get_xlabel().startswith("UMAP"):
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_aspect("equal")
stem = "_".join(genes)
matrix = adata.raw[:, genes].X if use_raw else adata[:, genes].X
values = matrix.toarray() if issparse(matrix) else np.asarray(matrix)
metadata = [
    x
    for x in ("sample", "group", "cluster", "cell_type")
    if x in adata.obs
]
plot_data = adata.obs[metadata].copy()
for index, gene in enumerate(genes):
    plot_data[gene] = values[:, index]
plot_data.to_csv(out_dir / f"{stem}_plot_data.csv")

save_figure(out_dir / stem)

groupby = groupby or ("cell_type" if "cell_type" in adata.obs else "cluster")
fig, axes = plt.subplots(len(genes), 1, figsize=(10, max(4, len(genes) * 4)), squeeze=False)
for ax, gene in zip(axes.ravel(), genes):
    sc.pl.violin(
        adata,
        gene,
        groupby=groupby,
        stripplot=False,
        inner="box",
        ax=ax,
        show=False,
        use_raw=use_raw,
    )
    ax.grid(False)
save_figure(out_dir / f"{stem}_violin", fig)
