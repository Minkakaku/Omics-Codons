"""可选 CPU 聚类。与 10_cluster_gpu.py 二选一，沿用相同的输入、输出和分辨率。"""
import scanpy as sc
from settings import processed

resolutions = (0.3, 0.6, 0.8, 1.0)
min_counts, min_cells = 50, 30
n_top_genes, n_neighbors, n_pcs = 2000, 15, 15
batch_key = "sample"
seed = 10

adata = sc.read_h5ad(processed / "02_adata_filtered.h5ad")
sc.pp.filter_cells(adata, min_counts=min_counts)
sc.pp.filter_genes(adata, min_cells=min_cells)
if min(adata.shape) < 3:
    raise ValueError("二次过滤后细胞或基因过少，请核对面板和阈值。")
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata)
sc.pp.log1p(adata)
adata.raw = adata.copy()

hvg_batch = batch_key if batch_key in adata.obs and adata.obs[batch_key].nunique() > 1 else None
sc.pp.highly_variable_genes(
    adata, n_top_genes=min(adata.n_vars, n_top_genes), flavor="seurat", batch_key=hvg_batch
)
adata = adata[:, adata.var["highly_variable"]].copy()
sc.pp.scale(adata, max_value=10)
adata.layers["scaled"] = adata.X.copy()
sc.pp.pca(adata, n_comps=min(50, min(adata.shape) - 1), random_state=seed)
sc.pp.neighbors(adata, n_neighbors=n_neighbors, n_pcs=min(n_pcs, adata.obsm["X_pca"].shape[1]),
                use_rep="X_pca", random_state=seed)
sc.tl.umap(adata, init_pos="random", random_state=seed)
for value in resolutions:
    sc.tl.leiden(adata, resolution=value, key_added=f"res_{value:g}", random_state=seed)
adata.write_h5ad(processed / "03_adata_clustered.h5ad")
