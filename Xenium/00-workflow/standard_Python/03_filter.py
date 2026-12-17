"""确认 config/qc_thresholds.tsv 之后运行。沿用原流程的开区间。"""
import anndata
import pandas as pd
import scanpy as sc
from settings import export_sample_qc, plot_qc_panel, processed, results

adata_qc = sc.read_h5ad(processed / "01_adata_qc.h5ad")
out_dir = results / "02-Cell_filter"
out_dir.mkdir(parents=True, exist_ok=True)
thresholds = pd.read_csv("config/qc_thresholds.tsv", sep="\t", dtype={"sample": str}, keep_default_na=False)
if thresholds["sample"].duplicated().any() or set(thresholds["sample"]) != set(adata_qc.obs["sample"]):
    raise ValueError("请为每个样本提供唯一的过滤阈值。")
for col in ("min_genes", "max_genes", "min_GenesPerUMI", "max_GenesPerUMI"):
    thresholds[col] = pd.to_numeric(thresholds[col], errors="raise")
    if thresholds[col].isna().any():
        raise ValueError(f"请补齐 {col}。")
objects = []
for row in thresholds.itertuples(index=False):
    tmp = adata_qc[adata_qc.obs["sample"] == row.sample]
    keep = (
        (tmp.obs["n_genes_by_counts"] > row.min_genes)
        & (tmp.obs["n_genes_by_counts"] < row.max_genes)
        & (tmp.obs["log10GenesPerUMI"] > row.min_GenesPerUMI)
        & (tmp.obs["log10GenesPerUMI"] < row.max_GenesPerUMI)
    )
    if not keep.any():
        print(f"样本 {row.sample} 没有通过过滤的细胞，请复核阈值。")
    objects.append(tmp[keep].copy())

adata = anndata.concat(objects, join="inner", merge="same", index_unique=None)
if not adata.n_obs:
    raise ValueError("没有通过过滤的细胞，请复核阈值。")
del objects
before = adata_qc.obs["sample"].value_counts()
after = adata.obs["sample"].value_counts().reindex(before.index, fill_value=0)
pd.DataFrame({"before": before, "after": after, "retained_fraction": after / before}).to_csv(
    out_dir / "Cell_retention_by_sample.tsv", sep="\t"
)
for key in ("sample", "group"):
    adata.obs[key] = pd.Categorical(adata.obs[key]).remove_unused_categories()
    adata.uns[key + "_colors"] = adata_qc.uns[key + "_colors"][
        adata_qc.obs[key].cat.categories.get_indexer(adata.obs[key].cat.categories)
    ]
plot_qc_panel(adata, out_dir, "filtered")
adata.obs.to_csv(out_dir / "All_cell_features_filtered.tsv", sep="\t")

for sample in adata.obs["sample"].drop_duplicates():
    sample_dir = out_dir / str(sample)
    sample_dir.mkdir(parents=True, exist_ok=True)
    tmp = adata[adata.obs["sample"] == sample].copy()
    plot_qc_panel(tmp, sample_dir, "filtered")
    if export_sample_qc:
        tmp.obs.to_csv(sample_dir / "All_cell_features_filtered.tsv", sep="\t")

adata.write_h5ad(processed / "02_adata_filtered.h5ad")
