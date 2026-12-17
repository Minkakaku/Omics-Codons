"""生成整体和逐样本 QC 图，按样本保留人工调整的阈值。"""
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from settings import export_sample_qc, plot_qc_panel, processed, results

min_gene_quantile, max_gene_quantile = 0.05, 0.995
min_complexity, max_complexity = 0.8, 0.99
adata = sc.read_h5ad(processed / "00_adata_raw.h5ad")
out_dir = results / "01-Data_QC"
out_dir.mkdir(parents=True, exist_ok=True)
percent_top = tuple(x for x in (10, 50, 100) if x < adata.n_vars) or None
sc.pp.calculate_qc_metrics(adata, percent_top=percent_top, inplace=True)
genes = adata.obs["n_genes_by_counts"].to_numpy(dtype=float)
counts = adata.obs["total_counts"].to_numpy(dtype=float)
with np.errstate(divide="ignore", invalid="ignore"):
    adata.obs["log10GenesPerUMI"] = np.where(
        (genes > 0) & (counts > 1),
        np.log10(genes) / np.log10(counts),
        np.nan,
    )

plot_qc_panel(adata, out_dir, "raw")
adata.obs.to_csv(out_dir / "all_cell_features_raw.tsv", sep="\t")

for sample in adata.obs["sample"].drop_duplicates():
    sample_dir = out_dir / str(sample)
    sample_dir.mkdir(parents=True, exist_ok=True)
    tmp = adata[adata.obs["sample"] == sample].copy()
    plot_qc_panel(tmp, sample_dir, "raw")
    if export_sample_qc:
        tmp.obs.to_csv(sample_dir / "all_cell_features_raw.tsv", sep="\t")

adata.write_h5ad(processed / "01_adata_qc.h5ad")

rows = []
for sample in adata.obs["sample"].drop_duplicates():
    tmp = adata[adata.obs["sample"] == sample]
    rows.append(
        {
            "sample": sample,
            "min_genes": int(np.quantile(tmp.obs["n_genes_by_counts"], min_gene_quantile)),
            "max_genes": int(np.quantile(tmp.obs["n_genes_by_counts"], max_gene_quantile)),
            "min_GenesPerUMI": min_complexity,
            "max_GenesPerUMI": max_complexity,
        }
    )
path = Path("config/qc_thresholds.tsv")
sheet = pd.DataFrame(rows).set_index("sample")
if path.exists():
    old = pd.read_csv(path, sep="\t", dtype={"sample": str}, keep_default_na=False).set_index("sample", verify_integrity=True)
    sheet.update(old)
sheet.to_csv(path, sep="\t")
print(f"请核对 {out_dir} 的图和 {path} 后再过滤。")
