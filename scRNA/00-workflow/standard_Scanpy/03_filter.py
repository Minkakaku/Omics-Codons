"""先按 QC 图修改阈值，再逐样本运行 Scrublet。"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from settings import export_sample_qc, processed, result_dirs, save_figure, plot_qc

min_genes, min_cells = 200, 3
upper_lim, total_counts = 8000, 50000
pct_counts_mt, pct_counts_ribo = 20, 100
expected_doublet_rate = 0.06
threshold = None
seed = 1234

adata = sc.read_h5ad(processed / "01_adata_qc.h5ad")
before = adata.obs["sample"].value_counts()
out_dir = result_dirs["filter"]
out_dir.mkdir(parents=True, exist_ok=True)
sc.pp.filter_cells(adata, min_genes=min_genes)
sc.pp.filter_genes(adata, min_cells=min_cells)
keep = (
    (adata.obs["n_genes_by_counts"] < upper_lim)
    & (adata.obs["pct_counts_mt"] < pct_counts_mt)
    & (adata.obs["pct_counts_ribo"] < pct_counts_ribo)
    & (adata.obs["total_counts"] < total_counts)
)
adata = adata[keep].copy()
if not adata.n_obs:
    raise ValueError("没有细胞通过过滤，请复核阈值。")

rate = expected_doublet_rate / 100 if expected_doublet_rate > 1 else expected_doublet_rate
adata.obs["doublet_score"] = np.nan
adata.obs["predicted_doublet"] = False
score_tables = []
thresholds = []
for sample in adata.obs["sample"].drop_duplicates():
    tmp = adata[adata.obs["sample"] == sample].copy()
    scrublet_kwargs = {
        "expected_doublet_rate": rate,
        "random_state": seed,
    }
    if threshold is not None:
        scrublet_kwargs["threshold"] = threshold
    sc.pp.scrublet(tmp, **scrublet_kwargs)
    adata.obs.loc[tmp.obs_names, "doublet_score"] = tmp.obs["doublet_score"]
    adata.obs.loc[tmp.obs_names, "predicted_doublet"] = tmp.obs["predicted_doublet"]
    score_tables.append(
        tmp.obs[["sample", "doublet_score", "predicted_doublet"]].copy()
    )
    thresholds.append(
        {
            "sample": sample,
            "threshold": tmp.uns.get("scrublet", {}).get("threshold", threshold),
        }
    )

scores = pd.concat(score_tables)
scores.to_csv(out_dir / "Scrublet_scores.csv")
pd.DataFrame(thresholds).to_csv(
    out_dir / "Scrublet_thresholds.csv",
    index=False,
)
fig, ax = plt.subplots(figsize=(8, 6))
sns.histplot(
    data=scores,
    x="doublet_score",
    hue="sample",
    element="step",
    stat="density",
    common_norm=False,
    ax=ax,
)
ax.grid(False)
save_figure(out_dir / "Scrublet_score_distribution", fig)
adata = adata[~adata.obs["predicted_doublet"].astype(bool)].copy()
if not adata.n_obs:
    raise ValueError("全部细胞被识别为双细胞，请复核 Scrublet。")

adata.obs.to_csv(out_dir / "All_cell_features_filtered.csv")
plot_qc(adata, out_dir, "filtered")
for sample in adata.obs["sample"].drop_duplicates():
    sample_dir = out_dir / str(sample)
    sample_dir.mkdir(parents=True, exist_ok=True)
    tmp = adata[adata.obs["sample"] == sample].copy()
    plot_qc(tmp, sample_dir, "filtered")
    if export_sample_qc:
        tmp.obs.to_csv(sample_dir / "Cell_features_filtered.csv")

retention = pd.DataFrame(
    {
        "before": before,
        "after": adata.obs["sample"].value_counts(),
    }
).fillna(0)
retention["retained_fraction"] = retention["after"] / retention["before"]
retention.to_csv(out_dir / "Cell_retention_by_sample.csv")
plt.close("all")
adata.write_h5ad(processed / "02_adata_filtered.h5ad")
