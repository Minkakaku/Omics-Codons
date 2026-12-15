"""过滤前的样本质控。线粒体和核糖体基因模式可按物种修改。"""
import scanpy as sc
from settings import export_sample_qc, processed, result_dirs, plot_qc

adata = sc.read_h5ad(processed / "00_adata_raw.h5ad")
out_dir = result_dirs["qc"]
out_dir.mkdir(parents=True, exist_ok=True)

adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
adata.var["ribo"] = adata.var_names.str.upper().str.startswith(("RPS", "RPL"))
sc.pp.calculate_qc_metrics(
    adata,
    qc_vars=["mt", "ribo"],
    percent_top=None,
    log1p=False,
    inplace=True,
)
plot_qc(adata, out_dir, "raw")
adata.obs.to_csv(out_dir / "all_cell_features_raw.csv")

for sample in adata.obs["sample"].drop_duplicates():
    sample_dir = out_dir / str(sample)
    sample_dir.mkdir(parents=True, exist_ok=True)
    tmp = adata[adata.obs["sample"] == sample].copy()
    plot_qc(tmp, sample_dir, "raw")
    if export_sample_qc:
        tmp.obs.to_csv(sample_dir / "cell_features_raw.csv")
adata.write_h5ad(processed / "01_adata_qc.h5ad")
