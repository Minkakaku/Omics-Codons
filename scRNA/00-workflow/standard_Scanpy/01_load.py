"""合并 10x 矩阵，只保留所有样本共有的基因。"""
from pathlib import Path
import re
import shutil

import anndata as ad
import pandas as pd
import scanpy as sc
from settings import colors, project_colors, processed, result_dirs

copy_cellranger_outputs = False  # 开启后同时复制报告、cloupe 和 MTX 目录
group_patterns = {
    "CON": r"(?i)(^|[_-])con(?:trol)?([_-]|$)",
    "EXP": r"(?i)(^|[_-])exp(?:eriment)?([_-]|$)",
}
samples = pd.read_csv("config/samples.tsv", sep="\t", dtype=str, keep_default_na=False)
if samples.empty or samples["sample"].duplicated().any() or samples["sample"].str.strip().eq("").any():
    raise ValueError("请在 config/samples.tsv 为每个样本填写唯一名称。")
if samples["sample"].str.contains(r"[/\\]").any() or samples["sample"].isin([".", ".."]).any():
    raise ValueError("sample 只能写样本名，目录请填在 input 列。")

# 兼容原 Python 样本表 raw、sample、group，raw 是 00-data/raw 下的样本目录。
if "input" not in samples and "raw" in samples:
    inputs = []
    for raw in samples["raw"]:
        outs = Path("00-data/raw") / raw / "outs"
        matrix = outs / "filtered_feature_bc_matrix"
        inputs.append(matrix if matrix.is_dir() else outs / "filtered_feature_bc_matrix.h5")
    samples["input"] = inputs
    if "group" not in samples:
        samples["group"] = ""
    for idx, row in samples[samples["group"].eq("")].iterrows():
        samples.at[idx, "group"] = next(
            (g for g, pattern in group_patterns.items() if re.search(pattern, row["sample"])), row["sample"]
        )
if not {"group", "input"}.issubset(samples) or samples[["group", "input"]].eq("").any().any():
    raise ValueError("请在 config/samples.tsv 填写分组和矩阵路径。")

out_dir = result_dirs["data"]
out_dir.mkdir(parents=True, exist_ok=True)
parts = []
for row in samples.itertuples(index=False):
    path = Path(row.input)
    if path.is_dir():
        sample = sc.read_10x_mtx(path, var_names="gene_symbols", gex_only=True)
    else:
        sample = sc.read_10x_h5(path, gex_only=True)
    sample.var_names_make_unique()
    sample.obs["barcode"] = sample.obs_names.astype(str)
    sample.obs_names = pd.Index(row.sample + ":" + sample.obs["barcode"], name="cell_id")
    sample.obs["sample"] = row.sample
    sample.obs["group"] = row.group
    parts.append(sample)
    if copy_cellranger_outputs:
        target = out_dir / row.sample
        target.mkdir(exist_ok=True)
        for filename in ("metrics_summary.csv", "cloupe.cloupe", "web_summary.html"):
            file = path.parent / filename
            if file.is_file():
                shutil.copy2(file, target / filename)
        matrix = path.parent / "filtered_feature_bc_matrix"
        if matrix.is_dir():
            shutil.copytree(matrix, target / matrix.name, dirs_exist_ok=True)

adata = ad.concat(parts, join="inner", merge="same", index_unique=None)
adata.var_names_make_unique()
if not adata.n_vars:
    raise ValueError("样本没有共同基因，请核对物种和基因标识。")
for field in ["sample", "group"]:
    labels = samples[field].drop_duplicates().tolist()
    adata.obs[field] = pd.Categorical(adata.obs[field], categories=labels)
    adata.uns[field + "_colors"] = project_colors(labels, "groups") if field == "group" else colors(labels)
adata.obs["sample"].value_counts().to_csv(out_dir / "cells_per_sample.csv")
adata.write_h5ad(processed / "00_adata_raw.h5ad")
