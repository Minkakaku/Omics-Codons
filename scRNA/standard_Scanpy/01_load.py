"""读取共用样本表，合并 10x filtered H5 或 MTX。"""
from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc
from settings import colors, project_colors, processed, results

samples = pd.read_csv("config/samples.tsv", sep="\t", dtype=str, keep_default_na=False)
if samples.empty or samples["sample"].duplicated().any() or (samples[["sample", "group", "input"]] == "").any().any():
    raise ValueError("请在 config/samples.tsv 为每个样本填写唯一名称、分组和矩阵路径。")

if samples["sample"].str.contains(r"[/\\]").any() or samples["sample"].isin([".", ".."]).any():
    raise ValueError("sample 只能写样本名，目录请填在 input 列。")
parts = []
for row in samples.itertuples(index=False):
    path = Path(row.input)
    if path.is_dir():
        sample = sc.read_10x_mtx(path, var_names="gene_symbols", gex_only=True)
    else:
        sample = sc.read_10x_h5(path, gex_only=True)
    sample.var_names_make_unique()
    sample.obs_names = row.sample + ":" + sample.obs_names
    sample.obs["sample"] = row.sample
    sample.obs["group"] = row.group
    parts.append(sample)

adata = ad.concat(parts, join="outer", merge="first", fill_value=0)
for field in ["sample", "group"]:
    labels = samples[field].drop_duplicates().tolist()
    adata.obs[field] = pd.Categorical(adata.obs[field], categories=labels)
    adata.uns[field + "_colors"] = project_colors(labels, "groups") if field == "group" else colors(labels)
out_dir = results / "01-CellRanger"
out_dir.mkdir(parents=True, exist_ok=True)
adata.obs["sample"].value_counts().to_csv(out_dir / "cells_per_sample.csv")
adata.write_h5ad(processed / "00_adata_raw.h5ad")
