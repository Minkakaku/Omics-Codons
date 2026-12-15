"""读取 Xenium 输出目录。一个 FOV 一行，按共有基因合并。"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from spatialdata_io import xenium
from settings import processed, project_colors

apply_roi = False
workers = 1  # 同时读取的 FOV 数
xenium_jobs = 6
raw_dir = Path("00-data/raw")
roi_dir = Path("config/ROI")
info = pd.read_csv("config/samples.tsv", sep="\t", dtype=str, keep_default_na=False)
if not {"raw", "fov", "sample", "group"}.issubset(info) or info.empty:
    raise ValueError("请在 config/samples.tsv 按 raw、fov、sample、group 填写视野。")
for key in ("raw", "fov", "sample", "group"):
    info[key] = info[key].str.strip()
    if info[key].eq("").any():
        raise ValueError(f"样本表的 {key} 列有空值。")
if info["fov"].duplicated().any() or info["raw"].duplicated().any():
    raise ValueError("每个原始目录和 FOV 只填一行。多 ROI 用逗号分隔。")
if info["sample"].str.contains(".csv_", regex=False).any() and not apply_roi:
    raise ValueError("检测到 ROI 拆分，请设置 apply_roi = True。")


def read_fov(record):
    # 只需表达矩阵、细胞表和微米坐标，无需把图像与全量转录本载入内存。
    sdata = xenium(
        raw_dir / record.raw, cells_as_circles=True, n_jobs=xenium_jobs,
        cells_boundaries=False, nucleus_boundaries=False, cells_labels=False, nucleus_labels=False,
        transcripts=False, morphology_mip=False, morphology_focus=False, aligned_images=False,
    )
    table = sdata.tables["table"].copy()
    table.var_names_make_unique()
    if "cell_id" not in table.obs:
        table.obs["cell_id"] = table.obs_names
    table.obs["cell_id"] = table.obs["cell_id"].astype(str)
    table.obs["fov"] = record.fov
    table.obs["sample"] = record.sample
    table.obs["group"] = record.group
    table.obs_names = pd.Index(record.fov + ":" + table.obs["cell_id"], name="cell_key")
    if not table.obs_names.is_unique:
        raise ValueError(f"视野 {record.fov} 存在重复 cell_id。")
    if apply_roi and ".csv_" in record.sample:
        names = record.sample.split(",")
        groups = record.group.split(",")
        if len(names) != len(groups):
            raise ValueError(f"视野 {record.fov} 的 ROI 与分组数不一致。")
        assignments = []
        for token, group in zip(names, groups):
            roi_name, sample = token.strip().split(".csv_", 1)
            roi = pd.read_csv(roi_dir / f"{roi_name}.csv", skiprows=2, dtype=str, keep_default_na=False)
            ids = roi["Cell ID" if "Cell ID" in roi else "cell_id"].str.strip().drop_duplicates()
            if not ids.isin(table.obs["cell_id"]).any():
                raise ValueError(f"{record.fov} 与 {roi_name}.csv 没有匹配的细胞。")
            assignments.append(pd.DataFrame({"sample": sample.strip(), "group": group.strip()}, index=ids))
        mapping = pd.concat(assignments)
        if not mapping.index.is_unique:
            raise ValueError(f"视野 {record.fov} 的 ROI 有重叠细胞，请先核对归属。")
        table = table[table.obs["cell_id"].isin(mapping.index)].copy()
        for key in ("sample", "group"):
            table.obs[key] = table.obs["cell_id"].map(mapping[key])
    return table


records = list(info.itertuples(index=False))
if workers > 1:
    with ThreadPoolExecutor(max_workers=workers) as pool:
        tables = list(pool.map(read_fov, records))
else:
    tables = [read_fov(record) for record in records]
adata = ad.concat(tables, join="inner", merge="same", index_unique=None)
del tables
if not adata.n_vars or not adata.obs_names.is_unique or not np.isfinite(adata.obsm["spatial"]).all():
    raise ValueError("请核对共有基因、细胞编号及空间坐标。")
if adata.obs.groupby("sample", observed=True)["group"].nunique().gt(1).any():
    raise ValueError("同一样本不能对应多个分组。")
for key in ("sample", "fov", "group"):
    values = adata.obs[key].astype(str)
    if values.eq("").any() or values.isin([".", ".."]).any() or values.str.contains(r"[/\\:]").any():
        raise ValueError(f"请为 {key} 使用有效的名称，避免路径分隔符或冒号。")
    labels = values.drop_duplicates().tolist()
    adata.obs[key] = pd.Categorical(values, categories=labels)
    if key != "fov":
        adata.uns[key + "_colors"] = project_colors(labels, key + "s")

adata.obs["cell_id_sample"] = adata.obs["cell_id"].astype(str) + "-" + adata.obs["sample"].astype(str)
adata.write_h5ad(processed / "00_adata_raw.h5ad")
print(adata.shape)
print(pd.crosstab(adata.obs["sample"], adata.obs["fov"]))
