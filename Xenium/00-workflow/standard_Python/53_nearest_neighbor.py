"""每个细胞的最近邻。分布图描述细胞，统计检验使用独立样本的中位距离。"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy.spatial import cKDTree
from settings import fields, processed, results, save_figure, palette, two_group_tests, type_dir

adata = sc.read_h5ad(processed / "04_adata_annotated.h5ad")
out_dir = results / "09-Nearest_neighbor"
out_dir.mkdir(parents=True, exist_ok=True)
rows = []
for sample, fov, positions in fields(adata):
    if len(positions) < 2:
        print(f"跳过没有邻居的视野 {sample}/{fov}。")
        continue
    obs = adata.obs.iloc[positions]
    coords = adata.obsm["spatial"][positions]
    dist, idx = cKDTree(coords).query(coords, k=2)
    # 若两个细胞坐标完全重合，按索引排除自身。
    i = np.arange(len(positions))
    col = (idx[:, 0] == i).astype(int)
    labels = obs["celltype"].astype(str).to_numpy()
    rows.append(pd.DataFrame({
        "cell_id": obs.index, "source_type": labels, "neighbor_type": labels[idx[i, col]],
        "distance": dist[i, col], "sample": sample, "group": obs["group"].iloc[0],
    }))
if not rows:
    raise ValueError("没有包含两个及以上细胞的视野。")
distances = pd.concat(rows, ignore_index=True)
summary = (
    distances.groupby(["sample", "group", "source_type", "neighbor_type"], observed=True)["distance"]
    .median()
    .rename("median_distance")
    .reset_index()
)
tests = two_group_tests(summary, "median_distance", ["source_type", "neighbor_type"])
distances.to_csv(out_dir / "Nearest_neighbor_cell_distances.tsv", sep="\t", index=False)
summary.to_csv(out_dir / "Nearest_neighbor_sample_medians.tsv", sep="\t", index=False)
if not tests.empty and tests["p_value"].notna().any():
    tests.to_csv(out_dir / "Nearest_neighbor_group_tests.tsv", sep="\t", index=False)
else:
    print("没有可报告的两组检验，跳过检验表。已有的检验表不适用于本次结果。")

group_colors = palette["groups"]
for source in summary["source_type"].drop_duplicates():
    data = summary[summary["source_type"] == source]
    targets = data["neighbor_type"].drop_duplicates().tolist()
    ncols = 4
    nrows = int(np.ceil(len(targets) / ncols))
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 4, nrows * 4), squeeze=False)
    source_tests = tests[tests["source_type"] == source].set_index("neighbor_type")
    for ax, target in zip(axes.ravel(), targets):
        panel = data[data["neighbor_type"] == target]
        sns.boxplot(data=panel, x="group", y="median_distance", hue="group", palette=group_colors, showfliers=False, ax=ax, legend=False)
        sns.stripplot(data=panel, x="group", y="median_distance", hue="group", palette=group_colors, ax=ax, legend=False)
        ymax = panel["median_distance"].max()
        label = source_tests.loc[target, "significance"] if target in source_tests.index else "NA"
        ax.text((panel["group"].nunique()-1)/2, ymax * 1.08 if ymax else 0.2, label, ha="center")
        ax.set_ylim(top=(ymax * 1.18 if ymax else 1))
        ax.set_title(str(target))
        ax.set_xlabel("")
        ax.set_ylabel("Median nearest-neighbor distance (µm)")
        ax.grid(False)
    for ax in axes.ravel()[len(targets):]:
        ax.remove()
    fig.suptitle(f"Source: {source}", y=1.01)

    source_dir = type_dir(out_dir, source)
    fig.tight_layout()
    save_figure(source_dir / "Nearest_neighbor_distance_by_group", fig)

    # 保留原始 notebook 的距离分布视图。单值不能估计密度，用竖线标出。
    points = distances[distances["source_type"] == source]
    points.to_csv(source_dir / "Nearest_neighbor_proportion.tsv", sep="\t", index=False)
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 4, nrows * 3.6), squeeze=False)
    for ax, target in zip(axes.ravel(), targets):
        panel = points[points["neighbor_type"] == target]
        for group, df in panel.groupby("group", observed=True):
            if df["distance"].nunique() > 1:
                sns.kdeplot(x=df["distance"], color=group_colors[group], label=group, cut=0, ax=ax)
            else:
                ax.axvline(df["distance"].iloc[0], color=group_colors[group], label=group)
        ax.set_title(str(target))
        ax.set_xlabel("Nearest-neighbor distance (µm)")
        ax.set_ylabel("Density")
        ax.legend(frameon=False)
        ax.grid(False)
    for ax in axes.ravel()[len(targets):]:
        ax.remove()
    fig.suptitle(f"Source: {source}")
    fig.tight_layout()
    save_figure(source_dir / "Nearest_neighbor_proportion", fig)
