"""半径内的邻居构成和分距离环带的邻居计数。坐标单位为 µm。"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy.spatial import cKDTree
from settings import fields, processed, results, save_figure, palette, two_group_tests, type_dir

radius = 50
distance_bins = (0, 50, 100, 150, 200)
adata = sc.read_h5ad(processed / "04_adata_annotated.h5ad")
out_dir = results / "08-Proximity_analysis"
out_dir.mkdir(parents=True, exist_ok=True)
if radius <= 0 or len(distance_bins) < 2 or min(distance_bins) < 0 or min(np.diff(distance_bins)) <= 0:
    raise ValueError("请填写正半径和递增的非负距离边界。")
categories = list(adata.obs["celltype"].cat.categories)
types = adata.obs["celltype"].cat.codes.to_numpy()
rings = list(zip(distance_bins[:-1], distance_bins[1:]))
parts = list(fields(adata))
radius_rows, annulus_rows = [], []

# 各视野单独建树。一个样本的所有来源细胞一起求均值或中位数。
for sample in adata.obs["sample"].drop_duplicates():
    views = []
    for name, fov, positions in parts:
        if name == sample:
            coords = adata.obsm["spatial"][positions]
            views.append((coords, types[positions], cKDTree(coords)))
    group = adata.obs.loc[adata.obs["sample"] == sample, "group"].iloc[0]
    for code, source in enumerate(categories):
        n = sum(np.count_nonzero(labels == code) for _, labels, _ in views)
        if not n:
            continue
        fractions = np.zeros(len(categories))
        counts = np.zeros((len(rings), n, len(categories)), dtype=np.int32)
        row = 0
        for coords, labels, tree in views:
            for i in np.flatnonzero(labels == code):
                # 逐个查询，不为整张切片同时缓存所有邻居列表。无邻居时保留零。
                ids = np.asarray(tree.query_ball_point(coords[i], max(radius, distance_bins[-1])), dtype=int)
                ids = ids[ids != i]
                distance = np.linalg.norm(coords[ids] - coords[i], axis=1)
                near = labels[ids[distance <= radius]]
                if len(near):
                    fractions += np.bincount(near, minlength=len(categories)) / len(near)
                for j, (low, high) in enumerate(rings):
                    in_ring = labels[ids[(distance > low) & (distance <= high)]]
                    counts[j, row] = np.bincount(in_ring, minlength=len(categories))
                row += 1

        for target, value in zip(categories, fractions / n):
            radius_rows.append((sample, group, source, target, value, n))
        for (low, high), medians in zip(rings, np.median(counts, axis=1)):
            for target, value in zip(categories, medians):
                annulus_rows.append((sample, group, source, target, f"{low}-{high}", (low+high)/2, value, n))

keys = ["sample", "group", "source_celltype", "target_celltype"]
radius_table = pd.DataFrame(radius_rows, columns=[*keys, "proportion", "source_cells"])
annulus_table = pd.DataFrame(annulus_rows, columns=[*keys, "distance_range", "distance_mid",
                                                   "median_count", "source_cells"])
radius_table.to_csv(out_dir / f"proximity_{radius}um_by_sample.tsv", sep="\t", index=False)
annulus_table.to_csv(out_dir / "proximity_distance_bins_by_sample.tsv", sep="\t", index=False)
tests = two_group_tests(radius_table, "proportion", ["source_celltype", "target_celltype"])
if not tests.empty and tests["p_value"].notna().any():
    tests.to_csv(out_dir / f"proximity_{radius}um_group_tests.tsv", sep="\t", index=False)
else:
    print("没有可报告的两组检验，跳过检验表。已有的检验表不适用于本次结果。")
group_colors = palette["groups"]

for source in radius_table["source_celltype"].drop_duplicates():
    source_dir = type_dir(out_dir, source)
    data = radius_table[radius_table["source_celltype"] == source]
    order = data["target_celltype"].drop_duplicates().tolist()
    fig, ax = plt.subplots(figsize=(max(10, len(order) * 0.65), 6))
    sns.boxplot(data=data, x="target_celltype", y="proportion", hue="group", order=order, palette=group_colors, showfliers=False, ax=ax)
    sns.stripplot(data=data, x="target_celltype", y="proportion", hue="group", order=order, palette=group_colors, dodge=True, ax=ax, legend=False)
    source_tests = tests[tests["source_celltype"] == source].set_index("target_celltype")
    ymax = data["proportion"].max()
    for x, target in enumerate(order):
        if target in source_tests.index:
            ax.text(x, ymax * 1.08 if ymax else 0.02, source_tests.loc[target, "significance"], ha="center")
    ax.set_ylim(top=(ymax * 1.18 if ymax else 0.05))
    ax.set_xlabel("")
    ax.set_ylabel(f"Neighbor proportion within {radius} µm")
    ax.tick_params(axis="x", rotation=75)
    ax.grid(False)
    ax.legend(title="", bbox_to_anchor=(1.02, 1), loc="upper left")
    save_figure(source_dir / f"proximity_{radius}um", fig)

    annulus = annulus_table[annulus_table["source_celltype"] == source]
    grid = sns.relplot(
        data=annulus,
        x="distance_mid",
        y="median_count",
        hue="group",
        col="target_celltype",
        col_wrap=4,
        kind="line",
        marker="o",
        errorbar="se",
        palette=group_colors,
        facet_kws={"sharey": False},
    )
    grid.set_axis_labels("Distance from source cell (µm)", "Median neighboring-cell count")
    save_figure(source_dir / "proximity_distance_ranges", grid.fig)
