from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from settings import cfg, processed, results, save_figure, write_result_readme
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from settings import palette, two_group_tests, group_palette, safe_label

def proximity_sample_summary_fast(adata, radius=50, distance_bins=(0, 50, 100, 150, 200),
                                  celltype_col="celltype", coord_key="spatial", workers=1,
                                  return_cell_proportions=False, interaction_rows=None):
    """与Xenium模板proximity_sample_summary同口径的低内存实现。

    坐标单位µm；各样本独立KD树。半径比例先逐细胞计算，再对来源类型求均值；
    无邻居细胞贡献全零。环带严格为(low, high]，输出计数的细胞间中位数，
    不做面积标准化。不同细胞的重合坐标在半径内计数，在第一个环带中排除。
    通过目标类型树的累计计数避免存储数亿条邻接边；不抽样、不改变统计口径。
    return_cell_proportions=True时额外返回逐细胞宽表，用于描述性分布图。
    """
    values = adata.obs[celltype_col]
    levels = ([str(x) for x in values.cat.categories] if isinstance(values.dtype, pd.CategoricalDtype)
              else sorted(pd.unique(values.astype(str)).tolist()))
    edges = np.asarray(distance_bins, dtype=float)
    if radius <= 0 or len(edges) < 2 or edges[0] < 0 or np.any(np.diff(edges) <= 0):
        raise ValueError("Invalid radius or distance bins")
    radius_rows, annulus_rows, cell_frames = [], [], []
    for sample in adata.obs["sample"].drop_duplicates():
        tmp = adata[adata.obs["sample"] == sample]
        coords = np.asarray(tmp.obsm[coord_key], dtype=float)
        types = tmp.obs[celltype_col].astype(str).to_numpy()
        if coords.shape != (len(types), 2) or not np.isfinite(coords).all():
            raise ValueError("Coordinates must be finite 2D positions in micrometres")
        if tmp.obs["group"].nunique() != 1:
            raise ValueError("Each sample must belong to exactly one group")
        group = str(tmp.obs["group"].iloc[0])
        radius_counts = np.zeros((len(types), len(levels)), dtype=np.int32)
        ring_counts = np.zeros((len(edges)-1, len(types), len(levels)), dtype=np.int32)
        for j, target in enumerate(levels):
            target_mask = types == target
            if not target_mask.any():
                continue
            tree = cKDTree(coords[target_mask])
            cumulative = {r: tree.query_ball_point(coords, r, return_length=True, workers=workers)
                          for r in sorted(set(edges.tolist() + [float(radius)]))}
            radius_counts[:, j] = cumulative[float(radius)] - target_mask.astype(int)
            for k, (low, high) in enumerate(zip(edges[:-1], edges[1:])):
                ring_counts[k, :, j] = cumulative[high] - cumulative[low]
        denominator = radius_counts.sum(axis=1, keepdims=True)
        proportions = np.divide(radius_counts, denominator,
                                out=np.zeros_like(radius_counts, dtype=float), where=denominator > 0)
        assert (radius_counts >= 0).all() and (ring_counts >= 0).all()
        if return_cell_proportions:
            frame = pd.DataFrame(proportions, index=tmp.obs_names, columns=levels)
            frame.index.name = "cell_id"
            frame.insert(0, "neighbor_count", denominator.ravel())
            frame.insert(0, "source_celltype", types)
            frame.insert(0, "sample", sample)
            cell_frames.append(frame)
        for source in levels:
            selected = types == source
            n = int(selected.sum())
            if not n:
                continue
            # 复用半径查询结果，避免为 HD 大切片展开所有邻接边。
            if interaction_rows is not None:
                for target, count in zip(levels, radius_counts[selected].sum(axis=0)):
                    interaction_rows.append(dict(sample=sample, group=group, source=source,
                                                 target=target, directed_edges=int(count)))
            for target, value in zip(levels, proportions[selected].mean(axis=0)):
                radius_rows.append(dict(sample=sample, group=group, source_celltype=source,
                    target_celltype=target, proportion=float(value), source_cells=n))
            for k, (low, high) in enumerate(zip(edges[:-1], edges[1:])):
                for target, value in zip(levels, np.median(ring_counts[k, selected, :], axis=0)):
                    annulus_rows.append(dict(sample=sample, group=group, source_celltype=source,
                        target_celltype=target, distance_range=f"{low:g}-{high:g}",
                        distance_mid=(low+high)/2, median_count=float(value), source_cells=n))
    result = pd.DataFrame(radius_rows), pd.DataFrame(annulus_rows)
    if return_cell_proportions:
        return *result, pd.concat(cell_frames)
    return result


def proximity_sample_summary(adata, radius=50, distance_bins=(0, 50, 100, 150, 200),
                             label_col="celltype", coord_key="spatial_um", interaction_rows=None):
    # 沿用原版结果列与单位，切换到同仓库的按目标类型累积计数实现。
    radius_table, rings = proximity_sample_summary_fast(
        adata, radius, distance_bins, celltype_col=label_col, coord_key=coord_key, interaction_rows=interaction_rows
    )
    labels = {"source_celltype": "source", "target_celltype": "target"}
    return (radius_table.rename(columns=labels).drop(columns="source_cells"),
            rings.rename(columns=labels).drop(columns="source_cells"))


def proximity_analysis(adata, out_dir, radius=50, distance_bins=(0, 50, 100, 150, 200), group_colors=None):
    import seaborn as sns

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    interactions = []
    radius_table, annulus_table = proximity_sample_summary(adata, radius, distance_bins, interaction_rows=interactions)
    edges = pd.DataFrame(interactions)
    edges.to_csv(out_dir / f"Interaction_matrix_{radius}um_by_sample.tsv", sep="\t", index=False)
    for sample, frame in edges.groupby("sample", observed=True):
        matrix = frame.pivot(index="source", columns="target", values="directed_edges")
        size = max(5, 2 + 0.35 * len(matrix))
        fig, ax = plt.subplots(figsize=(size, size))
        sns.heatmap(matrix, cmap="npg_sequential", square=True, ax=ax, cbar_kws={"label": "Directed edges"})
        ax.set_title(f"{sample} · {radius} µm")
        save_figure(out_dir / f"{safe_label(sample)}_interaction_matrix_{radius}um", fig)
    tests = two_group_tests(radius_table, "proportion", ["source", "target"])
    radius_table.to_csv(out_dir / f"Proximity_{radius}um_by_sample.tsv", sep="\t", index=False)
    annulus_table.to_csv(out_dir / "Proximity_distance_bins_by_sample.tsv", sep="\t", index=False)
    if not tests.empty and tests["p_value"].notna().any():
        tests.to_csv(out_dir / f"Proximity_{radius}um_group_tests.tsv", sep="\t", index=False)
    else:
        print("没有可报告的两组检验，跳过检验表。已有的检验表不适用于本次结果。")
    palette = group_palette(radius_table["group"].drop_duplicates(), group_colors)

    for source in radius_table["source"].drop_duplicates():
        source_dir = out_dir / safe_label(source)
        source_dir.mkdir(exist_ok=True)
        data = radius_table[radius_table["source"] == source]
        fig, ax = plt.subplots(figsize=(max(9, data["target"].nunique() * 0.65), 5))
        sns.boxplot(data=data, x="target", y="proportion", hue="group", palette=palette, showfliers=False, ax=ax)
        sns.stripplot(data=data, x="target", y="proportion", hue="group", palette=palette, dodge=True, legend=False, ax=ax)
        ax.tick_params(axis="x", rotation=75)
        ax.set(xlabel="", ylabel=f"Neighbor proportion within {radius} µm")
        ax.legend(title="", bbox_to_anchor=(1.02, 1), loc="upper left")
        ax.grid(False)
        save_figure(source_dir / f"Proximity_{radius}um", fig)

        annulus = annulus_table[annulus_table["source"] == source]
        grid = sns.relplot(data=annulus, x="distance_mid", y="median_count", hue="group", col="target", col_wrap=4, kind="line", marker="o", errorbar="se", palette=palette, facet_kws={"sharey": False})
        grid.set_axis_labels("Distance from source (µm)", "Median neighboring-bin count")
        save_figure(source_dir / "Proximity_distance_ranges", grid.fig)
    write_result_readme(
        out_dir,
        "08 Proximity analysis",
        "在每张切片的 µm 坐标中计算固定半径邻近比例和多个距离环带。组间比较以样本为单位。邻接矩阵记录半径内的有向邻接数，排除自身。同类的每对相邻单元贡献两条边。",
    )
    return radius_table, annulus_table, tests

if __name__ == "__main__":
    adata = sc.read_h5ad(processed / "04_adata_annotated.h5ad")
    proximity_analysis(
        adata,
        results / "08-Proximity_analysis",
        radius=cfg["proximity_radius_um"],
        distance_bins=cfg["proximity_bins_um"],
        group_colors=palette["groups"],
    )
