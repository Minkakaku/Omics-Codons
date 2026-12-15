from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from settings import cfg, processed, results, save_figure, write_result_readme
from scipy.spatial import cKDTree
from settings import palette, two_group_tests, group_palette, safe_label

def nearest_neighbor_table(adata, label_col="celltype", coord_key="spatial_um"):
    """每张切片按目标类型批量查询，保留同类中的其他单元。"""
    rows = []
    for sample in adata.obs["sample"].drop_duplicates():
        tmp = adata[adata.obs["sample"] == sample]
        coords = np.asarray(tmp.obsm[coord_key])
        labels = tmp.obs[label_col].astype(str).to_numpy()
        group = str(tmp.obs["group"].iloc[0])
        for target in sorted(set(labels)):
            same = labels == target
            tree = cKDTree(coords[same])
            # 第二近距离排除了自身，只有一个同类时第二近不存在。
            distance, _ = tree.query(coords, k=2)
            nearest = np.where(same, distance[:, 1], distance[:, 0])
            valid = np.isfinite(nearest)
            rows.append(pd.DataFrame({
                "bin_id": tmp.obs_names[valid], "sample": sample, "group": group,
                "source": labels[valid], "target": target, "distance_um": nearest[valid],
            }))
    return pd.concat(rows, ignore_index=True)


def nearest_neighbor_analysis(adata, out_dir, group_colors=None):
    import seaborn as sns

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    distances = nearest_neighbor_table(adata)
    summary = distances.groupby(["sample", "group", "source", "target"], observed=True)["distance_um"].median().reset_index()
    tests = two_group_tests(summary, "distance_um", ["source", "target"])
    distances.to_csv(out_dir / "nearest_neighbor_distances_by_bin.tsv", sep="\t", index=False)
    summary.to_csv(out_dir / "nearest_neighbor_median_by_sample.tsv", sep="\t", index=False)
    if not tests.empty and tests["p_value"].notna().any():
        tests.to_csv(out_dir / "nearest_neighbor_group_tests.tsv", sep="\t", index=False)
    else:
        print("没有可报告的两组检验，跳过检验表。已有的检验表不适用于本次结果。")
    palette = group_palette(summary["group"].drop_duplicates(), group_colors)
    for source in summary["source"].drop_duplicates():
        data = summary[summary["source"] == source]
        grid = sns.catplot(data=data, x="group", y="distance_um", hue="group", col="target", col_wrap=4, kind="box", palette=palette, sharey=False, legend=False)
        grid.set_axis_labels("", "Median nearest distance (µm)")
        save_figure(out_dir / f"{safe_label(source)}_nearest_neighbor_distance", grid.fig)
    write_result_readme(
        out_dir,
        "09 Nearest-neighbor analysis",
        "每个来源 bin 到每一种目标标签的最近距离均在同一切片内计算，随后用样本中位数进行组间比较。",
    )
    return distances, summary, tests

if __name__ == "__main__":
    adata = sc.read_h5ad(processed / "04_adata_annotated.h5ad")
    nearest_neighbor_analysis(
        adata,
        results / "09_Nearest_neighbor",
        palette["groups"],
    )
