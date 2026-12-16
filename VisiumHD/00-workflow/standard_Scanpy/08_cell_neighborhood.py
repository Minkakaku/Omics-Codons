from pathlib import Path

import numpy as np
import pandas as pd
from composition import summarize_composition
import scanpy as sc
from settings import cfg, processed, results, save_figure, write_result_readme
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
from settings import palette, two_group_tests, group_palette

from matplotlib.colors import LinearSegmentedColormap
from settings import NPG_DIVERGING, categorical_palette, spatial_scatter

def cn_group_comparison(sample_table, out_dir, n_clusters, group_colors=None):
    import seaborn as sns
    from matplotlib.path import Path as MplPath
    from matplotlib.patches import PathPatch
    from matplotlib.ticker import PercentFormatter

    out_dir = Path(out_dir)
    cn_order = [f"CN{x}" for x in range(n_clusters)]
    group_order = sample_table["group"].drop_duplicates().tolist()
    palette = group_palette(group_order, group_colors)
    tests = two_group_tests(sample_table, "proportion", ["CN"], method="welch_ttest")

    fig, ax = plt.subplots(figsize=(max(7, n_clusters * 0.72), 4.6))
    sns.boxplot(data=sample_table, x="CN", y="proportion", hue="group", order=cn_order,
                hue_order=group_order, palette=palette, showfliers=False, width=0.55,
                linewidth=0.75, ax=ax)
    sns.stripplot(data=sample_table, x="CN", y="proportion", hue="group", order=cn_order,
                  hue_order=group_order, palette=palette, dodge=True, legend=False,
                  size=4.2, linewidth=0.4, edgecolor="white", ax=ax)
    pad = max(0.005, sample_table["proportion"].max() * 0.06)
    top = sample_table["proportion"].max()
    for i, cn_id in enumerate(cn_order):
        label = tests.loc[tests["CN"].astype(str) == cn_id, "p_signif"]
        if len(label) and label.iloc[0]:
            y = sample_table.loc[sample_table["CN"].astype(str) == cn_id, "proportion"].max() + pad
            ax.text(i, y, label.iloc[0], ha="center", va="bottom", fontsize=10)
            top = max(top, y + pad)
    ax.set(xlabel="", ylabel="CN proportion", ylim=(0, top + pad))
    ax.tick_params(axis="x", rotation=45, length=0)
    ax.legend(title="", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    ax.grid(False)
    sns.despine(ax=ax)
    save_figure(out_dir / f"CNs_{n_clusters}_proportions_by_sample", fig, dpi=600)

    pooled = sample_table.pivot_table(index="group", columns="CN", values="n_cells", aggfunc="sum", fill_value=0)
    pooled = pooled.reindex(index=group_order, columns=cn_order, fill_value=0)
    stem = out_dir / f"CNs_{n_clusters}_group_pooled_roe"
    pooled, group_table = summarize_composition(pooled, stem, "CN", "n_cells")
    group_table.to_csv(stem.with_suffix(".tsv"), sep="\t", index=False)
    colors = categorical_palette(cn_order)
    x = np.arange(len(group_order))
    bottoms = np.zeros(len(group_order))
    fig, ax = plt.subplots(figsize=(4.8, 5.2))
    for cn_id in cn_order:
        values = pooled[cn_id].to_numpy()
        tops = bottoms + values
        for j in range(len(group_order) - 1):
            left, right = x[j] + 0.18, x[j + 1] - 0.18
            control_1, control_2 = left + (right - left) * 0.45, left + (right - left) * 0.55
            path = MplPath(
                [(left, bottoms[j]), (control_1, bottoms[j]), (control_2, bottoms[j + 1]),
                 (right, bottoms[j + 1]), (right, tops[j + 1]),
                 (control_2, tops[j + 1]), (control_1, tops[j]), (left, tops[j]),
                 (left, bottoms[j])],
                [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
                 MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
                 MplPath.CLOSEPOLY],
            )
            ax.add_patch(PathPatch(path, facecolor=colors[cn_id], edgecolor="none", alpha=0.68))
        ax.bar(x, values, bottom=bottoms, width=0.36, color=colors[cn_id],
               edgecolor="none", linewidth=0, label=cn_id, zorder=2)
        bottoms = tops
    ax.set(xlabel="", ylabel="Percentage", ylim=(0, 1), xticks=x, xticklabels=group_order)
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.tick_params(axis="x", rotation=45, length=0)
    ax.legend(title="", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    ax.grid(False)
    sns.despine(ax=ax)
    save_figure(out_dir / f"CNs_{n_clusters}_group_pooled_stacked_proportion", fig, dpi=600)
    return tests


def neighborhood_composition(adata, label_col="celltype", k=10, coord_key="spatial_um"):
    labels = adata.obs[label_col].astype(str)
    levels = sorted(labels.unique())
    composition = pd.DataFrame(0.0, index=adata.obs_names, columns=levels)

    for sample in adata.obs["sample"].drop_duplicates():
        tmp = adata[adata.obs["sample"] == sample]
        coords = np.asarray(tmp.obsm[coord_key])
        n_neighbors = min(int(k) + 1, tmp.n_obs)
        _, indices = cKDTree(coords).query(coords, k=n_neighbors)
        if indices.ndim == 1:
            indices = indices[:, None]
        local_labels = tmp.obs[label_col].astype(str).to_numpy()
        if n_neighbors <= 1:
            raise ValueError(f"切片 {sample} 不能独立计算邻域，请检查细胞数与 k。")
        # 重合坐标时自身不一定排第一。每行排除自身后保留相同数量的邻居。
        codes = pd.Categorical(local_labels, categories=levels).codes
        mat = np.zeros((tmp.n_obs, len(levels)), dtype=float)
        row = np.arange(tmp.n_obs)
        for column in indices.T:
            valid = column != row
            mat[row[valid], codes[column[valid]]] += 1
        missed = ~(indices == row[:, None]).any(axis=1)
        mat[row[missed], codes[indices[missed, -1]]] -= 1
        composition.loc[tmp.obs_names] = mat / (n_neighbors - 1)
    return composition


def cell_neighborhoods(
    adata,
    out_dir,
    label_col="celltype",
    k=10,
    n_clusters=10,
    group_colors=None,
    seed=0,
    composition=None,
):
    import seaborn as sns
    from sklearn.cluster import MiniBatchKMeans

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    if composition is None:
        composition = neighborhood_composition(adata, label_col, k)
    model = MiniBatchKMeans(n_clusters=n_clusters, random_state=seed, n_init="auto")
    cn = pd.Categorical([f"CN{x}" for x in model.fit_predict(composition)], ordered=False)
    cn_col = f"CNs_{n_clusters}"
    adata.obs[cn_col] = cn

    centers = pd.DataFrame(
        model.cluster_centers_,
        columns=composition.columns,
        index=[f"CN{x}" for x in range(n_clusters)],
    )
    tissue = pd.get_dummies(adata.obs[label_col].astype(str)).reindex(columns=composition.columns, fill_value=0).mean()
    enrichment = np.log2((centers + 1e-6).div(tissue + 1e-6, axis=1))
    enrichment.to_csv(out_dir / f"CNs_{n_clusters}_log2_enrichment.tsv", sep="\t")
    grid = sns.clustermap(
        enrichment,
        cmap=LinearSegmentedColormap.from_list("npg_diverging", NPG_DIVERGING),
        center=0,
        vmin=-2,
        vmax=2,
        row_cluster=False,
        col_cluster=False,
        figsize=(max(7, 0.55 * enrichment.shape[1] + 3), 6),
    )
    save_figure(out_dir / f"CNs_{n_clusters}_log2_enrichment", grid.fig)

    counts = pd.crosstab(adata.obs["sample"], adata.obs[cn_col])
    sample_groups = adata.obs[["sample", "group"]].drop_duplicates("sample")
    _, long = summarize_composition(counts, out_dir / f"CNs_{n_clusters}_proportions_by_sample_roe", "CN", "n_cells")
    long = long.merge(sample_groups, on="sample", how="left")
    long.to_csv(out_dir / f"CNs_{n_clusters}_proportions_by_sample.tsv", sep="\t", index=False)
    tests = cn_group_comparison(long, out_dir, n_clusters, group_colors)
    if not tests.empty and tests["p_value"].notna().any():
        tests.to_csv(out_dir / f"CNs_{n_clusters}_group_tests.tsv", sep="\t", index=False)
    else:
        print("没有可报告的两组检验，跳过检验表。已有的检验表不适用于本次结果。")

    cn_palette = categorical_palette([f"CN{x}" for x in range(n_clusters)])
    for sample in adata.obs["sample"].drop_duplicates():
        tmp = adata[adata.obs["sample"] == sample]
        fig, ax = plt.subplots(figsize=(7, 7))
        spatial_scatter(tmp, cn_col, ax=ax, size=2, title=f"{sample}: {cn_col}", palette=cn_palette)
        save_figure(out_dir / f"{sample}_spatial_{cn_col}", fig)
    write_result_readme(
        out_dir,
        "07 Cell neighborhood",
        "对每个切片分别计算 kNN 标签组成，再用 MiniBatchKMeans 得到 CN。热图是相对全对象标签背景的 log2 富集；按样本计算CN比例，双组比较使用Welch t-test，另输出组内合并比例alluvial图。",
    )
    return adata

if __name__ == "__main__":
    adata = sc.read_h5ad(processed / "04_adata_annotated.h5ad")
    out_dir = results / "07_Cell_neighborhood"
    out_dir.mkdir(parents=True, exist_ok=True)
    composition = neighborhood_composition(adata, k=cfg["cn_neighbors"])
    for n_clusters in cfg["cn_clusters"]:
        adata = cell_neighborhoods(
            adata,
            out_dir,
            composition=composition,
            n_clusters=n_clusters,
            group_colors=palette["groups"],
        )
    # 同一套近邻只保存一次，按 bin ID 对齐不同簇数的标签。
    labels = [f"CNs_{n}" for n in cfg["cn_clusters"]]
    composition.columns = [f"fraction_{name}" for name in composition.columns]
    composition[["sample", "group", *labels]] = adata.obs[["sample", "group", *labels]]
    composition.to_csv(out_dir / "neighbor_composition.tsv", sep="\t", index_label="unit_id")
    adata.write(processed / "05_adata_with_neighborhoods.h5ad")
