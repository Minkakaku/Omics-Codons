"""按样本和 FOV 分别做 Delaunay 三角剖分，计算细胞类型的网络中心性。"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
import squidpy as sq
from scipy.spatial import QhullError
from settings import fields, processed, results, save_figure, palette

cluster_key = "celltype"
adata = sc.read_h5ad(processed / "04_adata_annotated.h5ad")
out_dir = results / "06_Spatial_statistics"
out_dir.mkdir(parents=True, exist_ok=True)
parts = list(fields(adata))
all_scores = []
for sample, fov, positions in parts:
    tmp = adata[positions].copy()
    coords, first, inverse = np.unique(tmp.obsm["spatial"], axis=0, return_index=True, return_inverse=True)
    if len(coords) < 3 or tmp.obs[cluster_key].nunique() < 2:
        print(f"跳过 {sample}/{fov}，不足三个不同坐标或仅有一种细胞类型。")
        continue
    graph_data = tmp if len(coords) == tmp.n_obs else tmp[first].copy()
    try:
        sq.gr.spatial_neighbors_delaunay(graph_data)
    except QhullError:
        print(f"跳过 {sample}/{fov}，坐标不能构成三角网。")
        continue
    if graph_data is not tmp:
        # 同一位置的细胞彼此相邻并共享周围的邻居，避免重复点在三角剖分时成为孤立节点。
        graph = graph_data.obsp["spatial_connectivities"].tocsr().copy()
        graph.setdiag(1)
        inverse = inverse.ravel()
        graph = graph[inverse, :][:, inverse].tocsr()
        graph.setdiag(0)
        graph.eliminate_zeros()
        tmp.obsp["spatial_connectivities"] = graph
    sq.gr.centrality_scores(tmp, cluster_key=cluster_key)
    sq.pl.centrality_scores(tmp, cluster_key=cluster_key, figsize=(16, 5))
    name = sample if sum(x[0] == sample for x in parts) == 1 else f"{sample}__{fov}"
    save_figure(out_dir / f"{name}_centrality_scores")
    scores = tmp.uns[f"{cluster_key}_centrality_scores"].copy()
    scores.index.name = cluster_key
    scores = scores.reset_index()
    scores["sample"] = sample
    scores["group"] = tmp.obs["group"].iloc[0]
    scores["fov"] = fov
    all_scores.append(scores)

if not all_scores:
    raise ValueError("没有可计算中心性的视野，请核对坐标和细胞类型。")
by_fov = pd.concat(all_scores, ignore_index=True)
by_fov.to_csv(out_dir / "centrality_scores_by_fov.tsv", sep="\t", index=False)
# 同一样本有多个视野时，按细胞类型取有该类型的视野均值，每个样本仅占一个点。
metrics = [key for key in by_fov if key not in {cluster_key, "sample", "group", "fov"}]
scores = by_fov.groupby(["sample", "group", cluster_key], sort=False, observed=True)[metrics].mean().reset_index()
scores[[cluster_key, *metrics, "sample", "group"]].to_csv(
    out_dir / "centrality_scores_by_sample.tsv", sep="\t", index=False
)
group_colors = palette["groups"]
for metric in metrics:
    fig, ax = plt.subplots(figsize=(max(8, scores[cluster_key].nunique() * 0.7), 5))
    sns.boxplot(data=scores, x=cluster_key, y=metric, hue="group", palette=group_colors, ax=ax, showfliers=False)
    sns.stripplot(data=scores, x=cluster_key, y=metric, hue="group", palette=group_colors, dodge=True, ax=ax, legend=False)
    ax.grid(False)
    ax.tick_params(axis="x", rotation=75)
    ax.set_xlabel("")
    ax.legend(title="", loc="upper left", bbox_to_anchor=(1.02, 1))
    save_figure(out_dir / f"centrality_{metric}_by_group", fig)

# 保留旧报告的分组视图，按样本取平均，避免在不同视野之间建边。
for group, data in scores.groupby("group", observed=True):
    means = data.groupby(cluster_key, observed=True)[metrics].mean()
    means.to_csv(out_dir / f"{group}_centrality_scores_plot.tsv", sep="\t")
    fig, axes = plt.subplots(1, len(metrics), figsize=(16, 5), squeeze=False)
    for metric, ax in zip(metrics, axes.ravel()):
        sns.scatterplot(data=means.reset_index(), x=metric, y=cluster_key, hue=cluster_key,
                        palette=palette["cell_types"], ax=ax, legend=False)
        ax.set_title(metric.replace("_", " ").capitalize())
        ax.set_xlabel("Mean across samples")
        ax.set_ylabel("")
    fig.tight_layout()
    save_figure(out_dir / f"{group}_centrality_scores_plot", fig)
