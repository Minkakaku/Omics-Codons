"""每个视野内计算 k 近邻组成，合并所有组成向量后拟合可比较的 CN。"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from composition import summarize_composition
import scanpy as sc
import seaborn as sns
from scipy.spatial import cKDTree
from sklearn.cluster import MiniBatchKMeans
from settings import fields, processed, results, save_figure, spatial_panels, palette, colors, diverging

k = 10
cn_clusters = [10, 15]
column = "celltype"
adata = sc.read_h5ad(processed / "04_adata_annotated.h5ad")
out_dir = results / "07-Cell_neighborhood"
out_dir.mkdir(parents=True, exist_ok=True)
categories = list(adata.obs[column].cat.categories)
frames = []
for sample, fov, positions in fields(adata):
    coords = adata.obsm["spatial"][positions]
    if len(coords) < 2:
        print(f"跳过没有邻居的视野 {sample}/{fov}。")
        continue
    n = min(k, len(coords) - 1)
    indices = cKDTree(coords).query(coords, k=n + 1)[1]
    # 排除自身的行号。重合坐标时自身不一定在第一列。
    valid = indices != np.arange(len(coords))[:, None]
    indices = indices[valid & (valid.cumsum(axis=1) <= n)].reshape(len(coords), n)
    codes = adata.obs[column].cat.codes.to_numpy()[positions]
    counts = np.zeros((len(coords), len(categories)), dtype=np.int32)
    np.add.at(counts, (np.arange(len(coords))[:, None], codes[indices]), 1)
    frame = pd.DataFrame(counts / n, index=adata.obs_names[positions], columns=categories)
    frames.append(frame)
if not frames:
    raise ValueError("没有包含两个及以上细胞的视野。")
composition = pd.concat(frames)
sample_groups = adata.obs[["sample", "group"]].drop_duplicates("sample")
group_colors = palette["groups"]
for n_clusters in cn_clusters:
    if n_clusters > len(composition):
        raise ValueError("CN 数量超过参与聚类的细胞数，请调整 cn_clusters。")
    model = MiniBatchKMeans(n_clusters=n_clusters, random_state=0, n_init=10)
    labels = model.fit_predict(composition[categories])
    label_col = f"CNs_{n_clusters}"
    label_values = pd.Series([f"CN{x}" for x in labels], index=composition.index)
    adata.obs[label_col] = pd.Categorical(label_values.reindex(adata.obs_names))

    adata.uns[label_col + "_colors"] = colors(adata.obs[label_col].cat.categories)
    centers = pd.DataFrame(model.cluster_centers_, columns=categories, index=[f"CN{x}" for x in range(n_clusters)])
    tissue = pd.get_dummies(adata.obs[column].astype(str)).reindex(columns=categories, fill_value=0).mean()
    fold_change = np.log2((centers + 1e-6).div(tissue + 1e-6, axis=1))
    fold_change.to_csv(out_dir / f"CNs_{n_clusters}_log2_enrichment.tsv", sep="\t")
    grid = sns.clustermap(fold_change, vmin=-2, vmax=2, cmap=diverging, row_cluster=False, col_cluster=len(categories) > 1, linewidths=0)
    save_figure(out_dir / f"CNs_{n_clusters}_log2_enrichment", grid.fig)

    counts = pd.crosstab(adata.obs["sample"], adata.obs[label_col])
    _, long = summarize_composition(counts, out_dir / f"CNs_{n_clusters}_proportion_by_sample_roe", "CN")
    long = long.merge(sample_groups, on="sample", how="left")
    long.to_csv(out_dir / f"CNs_{n_clusters}_proportion_by_sample.tsv", sep="\t", index=False)

    fig, ax = plt.subplots(figsize=(max(8, n_clusters * 0.7), 6))
    sns.boxplot(data=long, x="CN", y="proportion", hue="group", palette=group_colors, showfliers=False, ax=ax)
    sns.stripplot(data=long, x="CN", y="proportion", hue="group", palette=group_colors, dodge=True, ax=ax, legend=False)
    ax.grid(False)
    ax.set_xlabel("")
    ax.set_ylabel("Cell proportion")
    ax.legend(title="", bbox_to_anchor=(1.02, 1), loc="upper left")
    save_figure(out_dir / f"CNs_{n_clusters}_cell_proportion", fig)
    spatial_panels(adata, label_col, out_dir, label_col)

# 保留参与邻域聚类的细胞，按细胞 ID 对齐各套标签，避免逐套复制全部元数据。
labels = [f"CNs_{n}" for n in cn_clusters]
metadata = [key for key in ("sample", "fov", "group", column, *labels) if key in adata.obs]
composition.columns = [f"fraction_{name}" for name in composition.columns]
composition[metadata] = adata.obs[metadata]
composition.to_csv(out_dir / "neighbor_composition.tsv", sep="\t", index_label="cell_id")
adata.write_h5ad(processed / "05_adata_with_neighborhoods.h5ad")
