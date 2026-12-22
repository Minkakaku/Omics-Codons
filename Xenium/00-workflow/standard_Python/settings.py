"""从项目根目录运行。共用路径、Nature 配色、图形保存和两次 QC 绘图。"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from violin import violin_panels
from matplotlib.colors import LinearSegmentedColormap, to_hex

resolution_key = "res_0.3"  # 核对 10 的聚类结果后，11 和 20 使用同一列
# 默认按阶段保留总表。单独交付时可开启拆表。
export_sample_qc = False
export_cluster_markers = False

processed = Path("00-data/processed")
processed.mkdir(parents=True, exist_ok=True)
results = Path(".")
palette = yaml.safe_load(Path("config/palette.yaml").read_text(encoding="utf-8"))
npg = palette["categorical"]
sequential = LinearSegmentedColormap.from_list("npg_seq", palette["sequential"])
diverging = LinearSegmentedColormap.from_list("npg_div", palette["diverging"])
plt.rcParams["axes.prop_cycle"] = plt.cycler(color=npg)


def colors(labels, fixed=None):
    fixed = fixed or {}
    extra = max(0, len(labels) - len(npg))
    gradient = LinearSegmentedColormap.from_list("npg", npg)
    values = npg + [to_hex(gradient((i + 0.5) / extra)) for i in range(extra)]
    return [fixed.get(str(key), color) for key, color in zip(labels, values)]


def project_colors(labels, key):
    """只给新标签分配颜色，让两条路线共用相同的名称映射。"""
    saved = palette.setdefault(key, {})
    keys = list(dict.fromkeys([*saved, *map(str, labels)]))
    if len(keys) > len(saved):
        palette[key] = dict(zip(keys, colors(keys, saved)))
        Path("config/palette.yaml").write_text(
            yaml.safe_dump(palette, sort_keys=False, allow_unicode=True), encoding="utf-8"
        )
    return [palette[key][str(x)] for x in labels]


def save_figure(path_no_ext, fig=None, dpi=300, close=True):
    path_no_ext = Path(path_no_ext)
    path_no_ext.parent.mkdir(parents=True, exist_ok=True)
    fig = fig or plt.gcf()
    fig.savefig(f"{path_no_ext}.png", dpi=dpi, facecolor="white", bbox_inches="tight")
    fig.savefig(f"{path_no_ext}.pdf", facecolor="white", bbox_inches="tight")
    if close:
        plt.close(fig)


def umap_limits(adata):
    coords = adata.obsm["X_umap"]
    return (coords[:, 0].min(), coords[:, 0].max()), (coords[:, 1].min(), coords[:, 1].max())


def fix_umap_axes(axes, xlim, ylim):
    for ax in np.atleast_1d(axes).ravel():
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_aspect("equal")


def plot_qc_panel(adata, out_dir, prefix):
    import matplotlib.pyplot as plt
    import scanpy as sc

    stem = f"{prefix.capitalize()}_nCount_nFeature_violin"
    fields = {key: key for key in ["n_genes_by_counts", "total_counts", "log10GenesPerUMI"]}
    groups = adata.obs["sample"]
    samples = groups.astype("category").cat.remove_unused_categories().cat.categories
    fig, _ = violin_panels(groups, adata.obs, fields, palette["violin"], stem, (16, 5), samples=samples)
    fig.tight_layout()
    save_figure(Path(out_dir) / stem, fig)

    fig, axes = plt.subplots(1, 2, figsize=(14, 7))
    sc.pl.scatter(
        adata,
        x="total_counts",
        y="n_genes_by_counts",
        color="sample",
        title="",
        legend_loc="none",
        ax=axes[0],
        show=False,
    )
    sc.pl.scatter(
        adata,
        x="total_counts",
        y="log10GenesPerUMI",
        color="sample",
        title="",
        ax=axes[1],
        show=False,
    )
    for ax in axes:
        ax.grid(False)
    fig.tight_layout()
    save_figure(Path(out_dir) / f"{prefix.capitalize()}_nCount_nFeature_scatter", fig)


def fields(adata):
    """同一坐标系只包含一个样本的一张 FOV。返回行位置，避免按名称重复索引。"""
    obs = adata.obs
    if obs.groupby("sample", observed=True)["group"].nunique().gt(1).any():
        raise ValueError("同一样本只能属于一个分组，请核对样本表。")
    by = ["sample", "fov"] if "fov" in obs else ["sample"]
    groups = obs.groupby(by, observed=True, sort=False).indices
    for key, positions in groups.items():
        sample, fov = key if isinstance(key, tuple) else (key, key)
        yield str(sample), str(fov), positions


def spatial_panels(adata, key, out_dir, suffix, size=1.5):
    """按视野画空间图。单视野沿用原文件名，多视野追加 FOV 名。"""
    import squidpy as sq

    parts = list(fields(adata))
    for sample, fov, positions in parts:
        name = sample if sum(x[0] == sample for x in parts) == 1 else f"{sample}__{fov}"
        tmp = adata[positions].copy()
        if tmp.obs[key].isna().all():
            continue
        fig, ax = plt.subplots(figsize=(8, 8))
        sq.pl.spatial_scatter(tmp, color=key, title=name, shape=None, size=size, img=False, ax=ax)
        stem = f"{name}_spatial_{key}" if key.startswith("CNs_") else f"Spatial_{name}_{suffix}"
        save_figure(out_dir / stem, fig)


def two_group_tests(table, value_col, key_cols):
    """两组时以样本为统计单位。没有可比较的样本时保留 NA。"""
    from scipy.stats import mannwhitneyu

    groups = table["group"].drop_duplicates().tolist()
    columns = [*key_cols, "group_1", "group_2", "p_value", "significance"]
    rows = []
    if len(groups) == 2:
        for keys, data in table.groupby(key_cols, observed=True):
            x = data.loc[data["group"] == groups[0], value_col].dropna()
            y = data.loc[data["group"] == groups[1], value_col].dropna()
            p = mannwhitneyu(x, y).pvalue if len(x) and len(y) else np.nan
            label = "NA" if pd.isna(p) else "**" if p < 0.01 else "*" if p < 0.05 else "ns"
            rows.append([*keys, *groups, p, label])
    return pd.DataFrame(rows, columns=columns)


def type_dir(out_dir, label):
    """保留标签含义，转义可能被当成路径的字符。"""
    from urllib.parse import quote

    name = quote(str(label), safe=" +-()")
    if name in ("", ".", ".."):
        raise ValueError("请核对细胞类型名称。")
    path = out_dir / name
    path.mkdir(parents=True, exist_ok=True)
    return path
