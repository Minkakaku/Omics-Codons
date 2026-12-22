"""共享图形设置、固定输入输出路径和两次 QC 用到的图。"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import yaml
from violin import violin_panels
from matplotlib.colors import LinearSegmentedColormap, to_hex

# 默认按阶段保留总表。单独交付时可开启拆表。
export_sample_qc = False
export_cluster_markers = False

processed = Path("00-data/processed")
processed.mkdir(parents=True, exist_ok=True)
with Path("config/result_dirs.yaml").open(encoding="utf-8") as file:
    result_dirs = {key: Path(path) for key, path in yaml.safe_load(file).items()}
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


def save_figure(path_no_ext, fig=None, fig_size=None, dpi=300, close=True):
    path_no_ext = Path(path_no_ext)
    path_no_ext.parent.mkdir(parents=True, exist_ok=True)
    fig = fig or plt.gcf()
    if fig_size:
        width = fig_size.get("width", fig.get_figwidth())
        height = fig_size.get("height", fig.get_figheight())
        fig.set_size_inches(width, height)
    if all(ax.get_subplotspec() is not None for ax in fig.axes):
        fig.tight_layout()
    fig.savefig(f"{path_no_ext}.png", dpi=dpi, facecolor="white", bbox_inches="tight")
    fig.savefig(f"{path_no_ext}.pdf", facecolor="white", bbox_inches="tight")
    if close:
        plt.close(fig)


def umap_limits(adata):
    coords = np.asarray(adata.obsm["X_umap"])
    return (
        (coords[:, 0].min(), coords[:, 0].max()),
        (coords[:, 1].min(), coords[:, 1].max()),
    )


def fix_umap_axes(axes, xlim, ylim):
    for ax in np.atleast_1d(axes).ravel():
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
        ax.set_aspect("equal")


QC_COLUMNS = [
    "n_genes_by_counts",
    "total_counts",
    "pct_counts_mt",
    "pct_counts_ribo",
]


def plot_qc(adata, out_dir, prefix):
    import scanpy as sc

    stem = f"{prefix.capitalize()}_nCount_nFeature_violin"
    fields = {key: key for key in QC_COLUMNS}
    groups = adata.obs["sample"]
    samples = groups.astype("category").cat.remove_unused_categories().cat.categories
    fig, _ = violin_panels(groups, adata.obs, fields, palette["violin"], stem, (25, 10), samples=samples)
    fig.tight_layout()
    save_figure(Path(out_dir) / stem, fig)

    fig, axes = plt.subplots(1, 2, figsize=(16, 8))
    sc.pl.scatter(
        adata,
        x="total_counts",
        y="pct_counts_mt",
        color="sample",
        legend_loc="none",
        ax=axes[0],
        show=False,
    )
    sc.pl.scatter(
        adata,
        x="total_counts",
        y="n_genes_by_counts",
        color="sample",
        ax=axes[1],
        show=False,
    )
    for ax in axes:
        ax.grid(False)
    save_figure(Path(out_dir) / f"{prefix.capitalize()}_nCount_nFeature_scatter", fig)
