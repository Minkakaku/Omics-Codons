"""与 R 共用 violin.colors 和按图填写的 violin.letters。"""
from functools import lru_cache
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import to_hex, to_rgb
from matplotlib.patches import Patch


@lru_cache(maxsize=1)
def _sample_order():
    # 逐样本作图或过滤掉部分样本后，仍沿用原样本表中的颜色位置。
    sheet = Path("config/samples.tsv")
    if not sheet.exists():
        return []
    samples = pd.read_csv(sheet, sep="\t", dtype=str, keep_default_na=False, usecols=["sample"])
    return samples["sample"].drop_duplicates().tolist()


def violin_colors(style, labels):
    colors = list(style["colors"])
    if not colors:
        raise ValueError("请在 config/palette.yaml 中设置 violin.colors。")
    if len(labels) > len(colors):
        # 与 R 的 colorRampPalette 一样保留原色，再按顺序补充插值色。
        rgb = np.array([to_rgb(c) for c in colors])
        steps = np.linspace(0, len(rgb) - 1, 2 * len(labels) + 1)
        ramp = np.stack([np.interp(steps, np.arange(len(rgb)), channel) for channel in rgb.T], axis=1)
        colors = list(dict.fromkeys([*map(to_hex, colors), *(to_hex(c) for c in ramp)]))
    if len(colors) < len(labels):
        raise ValueError("violin.colors 中的不同颜色不足，请补充颜色。")
    return dict(zip(labels, colors))


def draw_violin(ax, values, x, color, letter=None, width=1.0):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if not len(values):
        return
    if values.min() < values.max():
        parts = ax.violinplot(values, positions=[x], widths=0.9 * width, showextrema=False)
        parts["bodies"][0].set(facecolor=color, edgecolor=color, alpha=1, linewidth=1)
    line = dict(color="black", linewidth=0.95)
    ax.boxplot(values, positions=[x], widths=0.2 * width, patch_artist=True, manage_ticks=False,
               showfliers=False, showcaps=False, boxprops=dict(facecolor="white", edgecolor="black"),
               medianprops=dict(color="black", linewidth=1.6), whiskerprops=line)
    if letter:
        ax.annotate(str(letter), (x, values.max()), xytext=(0, 5), textcoords="offset points",
                    ha="center", va="bottom", color=color, fontsize=17)


def format_violin(ax, labels, ylabel, legend=None, annotated=False):
    rotate = len(labels) > 7 or any(len(str(label)) > 7 for label in labels)
    ax.set_xticks(range(len(labels)), labels, rotation=45 if rotate else 0,
                  ha="right" if rotate else "center")
    ax.set_xlim(-0.6, len(labels) - 0.4)
    ax.set_ylabel(ylabel, fontsize=15)
    ax.tick_params(axis="both", colors="black", labelsize=12)
    ax.set_facecolor("white")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(False)
    if annotated:
        ax.margins(y=0.18)
    if legend:
        handles = [Patch(color=color, label=str(name)) for name, color in legend.items()]
        ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.02, 0.5),
                  frameon=False, fontsize=11, ncol=max(1, (len(handles) + 13) // 14))


def violin_panels(groups, data, fields, style, stem, figsize, *, samples=None, vertical=False):
    """一项指标一个面板，沿用原有类别顺序。样本图按样本表统一配色。"""
    order = groups.astype("category").cat.remove_unused_categories().cat.categories
    labels = list(map(str, order if samples is None else samples))
    keys = labels if samples is None else list(dict.fromkeys([*_sample_order(), *labels]))
    colors = violin_colors(style, keys)
    legend = {label: colors[label] for label in labels}
    indices = groups.groupby(groups, observed=True, sort=False).indices
    indices = {str(k): v for k, v in indices.items()}
    shape = (len(fields), 1) if vertical else (1, len(fields))
    fig, axes = plt.subplots(*shape, figsize=figsize, squeeze=False)
    axes = axes.ravel()
    for ax, (field, ylabel) in zip(axes, fields.items()):
        letters = style.get("letters", {}).get(f"{stem}/{field}", {})
        values = data[field].to_numpy(dtype=float, na_value=np.nan)
        for i, label in enumerate(labels):
            draw_violin(ax, values[indices[label]], i, colors[label], letters.get(label))
        format_violin(ax, labels, ylabel, legend if ax is axes[0 if vertical else -1] else None, bool(letters))
    return fig, axes
