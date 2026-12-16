"""样本或分组 × 类别的计数、比例和观察数/期望数（ROE）。"""
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

from settings import palette, save_figure


def summarize_composition(counts, stem, category, measure="cells"):
    """按本次入图的全部观察单位估计背景比例，保留零计数。"""
    field = counts.index.name
    totals = counts.sum(axis=1)
    background = counts.sum(axis=0) / totals.sum()
    fractions = counts.div(totals, axis=0)

    long = counts.reset_index().melt(id_vars=field, var_name=category, value_name=measure)
    long_total = "total_" + measure.removeprefix("n_")
    long[long_total] = long.groupby(field, observed=True)[measure].transform("sum")
    long["proportion"] = long[measure] / long[long_total]
    long["expected"] = long[long_total] * long[category].map(background).astype(float)
    long["roe"] = long[measure] / long["expected"].where(long["expected"] > 0)

    if len(counts) > 1 and long["roe"].notna().any():
        matrix = long.pivot(index=category, columns=field, values="roe")
        plot_roe(matrix.reindex(index=counts.columns, columns=counts.index), stem)
    return fractions, long


def plot_roe(matrix, stem):
    rows, cols = matrix.shape
    fig, ax = plt.subplots(figsize=(max(4, 0.7 * cols + 2.5), max(3, 0.35 * rows + 1.5)))
    cmap = LinearSegmentedColormap.from_list("roe", palette["diverging"], N=257)
    cmap.set_bad(palette["missing"])
    upper = max(2, np.ceil(np.nanmax(matrix)))
    image = ax.imshow(matrix, aspect="auto", interpolation="nearest", cmap=cmap,
                      norm=TwoSlopeNorm(vmin=0, vcenter=1, vmax=upper))
    ax.set_xticks(range(cols), matrix.columns, rotation=45, ha="right")
    ax.set_yticks(range(rows), matrix.index)
    ax.tick_params(length=0)
    ax.grid(False)
    for i, j in zip(*np.where(np.isfinite(matrix))):
        ax.text(j, i, f"{matrix.iat[i, j]:.2f}", ha="center", va="center", fontsize=8,
                color="white" if matrix.iat[i, j] < 0.4 else "black")
    fig.colorbar(image, ax=ax, label="ROE", ticks=[0, 1, upper])
    save_figure(stem, fig)
