"""样本与组的细胞构成。两组比较以独立样本为单位，输出未经校正的 p 值。"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy.stats import mannwhitneyu
from settings import processed, results, colors, palette, save_figure

group_order = ["CON", "EXP"]  # 其他分组排在后面


def plot_proportions(adata, out_dir):
    """供注释步骤和本步骤使用同一套统计与配色。"""
    out_dir.mkdir(parents=True, exist_ok=True)
    for field in ["sample", "group"]:
        table = pd.crosstab(
            adata.obs[field],
            adata.obs["cell_type"],
            normalize="index",
        )
        table.to_csv(out_dir / f"celltype_proportion_{field}.csv")

        type_colors = adata.uns["cell_type_colors"]
        type_palette = dict(zip(adata.obs["cell_type"].cat.categories, type_colors))
        ax = table.plot(
            kind="bar",
            stacked=True,
            color=[type_palette[x] for x in table.columns],
            edgecolor="black",
            linewidth=0.3,
            width=0.8,
            figsize=(
                max(6, len(table) * 1.2),
                6,
            ),
        )
        ax.set_xlabel(field.capitalize())
        ax.set_ylabel("Proportion")
        ax.grid(False)
        ax.legend(
            bbox_to_anchor=(1.02, 1),
            loc="upper left",
            title="Cell types",
            frameon=False,
        )
        save_figure(out_dir / f"celltype_proportion_{field}", ax.figure)

    wide = pd.crosstab(
        adata.obs["sample"],
        adata.obs["cell_type"],
        normalize="index",
    )
    long = wide.reset_index().melt(
        id_vars="sample",
        var_name="cell_type",
        value_name="proportion",
    )
    groups = adata.obs[["sample", "group"]].drop_duplicates("sample")
    table = long.merge(groups, on="sample", how="left")
    table.to_csv(out_dir / "celltype_proportion_by_sample.csv", index=False)
    if adata.obs["group"].nunique() > 1:
        observed = table["group"].drop_duplicates().tolist()
        groups = [g for g in group_order if g in observed] + [g for g in observed if g not in group_order]
        group_colors = dict(zip(groups, colors(groups, palette["groups"])))
        celltype_order = table["cell_type"].drop_duplicates().tolist()

        tests = []
        if len(groups) == 2:
            for cell_type, data in table.groupby("cell_type", observed=True):
                x = data.loc[data["group"] == groups[0], "proportion"]
                y = data.loc[data["group"] == groups[1], "proportion"]
                p_value = mannwhitneyu(x, y).pvalue if len(x) and len(y) else np.nan
                tests.append(
                    {
                        "cell_type": cell_type,
                        "group_1": groups[0],
                        "group_2": groups[1],
                        "p_value": p_value,
                        "significance": (
                            "**" if p_value < 0.01 else "*" if p_value < 0.05 else "ns"
                        ) if not pd.isna(p_value) else "NA",
                    }
                )
        tests = pd.DataFrame(tests)
        tests.to_csv(out_dir / "celltype_proportion_group_tests.csv", index=False)

        fig, ax = plt.subplots(
            figsize=(max(8, table["cell_type"].nunique() * 0.8), 6)
        )
        sns.boxplot(
            data=table,
            x="cell_type",
            y="proportion",
            order=celltype_order,
            hue="group",
            hue_order=groups,
            palette=group_colors,
            showfliers=False,
            ax=ax,
        )
        sns.stripplot(
            data=table,
            x="cell_type",
            y="proportion",
            order=celltype_order,
            hue="group",
            hue_order=groups,
            palette=group_colors,
            dodge=True,
            legend=False,
            ax=ax,
        )
        if not tests.empty:
            labels = tests.set_index("cell_type")["significance"]
            global_max = table["proportion"].max()
            for x, cell_type in enumerate(celltype_order):
                local_max = table.loc[
                    table["cell_type"] == cell_type,
                    "proportion",
                ].max()
                ax.text(x, local_max + global_max * 0.06, labels[cell_type], ha="center")
            ax.set_ylim(top=global_max * 1.18 if global_max else 0.05)

        ax.set_xlabel("")
        ax.set_ylabel("Cell proportion")
        ax.tick_params(axis="x", rotation=75)
        ax.grid(False)
        ax.legend(title="", loc="upper left", bbox_to_anchor=(1.02, 1))
        save_figure(out_dir / "celltype_proportion_group_comparison", fig)


if __name__ == "__main__":
    adata = sc.read_h5ad(processed / "04_adata_annotated.h5ad")
    plot_proportions(adata, results / "07-Cell_proportion")
