"""复核 config/celltype_annotation.tsv，按 cluster 赋予 celltype。"""
import matplotlib.pyplot as plt
import pandas as pd
from composition import summarize_composition
import scanpy as sc
from matplotlib.pyplot import rc_context
from settings import (
    processed, results, resolution_key as res, save_figure, umap_limits,
    fix_umap_axes, spatial_panels, project_colors,
)

adata = sc.read_h5ad(processed / "03_adata_clustered.h5ad")
mapping = pd.read_csv("config/celltype_annotation.tsv", sep="\t", dtype=str, keep_default_na=False)
if "resolution" in mapping and not mapping["resolution"].eq(res).all():
    raise ValueError("注释表与分辨率不一致，请按当前分辨率重跑 11 并复核注释。")
mapping["celltype"] = mapping["celltype"].str.strip()
if mapping["cluster"].duplicated().any() or mapping["celltype"].eq("").any():
    raise ValueError("请填写所有 celltype，每个 cluster 只能有一行。")
anno_dict = dict(zip(mapping["cluster"], mapping["celltype"]))
clusters = adata.obs[res].astype(str)
missing = sorted(set(clusters) - set(anno_dict))
if missing:
    raise ValueError(f"Missing cell-type annotations for clusters: {', '.join(missing)}")
adata.obs["celltype"] = pd.Categorical(clusters.map(anno_dict))
adata.uns["celltype_colors"] = project_colors(adata.obs["celltype"].cat.categories, "cell_types")
out_dir = results / "05-Cell_type_annotation"
out_dir.mkdir(parents=True, exist_ok=True)
xlim, ylim = umap_limits(adata)
with rc_context({"figure.figsize": (6, 6)}):
    sc.pl.umap(
        adata,
        color="celltype",
        title="Cell Types",
        legend_loc="right margin",
        legend_fontsize=9,
        size=8,
        show=False,
    )
    fix_umap_axes(plt.gca(), xlim, ylim)
    save_figure(out_dir / "UMAP_DimPlot_celltype")

groups = adata.obs["group"].drop_duplicates().tolist()
if len(groups) > 1:
    fig, axes = plt.subplots(1, len(groups), figsize=(len(groups) * 6, 6), squeeze=False)
    for ax, group in zip(axes.ravel(), groups):
        sc.pl.umap(
            adata[adata.obs["group"] == group],
            color="celltype",
            title=str(group),
            ax=ax,
            size=10,
            legend_loc="on data",
            legend_fontsize=11,
            legend_fontoutline=2,
            show=False,
        )
    fix_umap_axes(axes, xlim, ylim)
    fig.tight_layout()
    save_figure(out_dir / "UMAP_DimPlot_celltype_groups", fig)

spatial_panels(adata, "celltype", out_dir, "celltype")
used = mapping.loc[mapping["cluster"].isin(clusters), ["cluster", "celltype"]]
used.to_csv(out_dir / "Celltype_annotation_used.tsv", sep="\t", index=False)
adata.obs.to_csv(out_dir / "All_cell_features_celltype.tsv", sep="\t")
counts = pd.crosstab(adata.obs["sample"], adata.obs["celltype"])
proportions, long = summarize_composition(counts, out_dir / "Celltype_proportion_ROE", "celltype", "cells")
long.to_csv(out_dir / "Celltype_proportion_ROE.tsv", sep="\t", index=False)
proportions.to_csv(out_dir / "Celltype_proportion.tsv", sep="\t")
colors = adata.uns["celltype_colors"]
palette = dict(zip(adata.obs["celltype"].cat.categories, colors))
ax = proportions.plot(
    kind="bar",
    stacked=True,
    edgecolor="none", linewidth=0,
    color=[palette[x] for x in proportions.columns],
    figsize=(max(6, len(proportions) * 1.2), 4.5),
    width=0.9,
)
ax.grid(False)
ax.set_xlabel("")
ax.set_ylabel("Cell proportion")
ax.set_title("Cell type proportions")
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left")
save_figure(out_dir / "Celltype_proportion", ax.figure)

adata.write_h5ad(processed / "04_adata_annotated.h5ad")
