"""人工注释默认读取 TSV。也可在本文件切换到 PanglaoDB 或 CellTypist。"""
from importlib import import_module

import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
from settings import processed, result_dirs, fix_umap_axes, project_colors, save_figure, umap_limits

database = "manual"
organism = "human"
celltypist_model = None
normalize_celltypist = True  # 若 .raw 已是每细胞 1 万的 log1p 表达，可设为 False 直接使用

adata = sc.read_h5ad(processed / "03_adata_clustered.h5ad")
out_dir = result_dirs["annotation"]
out_dir.mkdir(parents=True, exist_ok=True)

if database == "manual":
    sheet = pd.read_csv("config/celltype_annotation.tsv", sep="\t", dtype=str, keep_default_na=False)
    if sheet["cluster"].duplicated().any() or sheet["cell_type"].str.strip().eq("").any():
        raise ValueError("请逐群填写 cell_type，每个 cluster 只能有一行。")
    mapping = dict(zip(sheet["cluster"], sheet["cell_type"].str.strip()))
elif database == "panglaodb":
    import decoupler as dc

    markers = dc.get_resource("PanglaoDB")
    organism_col = "human" if organism.lower() == "human" else "mouse"
    if organism_col in markers:
        markers = markers[markers[organism_col].astype(str).str.lower() == "true"]
    markers = markers.drop_duplicates(["cell_type", "genesymbol"])
    matrix = adata.raw.to_adata() if adata.raw is not None else adata
    dc.run_ora(
        mat=matrix,
        net=markers,
        source="cell_type",
        target="genesymbol",
        min_n=3,
        verbose=True,
        use_raw=False,
    )
    acts = dc.get_acts(matrix, obsm_key="ora_estimate")
    mean_enrichment = dc.summarize_acts(acts, groupby="cluster", min_std=1)
    mapping = {str(k): v for k, v in dc.assign_groups(mean_enrichment).items()}
elif database == "celltypist":
    import celltypist
    import numpy as np

    if not celltypist_model:
        raise ValueError("CELLTYPIST_MODEL must be configured for CellTypist annotation")
    matrix = adata.raw.to_adata() if adata.raw is not None else adata.copy()
    if normalize_celltypist:
        # CellTypist 需要每个细胞总量为 10000 的 log1p 表达。
        matrix.X = matrix.X.expm1() if hasattr(matrix.X, "expm1") else np.expm1(matrix.X)
        matrix.uns.pop("log1p", None)
        sc.pp.normalize_total(matrix, target_sum=1e4)
        sc.pp.log1p(matrix)
    predictions = celltypist.annotate(
        matrix,
        model=celltypist_model,
        majority_voting=True,
        over_clustering=adata.obs["cluster"],
    )
    labels = predictions.predicted_labels
    column = "majority_voting" if "majority_voting" in labels else labels.columns[0]
    adata.obs["cell_type"] = pd.Categorical(labels[column].reindex(adata.obs_names))
    mapping = (
        adata.obs.groupby("cluster", observed=True)["cell_type"]
        .agg(lambda x: "|".join(sorted(set(x.astype(str)))))
        .to_dict()
    )
else:
    raise ValueError("database 请选择 manual、panglaodb 或 celltypist。")

if database != "celltypist":
    adata.obs["cell_type"] = pd.Categorical(adata.obs["cluster"].astype(str).map(mapping))
if adata.obs["cell_type"].isna().any():
    raise ValueError("存在未注释的细胞，请复核 cluster 和标签。")
adata.uns["cell_type_colors"] = project_colors(adata.obs["cell_type"].cat.categories, "cell_types")
adata.write_h5ad(processed / "04_adata_annotated.h5ad")

pd.DataFrame(
    sorted(mapping.items()),
    columns=["cluster", "cell_type"],
).to_csv(out_dir / "celltype_annotation_used.csv", index=False)
adata.obs.to_csv(out_dir / "all_cells_features.csv")
pd.crosstab(adata.obs["cell_type"], adata.obs["sample"]).to_csv(
    out_dir / "celltype_statistics.csv"
)
pd.DataFrame(
    adata.obsm["X_umap"],
    index=adata.obs_names,
    columns=["UMAP_1", "UMAP_2"],
).to_csv(out_dir / "data_umap.csv")

xlim, ylim = umap_limits(adata)
sc.pl.umap(
    adata,
    color="cell_type",
    title="",
    legend_loc="on data",
    legend_fontsize=9,
    legend_fontoutline=2,
    show=False,
)
fix_umap_axes(plt.gca(), xlim, ylim)
save_figure(out_dir / "umap_dimplot_celltype")

levels = adata.obs["group"].drop_duplicates().tolist()
if len(levels) > 1:
    fig, axes = plt.subplots(1, len(levels), figsize=(len(levels) * 5, 5), squeeze=False)
    for ax, group in zip(axes.ravel(), levels):
        sc.pl.umap(
            adata[adata.obs["group"] == group],
            color="cell_type",
            title=str(group),
            ax=ax,
            legend_loc="on data",
            legend_fontsize=10,
            legend_fontoutline=2,
            show=False,
        )
    fix_umap_axes(axes, xlim, ylim)
    save_figure(out_dir / "umap_split_group_celltype", fig)

sc.pl.umap(
    adata,
    color=["cluster", "cell_type"],
    legend_loc="on data",
    legend_fontsize=10,
    legend_fontoutline=2,
    show=False,
)
for ax in plt.gcf().axes:
    if ax.get_xlabel().startswith("UMAP"):
        ax.set_aspect("equal")
save_figure(out_dir / "umap_cluster_celltype")

# Use the same folder for proportions during annotation and standalone redraws.
import_module("07_proportion").plot_proportions(adata)
