"""选定分辨率后画聚类图、找 marker、按需做 GO，并生成注释表。"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
from matplotlib.pyplot import rc_context
from settings import (
    processed, results, export_cluster_markers, resolution_key as res, save_figure, umap_limits,
    fix_umap_axes, spatial_panels, colors, sequential, npg,
)

method = "t-test"
organism = "Human"  # 或 Mouse
run_go = False  # 确认允许将候选基因名发送给 Enrichr 后改为 True

adata = sc.read_h5ad(processed / "03_adata_clustered.h5ad")
if res not in adata.obs:
    raise ValueError(f"请在 settings.py 选择分辨率，可选 {[k for k in adata.obs if k.startswith('res_')]}")
adata.obs[res] = adata.obs[res].astype("category")
adata.uns[f"{res}_colors"] = colors(adata.obs[res].cat.categories)
out_dir = results / "03_Dimension_reduction_cluster"
out_dir.mkdir(parents=True, exist_ok=True)
xlim, ylim = umap_limits(adata)

with rc_context({"figure.figsize": (6, 6)}):
    sc.pl.umap(
        adata,
        color=res,
        title="Cell Cluster",
        legend_loc="on data",
        size=8,
        legend_fontsize=9,
        legend_fontweight="normal",
        legend_fontoutline=2,
        show=False,
    )
    fix_umap_axes(plt.gca(), xlim, ylim)
    save_figure(out_dir / "umap_dimplot_cluster")

spatial_panels(adata, res, out_dir, "cluster")
groups = adata.obs["group"].drop_duplicates().tolist()
if len(groups) > 1:
    fig, axes = plt.subplots(1, len(groups), figsize=(len(groups) * 5, 5), squeeze=False)
    for ax, group in zip(axes.ravel(), groups):
        sc.pl.umap(
            adata[adata.obs["group"] == group],
            color=res,
            title=str(group),
            ax=ax,
            size=8,
            legend_loc="on data",
            legend_fontsize=11,
            legend_fontweight="normal",
            legend_fontoutline=2,
            show=False,
        )
    fix_umap_axes(axes, xlim, ylim)
    fig.tight_layout()
    save_figure(out_dir / "umap_split_group_cluster", fig)

counts = pd.crosstab(adata.obs["sample"], adata.obs[res])
proportions = counts.div(counts.sum(axis=1), axis=0)
long = counts.reset_index().melt(id_vars="sample", var_name="cluster", value_name="cells")
long["total_cells"] = long.groupby("sample", observed=True)["cells"].transform("sum")
long["proportion"] = long["cells"] / long["total_cells"]
long.to_csv(out_dir / "cluster_cell_proportion.tsv", sep="\t", index=False)
umap = adata.obs[[key for key in ("sample", "fov", "group", res) if key in adata.obs]].copy()
umap[["UMAP_1", "UMAP_2"]] = adata.obsm["X_umap"]
umap.to_csv(out_dir / "data_umap.tsv", sep="\t")

color_key = f"{res}_colors"
cluster_colors = adata.uns[color_key]
palette = dict(zip(adata.obs[res].cat.categories, cluster_colors))
ax = proportions.plot(
    kind="bar",
    stacked=True,
    color=[palette[x] for x in proportions.columns],
    figsize=(max(6, len(proportions) * 0.75), 4.5),
    width=0.9,
)
ax.grid(False)
ax.set_xlabel("")
ax.set_ylabel("Cell proportion")
ax.set_title("Cluster cell proportions")
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", ncol=2)
save_figure(out_dir / "cluster_cell_proportion", ax.figure)

# 全基因 log 表达用于差异检验。按原阈值保留正向 marker。
out_dir = results / "04_Marker_gene_analysis"
out_dir.mkdir(parents=True, exist_ok=True)
sc.tl.rank_genes_groups(
    adata,
    groupby=res,
    use_raw=True,
    method=method,
    pts=True,
)
sc.pl.rank_genes_groups_dotplot(
    adata,
    groupby=res,
    standard_scale="var",
    n_genes=5,
    cmap=sequential,
    smallest_dot=18,
    show=False,
)
# 沿用原仓库绘图分支的白底、外框和纵向 marker 标签。
for ax in plt.gcf().axes:
    if not ax.get_xticklabels() or not ax.get_yticklabels():
        continue
    ax.set_facecolor("white")
    ax.tick_params(axis="x", rotation=90)
    ax.grid(False, which="both", axis="both")
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(0.6)
save_figure(out_dir / "dotplot_top5_marker_gene", dpi=600)

all_markers = []
for cluster in adata.obs[res].cat.categories:
    markers = sc.get.rank_genes_groups_df(adata, group=cluster)
    markers = markers[(markers["logfoldchanges"] > 0) & (markers["pvals_adj"] < 0.05)].copy()
    if export_cluster_markers:
        cluster_dir = out_dir / f"cluster_{cluster}"
        cluster_dir.mkdir(parents=True, exist_ok=True)
        markers.to_csv(cluster_dir / "differentially_expressed_genes.tsv", sep="\t", index=False)

    markers["cluster"] = str(cluster)
    all_markers.append(markers)

all_markers = pd.concat(all_markers, ignore_index=True)
all_markers = all_markers.rename(columns={"names": "Symbol"})
all_markers.to_csv(out_dir / "all_cluster_markers.tsv", sep="\t", index=False)

sheet = pd.DataFrame({"cluster": adata.obs[res].cat.categories.astype(str)})
sheet["celltype"] = ""
sheet["resolution"] = res
path = Path("config/celltype_annotation.tsv")
if path.exists():
    old = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "resolution" in old and not old["resolution"].eq(res).all():
        old_key = old["resolution"].iloc[0]
        if old_key.startswith("res_") and old_key[4:].replace(".", "", 1).isdigit():
            old.to_csv(path.with_name(f"celltype_annotation_{old_key}.tsv"), sep="\t", index=False)
        previous = path.with_name(f"celltype_annotation_{res}.tsv")
        old = pd.read_csv(previous, sep="\t", dtype=str, keep_default_na=False) if previous.exists() else None
    if old is not None:
        sheet["celltype"] = sheet["cluster"].map(old.set_index("cluster", verify_integrity=True)["celltype"])
top = all_markers.groupby("cluster", observed=True)["Symbol"].agg(lambda x: ";".join(x.head(10)))
sheet["top_markers"] = sheet["cluster"].map(top)
sheet["marker_count"] = sheet["cluster"].map(all_markers["cluster"].value_counts()).fillna(0).astype(int)
sheet.to_csv(path, sep="\t", index=False)
print(f"请核对 {res} 的 marker，在 {path} 填写 celltype。")

# 选择联网富集时为每个群分别输出 BP、CC、MF 表和条形图。
if run_go:
    import gseapy as gp

    if organism not in ("Human", "Mouse"):
        raise ValueError("请核对 GO 物种及背景库。")
    background = "hsapiens_gene_ensembl" if organism == "Human" else "mmusculus_gene_ensembl"
    libraries = {"GO_Biological_Process_2023": "BP", "GO_Cellular_Component_2023": "CC",
                 "GO_Molecular_Function_2023": "MF"}
    for cluster, markers in all_markers.groupby("cluster", observed=True):
        cluster_dir = out_dir / f"cluster_{cluster}"
        cluster_dir.mkdir(parents=True, exist_ok=True)
        try:
            result = gp.enrichr(
                gene_list=markers["Symbol"].tolist(), gene_sets=list(libraries), background=background,
                organism=organism, cutoff=0.05, no_plot=True, outdir=str(cluster_dir), verbose=False,
            )
            table = result.results.copy()
            table["Term"] = table["Term"].str.replace(r" \(.*?\)", "", regex=True)
            table["Gene_set"] = table["Gene_set"].replace(libraries)
            table = table.rename(columns={"Gene_set": "GO"})
            table.to_csv(cluster_dir / "GO_enrichment.tsv", sep="\t", index=False)
            for ext in ("png", "pdf"):
                gp.barplot(table, column="Adjusted P-value", group="GO", size=10, top_term=5,
                           figsize=(3, 5), title="GO Enrichment", color=npg[:3],
                           ofname=str(cluster_dir / f"GO_enrichment.{ext}"))
        except Exception as exc:
            print(f"群 {cluster} 的 GO 输出未完成，请核对基因集、网络或显著条目。{exc}")
