"""从全基因 log 表达中找 marker，生成待填写的注释表。"""
from pathlib import Path

import pandas as pd
import scanpy as sc
from settings import export_cluster_markers, processed, result_dirs, save_figure, diverging

method = "wilcoxon"
logfc, fdr, pct = 1.0, 0.05, 0.25
adata = sc.read_h5ad(processed / "03_adata_clustered.h5ad")
out_dir = result_dirs["markers"]
out_dir.mkdir(parents=True, exist_ok=True)
sc.tl.rank_genes_groups(
    adata,
    groupby="cluster",
    method=method,
    pts=True,
    use_raw=adata.raw is not None,
)
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False, show=False)
save_figure(
    out_dir / "rank_genes_groups",
    fig_size={"width": 20, "height": 12},
)

all_diff = []
has_ranked_genes = False
for cluster in adata.obs["cluster"].cat.categories:
    cluster_dir = out_dir / f"cluster_{cluster}"
    markers = sc.get.rank_genes_groups_df(adata, group=cluster)
    has_ranked_genes |= (markers["logfoldchanges"] > logfc).any()
    markers = markers[
        (markers["logfoldchanges"].abs() > logfc)
        & (markers["pvals_adj"] < fdr)
        & (markers["pct_nz_group"] >= pct)
    ].copy()
    if export_cluster_markers:
        cluster_dir.mkdir(parents=True, exist_ok=True)
        markers.to_csv(cluster_dir / "differentially_expressed_genes.csv", index=False)
    markers["cluster"] = str(cluster)
    all_diff.append(markers)

    top_genes = markers["names"].head(5).tolist()
    if top_genes:
        sc.pl.rank_genes_groups_violin(
            adata,
            groups=[cluster],
            gene_names=top_genes,
            jitter=False,
            size=0,
            show=False,
        )
        save_figure(cluster_dir / "top_5_genes_violin")

all_markers = pd.concat(all_diff, ignore_index=True)
all_markers = all_markers.rename(columns={"names": "Symbol"})
all_markers.to_csv(out_dir / "all_cluster_marker.csv", index=False)

# 保留已填写的标签。重新聚类后，请复核新旧 cluster 的对应关系。
path = Path("config/celltype_annotation.tsv")
sheet = pd.DataFrame({"cluster": adata.obs["cluster"].cat.categories.astype(str)})
sheet["cell_type"] = ""
if path.exists():
    old = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    sheet["cell_type"] = sheet["cluster"].map(old.set_index("cluster")["cell_type"]).fillna("")
positive = all_markers[all_markers["logfoldchanges"] > logfc]
top = positive.groupby("cluster", observed=True)["Symbol"].agg(lambda x: ";".join(x.head(10)))
sheet["top_markers"] = sheet["cluster"].map(top).fillna("")
sheet["marker_count"] = sheet["cluster"].map(all_markers["cluster"].value_counts()).fillna(0).astype(int)
sheet.to_csv(path, sep="\t", index=False)
print(f"请逐群核对并填写 {path}")

# 原图按 logFC 从完整排名选基因，独立于上面差异表的 FDR 和表达比例筛选。
if has_ranked_genes:
    sc.pl.rank_genes_groups_dotplot(
        adata,
        n_genes=3,
        values_to_plot="logfoldchanges",
        vmin=-3,
        vmax=3,
        min_logfoldchange=logfc,
        cmap=diverging,
        colorbar_title="log fold change",
        show=False,
    )
    save_figure(
        out_dir / "dotplot_top3_marker_gene",
        fig_size={"width": 20, "height": 8},
    )

    sc.pl.rank_genes_groups_heatmap(
        adata,
        n_genes=10,
        values_to_plot="logfoldchanges",
        min_logfoldchange=logfc,
        swap_axes=True,
        cmap=diverging,
        standard_scale="var",
        show_gene_labels=True,
        dendrogram=False,
        show=False,
    )
    save_figure(
        out_dir / "heatmap_top10_marker_gene",
        fig_size={"width": 26, "height": 20},
    )
