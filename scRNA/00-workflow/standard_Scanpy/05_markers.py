"""从全基因 log 表达中找 marker，生成待填写的注释表。"""
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
from marker_dotplots import marker_dotplots
from settings import export_cluster_markers, processed, result_dirs, save_figure, diverging, palette
from violin import draw_violin, format_violin, violin_colors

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
    out_dir / "Rank_genes_groups",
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
        markers.to_csv(cluster_dir / "Differentially_expressed_genes.csv", index=False)
    markers["cluster"] = str(cluster)
    all_diff.append(markers)

    top_genes = markers["names"].head(5).tolist()
    if top_genes:
        # 与原排名一致，每个基因并列展示当前群和其余细胞。
        params = adata.uns["rank_genes_groups"]["params"]
        expr = sc.get.obs_df(adata, keys=top_genes, use_raw=params["use_raw"])
        groups = adata.obs[params["groupby"]].astype(str)
        target = groups.eq(str(cluster)).to_numpy()
        rest = (~target if params["reference"] == "rest"
                else groups.eq(str(params["reference"])).to_numpy())
        style = palette["violin"]
        labels = [str(cluster), str(params["reference"])]
        colors = violin_colors(style, labels)
        fig, ax = plt.subplots(figsize=(max(6, 1.65 * len(top_genes)), 5))
        annotated = False
        for i, gene in enumerate(top_genes):
            key = f"{cluster_dir.name}/Top5_genes_violin/{gene}"
            letters = style.get("letters", {}).get(key, {})
            annotated |= bool(letters)
            for label, mask, offset in zip(labels, (target, rest), (-0.23, 0.23)):
                draw_violin(ax, expr[gene].to_numpy()[mask], i + offset, colors[label],
                            letters.get(label), width=0.46)
        format_violin(ax, top_genes, "Expression", colors, annotated)
        save_figure(cluster_dir / "Top5_genes_violin", fig)

all_markers = pd.concat(all_diff, ignore_index=True)
all_markers = all_markers.rename(columns={"names": "Symbol"})
all_markers.to_csv(out_dir / "All_cluster_markers.csv", index=False)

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

marker_dotplots(adata, "cluster", positive.rename(columns={"Symbol": "gene"}), out_dir, logfc=True)

# 热图沿用原始排名和阈值。
if has_ranked_genes:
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
        out_dir / "Heatmap_Top10_marker_genes",
        fig_size={"width": 26, "height": 20},
    )
