from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from composition import summarize_composition

import scanpy as sc
from settings import (
    cfg, processed, results, annotation_file, _fix_embedding_axes, palette, safe_label,
    embedding_limits,
    save_figure,
    set_adata_palette,
    spatial_scatter,
    write_result_readme,
)


# 根据显式 cluster-to-label 表进行人工注释，并输出 UMAP、空间图和样本比例。
def annotate_bins(adata, cluster_key, annotation_file, out_dir):
    mapping = pd.read_csv(annotation_file, sep="\t", dtype=str).dropna()
    if mapping["cluster"].duplicated().any() or mapping["celltype"].str.strip().eq("").any():
        raise ValueError("请核对注释表的空标签和重复 cluster。")
    annotation = dict(zip(mapping["cluster"], mapping["celltype"]))
    clusters = adata.obs[cluster_key].astype(str)
    missing = sorted(set(clusters) - set(annotation))
    if missing:
        raise ValueError(f"注释表缺少 cluster: {', '.join(missing)}")
    adata.obs["celltype"] = pd.Categorical(clusters.map(annotation))

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    xlim, ylim = embedding_limits(adata)
    colors = set_adata_palette(adata, "celltype", configured=palette["cell_types"])
    sc.pl.umap(adata, color="celltype", title="Bin annotation", legend_loc="right margin", show=False)
    _fix_embedding_axes(plt.gca(), xlim, ylim)
    save_figure(out_dir / "UMAP_annotation")

    for sample in adata.obs["sample"].drop_duplicates():
        tmp = adata[adata.obs["sample"] == sample]
        fig, ax = plt.subplots(figsize=(7, 7))
        spatial_scatter(tmp, "celltype", ax=ax, size=2, title=str(sample), palette=colors)
        save_figure(out_dir / f"Spatial_{sample}_annotation", fig)

    counts = pd.crosstab(adata.obs["sample"], adata.obs["celltype"])
    proportions, long = summarize_composition(counts, out_dir / "Annotation_proportions_by_sample_ROE", "celltype", "bins")
    long.to_csv(out_dir / "Annotation_proportions_by_sample_ROE.tsv", sep="\t", index=False)
    proportions.to_csv(out_dir / "Annotation_proportions_by_sample.tsv", sep="\t")
    annotations = adata.obs
    if not cfg.get("export_full_metadata", False):
        fields = ["barcode", "sample", "group", "analysis_unit", cluster_key, "celltype",
                  "pxl_col_in_fullres", "pxl_row_in_fullres"]
        annotations = annotations.loc[:, [key for key in fields if key in annotations]]
    if "spatial_um" in adata.obsm:
        x_um, y_um = np.asarray(adata.obsm["spatial_um"]).T
        annotations = annotations.assign(x_um=x_um, y_um=y_um)
    annotations.to_csv(out_dir / "All_bin_annotations.tsv", sep="\t")
    ax = proportions.plot(
        kind="bar",
        stacked=True,
        edgecolor="none", linewidth=0,
        figsize=(max(6, len(proportions) * 0.9), 4.5),
        width=0.9,
        color=[colors.get(x) for x in proportions.columns],
    )
    ax.set(xlabel="", ylabel="Bin proportion", title="Annotation proportions by sample")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
    ax.grid(False)
    save_figure(out_dir / "Annotation_proportions_by_sample", ax.figure)
    write_result_readme(
        out_dir,
        "05 Bin annotation",
        "依据 marker 和组织知识用 config/cluster_annotation_Scanpy_<分辨率>.tsv 显式映射。8 µm bin 标签表示主要表达特征，不应自动解释成单个纯细胞。",
    )
    return adata


# 逐样本绘制配置指定基因的空间表达，避免不同切片坐标互相混合。
def spatial_gene_plots(adata, genes, out_dir):
    out_dir = Path(out_dir)
    available = [gene for gene in genes if gene in adata.var_names or (adata.raw is not None and gene in adata.raw.var_names)]
    for sample in adata.obs["sample"].drop_duplicates():
        from anndata import AnnData
        view = adata[adata.obs["sample"] == sample]
        tmp = AnnData(obs=pd.DataFrame(index=view.obs_names.copy()))
        tmp.obsm["spatial"] = view.obsm["spatial"]
        for gene in available:
            values = view.raw[:, gene].X if view.raw is not None and gene in view.raw.var_names else view[:, gene].X
            values = values.toarray().ravel() if hasattr(values, "toarray") else np.asarray(values).ravel()
            tmp.obs[f"__plot_{gene}"] = values
            fig, ax = plt.subplots(figsize=(7, 7))
            spatial_scatter(tmp, f"__plot_{gene}", ax=ax, size=2, title=f"{sample}: {gene}")
            save_figure(out_dir / f"Spatial_{sample}_{safe_label(gene)}", fig)


if __name__ == "__main__":
    adata = sc.read_h5ad(processed / "03_adata_clustered.h5ad")
    adata = annotate_bins(
        adata,
        cfg["resolution_key"],
        annotation_file,
        results / "05-Bin_annotation",
    )
    spatial_gene_plots(adata, cfg["spatial_genes"], results / "05-Bin_annotation")
    adata.write(processed / "04_adata_annotated.h5ad")
