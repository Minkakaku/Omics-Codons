from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from settings import cfg, processed, results, save_figure, write_result_readme


def spatial_statistics(adata, out_dir, label_col="celltype", moran_genes=(), n_neighbors=10):
    import squidpy as sq

    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    score_tables = []
    moran_tables = []
    for sample in adata.obs["sample"].drop_duplicates():
        tmp = adata[adata.obs["sample"] == sample].copy()
        if tmp.n_obs < 2:
            continue
        tmp.obsm["spatial"] = np.asarray(tmp.obsm["spatial_um"])
        sq.gr.spatial_neighbors_knn(tmp, n_neighs=min(n_neighbors, tmp.n_obs - 1))
        if tmp.obs[label_col].nunique() < 2:
            print(f"{sample} 只有一种标签，跳过中心性计算。")
        else:
            sq.gr.centrality_scores(tmp, cluster_key=label_col)
            scores = tmp.uns[f"{label_col}_centrality_scores"].copy().reset_index()
            scores = scores.rename(columns={scores.columns[0]: label_col})
            scores["sample"] = str(sample)
            scores["group"] = str(tmp.obs["group"].iloc[0])
            score_tables.append(scores)

            sq.pl.centrality_scores(tmp, cluster_key=label_col, figsize=(15, 5))
            save_figure(out_dir / f"{sample}_centrality_scores")

        available = [gene for gene in moran_genes if gene in tmp.var_names]
        if tmp.raw is not None:
            available = [gene for gene in moran_genes if gene in tmp.raw.var_names]
        if available:
            # 只取指定基因，避免高变基因筛选使用户指定的基因消失。
            if tmp.raw is not None:
                from anndata import AnnData
                expr = AnnData(tmp.raw[:, available].X, obs=tmp.obs.copy())
                expr.var_names = available
                expr.obsp["spatial_connectivities"] = tmp.obsp["spatial_connectivities"]
            else:
                expr = tmp
            sq.gr.spatial_autocorr(expr, mode="moran", genes=available)
            moran = expr.uns["moranI"].rename_axis("gene").reset_index()
            moran["sample"] = str(sample)
            moran["group"] = str(tmp.obs["group"].iloc[0])
            moran_tables.append(moran)

    if score_tables:
        pd.concat(score_tables, ignore_index=True).to_csv(
            out_dir / "centrality_scores_by_sample.tsv", sep="\t", index=False
        )
    if moran_tables:
        pd.concat(moran_tables, ignore_index=True).to_csv(
            out_dir / "moran_by_sample.tsv", sep="\t", index=False
        )
    write_result_readme(
        out_dir,
        "06 Spatial statistics",
        "每个切片独立建立 kNN 空间图，再计算注释网络中心性；配置的基因可额外计算 Moran's I。Moran's I 衡量空间自相关，不是组间差异表达。",
    )

if __name__ == "__main__":
    adata = sc.read_h5ad(processed / "04_adata_annotated.h5ad")
    spatial_statistics(
        adata,
        results / "06_Spatial_statistics",
        moran_genes=cfg["moran_genes"],
    )
