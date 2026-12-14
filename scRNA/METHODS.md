# 单细胞下游分析

在本地项目根目录按需选择方法。R 使用 [Seurat 05](standard_Seurat/05_annotation.R) 导出的 `data/processed/annotated.rds`，Python 使用 [Scanpy 06](standard_Scanpy/06_annotation.py) 导出的 `data/processed/04_adata_annotated.h5ad`。外部对象需要核对表达层及 `sample`、`group`、`cell_type`。下面的组名、起点和参考细胞均为占位示例，运行前替换为实际标签。

按方法选择 [envs](envs/) 中对应的环境文件。环境文件列出依赖，CellChat 和 R SCENIC 本体需按各自安装说明补装。各分析的编号固定，重跑时复用原位置。需要原始计数的方法请核对 RNA counts 或对应输入，Scanpy 的 `--use-raw` 在这里读取全基因 log 表达。

## 细胞通讯

[CellChat](communication/R/cellchat.R) 在文件开头设置物种、分组列和比较组，默认按 `group` 比较 CON 和 EXP，输出 `results/10_cellchat`。[CellPhoneDB](communication/Python/cellphonedb.py) 需要另备数据库，小鼠样本还需同源基因表。

```sh
Rscript communication/R/cellchat.R
python communication/Python/cellphonedb.py --input data/processed/04_adata_annotated.h5ad --use-raw --database data/reference/cellphonedb.zip --output results/11_cellphonedb
```

## 富集与基因集打分

[GO、KEGG 和 GSEA](enrichment/R/enrichment.R) 读取独立的组间差异表，默认列为 `gene, avg_log2FC, p_val, p_val_adj`，正值表示 EXP 较高。全局 cluster marker 的比较对象不同。运行自定义 GSEA 时另加 `--gsea-gmt data/reference/signatures.gmt`。

[GSVA](enrichment/R/gsva.R) 先按样本和细胞类型汇总表达。[Module score](enrichment/Python/module_score.py) 先计算细胞分数，再按样本比较。两者的组间比较针对 CON 和 EXP，需要独立生物学重复。GMT 每行依次是集合名、说明和基因，使用制表符分隔。

```sh
Rscript enrichment/R/enrichment.R --input data/processed/differential_expression.csv --species human --output results/20_enrichment
Rscript enrichment/R/gsva.R --input data/processed/annotated.rds --gmt data/reference/signatures.gmt --workers 1 --output results/21_gsva
python enrichment/Python/module_score.py --input data/processed/04_adata_annotated.h5ad --use-raw --gmt data/reference/signatures.gmt --output results/22_module_score
```

另有可选的 [AUCell](enrichment/R/aucell_scores.R) 片段。在 R 中加载该文件后，用 `aucell_score_block(expr, gene_sets, auc_max_rank)` 给指定的基因集打分，输入为基因 × 细胞的原始表达矩阵、命名基因集列表和指定的排名上限。

## 轨迹

[Monocle2](trajectory/R/monocle2.R)、[Monocle3](trajectory/R/monocle3.R) 和 [Slingshot](trajectory/R/slingshot.R) 是独立方案。[tradeSeq](trajectory/R/tradeseq.R) 可从注释对象内部拟合 Slingshot。按研究问题选择相关谱系和有依据的起始群，示例中的 `Progenitor` 需要替换。Monocle3 的 RDS 适合查看本次结果，若需保留近邻索引，请另用包内的 `save_monocle_objects()`。

```sh
Rscript trajectory/R/monocle2.R --rds data/processed/annotated.rds --cluster seurat_clusters --root_col cell_type --root_group Progenitor --output results/30_monocle2 --object_dir data/processed/monocle2
Rscript trajectory/R/monocle3.R --input data/processed/annotated.rds --root-col cell_type --root-groups Progenitor --output results/31_monocle3 --object-dir data/processed/monocle3
Rscript trajectory/R/slingshot.R --input data/processed/annotated.rds --cluster-col cell_type --start-cluster Progenitor --output results/32_slingshot --object-dir data/processed/slingshot
Rscript trajectory/R/tradeseq.R --input data/processed/annotated.rds --input-type seurat --start-cluster Progenitor --output results/33_tradeseq
```

[PAGA](trajectory/Python/paga.py) 要求不同群之间存在近邻连接。指定 `--root-group` 后才计算 DPT。[scVelo](trajectory/Python/scvelo.py) 必须另备具有 `spliced`、`unspliced` 层和注释的对象，普通 10x 表达矩阵无法提供这些信息。

```sh
python trajectory/Python/paga.py --input-h5ad data/processed/04_adata_annotated.h5ad --groupby cell_type --output-dir results/34_paga --object-out data/processed/34_paga.h5ad
python trajectory/Python/scvelo.py --input-h5ad data/processed/velocity.h5ad --groupby cell_type --mode stochastic --output-dir results/35_scvelo --object-out data/processed/35_scvelo.h5ad
```

[轨迹重绘片段](trajectory/R/trajectory_plot.R) 仅用于已有坐标和路径。加载后调用 `plot_existing_trajectory(result, "pseudotime")`，其中 `result` 需含 `method`、`cells` 和 `segments`，各列要求见文件开头。

## CNV

[CopyKAT](CNV/R/copykat.R) 按样本分别运行。[inferCNV](CNV/R/infercnv.R) 需要无表头的基因坐标表，列顺序为基因、染色体、起点、终点。[infercnvpy](CNV/Python/infercnvpy.py) 可提供 GTF。请核对物种、基因组版本、基因标识和正常参考群。

```sh
Rscript CNV/R/copykat.R --input data/processed/annotated.rds --sample-col orig.ident --references "T cell,B cell" --output results/40_copykat
Rscript CNV/R/infercnv.R --input data/processed/annotated.rds --gene-order data/reference/gene_order.tsv --references "T cell,B cell" --output results/41_infercnv
python CNV/Python/infercnvpy.py --input-h5ad data/processed/04_adata_annotated.h5ad --use-raw --gtf data/reference/genes.gtf --references "T cell,B cell" --output-dir results/42_infercnvpy --object-out data/processed/42_infercnvpy.h5ad
```

## 转录调控网络

[R SCENIC](SCENIC/R/scenic.R) 和 [pySCENIC](SCENIC/Python/pyscenic.py) 需要与物种及基因标识匹配的 cisTarget 数据库。Python 还需转录因子列表及 motif 注释表。请替换示例文件名。

```sh
Rscript SCENIC/R/scenic.R --input data/processed/annotated.rds --organism hgnc --database-dir data/reference/cisTarget --databases db1.feather,db2.feather --output results/50_scenic
python SCENIC/Python/pyscenic.py --input data/processed/04_adata_annotated.h5ad --use-raw --tf-list data/reference/allTFs.txt --databases data/reference/cisTarget/db1.feather data/reference/cisTarget/db2.feather --motif-annotations data/reference/motifs.tbl --output results/51_pyscenic
```
