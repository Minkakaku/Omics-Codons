# 单细胞下游分析

在本地项目根目录按需选择方法。R 使用 [Seurat 05](00-workflow/standard_Seurat/05_annotation.R) 导出的 `00-data/processed/annotated.rds`，Python 使用 [Scanpy 06](00-workflow/standard_Scanpy/06_annotation.py) 导出的 `00-data/processed/04_adata_annotated.h5ad`。外部对象需要核对表达层及 `sample`、`group`、`cell_type`。下面的组名、起点和参考细胞均为占位示例，运行前替换为实际标签。

按方法选择 [envs](envs/) 中对应的环境文件。环境文件列出依赖，CellChat 和 R SCENIC 本体需按各自安装说明补装。脚本放在 `00-workflow/` 中，编号结果目录与它同级，重跑时复用原位置。需要原始计数的方法请核对 RNA counts 或对应输入，Scanpy 的 `--use-raw` 在这里读取全基因 log 表达。

## 细胞通讯

[CellChat](00-workflow/communication/R/cellchat.R) 在文件开头设置物种、分组列和比较组，默认按 `group` 比较 CON 和 EXP，输出 `10_cellchat`。比较时各组配体受体结果合并在 `tables/all_groups_ligand_receptor.csv`，按 `dataset` 区分。设 `export_group_tables <- TRUE` 可另存分组表。单组结果和各组通路表照常保存。[CellPhoneDB](00-workflow/communication/Python/cellphonedb.py) 需要另备数据库，小鼠样本还需同源基因表。

```sh
Rscript 00-workflow/communication/R/cellchat.R
python 00-workflow/communication/Python/cellphonedb.py --input 00-data/processed/04_adata_annotated.h5ad --use-raw --database 00-data/reference/cellphonedb.zip --output 11_cellphonedb
```

## 富集与基因集打分

[GO、KEGG 和 GSEA](00-workflow/enrichment/R/enrichment.R) 读取独立的组间差异表，默认列为 `gene, avg_log2FC, p_val, p_val_adj`，正值表示 EXP 较高。全局 cluster marker 的比较对象不同。运行自定义 GSEA 时另加 `--gsea-gmt 00-data/reference/signatures.gmt`。

[GSVA](00-workflow/enrichment/R/gsva.R) 先按样本和细胞类型汇总表达。[Module score](00-workflow/enrichment/Python/module_score.py) 先计算细胞分数，再按样本比较。两者的组间比较针对 CON 和 EXP，需要独立生物学重复。GMT 每行依次是集合名、说明和基因，使用制表符分隔。

```sh
Rscript 00-workflow/enrichment/R/enrichment.R --input 00-data/processed/differential_expression.csv --species human --output 20_enrichment
Rscript 00-workflow/enrichment/R/gsva.R --input 00-data/processed/annotated.rds --gmt 00-data/reference/signatures.gmt --workers 1 --output 21_gsva
python 00-workflow/enrichment/Python/module_score.py --input 00-data/processed/04_adata_annotated.h5ad --use-raw --gmt 00-data/reference/signatures.gmt --output 22_module_score
```

另有可选的 [AUCell](00-workflow/enrichment/R/aucell_scores.R) 片段。在 R 中加载该文件后，用 `aucell_score_block(expr, gene_sets, auc_max_rank)` 给指定的基因集打分，输入为基因 × 细胞的原始表达矩阵、命名基因集列表和指定的排名上限。

### 一次运行全部基因集打分

[统一打分入口](00-workflow/enrichment/Python/score_all.py) 直接读取注释对象和 GMT。全局分析和亚群分析共用入口。无需先跑差异分析、GO 或 GSEA。按实际对象选择下面一条命令。

```sh
python 00-workflow/enrichment/Python/score_all.py --input 00-data/processed/rds/04.sc_annotated.qs2 --gmt 00-data/reference/signatures.gmt
python 00-workflow/enrichment/Python/score_all.py --input 00-data/processed/04_adata_annotated.h5ad --gmt 00-data/reference/signatures.gmt
```

- 使用 [Python 环境](envs/Python_Enrichment.yaml)，完整运行需同时准备 [R 环境](envs/R_Enrichment.yaml)。若 Rscript 不在 PATH，用 `--rscript` 指定 R 环境的 Rscript 可执行文件。[R 后端](00-workflow/enrichment/R/scores.R) 通过临时稀疏矩阵交换数据，需预留磁盘空间。保留原对象和原 UMAP。
- Seurat 的 .qs2 和 .rds 默认读取 RNA 的 data 层。H5AD 默认读取本模板的全基因 .raw.X。外部对象务必核对输入为库大小归一化后自然对数 log1p 表达，必要时用 `--layer X` 或指定层名。不要传入原始计数、缩放残差或仅含高变基因的矩阵。
- 默认列为 sample、group、cell_type。可用 `--sample-col`、`--group-col`、`--celltype-col` 指定。亚群对象使用 `--celltype-col sub_cell_type --output 08-Subcluster/<母群>/23_Gene_set_scoring`，先替换母群占位符。
- GMT 使用无方向的正向集合。基因名区分大小写，每个集合内去重，集合名不能重复。默认至少命中 3 个基因且不覆盖整个基因背景。用 `--min-genes` 调整。逐细胞分块默认 256，内存不足时调小 `--block`。只跑部分方法可加 `--methods UCell AUCell AddModuleScore`。大型 GMT 可加 `--no-plots`。

| 计算层级 | 方法 | 说明 |
| --- | --- | --- |
| 逐细胞 | Mean、MeanZ、VISION、SCSE | 分别为平均表达、逐基因标准化后的均值、[VISION 正向集合公式](https://github.com/YosefLab/VISION/blob/master/vignettes/Signatures.Rmd)的细胞内标准化均值、还原线性表达后的集合占比 |
| 逐细胞 | AddModuleScore、Scanpy | 调用 Seurat 和 Scanpy 的表达匹配背景评分，默认种子 1001 |
| 逐细胞 | AUCell、UCell、singscore、JASMINE | AUCell 取前 5% 并遮蔽未检出基因，UCell 最多取前 1500 名。singscore 用正向集合。[JASMINE](https://github.com/NNoureen/JASMINE) 使用非零表达秩和检出优势比，零分母按 1 处理，常量分量记作 0 |
| 逐细胞 | ssGSEA_cell、VIPER | ssGSEA 各块共用全体分数范围归一化。VIPER 用正向等权成员做富集，不据此推断调控方向 |
| 样本 × 细胞类型 | GSVA、ssGSEA、Zscore、PLAGE | 先按样本和细胞类型求平均 log 表达，再用 GSVA 包的四种方法打分。PLAGE 的奇异向量符号不固定，比较方向需结合表达核对 |

结果写入 `23_Gene_set_scoring/`。先看 `methods.csv` 中本次各方法的计算层级、完成状态、出图和检验数量。部分失败时继续其他方法，最终返回非零退出码。重跑不清空旧文件，仅以本次状态和有效列为准。

- `gene_sets.csv` 记录集合编号、名称、命中与缺失基因。表头及图名用集合编号，避免名称中的路径符号造成重名。`cells.csv.gz` 保存细胞 ID、分组、细胞类型及可用的 UMAP 坐标。
- 每种方法单独保存 `sample_scores.csv` 和各集合的样本箱线图及散点。逐细胞方法另存 `cell_scores.csv.gz`，按样本和细胞类型取均值，有坐标时按全体分数的 5%–95% 分位显示 UMAP。图片均输出 PNG 和 PDF。
- 假定 sample 为独立重复。同一细胞类型中 CON 和 EXP 各至少 2 个样本才输出 `CON_EXP.csv`，采用双侧 Mann–Whitney U 检验，按方法对所有有效比较作 BH 校正，差值为 EXP 减 CON。其他分组保留描述图表。配对实验需另按配对设计分析。不同算法的原始分数不可直接相加或比较数值大小。

## 轨迹

[Monocle2](00-workflow/trajectory/R/monocle2.R)、[Monocle3](00-workflow/trajectory/R/monocle3.R) 和 [Slingshot](00-workflow/trajectory/R/slingshot.R) 是独立方案。[tradeSeq](00-workflow/trajectory/R/tradeseq.R) 可从注释对象内部拟合 Slingshot。按研究问题选择相关谱系和有依据的起始群，示例中的 `Progenitor` 需要替换。Monocle3 的 RDS 适合查看本次结果，若需保留近邻索引，请另用包内的 `save_monocle_objects()`。

```sh
Rscript 00-workflow/trajectory/R/monocle2.R --rds 00-data/processed/annotated.rds --cluster seurat_clusters --root_col cell_type --root_group Progenitor --output 30_monocle2 --object_dir 00-data/processed/monocle2
Rscript 00-workflow/trajectory/R/monocle3.R --input 00-data/processed/annotated.rds --root-col cell_type --root-groups Progenitor --output 31_monocle3 --object-dir 00-data/processed/monocle3
Rscript 00-workflow/trajectory/R/slingshot.R --input 00-data/processed/annotated.rds --cluster-col cell_type --start-cluster Progenitor --output 32_slingshot --object-dir 00-data/processed/slingshot
Rscript 00-workflow/trajectory/R/tradeseq.R --input 00-data/processed/annotated.rds --input-type seurat --start-cluster Progenitor --output 33_tradeseq
```

[PAGA](00-workflow/trajectory/Python/paga.py) 要求不同群之间存在近邻连接。指定 `--root-group` 后才计算 DPT。[scVelo](00-workflow/trajectory/Python/scvelo.py) 必须另备具有 `spliced`、`unspliced` 层和注释的对象，普通 10x 表达矩阵无法提供这些信息。

```sh
python 00-workflow/trajectory/Python/paga.py --input-h5ad 00-data/processed/04_adata_annotated.h5ad --groupby cell_type --output-dir 34_paga --object-out 00-data/processed/34_paga.h5ad
python 00-workflow/trajectory/Python/scvelo.py --input-h5ad 00-data/processed/velocity.h5ad --groupby cell_type --mode stochastic --output-dir 35_scvelo --object-out 00-data/processed/35_scvelo.h5ad
```

[轨迹重绘片段](00-workflow/trajectory/R/trajectory_plot.R) 仅用于已有坐标和路径。加载后调用 `plot_existing_trajectory(result, "pseudotime")`，其中 `result` 需含 `method`、`cells` 和 `segments`，各列要求见文件开头。

## CNV

[CopyKAT](00-workflow/CNV/R/copykat.R) 按样本分别运行。预测结果汇总在 `copykat_predictions_all_samples.csv`，加 `--export-sample-tables` 可另存逐样本表。[inferCNV](00-workflow/CNV/R/infercnv.R) 需要无表头的基因坐标表，列顺序为基因、染色体、起点、终点。[infercnvpy](00-workflow/CNV/Python/infercnvpy.py) 可提供 GTF。请核对物种、基因组版本、基因标识和正常参考群。

```sh
Rscript 00-workflow/CNV/R/copykat.R --input 00-data/processed/annotated.rds --sample-col orig.ident --references "T cell,B cell" --output 40_copykat
Rscript 00-workflow/CNV/R/infercnv.R --input 00-data/processed/annotated.rds --gene-order 00-data/reference/gene_order.tsv --references "T cell,B cell" --output 41_infercnv
python 00-workflow/CNV/Python/infercnvpy.py --input-h5ad 00-data/processed/04_adata_annotated.h5ad --use-raw --gtf 00-data/reference/genes.gtf --references "T cell,B cell" --output-dir 42_infercnvpy --object-out 00-data/processed/42_infercnvpy.h5ad
```

## 转录调控网络

[R SCENIC](00-workflow/SCENIC/R/scenic.R) 和 [pySCENIC](00-workflow/SCENIC/Python/pyscenic.py) 需要与物种及基因标识匹配的 cisTarget 数据库。Python 还需转录因子列表及 motif 注释表。请替换示例文件名。

```sh
Rscript 00-workflow/SCENIC/R/scenic.R --input 00-data/processed/annotated.rds --organism hgnc --database-dir 00-data/reference/cisTarget --databases db1.feather,db2.feather --output 50_scenic
python 00-workflow/SCENIC/Python/pyscenic.py --input 00-data/processed/04_adata_annotated.h5ad --use-raw --tf-list 00-data/reference/allTFs.txt --databases 00-data/reference/cisTarget/db1.feather 00-data/reference/cisTarget/db2.feather --motif-annotations 00-data/reference/motifs.tbl --output 51_pyscenic
```
