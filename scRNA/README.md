# 单细胞转录组

在本地项目根目录运行命令。这里应能看到 `config/`、`00-workflow/standard_Seurat/` 和 [logs/README.md](logs/README.md)。标准流程选 R 或 Python 其中一条即可。已拿到注释对象时可以直接看 [下游方法](METHODS.md)。用同一份 GMT 比较打分方法时，运行[全部基因集打分](00-workflow/enrichment/Python/score_all.py)，详见 [16 种打分入口和输出说明](METHODS.md#一次运行全部基因集打分)。

## Project layout

Seurat and Scanpy use the same English folder names from [config/result_dirs.yaml](config/result_dirs.yaml). Run scripts in `00-workflow/` from the project root. Each step creates its numbered output folder directly at the root. Reruns update the same files.

```text
<project>/
├── 00-data/
│   ├── raw/
│   ├── reference/
│   ├── processed/
│   └── summary/
├── 00-workflow/
│   ├── standard_Seurat/
│   ├── standard_Scanpy/
│   ├── subcluster_Seurat/
│   ├── communication/
│   ├── enrichment/
│   ├── trajectory/
│   ├── CNV/
│   └── SCENIC/
├── 01-Data_QC/
├── 02-Cell_filter/
├── 03-Dimension_reduction_cluster/
├── 04-Marker_gene_analysis/
├── 05-Cell_type_annotation/
├── 06-Cell_proportion/
├── 07-Gene_visualization/                # Optional in Scanpy
├── 08-Subcluster/<parent_cell_type>/     # Optional in Seurat
├── config/
├── docs/reports/
├── envs/
├── logs/README.md
├── METHODS.md
├── SOURCES.md
└── README.md
```

- `00-data/summary/` contains input summaries. Seurat records sample status and cell counts after initial screening in `Seurat_input_summary.csv`. Scanpy records input counts in `cells_per_sample.csv` and can also copy Cell Ranger outputs here. Raw inputs stay in place.
- `01-Data_QC` contains pre-filter QC plots. `02-Cell_filter` contains post-filter plots and cell retention tables.
- Folder numbers identify analysis stages. Keep the scripts and `config/result_dirs.yaml` from the same version. Earlier outputs stay in place.

## 先准备样本表

在 [config/samples.tsv](config/samples.tsv) 逐行填写样本名、分组和输入路径，三列用制表符分隔。支持 10x 过滤后矩阵目录或 H5 文件。

```tsv
sample	group	input
S01	CON	00-data/raw/S01/outs/filtered_feature_bc_matrix
S02	EXP	00-data/raw/S02/outs/filtered_feature_bc_matrix.h5
```

样本名必须唯一。两条路线共用 [Nature/NPG 配色](config/palette.yaml)，分组和细胞类型按名称记色。首次注释生成映射后可在本地调整。R 和 Python 各自聚类，群编号不能跨流程套用。

## R · Seurat 标准流程

用 [Seurat.yaml](envs/Seurat.yaml) 准备环境，例如 `conda env create -f envs/Seurat.yaml`，再运行 `conda activate r-scrna`。在项目根目录运行 `Rscript 00-workflow/standard_Seurat/01_QC.R`，其余步骤按表中的文件名依次执行。在 RStudio 也可逐段运行。[00_setup.R](00-workflow/standard_Seurat/00_setup.R) 会由各步骤加载。

| 步骤 | 操作和需要确认的内容 | 固定结果目录 |
| --- | --- | --- |
| [01_QC.R](00-workflow/standard_Seurat/01_QC.R) | 逐样本计算质控指标、scDblFinder 双细胞和 DecontX 污染比例。查看图和分位数，填写 `config/qc_thresholds.csv` | `00-data/summary`、`01-Data_QC` |
| [02_filter.R](00-workflow/standard_Seurat/02_filter.R) | 按样本过滤，核对保留细胞数和过滤后分布 | `02-Cell_filter` |
| [03_global_cluster.R](00-workflow/standard_Seurat/03_global_cluster.R) | 默认逐样本 SCT、Harmony、20 个主成分、分辨率 0.4。核对 PCA、UMAP 和样本覆盖 | `03-Dimension_reduction_cluster` |
| [04_markers.R](00-workflow/standard_Seurat/04_markers.R) | 查看各群 marker 和 DotPlot，填写 `config/cell_annotation.csv` 的 `cell_type` 列 | `04-Marker_gene_analysis` |
| [05_annotation.R](00-workflow/standard_Seurat/05_annotation.R) | 应用注释，查看分组及分样本 UMAP，导出下游用的 RDS | `05-Cell_type_annotation` |
| [06_proportion.R](00-workflow/standard_Seurat/06_proportion.R) | 统计各样本和各组的细胞数及比例，绘制堆叠图和桑基图 | `06-Cell_proportion` |

**Marker DotPlot**　按 cluster 绘制 Top 3 图，填写项目参考基因后另出注释图。全局 Seurat 的两张 DotPlot 文件名前加 `Seurat_`，以便与 Scanpy 图共存。`DotPlot_Top3_markers` 从各流程通过筛选的正向 marker 中按 log2FC 降序取每群前 3 个，并列按基因名排序，不足 3 个按实际数量绘制。`DotPlot_annotation_markers` 按 [注释参考面板](config/annotation_markers.tsv) 的顺序展示，独立于差异筛选。模板只提供表头。按本项目的物种、组织和检测面板填写，每行一个 `label`，`genes` 用分号分隔。亚群优先用 `config/subcluster_markers_<母群>.tsv`，缺省读取[亚群参考面板](config/subcluster_markers.tsv)。参考表为空时跳过注释图，Top 3 照常运行。每张图保存 PNG 和 PDF，点大小表示表达比例，Scanpy 的 Top 3 图保留原 logFC 色标（−3 到 3），其他图按基因缩放平均表达着色。`*_genes.tsv` 记录所选基因与命中情况，跨组重复基因只绘制一次，`*_data.tsv` 保存作图数值。无可用基因时只跳过对应图并提示。

- 只有表头时，01 可发现 `00-data/raw/…/<样本>/outs/` 下的输入，优先 H5。请在 03 前补齐分组。
- 01 默认跳过初筛后不足 1,000 个细胞的样本。阈值是起点，尤其要核对污染比例。按样本缓存到 `00-data/processed/rds/qc_samples/`。输入路径、文件大小、修改时间、预筛参数或双细胞与污染检测开关变动时，重算对应样本。按样本表行号和 `qc_seed` 固定随机种子，复用缓存时请保持样本顺序。设 `reuse_qc_cache <- FALSE` 可全部重算。重跑 01 会按样本名保留已填阈值。DecontX 用于估计污染，后续使用保留细胞的原始计数。
- 02 的实际保留率见 `QC_filter_retention_by_sample.csv`，03 的群细胞数和样本覆盖情况见 `Cluster_sample_coverage.csv`，逐样本计数见 `Cluster_by_sample_counts.csv`。
- 03 可选 `NormalizeData`，批次方法可选 `none`、`harmony`、`cca` 或逐样本 SCT 的 `sct_integration`。做锚点整合时，`anchor_reduction` 可设为 `rpca` 或 `cca`。DotPlot 沿用 Seurat 的 `DotPlot() + RotatedAxis()`，额外内框线默认关闭。
- 人工注释表按群编号保留旧标签。重新聚类后，必须根据新 marker 复核对应关系。05 默认另存 `00-data/processed/annotated.rds`，只做标准分析时可关闭 `export_rds` 节省空间。

### 补图或从 PCA 继续运行

直接改 03 文件开头的 `mode`，默认 `full` 从过滤后对象开始。

| 模式 | 作用 |
| --- | --- |
| `pca` → `from_pca` | 第一次运行到 PCA 并保存对象。查看肘图，调整 `dims` 和 `resolution`，第二次从 PCA 接着做。两次保持归一化和整合方式一致 |
| `recluster` | 从已有聚类对象重算 PCA、邻接图、聚类和 UMAP。切换归一化或 SCT 锚点整合时请用 `full` |
| `redraw` | 用已有坐标重画聚类、批次校正前后和污染图，保留聚类对象 |
| `batch_umap` | 重算并保存校正前的 PCA UMAP，保留原聚类和校正后坐标，重画批次图 |
| `contamination` | 只画污染图和汇总表。优先读取 02 过滤时记录的逐样本阈值。旧对象使用当前阈值表，请核对 |

## R · Seurat 亚群

从全局注释对象 `00-data/processed/rds/04.sc_annotated.qs2` 开始。在 [00_target.R](00-workflow/subcluster_Seurat/00_target.R) 将 `target` 设为本项目已注释的一个或多个 `cell_type` 名称，未填写时停止。依次执行 [01 聚类](00-workflow/subcluster_Seurat/01_cluster.R) 和 [02 marker](00-workflow/subcluster_Seurat/02_markers.R)。填写 `config/subcluster_annotation_<母群>.csv` 的 `sub_cell_type` 列，再执行 [03 注释](00-workflow/subcluster_Seurat/03_annotation.R) 和 [04 比例](00-workflow/subcluster_Seurat/04_proportion.R)。

结果固定写入 `08-Subcluster/<parent_cell_type>/`。比例分母是所选母群中保留的细胞。不同母群分别保存对象和注释表。01 支持 `full`、`pca`、`from_pca` 和 `redraw`。可选 Harmony、CCA 或不校正。输出校正前按样本着色的 UMAP、校正后按群、样本和分组着色的 UMAP。03 另画注释总图、按样本和分组的分面图。

### 全局和亚群的共同选项

- `npcs` 控制 PCA 计算上限，全局默认 20，亚群默认 30。Harmony 默认整合对象中实际算出的全部 PC，`from_pca` 也按保存的 PCA 列数整合。例如算出 50 个 PC，设 `dims <- 1:20`，Harmony 用全部 50 个，建图和 UMAP 用前 20 个。全局聚类的 `Clustering_parameters.csv` 分别记录 `pca_dims`、启用 Harmony 时的 `harmony_dims` 和 `clustering_dims`。
- 分步运行的图在各自结果目录的 `stepwise/`，对象在 `00-data/processed/rds/stepwise/`，亚群对象按母群分开。PCA 方差和拐点表仅在对应结果目录保存一份。亚群 marker 总表为 `Subcluster_markers.csv`。
- 全局 05 和亚群 03 默认保留所有群。按项目在 `remove_clusters` 中指定要移除的群，再按需开启 `rerun_neighbors_clusters` 和 `rerun_umap`。对象会保留清理前的群编号，注释沿用原编号对应的标签。移除的群和细胞数写入 `*_removed_clusters.csv`。`Cluster_celltype_mapping.csv` 和 `Subcluster_celltype_mapping.csv` 只汇总实际保留的群、标签和细胞数。移除后若重聚类，`current_cluster` 记录新群号。
- 全局 06 和亚群 04 按样本和按组各写一张长表（`*_by_sample.csv`、`*_by_group.csv`）。每行列出细胞类型、`cells`、`total_cells` 和 `fraction`，包括零计数。样本表另含分组。
- `comparisons` 控制比较图和子集统计。例如 `list(c("CON", "EXP"))` 始终单独画比较图，只有比较范围小于全体时才另存带 `_CON_vs_EXP` 后缀的表。缺组时跳过该比较。只要全体结果可设为 `list()`。
- `make_sankey` 控制是否画桑基图，`sankey_min_count` 只过滤细胞数不足的连线。分组比例按该组保留的细胞总数计算。

**比例与 ROE**　Seurat 全局 06 和亚群 04 分别按样本、分组计算。每个比较重新估计背景，亚群只统计选定母群。Scanpy 04 按样本统计聚类，06 和 07 按样本、分组统计注释类型。长表中的 `expected` 为当前样本或组的总数乘以该类别在本次统计范围内的总体占比，`roe` 为观察数除以期望数。期望数为正时，观察数为零记作 0。至少两个样本或组时输出 `*_ROE.png` 和 `*_ROE.pdf`，蓝色低于 1，白色等于 1，红色高于 1。ROE 仅描述相对富集程度，不代表统计显著性。

## Python · Scanpy 标准流程

用 [Scanpy.yaml](envs/Scanpy.yaml) 准备环境并激活 `python-scrna`。先填好样本表，在项目根目录运行 `python 00-workflow/standard_Scanpy/01_load.py`，接着按下表继续。[settings.py](00-workflow/standard_Scanpy/settings.py) 管理路径、配色和重复使用的质控图。

| 步骤 | 操作和需要确认的内容 | 固定结果目录 |
| --- | --- | --- |
| [01_load.py](00-workflow/standard_Scanpy/01_load.py) | 按共有基因合并 10x 矩阵，保留原始条形码 | `00-data/summary` |
| [02_QC.py](00-workflow/standard_Scanpy/02_QC.py) | 查看总览和逐样本质控图 | `01-Data_QC` |
| [03_filter.py](00-workflow/standard_Scanpy/03_filter.py) | 按图调整文件开头的阈值，逐样本运行 Scrublet | `02-Cell_filter` |
| [04_global_cluster.py](00-workflow/standard_Scanpy/04_global_cluster.py) | 默认 Leiden，可选 Harmony 或 BBKNN | `03-Dimension_reduction_cluster` |
| [05_markers.py](00-workflow/standard_Scanpy/05_markers.py) | 检查 marker，填写 `config/celltype_annotation.tsv` 的 `cell_type` 列 | `04-Marker_gene_analysis` |
| [06_annotation.py](00-workflow/standard_Scanpy/06_annotation.py) | 默认人工注释并输出 UMAP 和比例图。可选 PanglaoDB 或 CellTypist，需另备资源或模型 | `05-Cell_type_annotation`、`06-Cell_proportion` |
| [07_proportion.py](00-workflow/standard_Scanpy/07_proportion.py) | 可单独重画样本及分组比例。两组比较以独立样本为单位 | `06-Cell_proportion` |
| [08_gene_expression.py](00-workflow/standard_Scanpy/08_gene_expression.py) | 可选，修改基因列表后画 UMAP 和小提琴图 | `07-Gene_visualization` |

- 01 使用所有样本的基因交集。细胞 ID 为 `样本名:条形码`，另存 `obs["barcode"]`。原版 Python 样本表也可沿用 `raw`、`sample`、`group` 列，从 `00-data/raw/<raw>/outs/` 读取。将 `copy_cellranger_outputs` 改为 `True` 可复制已有的报告、cloupe 和 MTX 目录。
- 04 使用 Scanpy 默认的 PCA 计算数，通常为 50，数据较小时以 `adata.obsm["X_pca"].shape[1]` 为准。启用 Harmony 时传入完整的 `X_pca`，再用 `n_pcs` 指定的维数建图，默认取前 30 个。
- 02 和 03 各保存一份全体 QC 明细，逐样本图保留。05 默认写 `All_cluster_markers.csv`，在注释模板用 `marker_count` 记录各群命中数。需要拆表时，在 `settings.py` 将 `export_sample_qc` 或 `export_cluster_markers` 设为 `True`。
- 03 号结果目录的 `UMAP_coordinates.csv` 含坐标、样本、组别和群号。可按细胞 ID 关联 05 号目录的 `All_cells_features.csv`。实际标签和细胞数见 `Celltype_annotation_used.csv`。
- `Cluster_proportion_by_sample.csv`、`Celltype_proportion_by_sample.csv` 和 `Celltype_proportion_by_group.csv` 采用长表，含 `cells`、`total_cells` 和 `proportion`。组内分母为该组总细胞数。
- 06 的 CellTypist 分支默认将模型输入换算为每细胞总量 10,000 的 log1p 表达。设置 `normalize_celltypist = False` 可直接传入原始对数表达。06 将样本及分组比例表、堆叠图写入 `06-Cell_proportion`，多组时另画组间比较。07 单独重画时更新同一目录。仅两组时报告 Mann–Whitney U 检验的原始 p 值，独立样本不足时不宜作显著性解释。其他组数跳过检验表，已有同名文件不代表本次结果。

注释结果为 `00-data/processed/04_adata_annotated.h5ad`。其中 `.raw` 是过滤后全基因的归一化对数表达，`.X` 是缩放后的高变基因表达，`layers["counts"]` 仅保留高变基因的计数。全基因过滤后计数见 `00-data/processed/02_adata_filtered.h5ad`。跨语言传递时需按细胞 ID 对齐样本、注释和表达层。

## 本地记录

所有结果路径都相对于项目根目录。编号跟随分析点，调整参数、补图或重跑复用原目录。中间对象写入 `00-data/processed/`。把阈值、注释决策、版本、命令和结果核对情况依次写入 [项目总记录](logs/README.md)。来源见 [原始仓库版本](SOURCES.md)。

## R 与 Python 小提琴图

[配色文件](config/palette.yaml) 中的 `violin.colors` 专用于小提琴的填充和轮廓。白底黑框箱线展示中位数与四分位数。单值或恒定类别只画箱线，默认不添加显著性标注。

如有独立统计结果，可将 `violin` 下的 `letters: {}` 替换为 `letters: {"QC_violin_before/nFeature_RNA": {"类别名": "a"}}`。图名可用 `QC_violin_before/nFeature_RNA`、`QC_violin_after/nCount_RNA`、`QC_contamination_before`、`QC_contamination_after`。请按实际图名和横轴类别填写，多个指标或阶段分别对应各自的结果。字母与该类别同色，仅用于显示，不执行检验。

Python 的 QC 图按样本表顺序配色，单样本与全体样本保持一致。字母按 `文件名（不含扩展名）/指标` 匹配，例如 `Raw_nCount_nFeature_violin/total_counts`，过滤后改用 `Filtered` 前缀。类别名按实际样本名填写，数字名称需加引号。基因图用 `基因列表_violin/基因名`，按细胞类型填写。Top 5 图保留当前群与其余细胞的比较，每个基因并排两把小提琴。字母用 `cluster_0/Top5_genes_violin/基因名`，分别匹配 `"0"` 和 `"rest"`，按实际群号替换。
