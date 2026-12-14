# 单细胞转录组

在本地项目根目录运行命令。这里应能看到 `config/`、`standard_Seurat/` 和 [logs/README.md](logs/README.md)。标准流程选 R 或 Python 其中一条即可。已拿到注释对象时可以直接看 [下游方法](METHODS.md)。

## 先准备样本表

在 [config/samples.tsv](config/samples.tsv) 逐行填写样本名、分组和输入路径，三列用制表符分隔。支持 10x 过滤后矩阵目录或 H5 文件。

```tsv
sample	group	input
S01	CON	data/raw/S01/outs/filtered_feature_bc_matrix
S02	EXP	data/raw/S02/outs/filtered_feature_bc_matrix.h5
```

样本名必须唯一。两条路线共用 [Nature/NPG 配色](config/palette.yaml)，分组和细胞类型按名称记色。首次注释生成映射后可在本地调整。R 和 Python 各自聚类，群编号不能跨流程套用。

## R · Seurat 标准流程

用 [Seurat.yaml](envs/Seurat.yaml) 准备环境，例如 `conda env create -f envs/Seurat.yaml`，再运行 `conda activate r-scrna`。在项目根目录运行 `Rscript standard_Seurat/01_QC.R`，其余步骤按表中的文件名依次执行。在 RStudio 也可逐段运行。[00_setup.R](standard_Seurat/00_setup.R) 会由各步骤加载。

| 步骤 | 操作和需要确认的内容 | 固定结果目录 |
| --- | --- | --- |
| [01_QC.R](standard_Seurat/01_QC.R) | 逐样本计算质控指标、scDblFinder 双细胞和 DecontX 污染比例。查看图和分位数，填写 `config/qc_thresholds.csv` | `01_qc` |
| [02_filter.R](standard_Seurat/02_filter.R) | 按样本过滤，核对保留细胞数和过滤后分布 | `01_qc` |
| [03_global_cluster.R](standard_Seurat/03_global_cluster.R) | 默认逐样本 SCT、Harmony、20 个主成分、分辨率 0.4。核对 PCA、UMAP 和样本覆盖 | `02_global_clustering` |
| [04_markers.R](standard_Seurat/04_markers.R) | 查看各群 marker 和 DotPlot，填写 `config/cell_annotation.csv` 的 `cell_type` 列 | `03_markers` |
| [05_annotation.R](standard_Seurat/05_annotation.R) | 应用注释，查看分组及分样本 UMAP，导出下游用的 RDS | `04_annotation` |
| [06_proportion.R](standard_Seurat/06_proportion.R) | 统计各样本和各组的细胞数及比例，绘制堆叠图和桑基图 | `05_proportion` |

- 只有表头时，01 可发现 `data/…/<样本>/outs/` 下的输入，优先 H5。请在 03 前补齐分组。
- 01 默认跳过初筛后不足 1,000 个细胞的样本。阈值是起点，尤其要核对污染比例。重跑 01 会按样本名保留已填阈值。DecontX 用于估计污染，后续使用保留细胞的原始计数。
- 03 可选 `NormalizeData`，批次方法可选 `none`、`harmony`、`cca` 或逐样本 SCT 的 `sct_integration`。04 里的参考 marker 以人类基因为例。DotPlot 沿用 Seurat 的 `DotPlot() + RotatedAxis()`，额外内框线默认关闭。
- 人工注释表按群编号保留旧标签。重新聚类后，必须根据新 marker 复核对应关系。05 默认另存 `data/processed/annotated.rds`，只做标准分析时可关闭 `export_rds` 节省空间。

## R · Seurat 亚群

从全局注释对象 `data/processed/rds/04.sc_annotated.qs2` 开始。在 [00_target.R](subcluster_Seurat/00_target.R) 填入母群名称，依次执行 [01 聚类](subcluster_Seurat/01_cluster.R) 和 [02 marker](subcluster_Seurat/02_markers.R)。填写 `config/subcluster_annotation_<母群>.csv` 的 `sub_cell_type` 列，再执行 [03 注释](subcluster_Seurat/03_annotation.R) 和 [04 比例](subcluster_Seurat/04_proportion.R)。

结果固定写入 `results/06_subcluster/<母群>/`。比例分母是所选母群中保留的细胞。不同母群分别保存对象和注释表。

## Python · Scanpy 标准流程

用 [Scanpy.yaml](envs/Scanpy.yaml) 准备环境并激活 `python-scrna`。先填好样本表，在项目根目录运行 `python standard_Scanpy/01_load.py`，接着按下表继续。[settings.py](standard_Scanpy/settings.py) 管理路径、配色和重复使用的质控图。

| 步骤 | 操作和需要确认的内容 | 固定结果目录 |
| --- | --- | --- |
| [01_load.py](standard_Scanpy/01_load.py) | 读取并合并 10x 矩阵 | `01-CellRanger` |
| [02_QC.py](standard_Scanpy/02_QC.py) | 查看总览和逐样本质控图 | `02-Data_QC` |
| [03_filter.py](standard_Scanpy/03_filter.py) | 按图调整文件开头的阈值，逐样本运行 Scrublet | `03-Cell_filter` |
| [04_global_cluster.py](standard_Scanpy/04_global_cluster.py) | 默认 Leiden，可选 Harmony 或 BBKNN | `04-Dimension_reduction_cluster` |
| [05_markers.py](standard_Scanpy/05_markers.py) | 检查 marker，填写 `config/celltype_annotation.tsv` 的 `cell_type` 列 | `05-Marker_gene_analysis` |
| [06_annotation.py](standard_Scanpy/06_annotation.py) | 默认人工注释，可选 PanglaoDB 或 CellTypist，需另备资源或模型 | `06-Cell_type_annotation` |
| [07_proportion.py](standard_Scanpy/07_proportion.py) | 按样本及分组汇总比例。两组比较以独立样本为单位 | `07-Cell_proportion` |
| [08_gene_expression.py](standard_Scanpy/08_gene_expression.py) | 可选，修改基因列表后画 UMAP 和小提琴图 | `08-Gene_visualization` |

注释结果为 `data/processed/04_adata_annotated.h5ad`。其中 `.raw` 是过滤后全基因的归一化对数表达，`.X` 是缩放后的高变基因表达，`layers["counts"]` 仅保留高变基因的计数。全基因过滤后计数见 `data/processed/02_adata_filtered.h5ad`。跨语言传递时需按细胞 ID 对齐样本、注释和表达层。

## 本地记录

所有结果路径都相对于 `results/`。编号跟随分析点，调整参数、补图或重跑复用原目录。中间对象写入 `data/processed/`。把阈值、注释决策、版本、命令和结果核对情况依次写入 [项目总记录](logs/README.md)。来源见 [原始仓库版本](SOURCES.md)。
