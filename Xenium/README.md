# Xenium 空间转录组

从公共库复制整个 `Xenium/` 作为本地项目，从项目根目录运行 [00-workflow/](00-workflow/) 中的脚本。常规分析用 Python。只看单个视野的计数分布，可以直接用下方的 Seurat 预览。

## 样本和视野

填写 [config/samples.tsv](config/samples.tsv)，每个原始视野一行。下例有两个样本，第二个样本分两张视野采集。文件用制表符分隔。

```tsv
raw	fov	sample	group
output-01	F01	S01	CON
output-02	F02	S02	EXP
output-03	F03	S02	EXP
```

- `raw` 填 Xenium 输出目录，可相对 `00-data/raw/` 或使用绝对路径。保留原始的 `experiment.xenium`、`cell_feature_matrix.h5`、`cells.parquet` 和 `cells.zarr.zip`。01 仅读取分析用的细胞表、表达矩阵和微米坐标。
- `fov` 是唯一的视野名。一个 `sample` 可以有多个视野，只能属于一个 `group`。空间邻居在同一样本、同一视野内计算。
- 一个视野拆成多个样本时，把 Xenium Explorer 导出的细胞选择 CSV 放入 `config/ROI/`。例如将样本列写为 `left.csv_S01,right.csv_S02`，分组列写为 `CON,EXP`，并在 01 开启 `apply_roi`。CSV 前两行是说明，第三行包含 `Cell ID` 或 `cell_id`。只保留选中细胞，同一视野有重叠归属时暂停供人工核对。
- 合并时保留共有基因和原始 `cell_id`，按 `fov:cell_id` 对齐细胞。不同面板应先检查基因交集。结果配色从 [Nature/NPG 配置](config/palette.yaml) 读取，按名称追加新类别。

## Python 标准流程

```sh
conda env create -f envs/Python.yaml
conda activate python-xenium
python 00-workflow/standard_Python/01_load.py
python 00-workflow/standard_Python/02_QC.py
```

先确认各样本 QC 图和阈值，再运行 03。步骤参数放在各自脚本中，11 和 20 共用 [settings.py](00-workflow/standard_Python/settings.py) 的 `resolution_key`。

| 步骤 | 操作 | 固定结果目录或中间对象 |
| --- | --- | --- |
| [01 读取](00-workflow/standard_Python/01_load.py) | 按视野读取，按需拆分 ROI。默认逐个读取，可调 `workers` | `00_adata_raw.h5ad` |
| [02 质控](00-workflow/standard_Python/02_QC.py) | 全体和逐样本小提琴图、散点图，全体细胞表。生成并保留已填写的 `config/qc_thresholds.tsv` | `01-Data_QC`、`01_adata_qc.h5ad` |
| [03 过滤](00-workflow/standard_Python/03_filter.py) | 按样本应用阈值，检查过滤后分布和保留率 | `02-Cell_filter`、`02_adata_filtered.h5ad` |
| 10 [GPU](00-workflow/standard_Python/10_cluster_gpu.py) 或 [CPU](00-workflow/standard_Python/10_cluster_cpu.py) | 任选一个。归一化、按样本选高变基因、PCA、UMAP 和多分辨率 Leiden 聚类 | `03_adata_clustered.h5ad` |
| [11 聚类图及 marker](00-workflow/standard_Python/11_markers.py) | 聚类和分组 UMAP、各视野空间图、比例图、含群号的差异总表、Top 3 和注释参考 DotPlot、可选 GO | `03-Dimension_reduction_cluster`、`04-Marker_gene_analysis` |
| [20 人工注释](00-workflow/standard_Python/20_annotation.py) | 先填 `config/celltype_annotation.tsv` 的 `celltype` 列，再输出注释 UMAP、分组 UMAP、各视野空间图及比例图表 | `05-Cell_type_annotation`、`04_adata_annotated.h5ad` |

**Marker DotPlot**　按 cluster 绘制 Top 3 图，填写项目参考基因后另出注释图。`DotPlot_Top3_markers` 从各流程通过筛选的正向 marker 中按 log2FC 降序取每群前 3 个，并列按基因名排序，不足 3 个按实际数量绘制。`DotPlot_annotation_markers` 按 [注释参考面板](config/annotation_markers.tsv) 的顺序展示，独立于差异筛选。模板只提供表头。按本项目的物种、组织和检测面板填写，每行一个 `label`，`genes` 用分号分隔。参考表为空时跳过注释图，Top 3 照常运行。每张图保存 PNG 和 PDF，点大小表示表达比例，颜色表示按基因缩放的平均表达。`*_genes.tsv` 记录所选基因与命中情况，跨组重复基因只绘制一次，`*_data.tsv` 保存作图数值。无可用基因时只跳过对应图并提示。

02 默认以各样本基因数的 5% 和 99.5% 分位数、复杂度 0.8 和 0.99 生成建议值。03 严格排除等于边界的细胞。10 还会按 50 个总计数和 30 个表达细胞筛选，需结合面板大小核对。聚类对象的 `.raw` 保存这次筛选后的全基因对数表达，`.X`、`layers["counts"]` 和 `layers["scaled"]` 只对应高变基因。

**选择聚类路线。** 有 NVIDIA GPU 时按 [GPU.yaml](envs/GPU.yaml) 准备独立环境，运行原版 RAPIDS 路线。没有 GPU 时在 `python-xenium` 环境运行 `python 00-workflow/standard_Python/10_cluster_cpu.py`。两条路线写入同一对象，结果可能不同。完成 GPU 步骤后切回普通环境再运行 11。

```sh
conda env create -f envs/GPU.yaml
conda activate xenium-gpu
python 00-workflow/standard_Python/10_cluster_gpu.py --device 0 --resolution 0.3 0.6 0.8 1.0
conda activate python-xenium
python 00-workflow/standard_Python/11_markers.py
```

02 和 03 各保存一份全体 QC 明细。11 的 `Cluster_cell_proportion.tsv` 合并计数、分母与比例，`All_cluster_markers.tsv` 汇总各群 marker，注释模板的 `marker_count` 记录命中数。需要拆表时，在 [settings.py](00-workflow/standard_Python/settings.py) 将 `export_sample_qc` 或 `export_cluster_markers` 设为 `True`。20 的 `Celltype_annotation_used.tsv` 只记录本次使用的群和标签。

**比例与 ROE**　11、20 和 51 分别按样本统计聚类、注释类型和细胞邻域。20 保留原比例宽表，另写 `Celltype_proportion_ROE.tsv`。长表中的 `expected` 为当前样本或组的总数乘以该类别在本次统计范围内的总体占比，`roe` 为观察数除以期望数。期望数为正时，观察数为零记作 0。至少两个样本或组时输出 `*_ROE.png` 和 `*_ROE.pdf`，蓝色低于 1，白色等于 1，红色高于 1。ROE 仅描述相对富集程度，不代表统计显著性。

**选择分辨率。** 默认生成 `res_0.3`、`res_0.6`、`res_0.8`、`res_1`，11 和 20 默认选择 `res_0.3`。切换时先重跑 11 并核对注释表。即使编号相同，重聚类后也需重新核对 marker。DotPlot 用 Nature 连续色、白底和外框，关闭内网格。

**可选 GO。** 11 默认关闭联网查询。核对物种、面板背景和数据共享要求后，可将 `run_go` 改为 `True`。这会向 Enrichr 提交每群的正向显著基因名，输出 GO 2023 的 BP、CC、MF 表和条形图。原版使用物种基因组背景，靶向面板分析需确认该背景是否适用。

## 可独立运行的空间分析

以下脚本都从 20 的注释对象开始。需要哪项就运行哪项，例如 `python 00-workflow/standard_Python/52_proximity.py`。

| 入口 | 默认算法与解释 | 固定结果目录 |
| --- | --- | --- |
| [50 中心性](00-workflow/standard_Python/50_spatial.py) | 逐视野建立 Delaunay 图，输出度中心性、平均聚类系数和接近中心性。多视野按细胞类型取视野均值，再按样本比较 | `06-Spatial_statistics` |
| [51 细胞邻域](00-workflow/standard_Python/51_neighborhood.py) | 统计 10 个最近邻的组成，用 MiniBatchKMeans 分别拟合 10 和 15 类 CN，输出富集热图、样本比例、空间图和 `05_adata_with_neighborhoods.h5ad` | `07-Cell_neighborhood` |
| [52 邻近度](00-workflow/standard_Python/52_proximity.py) | 求 50 µm 内各类型邻居比例的样本均值，另算 0 至 200 µm 每 50 µm 环带内的邻居数中位数。环带左开右闭，保留零计数 | `08-Proximity_analysis` |
| [53 最近邻](00-workflow/standard_Python/53_nearest_neighbor.py) | 找每个细胞最近的其他细胞，输出逐细胞距离、分布图、样本中位距离和组间箱线图 | `09-Nearest_neighbor` |

50 在不同坐标上建立三角网。坐标完全相同的细胞彼此相邻，并共享周围的邻居。少于三个不同坐标、坐标共线或仅含一个细胞类型的视野跳过中心性计算。

51 将同一套近邻的组成和不同簇数的标签合并到 `Neighbor_composition.tsv`，按 `cell_id` 关联注释。各簇数的富集、样本比例和图分别保留。

52 和 53 仅在两组时进行样本级 Mann–Whitney U 检验，报告未经多重校正的 p 值。无适用比较或没有可报告的 p 值时跳过检验表。最近邻密度图描述细胞分布。独立样本过少时不宜作显著性解释。

## R 单视野预览

用 [Seurat.yaml](envs/Seurat.yaml) 创建并激活 `r-xenium`，执行 `Rscript 00-workflow/preview_Seurat/01_preview.R`。默认读取样本表的第一个完整视野，可在[脚本](00-workflow/preview_Seurat/01_preview.R)开头改 `fov`。请保留细胞边界、转录本和细胞元数据。沿用 `LoadXenium`、细胞分割、`flip.xy = TRUE`、反向 Y 轴和 95% 分位数色阶上限，输出细胞表和 `nCount_Xenium` 空间图到 `01-Data_QC/Seurat/<视野>/`。这一步独立于 Python 的 ROI 拆分。

## 项目记录

中间对象在 `00-data/processed/`，图表保存在项目根目录下的固定编号目录。重跑复用同名文件，切换参数后只解读本次选择的样本、群和方法。图同时保存 PNG 和 PDF。按时间把参数、命令、人工判断和核对结果写入 [logs/README.md](logs/README.md)。版本和改动见[代码来源](SOURCES.md)。

## Python 小提琴图

[配色文件](config/palette.yaml) 中的 `violin.colors` 专用于小提琴的填充和轮廓。白底黑框箱线展示中位数与四分位数。单值或恒定类别只画箱线，默认不添加显著性标注。

如有已核实的统计结果，可设置 `letters: {"Raw_nCount_nFeature_violin/total_counts": {"类别名": "a"}}`。仅显示已有字母，不执行检验。

Python 的 QC 图按样本表顺序配色，单样本与全体样本保持一致。字母按 `文件名（不含扩展名）/指标` 匹配，例如 `Raw_nCount_nFeature_violin/total_counts`，过滤后改用 `Filtered` 前缀。类别名按实际样本名填写，数字名称需加引号。
