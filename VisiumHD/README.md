# Visium HD 空间转录组

把整个 VisiumHD 目录复制到独立项目，从项目根目录运行 [00-workflow/](00-workflow/) 中的脚本。R 和 Python 共用[样本表](config/samples.tsv)与 [Nature/NPG 配色](config/palette.yaml)，各自保留阈值、注释和中间对象。通常选一条路线即可。

## 输入

每张切片一行，sample 在整个项目内唯一。spaceranger_dir 可以是样本目录或 outs，支持相对项目根目录的路径。以下是 8 µm 方形 bin 的示例，后三列可留空。

~~~tsv
sample	group	spaceranger_dir	input_mode	table_key	shape_key	microns_per_unit
S01	CON	00-data/raw/S01	bins	NA	NA	NA
S02	EXP	00-data/raw/S02/outs	bins	NA	NA	NA
~~~

保留 Space Ranger 的 binned_outputs/square_008um 下的 filtered_feature_bc_matrix.h5 和 spatial 目录，包括坐标 parquet、比例系数 JSON 和组织图像。用其他 bin 大小时，在对应路线的 YAML 中改 bin_size。不同分辨率应分别分析。

已有输入可跳过 Space Ranger。如果需要上游计数，复制 [spaceranger.example.yaml](config/spaceranger.example.yaml) 为 config/spaceranger.yaml，填写参考、FASTQ 和图像路径。先运行以下命令检查参数。实际计数需要安装 Space Ranger 并去掉 --dry-run。

~~~sh
python 00-workflow/standard_Scanpy/00_spaceranger.py --config config/spaceranger.yaml --dry-run
~~~

Seurat 和 Scanpy 标准聚类默认最多计算 50 个 PC。启用 Harmony 时，整合使用实际算出的全部 PC。建图和 UMAP 按拐点或手动设置的维度选择，Seurat 使用 `dims`，Scanpy 使用 `n_pcs`。Seurat 的 ProjectData 仍用 PCA 投射。

## R · Seurat

~~~sh
conda env create -f envs/Seurat.yaml
conda activate r-visium-hd
Rscript 00-workflow/standard_Seurat/01_load_QC.R
~~~

参数见 [Seurat.yaml](config/Seurat.yaml)。首轮 01 按默认值生成阈值、过滤前后图和汇总表。根据组织情况修改 config/qc_thresholds_Seurat.tsv 并重跑 01，再依次执行 02 至 05。每个脚本都可以单独用 Rscript 运行。

| 步骤 | 内容 | 固定结果目录 |
| --- | --- | --- |
| [01 读取与 QC](00-workflow/standard_Seurat/01_load_QC.R) | 逐片核对平台，统计基因数、UMI、线粒体、核糖体和复杂度，逐样本过滤后合并 | 01-QC |
| [02 聚类](00-workflow/standard_Seurat/02_clustering.R) | LogNormalize、HVG、PCA 拐点、多样本可选 Harmony。超过 50,000 个 bin 使用 LeverageScore 抽样，ProjectData 投射回全量 | 02-Clustering |
| [03 marker](00-workflow/standard_Seurat/03_markers.R) | 全量 assay 每群最多取 1,000 个 bin 做 Wilcoxon，保存总表、Top 3、两种 DotPlot 和作图表 | 03-Markers |
| [04 人工注释](00-workflow/standard_Seurat/04_annotation.R) | 填写 config/cluster_annotation_Seurat.tsv 的 cell_type 后运行，保存映射、全量 UMAP 与样本统计 | 04-Annotation |
| [05 空间图](00-workflow/standard_Seurat/05_spatial_plots.R) | 每片导出组织位置、标签图和 Spatial_features 基因表达图，色阶 q05 至 q95 | 05-Spatial |

**Marker DotPlot**　按 cluster 绘制 Top 3 图，填写项目参考基因后另出注释图。`DotPlot_Top3_markers` 从各流程通过筛选的正向 marker 中按 log2FC 降序取每群前 3 个，并列按基因名排序，不足 3 个按实际数量绘制。`DotPlot_annotation_markers` 按 [注释参考面板](config/annotation_markers.tsv) 的顺序展示，独立于差异筛选。模板只提供表头。按本项目的物种、组织和检测面板填写，每行一个 `label`，`genes` 用分号分隔。参考表为空时跳过注释图，Top 3 照常运行。每张图保存 PNG 和 PDF，点大小表示表达比例，颜色表示按基因缩放的平均表达。`*_genes.tsv` 记录所选基因与命中情况，跨组重复基因只绘制一次，`*_data.tsv` 保存作图数值。无可用基因时只跳过对应图并提示。

以下四项各自从 04 的 00-data/processed/03.visium_hd_annotated.rds 开始，可任意选用。

| 方法 | 输入与输出 | 固定结果目录 |
| --- | --- | --- |
| [06 RCTD](00-workflow/standard_Seurat/06_RCTD.R) | 准备 00-data/reference/scrna_reference.rds，默认取 RNA counts 和 cell_type。使用 spacexr 的 doublet 模式，输出首选标签、两类权重、图和对象 | 06-RCTD |
| [07 BANKSY](00-workflow/standard_Seurat/07_BANKSY.R) | 默认 λ 为 0.8，k 为 50。各切片单独建邻域再联合聚类，保留原聚类，输出空间图、域计数与 RDS | 07-BANKSY_domains |
| [08 Moran’s I](00-workflow/standard_Seurat/08_spatial_statistics.R) | 每张切片单独计算最多 2,000 个高变基因的空间自相关，输出排名、前 12 个基因和表达图。大切片请提前评估内存 | 08-Spatial_statistics |
| [09 邻域组成](00-workflow/standard_Seurat/09_neighborhood.R) | 每张切片取 20 个邻居，导出相对切片标签背景的 log2 富集与热图 | 09-Neighborhood |

04 的注释映射只记录本次使用的群和标签，按样本的 bin 计数见 `Annotation_bin_counts.csv`。空间图附表默认保留坐标、样本、组别和作图标签。若需全部元数据，将 `config/Seurat.yaml` 中 `spatial_plot` 下的 `export_full_metadata` 设为 `true`。

06 使用 [dmcable/spacexr](https://github.com/dmcable/spacexr) 的 Reference、SpatialRNA 和 run.RCTD 接口。07 直接调用 [Banksy](https://bioconductor.org/packages/Banksy/) 和 SummarizedExperiment。默认使用邻域均值，设置 `banksy.use_agf: true` 可加入一阶方向梯度。内存用量随 bin 数和高变基因数增加，运行前请预估矩阵大小。

### 可选的空间通信和 KEGG 富集

空间通信从 04 的注释对象开始。核对 [CellChat.yaml](config/CellChat.yaml) 的物种、样本和分析名。默认联合所选切片估计一套分泌信号网络，距离按切片分别计算。各片的图展示该网络在对应切片上的位置。若要分组建网，逐组填写 `samples` 和 `analysis`，每组从 10 开始运行。输出在 `10-Spatial_CellChat/<analysis>/`。bin 可能混合多类细胞，网络结果需要结合组织学解释。

| 步骤 | 依赖与输出 |
| --- | --- |
| [10 空间 CellChat](00-workflow/optional_Seurat/10_spatial_CellChat.R) | 从 04 读取完整空间表达，按条形码对齐坐标。保存网络对象、互作表、通路清单、数量和强度矩阵 |
| [11 网络图](00-workflow/optional_Seurat/11_CellChat_networks.R) | 读取 10 的对象，画总网络、分发送者环图、传出和传入热图 |
| [12 切片通信图](00-workflow/optional_Seurat/12_CellChat_spatial.R) | 读取 10 的对象和互作表。每片画通路图和配体受体表达图。单基因配体与受体另画二值图，阈值 0.05 |
| [13 通信模式](00-workflow/optional_Seurat/13_CellChat_patterns.R) | 读取 10 的对象，输出 NMF 贡献热图、河流图、点图、功能与结构相似性全图和分面图 |
| [14 marker KEGG](00-workflow/optional_Seurat/14_marker_KEGG.R) | 只需要 03 的 marker，逐群导出富集表和前 10 条显著通路的 DotPlot，保存在 `03-Markers/KEGG/` |

12 默认画全部通路和互作，图量较大时从 10 的表中选择 `pathways` 和 `pairs`。13 的 `patterns` 至少为 2，不能超过标签数或通路数，少于 5 条通路时跳过相似性嵌入。

14 默认读取本地制表符分隔的 `00-data/reference/KEGG.tsv`，列为 `pathway`、`term`、`gene`，每行一个通路编号、名称和基因符号。背景为参考中有注释的基因。使用完整参考，避免只提供待测基因。需要从 KEGG 下载物种注释时显式加 `--online human` 或 `--online mouse`，另装对应的 org.Hs.eg.db 或 org.Mm.eg.db。

按需在 R 中安装相应依赖。CellChat 绘图使用 2.2 系列接口。

~~~r
remotes::install_github("dmcable/spacexr")  # 06
BiocManager::install(c("Banksy", "SummarizedExperiment"))  # 07
BiocManager::install(c("ComplexHeatmap", "BiocNeighbors"))  # 10 至 13
install.packages(c("NMF", "ggalluvial", "uwot"))
remotes::install_github("jinworks/CellChat")
BiocManager::install("clusterProfiler")  # 14
~~~

例如从 04 生成网络和总览图，另从 03 做本地 KEGG 富集。

~~~sh
Rscript 00-workflow/optional_Seurat/10_spatial_CellChat.R
Rscript 00-workflow/optional_Seurat/11_CellChat_networks.R
Rscript 00-workflow/optional_Seurat/14_marker_KEGG.R
~~~

## Python · Scanpy

~~~sh
conda env create -f envs/Scanpy.yaml
conda activate python-visium-hd
python 00-workflow/standard_Scanpy/01_load.py
python 00-workflow/standard_Scanpy/02_QC.py
~~~

参数见 [Scanpy.yaml](config/Scanpy.yaml)。方形 bin 按条形码对齐表达矩阵和坐标。分析 Space Ranger v4 分割结果时将 input_mode 改为 segmented，填写 spatialdata_io 产生的 table_key、shape_key。分割模式优先从 segmented_outputs 的比例文件读取 microns_per_pixel，缺失时查找方形 bin 的比例文件。可在样本表用 microns_per_unit 明确指定换算值。两种单元需分开分析。图像位置保存在 spatial，距离统计使用 spatial_um。

| 步骤 | 内容 | 固定结果目录或中间对象 |
| --- | --- | --- |
| [01 读取](00-workflow/standard_Scanpy/01_load.py) | 读取和合并共有基因，保留原条形码和切片信息 | 00_adata_raw.h5ad |
| [02 QC](00-workflow/standard_Scanpy/02_QC.py) | 全体和逐片小提琴图、散点、分布、密度、候选阈值保留率。核对 config/qc_thresholds_Scanpy.tsv | 01-Data_QC |
| [03 过滤](00-workflow/standard_Scanpy/03_filter.py) | 按阈值过滤并重画 QC，输出前后数量和保留对象 | 02-Bin_filter |
| 04 [CPU](00-workflow/standard_Scanpy/04_cluster_cpu.py) 或 [GPU](00-workflow/standard_Scanpy/04_cluster_gpu.py) | 标准化、HVG、PCA 自动拐点、可选 Harmony、UMAP 和四档 Leiden | 03-Dimension_reduction_cluster |
| [05 聚类与 marker](00-workflow/standard_Scanpy/05_cluster_markers.py) | 总体和分组 UMAP、逐片空间图、计数、比例、Wilcoxon 正向 marker 和 DotPlot | 04-Marker_gene_analysis |
| [06 人工注释](00-workflow/standard_Scanpy/06_annotation.py) | 默认填写 config/cluster_annotation_Scanpy_res_0.7.tsv 的 celltype。输出注释图、比例表和 spatial_genes 表达图 | 05-Bin_annotation |
| [07 空间统计](00-workflow/standard_Scanpy/07_spatial_statistics.py) | 每片 kNN 中心性，按组等权汇总有该标签的切片并记录片数。可在 moran_genes 填待查基因做 Moran’s I | 06-Spatial_statistics |
| [08 细胞邻域](00-workflow/standard_Scanpy/08_cell_neighborhood.py) | k 为 10，分别聚为 10 和 15 类。输出组成、富集热图、空间图、箱线图、组内合并比例流图和对象 | 07-Cell_neighborhood |
| [09 邻近度](00-workflow/standard_Scanpy/09_proximity.py) | 50 µm 内标签比例、按片有向邻接计数矩阵和热图、0 至 200 µm 的 50 µm 环带计数中位数，保留零计数 | 08-Proximity_analysis |
| [10 最近邻](00-workflow/standard_Scanpy/10_nearest_neighbor.py) | 每个单元到每类目标的最近距离、逐样本中位数与组间比较 | 09-Nearest_neighbor |

04 只运行一种。GPU 另用 [GPU.yaml](envs/GPU.yaml) 安装 visium-hd-gpu，执行 python 00-workflow/standard_Scanpy/04_cluster_gpu.py --device 0，再切回普通环境。05 和 06 共用 resolution_key，切换后重跑 05 并复核标签。07 至 10 都独立读取 00-data/processed/04_adata_annotated.h5ad。可选 [H&E 工具](00-workflow/standard_Scanpy/spatial_plot_helpers.py) 保留轮廓、孔洞、仿射配准、等面积取景、裁剪、比例尺、共用色阶和带标签及无标签导出。

**比例与 ROE**　05、06 和 08 分别按样本统计聚类、注释类型和细胞邻域，08 另按组合并计数。单位与原图一致，bin 表示空间单元。06 保留原比例宽表，另写 `Annotation_proportions_by_sample_ROE.tsv`。长表中的 `expected` 为当前样本或组的总数乘以该类别在本次统计范围内的总体占比，`roe` 为观察数除以期望数。期望数为正时，观察数为零记作 0。至少两个样本或组时输出 `*_ROE.png` 和 `*_ROE.pdf`，蓝色低于 1，白色等于 1，红色高于 1。ROE 仅描述相对富集程度，不代表统计显著性。

`config/Scanpy.yaml` 中有两个可选导出开关，默认均为 `false`。

- `export_full_metadata` 开启后另存过滤前后的完整元数据，并展开 `All_bin_annotations.tsv` 的字段。默认保留 QC 汇总、阈值、实际作图抽样行及注释表中的标识、标签和微米坐标，完整信息保存在 h5ad。
- `export_cluster_markers` 开启后另存逐群 marker 表。默认保存 `All_cluster_positive_markers.tsv`。`Cluster_proportions_by_sample.tsv` 包含 `bins`、`total_bins` 和 `proportion`。

08 的 `Neighbor_composition.tsv` 按 `unit_id` 保存近邻组成和各套 CN 标签。各簇数的富集、样本比例与图分别保存。

08 比较样本比例用 Welch t 检验，09 和 10 用 Mann–Whitney U 检验，均仅处理两组并报告原始 p 值。无适用比较或全部 p 值缺失时跳过检验表。这里假定每张切片来自独立样本。同一供体多张切片时应先按供体汇总或按研究设计建模。bin 的标签是主要表达特征，混合区域须结合组织图和参考细胞复核。

### 可选的 GO 富集和组织图视野

[11 marker GO](00-workflow/standard_Scanpy/11_marker_GO.py) 读取 05 的正向 marker，在 `04-Marker_gene_analysis/GO/` 分群保存表和每个本体最多 5 条显著结果的柱状图。默认使用本地 `00-data/reference/GO.tsv`，每行包含 `GO`（BP、CC 或 MF）、`term` 和 `gene` 三列，用制表符分隔。背景为参考表的全部基因符号。**仅当明确允许把 marker 基因列表提交给 Enrichr 时**，才加 `--online human` 或 `--online mouse` 使用 GO 2023 和相应物种的 BioMart 背景。

[12 组织图视野](00-workflow/standard_Scanpy/12_HE_fields.py) 读取 06 的对象和 Space Ranger 组织图。确认使用 H&E 图像并与全分辨率坐标对齐。先找 hires，再找 lowres。分割单元按质心展示。整片、随机和指定中心的结果分别在 `05-Bin_annotation/HE_fields/<sample>/` 下的固定子目录，包含坐标表、有标签和无标签两版图。同一基因共用全部切片的色阶。未选基因时展示组织图和细胞类型。

~~~sh
python 00-workflow/standard_Scanpy/11_marker_GO.py
python 00-workflow/standard_Scanpy/12_HE_fields.py
python 00-workflow/standard_Scanpy/12_HE_fields.py --sample S01 --side-um 500 --fields 4 --genes EPCAM COL1A1
python 00-workflow/standard_Scanpy/12_HE_fields.py --sample S01 --side-um 500 --center 1500 2400 --genes EPCAM
~~~

局部视野以图像左上角为原点，横坐标向右，纵坐标向下，单位为微米。按实际组织范围替换示例坐标。随机取景固定种子，使用非空且不重叠的等大窗口。

## 项目记录

两条路线都复用项目根目录下各自的编号目录，图成对保存为 PNG 和 PDF，旧参数独有的文件不会自动清空。每次操作追加到 [logs/README.md](logs/README.md)。原版与改动见[代码来源](SOURCES.md)。

## R 与 Python 小提琴图

[配色文件](config/palette.yaml) 中的 `violin.colors` 专用于小提琴的填充和轮廓。白底黑框箱线展示中位数与四分位数。单值或恒定类别只画箱线，默认不添加显著性标注。

如有独立统计结果，可将 `violin` 下的 `letters: {}` 替换为 `letters: {"样本名_before_filter_QC/percent.mt": {"类别名": "a"}}`。图名可用 `样本名_before_filter_QC/percent.mt`、`样本名_after_filter_QC/percent.ribo`。请按实际图名和横轴类别填写，多个指标或阶段分别对应各自的结果。字母与该类别同色，仅用于显示，不执行检验。

Python 的 QC 图按样本表顺序配色，单样本与全体样本保持一致。字母按 `文件名（不含扩展名）/指标` 匹配，例如 `Raw_QC_violin/total_counts`，过滤后改用 `Filtered` 前缀。类别名按实际样本名填写，数字名称需加引号。
