# Visium HD 空间转录组

把整个 VisiumHD 目录复制到独立项目，在项目根目录运行命令。R 和 Python 共用[样本表](config/samples.tsv)与 [Nature/NPG 配色](config/palette.yaml)，各自保留阈值、注释和中间对象。通常选一条路线即可。

## 输入

每张切片一行，sample 在整个项目内唯一。spaceranger_dir 可以是样本目录或 outs，支持相对项目根目录的路径。以下是 8 µm 方形 bin 的示例，后三列可留空。

~~~tsv
sample	group	spaceranger_dir	input_mode	table_key	shape_key	microns_per_unit
S01	CON	data/raw/S01	bins	NA	NA	NA
S02	EXP	data/raw/S02/outs	bins	NA	NA	NA
~~~

保留 Space Ranger 的 binned_outputs/square_008um 下的 filtered_feature_bc_matrix.h5 和 spatial 目录，包括坐标 parquet、比例系数 JSON 和组织图像。用其他 bin 大小时，在对应路线的 YAML 中改 bin_size。不同分辨率应分别分析。

已有输入可跳过 Space Ranger。如果需要上游计数，复制 [spaceranger.example.yaml](config/spaceranger.example.yaml) 为 config/spaceranger.yaml，填写参考、FASTQ 和图像路径。先运行以下命令检查参数。实际计数需要安装 Space Ranger 并去掉 --dry-run。

~~~sh
python standard_Scanpy/00_spaceranger.py --config config/spaceranger.yaml --dry-run
~~~

## R · Seurat

~~~sh
conda env create -f envs/Seurat.yaml
conda activate r-visium-hd
Rscript standard_Seurat/01_load_QC.R
~~~

参数见 [Seurat.yaml](config/Seurat.yaml)。首轮 01 按默认值生成阈值、过滤前后图和汇总表。根据组织情况修改 config/qc_thresholds_Seurat.tsv 并重跑 01，再依次执行 02 至 05。每个脚本都可以单独用 Rscript 运行。

| 步骤 | 内容 | 固定结果目录 |
| --- | --- | --- |
| [01 读取与 QC](standard_Seurat/01_load_QC.R) | 逐片核对平台，统计基因数、UMI、线粒体、核糖体和复杂度，逐样本过滤后合并 | 01_qc |
| [02 聚类](standard_Seurat/02_clustering.R) | LogNormalize、HVG、PCA 拐点、多样本可选 Harmony。超过 50,000 个 bin 使用 LeverageScore 抽样，ProjectData 投射回全量 | 02_clustering |
| [03 marker](standard_Seurat/03_markers.R) | 全量 assay 每群最多取 1,000 个 bin 做 Wilcoxon，保存总表、Top 5、DotPlot 和作图表 | 03_markers |
| [04 人工注释](standard_Seurat/04_annotation.R) | 填写 config/cluster_annotation_Seurat.tsv 的 cell_type 后运行，保存映射、全量 UMAP 与样本统计 | 04_annotation |
| [05 空间图](standard_Seurat/05_spatial_plots.R) | 每片导出组织位置、标签图和 spatial_features 基因表达图，色阶 q05 至 q95 | 05_spatial |

以下四项各自从 04 的 data/processed/03.visium_hd_annotated.rds 开始，可任意选用。

| 方法 | 输入与输出 | 固定结果目录 |
| --- | --- | --- |
| [06 RCTD](standard_Seurat/06_RCTD.R) | 准备 data/reference/scrna_reference.rds，默认取 RNA counts 和 cell_type。使用 spacexr 的 doublet 模式，输出首选标签、两类权重、图和对象 | 06_rctd |
| [07 BANKSY](standard_Seurat/07_BANKSY.R) | 默认 λ 为 0.8，k 为 50。按样本计算组织域，输出空间图、域计数与 RDS | 07_banksy_domains |
| [08 Moran’s I](standard_Seurat/08_spatial_statistics.R) | 每张切片单独计算最多 2,000 个高变基因的空间自相关，输出排名、前 12 个基因和表达图。大切片请提前评估内存 | 08_spatial_statistics |
| [09 邻域组成](standard_Seurat/09_neighborhood.R) | 每张切片取 20 个邻居，导出相对切片标签背景的 log2 富集与热图 | 09_neighborhood |

06 使用 [dmcable/spacexr](https://github.com/dmcable/spacexr) 的 Reference、SpatialRNA 和 run.RCTD 接口。07 需另装 [Banksy](https://bioconductor.org/packages/Banksy/) 和 [SeuratWrappers](https://github.com/satijalab/seurat-wrappers)。这两个步骤独立于主流程。

## Python · Scanpy

~~~sh
conda env create -f envs/Scanpy.yaml
conda activate python-visium-hd
python standard_Scanpy/01_load.py
python standard_Scanpy/02_QC.py
~~~

参数见 [Scanpy.yaml](config/Scanpy.yaml)。方形 bin 按条形码对齐表达矩阵和坐标。分析 Space Ranger v4 分割结果时将 input_mode 改为 segmented，填入本次 spatialdata_io 读取产生的 table_key、shape_key 和每坐标单位的微米数 microns_per_unit。两种单元需分开分析。图像位置保存在 spatial，距离统计使用 spatial_um。

| 步骤 | 内容 | 固定结果目录或中间对象 |
| --- | --- | --- |
| [01 读取](standard_Scanpy/01_load.py) | 读取和合并共有基因，保留原条形码和切片信息 | 00_adata_raw.h5ad |
| [02 QC](standard_Scanpy/02_QC.py) | 全体和逐片小提琴图、散点、分布、密度、候选阈值保留率。核对 config/qc_thresholds_Scanpy.tsv | 01_Data_QC |
| [03 过滤](standard_Scanpy/03_filter.py) | 按阈值过滤并重画 QC，输出前后数量和保留对象 | 02_Bin_filter |
| 04 [CPU](standard_Scanpy/04_cluster_cpu.py) 或 [GPU](standard_Scanpy/04_cluster_gpu.py) | 标准化、HVG、PCA 自动拐点、可选 Harmony、UMAP 和四档 Leiden | 03_Dimension_reduction_cluster |
| [05 聚类与 marker](standard_Scanpy/05_cluster_markers.py) | 总体和分组 UMAP、逐片空间图、计数、比例、Wilcoxon 正向 marker 和 DotPlot | 04_Marker_gene_analysis |
| [06 人工注释](standard_Scanpy/06_annotation.py) | 默认填写 config/cluster_annotation_Scanpy_res_0.7.tsv 的 celltype。输出注释图、比例表和 spatial_genes 表达图 | 05_Bin_annotation |
| [07 空间统计](standard_Scanpy/07_spatial_statistics.py) | 每片 kNN 中心性，可在 moran_genes 填待查基因做 Moran’s I | 06_Spatial_statistics |
| [08 细胞邻域](standard_Scanpy/08_cell_neighborhood.py) | k 为 10，分别聚为 10 和 15 类。输出组成、富集热图、空间图、箱线图、组内合并比例流图和对象 | 07_Cell_neighborhood |
| [09 邻近度](standard_Scanpy/09_proximity.py) | 50 µm 内标签比例、0 至 200 µm 的 50 µm 环带计数中位数，保留零计数 | 08_Proximity_analysis |
| [10 最近邻](standard_Scanpy/10_nearest_neighbor.py) | 每个单元到每类目标的最近距离、逐样本中位数与组间比较 | 09_Nearest_neighbor |

04 只运行一种。GPU 另用 [GPU.yaml](envs/GPU.yaml) 安装 visium-hd-gpu，执行 python standard_Scanpy/04_cluster_gpu.py --device 0，再切回普通环境。05 和 06 共用 resolution_key，切换后重跑 05 并复核标签。07 至 10 都独立读取 data/processed/04_adata_annotated.h5ad。可选 [H&E 工具](standard_Scanpy/spatial_plot_helpers.py) 保留轮廓、孔洞、仿射配准、等面积取景、裁剪、比例尺、共用色阶和带标签及无标签导出。

08 比较样本比例用 Welch t 检验，09 和 10 用 Mann–Whitney U 检验，均仅处理两组并报告原始 p 值。这里假定每张切片来自独立样本。同一供体多张切片时应先按供体汇总或按研究设计建模。bin 的标签是主要表达特征，混合区域须结合组织图和参考细胞复核。

两条路线都复用 results 下的同名目录，图成对保存为 PNG 和 PDF，旧参数独有的文件不会自动清空。每次操作追加到 [logs/README.md](logs/README.md)。原版与改动见[代码来源](SOURCES.md)。
