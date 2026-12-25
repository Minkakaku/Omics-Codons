# Omics Codons

按组学和分析方法整理的公共代码库。选择对应目录，先读其中的 README，再按编号运行。每个项目只需复制要使用的组学目录。

| 我想做什么 | 从哪里开始 |
| --- | --- |
| 从 10x 矩阵做常规分析，使用 R | [Seurat 标准流程](scRNA/00-workflow/standard_Seurat/) |
| 细分一类或几类已注释的细胞 | [Seurat 亚群分析](scRNA/00-workflow/subcluster_Seurat/) |
| 用 Python 做常规分析 | [Scanpy 标准流程](scRNA/00-workflow/standard_Scanpy/) |
| 做通讯、富集、轨迹、CNV 或调控网络 | [单细胞下游分析](scRNA/METHODS.md) |
| 从 Xenium 输出做质控、聚类、注释和空间分析 | [Xenium 标准流程](Xenium/README.md) |
| 预览单张 Xenium 视野的计数分布 | [Seurat 空间图](Xenium/00-workflow/preview_Seurat/01_preview.R) |
| 从 Space Ranger 做 Visium HD 分析 | [Seurat 和 Scanpy 两条路线](VisiumHD/README.md) |
| 从 FASTQ 或计数表做差异、富集、WGCNA 或 Mfuzz | [Bulk RNA 测序](bulkRNA/README.md) |
| 做小 RNA 计数、tRNA 匹配和 tRF 分类 | [小 RNA 与 tsRNA](smallRNA/README.md) |
| 做蛋白和修饰位点的定量、差异和功能分析 | [蛋白组与 PTM](proteomics/README.md) |
| 做代谢组、脂质组或靶向 PC1 质控 | [代谢组与脂质组](metabolomics/README.md) |
| 从 ASV 表分析物种组成、α 和 β 多样性 | [微生物组](microbiome/README.md) |
| 做 ATAC、CUT&Tag、ChIP-seq 峰分析与差异比较 | [表观组与 DiffBind](epigenomics/README.md) |
| 从 BAM 做比对质控，整理 SnpEff 变异注释 | [基因组](genomics/README.md) |

## 使用约定

- 分析代码放在项目根目录的 `00-workflow/`，每套方法一个子目录。R 和 Python 分目录。按方法选择入口，可选分析按需执行。每个目录的 README 列出适用输入、参考库、运行命令和已验证范围。
- 在项目根目录运行，参数和样本表放在 `config/`，原始输入、参考库、中间对象和输入汇总统一放在 `00-data/`。图形默认使用 `config/palette.yaml` 中的 Nature/NPG 配色。R 质控小提琴图沿用各流程原有样式。Python 小提琴图使用其中单独的 `violin.colors`，并叠加白底黑框窄箱线。
- 结果目录统一用两位编号、短横线和分析名称，例如 `01-Data_QC/`、`02-Cell_filter/`。名称内部保留下划线。普通名称首词首字母大写，缩写和工具名保留惯用大小写，例如 `01-Expression_QC/`、`10-CellChat/` 和 `35-scVelo/`。Linux 路径区分大小写，上下游需使用完全一致的目录名。按分析点在项目根目录创建，运行到该步时才生成。重跑写回对应方法和比较组的同名文件，不额外创建轮次目录。切换参数后留意之前生成但本次未更新的文件。
- 结果文件用下划线分词，普通名称首词首字母大写，其余普通词小写。保留工具、缩写、基因和项目标识的原有大小写。已有图表编号保留，例如 `Figure_2a_DEPs_volcano_EXP-vs-CON.pdf`。同一张图的 PNG 和 PDF 同名，扩展名小写。成套图表共用名称，例如 `DotPlot_Top3_markers.png`、`DotPlot_Top3_markers_data.tsv`。原始输入、配置、中间对象和外部工具固定产物沿用原名。升级已有项目时同步核对上下游文件路径，Linux 区分大小写。
- 同一统计口径默认只写总表。按样本或按群拆表的开关见各流程说明。升级已有项目时，先核对外部脚本读取的表名和列名。重跑不会清理已停用的旧表。
- `logs/README.md` 是项目的操作总记录。项目数据、个性化修改和结果留在本地。

### 单细胞项目示例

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
│   └── ...
├── 01-Data_QC/
├── 02-Cell_filter/
├── ...
├── config/
├── docs/reports/
├── envs/
├── logs/README.md
└── README.md
```

在项目根目录执行 `Rscript 00-workflow/standard_Seurat/01_QC.R`。单细胞的 `00-data/summary/` 保存输入汇总，`01-Data_QC/` 保存过滤前的质控图。数据与编号结果目录由 Git 忽略。已有项目继续使用原来记录的版本，更新公共库不会搬动历史输出。若把新版脚本引入旧项目，需同时核对上游输出、下游输入和自定义参数中的目录名。脚本文件名及 `00-data/processed/` 下的中间对象路径保持原样。

## 获取公共库

安装 Git 后，首次克隆运行以下命令。

```sh
git clone https://github.com/Minkakaku/Omics-Codons.git
```

以后在公共库目录运行 `git pull --ff-only`。Windows 也可以下载 [sync-windows.ps1](sync-windows.ps1)，在下载目录打开 PowerShell，执行 `powershell.exe -NoProfile -File .\sync-windows.ps1`。默认同步到 `D:\Omics-Codons`，可用 `-Destination` 指定其他目录。脚本只从 GitHub 下载，遇到本地改动会停止。

## 开始一个独立项目

从公共库的上级目录运行以下命令。把 `my_project` 换成新的本地目录名。示例使用 Bash 或 Git Bash。将 `HEAD:scRNA` 中的 scRNA 换成对应组学的目录名，例如 `HEAD:VisiumHD`。

```sh
mkdir my_project && git -C Omics-Codons archive HEAD:scRNA | tar -x -C my_project
mkdir -p my_project/00-data/{raw,reference,processed,summary} my_project/docs/reports
git -C my_project init
git -C Omics-Codons rev-parse HEAD
```

把最后一行输出的提交号记入新项目的操作总记录 `logs/README.md`。在项目内编辑配置并运行脚本，按需要做本地 Git 提交。项目没有远程仓库，公共库同步不会改动项目。只将通用方法维护在 GitHub，样本表、项目代码、结果和操作记录保留在本地。
