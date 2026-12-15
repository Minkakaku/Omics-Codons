---
name: omics-project
description: 在 Omics-Codons 公共库或独立的组学项目中使用。适用于新建、接手或整理生信项目，选择 R、Python 或 Shell 编号流程，做质控、聚类、注释、统计、补图和重跑，维护 Nature/NPG 配色、固定结果目录和项目总记录。涵盖单细胞、Xenium、Visium HD、转录组、蛋白组、代谢组、微生物组、表观组和基因组。
---

# 组学项目规范

先识别当前目录是公共库还是具体项目。新项目使用 [Minkakaku/Omics-Codons](https://github.com/Minkakaku/Omics-Codons) 的一个组学目录。已有项目先读根目录 `README.md`、`logs/README.md`、相关配置和实际脚本，沿用已选路线和固定编号。只询问无法从项目中确定且会影响本次工作的必要信息。

## 选流程

以所选组学的 README 和当前版本的文件名为准。下表中的路径相对于该组学目录，导出后即相对于项目根目录。

| 需求 | 公共库目录 | 入口 |
| --- | --- | --- |
| 单细胞转录组 | `scRNA` | 常规分析优先 `00-workflow/standard_Seurat/`，也可选 `00-workflow/standard_Scanpy/`。亚群用 `00-workflow/subcluster_Seurat/`。通讯、富集、轨迹、CNV 和 SCENIC 见 `METHODS.md` |
| Xenium | `Xenium` | `00-workflow/standard_Python/`，单视野快速预览用 `00-workflow/preview_Seurat/` |
| Visium HD | `VisiumHD` | 方形 bin 可选 `00-workflow/standard_Seurat/` 或 `00-workflow/standard_Scanpy/`，分割单元用 Scanpy。空间 CellChat 和 KEGG 见 `00-workflow/optional_Seurat/` |
| Bulk RNA | `bulkRNA` | 已有计数表用 `00-workflow/standard_R/`，原始读段先看 `00-workflow/upstream_shell/`。按需选 `00-workflow/optional_R/` 或 `00-workflow/TCGA_R/` |
| 小 RNA 和 tsRNA | `smallRNA` | `00-workflow/tsRNA_R/` |
| 蛋白组和 PTM | `proteomics` | `00-workflow/standard_R/`，按定量层级选一个 01 入口 |
| 代谢组和脂质组 | `metabolomics` | `00-workflow/standard_R/`，靶向质控用 `00-workflow/targeted_R/` |
| 微生物组 | `microbiome` | ASV 表用 `00-workflow/standard_R/`，按需补充 `00-workflow/optional_R/` |
| ATAC、CUT&Tag、ChIP-seq | `epigenomics` | `00-workflow/peaks_shell/`，已有峰和 BAM 可直接选 `00-workflow/DiffBind_R/` |
| 基因组 | `genomics` | 比对质控、变异表用 `00-workflow/standard_Python/`，SnpEff 作图用 `00-workflow/standard_R/` |

只运行本次需要的步骤。CPU 与 GPU、不同归一化方案、不同聚类及备选方法按任务选择。保留 QC 阈值、分辨率、marker 复核和人工注释等需要判断的节点。不要把模板或模拟测试写成真实分析结果。

## 新建独立项目

1. 优先采用用户指定的目录。Windows 默认公共库为 `D:\Omics-Codons`，项目为 `D:\Projects\<项目名>`。服务器按 `<组学工作根目录>/<组学目录>/<项目名>/` 放置，如 `<组学工作根目录>/scRNA/<项目名>/`。工作根目录优先沿用已确认的个人设置或服务器的 `OMICS_PROJECT_ROOT`，组学目录下直接放项目名。先确认挂载情况，避免把 Windows 路径当成 Linux 文件名。
2. 首次获取公共库用 `git clone https://github.com/Minkakaku/Omics-Codons.git`。新建项目前核对来源、分支和本地改动。干净的公共库可在 main 上用 `git pull --ff-only` 更新。离线或有本地改动时可用已确认的提交，说明实际版本，保留未提交修改。已有项目按其记录的版本继续，公共库升级单独评估。
3. 在公共库根目录用 [建项目脚本](scripts/new_project.py)。第一个参数为表中大小写一致的组学目录，第二个参数为新项目的完整目标路径。下例使用 PowerShell。

   ```powershell
   python .agents/skills/omics-project/scripts/new_project.py scRNA 'D:\Projects\study_a'
   ```

   脚本使用本地 Git 的 HEAD，导出整个组学模板和本 skill，创建独立的本地 Git 仓库并登记来源提交。确认 `00-workflow/` 包含所选组学的脚本，`00-data/` 下有 `raw/`、`reference/`、`processed/` 和 `summary/`。若使用单独安装的 skill，把脚本路径改为其实际位置，并用 `--library` 指向公共库。目标已存在时先检查现有项目，按需补齐，保留样本表、注释、配色和日志。
4. 也可照公共库 README 手工导出指定版本的组学目录。核对 `00-workflow/`、`config/palette.yaml`、`config/samples.tsv`、`logs/README.md` 和忽略规则。项目只在本地 Git 管理代码、环境说明、配置、人工决策和总记录。忽略数据、结果、原始日志和密钥。项目不配置远端，不推送到 GitHub。只将去除项目特定信息的通用方法维护在公共库。

## 写代码和运行

- 一个项目用一份样本表和分组定义。按表头填写，保留原始样本名、条形码和视野标识。R、Python、Shell 入口分目录，环境按 `envs/` 准备。同一项目可选不同语言处理不同步骤。
- 在项目根目录运行，内部路径使用相对路径。原始输入、参考库、中间对象和输入汇总分别放在 `00-data/raw/`、`00-data/reference/`、`00-data/processed/` 和 `00-data/summary/`。原始输入只读。跨语言转换时核对样本及细胞 ID、特征顺序、计数或标准化层和注释来源。空间分析另查切片、坐标单位和缩放比例。
- 所有分析脚本集中在项目根目录的 `00-workflow/`，每套常用方法一个文件夹，按执行顺序写能直接阅读和运行的编号脚本。参数靠前，关键分析与作图放在对应步骤。少量共用设置可留在 `00_setup.R` 或 `settings.py`。避免多层 `src/`、只转调函数的入口和重复的调度层。已有项目保留其可用结构。
- 单细胞全局、亚群和空间分析启用 Harmony 时，默认整合当前 PCA 对象实际算出的全部 PC。从已保存的 PCA 继续时也按对象的实际列数取值。Seurat 使用 PCA 嵌入的全部列，Scanpy 使用完整的 `X_pca`。建图和 UMAP 的选维由 `dims`、`n_pcs` 或拐点单独决定，保留原有维度编号。
- 改动已运行的脚本前用本地 Git 保留可恢复版本。补图优先复用原对象和坐标。重做聚类后重新核对 marker 和标签，禁止跨语言、跨分辨率照搬群号。迁移旧代码逐项核对分析、图、支撑表和可选分支，说明删改及验证范围。
- 只做关系到结论的检查，例如样本对应、关键输入、QC、对象交接和结果是否齐全。复用现有日志，避免新增审计框架、逐函数追踪、重复检查脚本或层层防御性封装。

## 配色与出图

所有新项目自动采用 `config/palette.yaml` 的 Nature/NPG，只有用户明确指定时才更换。已有项目保留已确认的名称映射。所有语言均按名称读取，补图、筛选和排序后保持同色。

- 分类色依次为 `#E64B35`、`#4DBBD5`、`#00A087`、`#3C5488`、`#F39B7F`、`#8491B4`、`#91D1C2`、`#DC0000`、`#7E6148`、`#B09C85`。超过 10 类才在原色后追加衍生色。
- CON 固定 `#E64B35`，EXP 固定 `#4DBBD5`。其他组别和细胞类型确定后写入同一文件的 `groups` 和 `cell_types`。
- 连续色用 `#FFF5F0 → #F39B7F → #E64B35 → #7A0019`。零中心发散色用 `#3C5488 → #FFFFFF → #E64B35`，零值为白色。缺失值用 `#C8C8C8`。
- UMAP、比例、桑基、热图、轨迹和通讯图显式应用项目色标。DotPlot 保留外框，去掉内部网格和逐格边框。Seurat 沿用 `DotPlot() + RotatedAxis()`。正式图成对保存 PNG 和 PDF，保留作图数据和简明中文结果说明。

## 固定结果与操作记录

- 结果目录直接放在项目根目录，与 `00-workflow/` 同级。新项目和分析脚本均不创建单独的 `data/` 或 `results/`。按需生成图表目录。Git 跟踪 `00-workflow/`、配置、环境和操作总记录，忽略数据和各编号结果目录。
- 编号对应分析点。同一分析点重跑、调参或补图仍写入原结果目录，更新对应文件。仅新增分析点才分配新编号。在编号目录下按样本、比较组、母群或方法区分。蛋白组和代谢组也先按步骤编号，再分类型，例如 `02_differential/PTM/` 和 `03-Differential_abundance/Lipidomics/`。不要按日期或运行轮次堆目录，也不要清空无关结果。
- 默认精简表格。保留关键分析结果、QC 阈值与保留率、实际注释与移除记录、关键参数、作图数据和下游输入。同一统计口径只写一份总表，计数、分母和比例放在同一张长表。逐样本、逐群拆表和额外全量元数据按需导出。不同样本范围、分母或分析阶段有独立意义时分别保留。
- 比较覆盖全体且统计口径相同时复用全体表，保留比较图。检验未执行或全部 p 值缺失时跳过检验表，注明本次跳过，保留有效的非显著结果。升级前核对下游文件名和列名，保留历史文件，在总记录注明本次有效输出。
- For new scRNA projects, use the English folder names in `config/result_dirs.yaml` for both Seurat and Scanpy. Use `00-data/summary` for input summaries, `01-Data_QC` for pre-filter QC, `02-Cell_filter` for post-filter QC and retention, then `03-Dimension_reduction_cluster`, `04-Marker_gene_analysis` and `05-Cell_type_annotation`.
- Save cell proportions in `06-Cell_proportion`, including Scanpy plots generated during annotation or redrawn separately. Use `07-Gene_visualization` for Scanpy gene plots and `08-Subcluster/<parent_cell_type>/` for Seurat subclusters. Keep the original script numbers. Follow the relevant README for other workflows.
- 根目录 README 用于导航。全项目只在 `logs/README.md` 维护一份操作总记录，按时间追加初始化、检查、代码和环境变动、参数、人工决策、失败、重跑及核对结果。写清时区、脚本或命令、关键输入、版本、状态和输出路径。原始运行日志另存 `logs/`。更正时追加原因，保留历史。
- 交付前核对本次实际产物、对应支撑表、配色和日志。明确哪些步骤已运行、哪些只做了语法或模拟检查、哪些因缺少真实输入或环境尚未验证。
