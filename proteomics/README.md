# 蛋白组与翻译后修饰

从[原始归档](https://github.com/Minkakaku/R-Python-bioinformatics-code-archive/tree/af5645ef729b81b6327ec4a695d8ccae2a167a12/%E8%9B%8B%E7%99%BD%E7%BB%84%E5%AD%A6)的蛋白组和 PTM 脚本整理。11 来自 [修饰分析归档](https://github.com/Minkakaku/bio-coding/tree/73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39/epitranscriptomics)，按实际输入归入蛋白序列分析。保留定量、差异、功能图和可选网络。

从项目根目录运行 [00-workflow/](00-workflow/) 中的脚本。先按文件表头填写 [config](config/) 里的空表，保留列名和大小写。

~~~bash
conda env create -f envs/proteomics.yaml
conda activate r-proteomics
~~~

## 选择入口

在 [protein.yaml](config/protein.yaml) 选择 `level` 和 `search_soft`。在 `config/samples.tsv` 用 `ID` 对应原始量化列名，`Sample` 是输出样本名，`Group` 是分组。在 `config/contrasts.tsv` 每行填写 `Case` 和 `Control`。组间变化以 Case 相对 Control 计算。

| 起点 | 准备内容 |
| --- | --- |
| `protein` | 默认 MaxQuant 放置 `00-data/raw/proteinGroups.txt`、`evidence.txt`、`summary.txt`。可选 Proteome Discoverer 或 DIA-NN，修改配置中的文件路径 |
| `PTM` | MaxQuant 用 `00-data/raw/sites.txt`，筛选定位概率 > 0.75。可选 DIA-NN。`modified_type` 对应修饰名，`normalized_file` 可指定配套蛋白归一化表 |
| 已有定量表 | 将 `matrix` 设为归一化后 log2 表的路径，从 02 开始。TSV 必须有 `Protein accession`、`Gene name`、`Protein description` 及各 `Sample` 列。PTM 还要 `Position`、`Amino acid`。significance_B 还要正值 `Intensity` |

把参考数据放在 `00-data/reference/`。`product.tsv` 需要上述三个蛋白注释列。蛋白质控用 `AA_percentage.tsv` 的 `Var1` 和 `Freq`。根据 DIA-NN 分支准备 `sequence.fasta`、`annotation.tsv`、`modifications.tsv`，后者提供 `Name` 和 `Accession`。

~~~bash
Rscript 00-workflow/standard_R/01_protein.R    # PTM 项目改为 Rscript 00-workflow/standard_R/01_PTM.R
Rscript 00-workflow/standard_R/02_differential.R
Rscript 00-workflow/standard_R/03_annotation.R 1
Rscript 00-workflow/standard_R/04_classification.R 1
Rscript 00-workflow/standard_R/05_enrichment.R 1
Rscript 00-workflow/standard_R/06_enrichment_cluster.R
~~~

01 保存鉴定、定量与质控，02 生成差异表、火山图和热图。默认 limma、BH 校正后 P < 0.01、倍数 > 1.5 或 < 1/1.5。配对分析设置 `paired: true` 并在样本表加 `Pair` 列，每对在两组各有一个样本。`significance_B` 是另一个非配对选项。

03–05 的参数是比较表数据行号，从 1 开始。多组时逐行运行，再用 06 汇总。功能分析需按 `Protein accession` 关联下列参考表。

- `GO_annotation.tsv` 包含 `Terms`、`GO levels`、`ID`、`Category`。
- `KEGG_annotation.tsv` 包含 `Terms`、`Pathway level 1`、`Pathway level 2`、`Pathway ID`、`KEGG ID`。
- `Pfam_annotation.tsv` 和 `NOG_annotation.tsv` 提供 `Terms`。

## 可选步骤

| 命令 | 条件 |
| --- | --- |
| `Rscript 00-workflow/standard_R/07_STRING.R 1` | 会将蛋白标识符提交给 STRING，默认关闭。获准提交后才设置 `allow_string: true`。需要 visNetwork、igraph、Pandoc 及带有 `Entry` 和 `Cross-reference (STRING)` 的 `annotation.tsv` |
| `Rscript 00-workflow/standard_R/08_KEGG_maps.R 1` | 在 `00-data/reference/kegg.dir/` 准备与通路 ID 对应的 XML、PNG 和 HTML |
| `Rscript 00-workflow/standard_R/09_PTM_motif.R` | PTM 序列基序，另需 rmotifx、ggseqlogo 和蛋白 FASTA |
| `Rscript 00-workflow/standard_R/10_multi_database.R 1` | 扩展功能富集，补充 Reactome、InterPro、Wikipathways 的 `<库名>_annotation.tsv` |
| `Rscript 00-workflow/standard_R/11_PTM_heatmap.R` | PTM 赖氨酸位点热图，`00-data/raw/motif.txt` 每行一条中心为 K 的 13 肽，背景用 `sequence.fasta`。图中显著性使用 Fisher 原始 P 值 |

每个编号目录下按 `level` 分开保存，定量表在 `01-Quantification/protein/` 或 `01-Quantification/PTM/`，差异结果在 `02-Differential/protein/` 或 `02-Differential/PTM/`。沿用旧命名的 `.xls` 表实际为制表符文本。用模拟 MaxQuant 输入跑通两条分支的 01–06、08、10 和 PTM 的 11。已修正分类图重复使用同一图对象的问题。未运行在线 STRING、09 和其他搜索软件的真实导出文件。

图形默认采用 [Nature/NPG](config/palette.yaml)。把版本、参数和执行结果记入 [操作总记录](logs/README.md)。重跑会覆盖同路径文件。若改变比较组或关闭某项输出，旧文件可能仍在，请按本次记录取用。

## R 小提琴图

[配色文件](config/palette.yaml) 中的 `violin.colors` 专用于小提琴的填充和轮廓。白底黑框箱线展示中位数与四分位数。单值或恒定类别只画箱线，默认不添加显著性标注。

如有独立统计结果，可将 `violin` 下的 `letters: {}` 替换为 `letters: {"protein_density": {"类别名": "a"}}`。图名可用 `protein_density`、`protein_CV`、`PTM_density`、`PTM_CV`、`TMT_intensity`、`experiment_intensity`。请按实际图名和横轴类别填写，多个指标或阶段分别对应各自的结果。字母与该类别同色，仅用于显示，不执行检验。

蛋白组和 PTM 的离散程度图沿用原文件名中的 `CV`。脚本实际计算标准差，纵轴标为 SD。
