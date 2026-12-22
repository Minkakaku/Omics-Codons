# 代谢组与脂质组

标准流程来自[原始归档](https://github.com/Minkakaku/R-Python-bioinformatics-code-archive/tree/af5645ef729b81b6327ec4a695d8ccae2a167a12/%E9%9D%9E%E9%9D%B6%E5%90%91%E4%BB%A3%E8%B0%A2%E7%BB%84%E5%AD%A6)，另外收录 [靶向 PC1 质控](https://github.com/Minkakaku/bio-coding/tree/73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39/metabolomics/metabolism)。输入是已鉴定的峰表。

从项目根目录运行 [00-workflow/](00-workflow/) 中的脚本。先按文件表头填写 [config](config/) 里的空表，保留列名和大小写。

~~~bash
conda env create -f envs/metabolomics.yaml
conda activate r-metabolomics
~~~

## 配置与参考数据

在 [analysis.yaml](config/analysis.yaml) 选择 `Metabolomics` 或 `Lipidomics`。`config/samples.tsv` 的 `ID` 对应强度列名，`Sample` 是输出名，`Group` 为分组。`config/contrasts.tsv` 每行填 `Case` 和 `Control`。若为配对实验，加 `Pair` 列并选 `Paired-T test`。

`00-data/raw/features.tsv` 包含下列字段和对应的样本强度列。可在配置中改为 Excel 路径。内标表 `00-data/raw/internal_standards.tsv` 使用 `Molecule Name` 和同样的强度列。正负离子模式图 `positive.png`、`negative.png` 按需提供。

| 入口 | 峰表注释字段 |
| --- | --- |
| Metabolomics | `name`、`adduct`、`mz`、`rt`、`score`、`source`、`Levels`、`inchikey`、`hmdb_accession`、`hmdb_super_class`、`hmdb_class`、`hmdb_sub_class` |
| Lipidomics | `Molecule Name`、`Molecule List Name`、`Precursor Mz`、`Product Mz`、`Explicit Retention Time` |

将所选分支的参考文件放到 `00-data/reference/`。

- 代谢组用 `KEGG_compound_pathway_annotation.tsv` 的 `HMDB ID`、`Pathway ID`（map 编号）、`Pathway level 1`、`Pathway level 2`、`Terms`、`cpd_id`。`pathways.tsv` 无表头，第一列是物种通路编号。缺少该文件时会用配置的物种代码向 KEGG 查询通路列表。03 的 MSEA 另需在 R 中执行 `install.packages("corto")`。
- 脂质组用 `internal.standard.for.normalization.txt` 的 `Internal Standard` 和 `Lipid_category.txt` 的 `Abbreviation`、`Categories`、`Name`、`中文名`。`LION_data.txt` 提供 `Metabolite name`、`LION name`、`LION ID`、`ChEBI`、`LIPID.MAPS.ID`、`SwissLipids.ID`、`HMDB.ID`、`KEGG.ID`、`PubChem.CID`。另备 `obo.RDS` 和含 `source`、`target`、`reaction_type` 的 `Network.txt`。

## 执行

~~~bash
Rscript 00-workflow/standard_R/01_QC.R
Rscript 00-workflow/standard_R/02_differential.R
Rscript 00-workflow/standard_R/03_enrichment.R
Rscript 00-workflow/standard_R/04_network.R
Rscript 00-workflow/standard_R/05_KEGG_maps.R   # 仅代谢组，需有本地通路底图
~~~

01 做强度质控、归一化、缺失值处理、PCA 和功能分类。02 默认 T 检验结合 OPLS-DA，以 BH 校正 P < 0.05 和 VIP > 1 筛选，可另设 `logfc`。`significance_B` 分支不使用 VIP。03 分别做 KEGG/MSEA 或 LIPID MAPS/LION 富集，04 绘制网络。05 读取 `00-data/reference/kegg.dir/` 中与通路编号对应的 XML、PNG 和 HTML。

每个编号目录下按 `Metabolomics/` 和 `Lipidomics/` 分开保存。01 脚本生成 `01-MS_identified_summary/` 和 `02-Functional_classification/`。后续步骤写入 `03-Differential_abundance/`、`04-Functional_annotation_and_enrichment/`、`05-Pathway_network_analysis/` 和 `06-KEGG_pathway_image/`。文件名为 `.xls` 的文本表按制表符读取。

## 单独检查靶向数据

已有 `00-data/raw/PCA_Score.csv` 时可独立运行 `Rscript 00-workflow/targeted_R/01_PC1_QC.R`。第一列为样本名，包含 `PC1` 列。QC 样本以 QC 开头。图中标出 ±2 和 ±3 个标准差，输出到 `01-PC1_QC/`。

使用 10 个样本、120 个特征的模拟数据验证两条流程和独立 PC1 图。通路着色使用模拟底图。实际项目应核对参考库版本、内标和统计模型适用性。

图形默认采用 [Nature/NPG](config/palette.yaml)。把版本、参数和执行结果记入 [操作总记录](logs/README.md)。重跑会覆盖同路径文件。若改变比较组或关闭某项输出，旧文件可能仍在，请按本次记录取用。

## R 小提琴图

[配色文件](config/palette.yaml) 中的 `violin.colors` 专用于小提琴的填充和轮廓。白底黑框箱线展示中位数与四分位数。单值或恒定类别只画箱线，默认不添加显著性标注。

如有独立统计结果，可将 `violin` 下的 `letters: {}` 替换为 `letters: {"Metabolomics_density": {"类别名": "a"}}`。图名可用 `Metabolomics_density`、`Lipidomics_density`。请按实际图名和横轴类别填写，多个指标或阶段分别对应各自的结果。字母与该类别同色，仅用于显示，不执行检验。
