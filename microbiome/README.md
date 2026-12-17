# 微生物组 ASV 分析

新增 01–03 作为从 ASV 计数表开始的标准流程。04–20 来自[原始归档](https://github.com/Minkakaku/R-Python-bioinformatics-code-archive/tree/af5645ef729b81b6327ec4a695d8ccae2a167a12/%E5%BE%AE%E7%94%9F%E7%89%A9%E7%BB%84)，已将依赖 Snakemake 的输入和输出改为配置文件或命令行参数。

从项目根目录运行 [00-workflow/](00-workflow/) 中的脚本。先按文件表头填写 [config](config/) 里的空表，保留列名和大小写。

~~~bash
conda env create -f envs/microbiome.yaml
conda activate r-microbiome
~~~

## 标准流程

- [samples.tsv](config/samples.tsv) 使用 `SampleID` 和 `Group`。建议样本名保持唯一，分组名中避免使用 `-vs-`。
- `00-data/raw/asv_counts.tsv` 的首列为唯一 `feature_id`，其他列为各样本的非负整数计数。需要先完成去噪和去嵌合体。
- 可选的 `00-data/raw/taxonomy.tsv` 首列为相同的 `feature_id`，另有 `Genus` 和建议提供的 `Taxonomy`（分号分隔）。缺失属合并到 Unassigned。
- 路径、置换次数、随机种子和比较组统一写在 [analysis.yaml](config/analysis.yaml)。

~~~bash
Rscript 00-workflow/standard_R/01_ASV.R
Rscript 00-workflow/standard_R/02_alpha.R
Rscript 00-workflow/standard_R/03_beta.R
~~~

| 步骤 | 输出 |
| --- | --- |
| 01 | `01-ASV/` 的样本读数、检出数，以及提供分类表后生成的属水平相对丰度和组成图 |
| 02 | `02-Alpha/Indices.tsv` 的观测物种数、Shannon、Simpson、Chao1、ACE、Good’s coverage 和对应图表。另有稀释曲线。数据不足时部分估计值可能为 NA |
| 03 | `03-Beta/` 的 Hellinger PCA、相对丰度 Bray-Curtis 和二元 Jaccard 距离、UPGMA 树、热图、PCoA 和满足样本要求时的 NMDS、ANOSIM。至少 3 个样本，NMDS 至少 5 个样本 |

## 按需选图

[optional_R](00-workflow/optional_R/) 中的脚本可独立运行。常见例子如下。

~~~bash
Rscript 00-workflow/optional_R/08_tax_stackplot.R --input 01-ASV/Genus_relative.tsv --level Genus
Rscript 00-workflow/optional_R/09_tax_heatmap.R --input 01-ASV/Genus_relative.tsv --level Genus
Rscript 00-workflow/optional_R/12_beta_anosim.R --input 03-Beta/Bray.tsv --contrast EXP-vs-CON
Rscript 00-workflow/optional_R/14_beta_pca.R --input 03-Beta/Bray.tsv --type PCoA
Rscript 00-workflow/optional_R/15_beta_upgma.R --input 03-Beta/Bray.nwk --abundance 01-ASV/Genus_relative.tsv --level Genus
Rscript 00-workflow/optional_R/16_diff_abundance_test.R --input 01-ASV/Genus_relative.tsv --level Genus
~~~

- 04 用配置指定的 fastp JSON。05–07 传入 `--input 00-data/raw/asv_counts.tsv`，05 另传 `--length` 指定无表头的 ASV ID 与长度两列表，07 另需 R 包 venn。
- 10–11 用配置中的稀释和检验参数。Faith PD 需另备带 `faith_pd` 的多样性表。13 用 `--input` 指定距离矩阵。15 需 ggtree、treeio 和 aplot。
- 16 的差异丰度表对同一批检验做 BH 校正，图沿用原始 P 值排序。17 是关联网络，18 汇总已有的 FUNGuild 输出。
- 19–20 另需 PICRUSt2 功能丰度表、ggpicrust2、ggprism 和 patchwork。用 `--help` 查看输入参数。当前流程没有从原始序列推断功能。

使用 14 个模拟样本运行 01–18。对照独立计算核对了两套距离、ANOSIM 的 R 值及差异丰度的校正 P 值。19–20 仅检查了语法和参数入口。

图形默认采用 [Nature/NPG](config/palette.yaml)。把版本、参数和执行结果记入 [操作总记录](logs/README.md)。重跑会覆盖同路径文件。若改变比较组或关闭某项输出，旧文件可能仍在，请按本次记录取用。
