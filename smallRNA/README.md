# 小 RNA 与 tsRNA 分类

从 [原 seqpac 脚本](https://github.com/Minkakaku/bio-coding/tree/73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39/transcriptomics/small_rna/seqac%E5%8C%85tsRNA%E5%88%86%E7%B1%BB%E5%88%86%E6%9E%90) 整理。按完整样本名匹配计数和分组，保留取并集的计数方法及注释表，按每组比较保存三联图。

从项目根目录运行 [00-workflow/](00-workflow/) 中的脚本。先按文件表头填写 [config](config/) 里的空表，保留列名和大小写。

~~~bash
conda env create -f envs/smallRNA.yaml
conda activate r-smallrna
~~~

Bioconda 环境准备好后，通过 Bioconductor 安装 seqpac。验证环境为 R 4.5 和 Bioconductor 3.22。

~~~bash
Rscript -e 'BiocManager::install("seqpac", ask=FALSE, update=FALSE)'
~~~

## 输入

在 [samples.tsv](config/samples.tsv) 填写 `Sample_ID`、`Group` 和 `fastq`，每个样本一行。`config/contrasts.tsv` 里每行是一次作图比较，先写 `Case` 再写 `Control`。在 [tsRNA.yaml](config/tsRNA.yaml) 选择一种计数方式。

| `input` | 输入与处理 |
| --- | --- |
| `matrix` | `00-data/raw/counts.tsv` 第一列是唯一序列，其余列是与样本名匹配的非负整数计数。此时样本表的 fastq 可留空 |
| `union` | 每个样本提供已去接头的单端 FASTQ，ShortRead 按序列取并集，未检出填 0 |
| `seqpac` | 每个样本提供原始单端 .fastq 或 .fastq.gz。按实际建库方式设置 `parse`，默认 `default_neb`。不同样本的文件基本名必须唯一。seqpac 默认仅保留至少两个独立样本检出的序列，与 union 对低频序列的处理不同 |

将同一版本、标识符相互匹配的 tRNA 序列和二级结构放在 `00-data/reference/tRNA.fa` 与 `00-data/reference/tRNA.ss`。配置中可调比对错配数、末端范围、环宽和显示数量。

~~~bash
Rscript 00-workflow/tsRNA_R/01_counts.R
Rscript 00-workflow/tsRNA_R/02_PAC.R
Rscript 00-workflow/tsRNA_R/03_tRNA_class.R
Rscript 00-workflow/tsRNA_R/04_annotation_plots.R
~~~

01 写出 `01_counts/` 中的计数表、样本质控和读数图。02 建立 PAC 对象并做 CPM 归一化。03 匹配 tRNA 并分类。中间对象位于 `00-data/processed/`，其中 03 可直接用于重复作图。

04 在 `04_annotation/` 保存完整注释、带注释的逐序列 tRF 原始计数矩阵和类型汇总。需要单独的纯计数矩阵时设 `export_counts_only <- TRUE`。每个比较各有一张表达量、log2FC 与类别占比的三联图。log2FC 按 Case/Control 描述表达变化，未做差异显著性检验。

用 seqpac 示例参考构造了 6 个模拟样本，分别包含 S1 和 S10。本次模拟中每条序列都在至少两个样本出现。矩阵、已去接头 FASTQ 和带 NEB 接头的 FASTQ 三种入口的计数完全一致。188 条序列完成分类，176 条归入 tRF，逐样本原始计数和类别合计均与输入核对。

图形默认采用 [Nature/NPG](config/palette.yaml)。把版本、参数和执行结果记入 [操作总记录](logs/README.md)。重跑会覆盖同路径文件。若改变比较组或关闭某项输出，旧文件可能仍在，请按本次记录取用。
