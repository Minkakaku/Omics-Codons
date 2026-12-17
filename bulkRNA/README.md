# Bulk RNA 测序

已有计数表时从 R 的 01 开始。若从本地 FASTQ 开始，先选下方的 Shell 步骤。整理自 [bulk_rnaseq](https://github.com/Minkakaku/bio-coding/tree/73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39/transcriptomics/bulk_rnaseq) 和 [bulk](https://github.com/Minkakaku/bio-coding/tree/73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39/bulk)，增加按比较组独立筛选、样本质控和图形输出。原服务器的数据下载和报告模板未纳入本流程。

从项目根目录运行 [00-workflow/](00-workflow/) 中的脚本。先按文件表头填写 [config](config/) 里的空表，保留列名和大小写。

~~~bash
conda env create -f envs/bulkRNA.yaml
conda activate r-bulkrna
~~~

## 可选的本地 FASTQ 处理

在 Linux 或 WSL 上安装 [上游环境](envs/upstream.yaml)。在 [reads.tsv](config/reads.tsv) 填写 `sample_id`、`layout`（SE 或 PE）、`read1` 和 `read2`。SE 的 read2 留空，PE 填两个 FASTQ 路径。样本名唯一且与下游表一致。`THREADS` 默认 4。`STRAND` 默认为 0（非链特异），1 表示正向、2 表示反向。按建库方案选择。

~~~bash
conda env create -f envs/upstream.yaml
conda activate bulk-upstream
bash 00-workflow/upstream_shell/01_fastp.sh
# 下面三条路线选一条
bash 00-workflow/upstream_shell/02_align_counts.sh star 00-data/reference/STAR 00-data/reference/genes.gtf
bash 00-workflow/upstream_shell/02_align_counts.sh hisat2 00-data/reference/hisat2/genome 00-data/reference/genes.gtf
bash 00-workflow/upstream_shell/02_align_counts.sh rsem 00-data/reference/rsem/genome
conda activate r-bulkrna
~~~

fastp 在 `00-Upstream/01-fastp/` 写入 HTML 和 JSON。STAR 或 HISAT2 路线调用 featureCounts 统计 exon，按 gene_id 汇总，PE 按片段计数。RSEM 路线使用 `rsem-prepare-reference --star` 构建的参考前缀及配套的 STAR 比对。旧脚本直接向 RSEM 传入按基因组坐标排序的 BAM，这里改为由 RSEM 处理 FASTQ。

将 [counts.yaml](config/counts.yaml) 的 `input_dir` 指向 `00-Upstream/02-Counts/<路线名>/`，路线名用小写。前两条设置 `input_type: featurecounts`，第三条设置 `input_type: rsem`。已用 4 个模拟样本同时验证单端和双端，STAR、HISAT2 结合 featureCounts 以及单独的 RSEM 路线均已接入下游 01。该模拟中 18 个基因共 72 项计数与预设值完全一致，实际多重比对的估计计数可能不同。

## 从计数到差异图

1. `config/samples.tsv` 每行填写 `sample_id` 和 `group`。`config/contrasts.tsv` 填写 `case`、`control`，例如 EXP 和 CON。每组至少两个独立重复。正的 log2FC 表示 case 较高。
2. 在 [counts.yaml](config/counts.yaml) 选择一种输入。默认 `matrix` 读取 `00-data/raw/counts.tsv`，第一列是唯一的 `gene_id`，后续列名与样本 ID 对应。`rsem` 或 `featurecounts` 从 `00-data/raw/counts/` 分别读取每样本一份的 `S01.genes.results` 或 `S01_featureCounts.txt`。RSEM 默认取 expected_count，featureCounts 默认取计数列，可在配置中指定列名。
3. 选择 `deseq2`、`edger` 或 `limma`。DESeq2 使用整数计数。若有小数的估计计数，请先核对定量方法及适用的统计模型。

~~~bash
Rscript 00-workflow/standard_R/01_counts_QC.R
Rscript 00-workflow/standard_R/02_differential.R
Rscript 00-workflow/standard_R/03_plots.R
~~~

| 步骤 | 主要结果 |
| --- | --- |
| 01 | `01-Expression_QC/` 内有原始和过滤后计数、log2(CPM+1)、PCA 和相关性。`Sample_QC.tsv` 合并样本信息、文库大小和检出基因数 |
| 02 | `02-Differential/<方法>/<case>_vs_<control>/` 中有全表、差异基因和统计摘要。默认至少两个样本计数 ≥ 1，校正 P ≤ 0.05 且绝对 log2FC ≥ 1 |
| 03 | `03-Plots/` 下按同一方法和比较分目录，输出火山图、MA 图和基因热图 |

## 手动选用的下游分析

以下以人类 SYMBOL 为例。04 默认使用小鼠库。去掉 `--go-only` 会启用联网 KEGG 富集。多组比较请用 `--outdir` 分开指定 04 的输出目录。

~~~bash
Rscript 00-workflow/standard_R/04_GO_KEGG.R --diff 02-Differential/deseq2/EXP_vs_CON/All_results.tsv --orgdb org.Hs.eg.db --organism hsa --keytype SYMBOL --go-only
Rscript 00-workflow/standard_R/05_WGCNA.R --expression 01-Expression_QC/Log2CPM_filtered.tsv
Rscript 00-workflow/standard_R/06_Mfuzz.R --expression 01-Expression_QC/Log2CPM_filtered.tsv --sample-sheet config/samples.tsv
~~~

05 用于样本量充足的共表达网络，输出基因模块和模块特征向量。06 需要样本表另加 `time` 列，按该列排序进行软聚类。请提前确定时间点和生物学重复的处理方式。

~~~bash
Rscript 00-workflow/optional_R/07_CIBERSORT.R --sig-matrix 00-data/reference/signature.tsv --mixture-file 00-data/raw/expression.tsv --perm 100 --qn false
Rscript 00-workflow/optional_R/08_drug_FGSEA.R --manifest config/drugs.tsv --gmt-file 00-data/reference/modules.gmt --nperm 10000
Rscript 00-workflow/optional_R/09_IOBR.R
~~~

- 07 需自备签名矩阵和混合样本表达矩阵，首列为基因名。沿用旧脚本的自动反变换条件，混合表达矩阵最大值小于 50 时会计算 2 的对应次方，运行前请核对表达尺度。
- 08 的清单含 `drug_name` 和 `dep_file`，文件按清单所在目录定位。每份排序表提供 `gene` 和 `stat`。联合 NES 仅用于候选排序，不能单独证明协同效应。
- 09 需单独安装 IOBR，并编辑 [IOBR.yaml](config/IOBR.yaml)。
- [TCGA_R](00-workflow/TCGA_R/) 是独立流程。先核对 [队列和基因集](config/TCGA/)，再执行 `00_install_packages.R`、`01_download.R` 和 `02_PANoRG.R`。需要联网和本地存储，结果写入 `10-TCGA/`。

用 3 组共 12 个模拟样本验证了 01–03，三种方法均检出预设的 20 个上调和 20 个下调基因。另用测试数据检查了 GO、WGCNA、Mfuzz、CIBERSORT 和药物 FGSEA。未下载实际 TCGA 队列，也未验证在线 KEGG 或 IOBR。

图形默认采用 [Nature/NPG](config/palette.yaml)。把版本、参数和执行结果记入 [操作总记录](logs/README.md)。重跑会覆盖同路径文件。若改变比较组或关闭某项输出，旧文件可能仍在，请按本次记录取用。
