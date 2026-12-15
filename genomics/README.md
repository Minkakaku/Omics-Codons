# 基因组比对质控与 SnpEff 注释整理

继承 [基因组模板](https://github.com/Minkakaku/bio-coding/tree/73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39/genomics) 的 TSV 和 HTML 报告，补充 BAM 索引统计。02、03 改编自[原始归档](https://github.com/Minkakaku/R-Python-bioinformatics-code-archive/tree/af5645ef729b81b6327ec4a695d8ccae2a167a12/%E4%BA%BA%E6%88%96%E5%B0%8F%E9%BC%A0%E8%BD%AC%E5%BD%95%E7%BB%84)里的 `vcf2xls.py` 和 `snpeff_stats_plot.R`。三步可独立使用，均需自备相应的上游文件。

从项目根目录运行 [00-workflow/](00-workflow/) 中的脚本。先按文件表头填写 [config](config/) 里的空表，保留列名和大小写。

~~~bash
conda env create -f envs/genomics.yaml
conda activate genomics
~~~

## 按输入选步骤

~~~bash
python 00-workflow/standard_Python/01_alignment_QC.py
python 00-workflow/standard_Python/02_variant_table.py
Rscript 00-workflow/standard_R/03_snpeff_plots.R
~~~

| 输入 | 操作及输出 |
| --- | --- |
| 01 在 [samples.tsv](config/samples.tsv) 填 `sample_id` 和 `bam`，每个 BAM 需有索引 | `01_alignment_QC/` 输出比对和未比对记录数、比对比例。索引按比对记录计数，可能含次要或补充比对，不能当作去重片段数 |
| 02 填 `sample_id` 和 `vcf`，支持 .vcf 或 .vcf.gz，样本名须匹配 VCF 表头 | `02_variant_table/<样本>.tsv` 保留原 16 列，按 FORMAT 提取 DP、AD、GT，缺失填点号。每个 ANN 注释一行，未注释的记录跳过 |
| 03 在 `00-data/raw/` 放入 `var_region.tsv`、`var_function.tsv`、`var_impact.tsv` | 每张表包含 `var_type` 和各样本的 `<样本>_count` 列。在 `03_snpeff_plots/` 输出 3 张堆叠图，各有 PNG 和 PDF |

02 保留多等位位点原始 ALT 及 AD 顺序。多样本 VCF 会输出该样本的基因型，包括纯合参考和缺失基因型。按转录本展开的行数不能作为唯一位点数。03 使用单独汇总表。这里没有自动调用变异或运行 SnpEff。

模拟测试覆盖两个 BAM 的逐条计数核对、普通和压缩 VCF、交换样本列及 FORMAT 顺序、多个 ANN、缺失字段，以及三类统计图。

图形默认采用 [Nature/NPG](config/palette.yaml)。把版本、参数和执行结果记入 [操作总记录](logs/README.md)。重跑会覆盖同路径文件。若改变比较组或关闭某项输出，旧文件可能仍在，请按本次记录取用。
