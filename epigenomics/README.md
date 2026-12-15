# ATAC-seq、CUT&Tag 与 ChIP-seq

差异分析由 [原 DiffBind 脚本](https://github.com/Minkakaku/bio-coding/tree/73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39/epigenomics/chip/chip) 整理。适用于已有 BAM 和峰文件的两组独立重复实验。已有峰文件时直接从 DiffBind 开始。所有分支都需要自行完成比对、过滤及适用的黑名单处理。

从项目根目录运行 [00-workflow/](00-workflow/) 中的脚本。先按文件表头填写 [config](config/) 里的空表，保留列名和大小写。

~~~bash
conda env create -f envs/epigenomics.yaml
conda activate r-epigenomics
~~~

## 从过滤后的 BAM 做峰分析

根据 [ATAC](https://github.com/Minkakaku/bio-coding/tree/73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39/epigenomics/atac/atac)、[CUT&Tag](https://github.com/Minkakaku/bio-coding/tree/73eb4aee584d0f2e6ff9a99cb66a2eb5bc20af39/epigenomics/cut_tag/cut_tag) 和 ChIP 原脚本整理。将 MACS2 命令改为 MACS3，去除指定样本和集群队列。每个样本选一个命令，末尾的 `hs` 是示例有效基因组大小代码，需按参考版本调整。

~~~bash
conda env create -f envs/peaks.yaml
conda activate chromatin-peaks
bash 00-workflow/peaks_shell/01_call_peaks.sh atac S1 00-data/raw/S1.bam hs
bash 00-workflow/peaks_shell/01_call_peaks.sh cut_tag S1 00-data/raw/S1.bam hs
bash 00-workflow/peaks_shell/01_call_peaks.sh chip S1 00-data/raw/S1.bam hs 00-data/raw/Input.bam
~~~

01 在 `00_peaks/<方法>/<样本>/` 生成 flagstat、峰表和 narrowPeak。旧方案按单端比对位置处理。ATAC 使用 shift −75、extsize 150 和 P < 0.01。CUT&Tag 使用 q < 0.01。两者均用 BED、保留全部重复位置、关闭局部背景估计，并要求上游已经按实验设计处理重复。ChIP 带 Input 时沿用原组蛋白示例参数 shift 37 和 extsize 73，无 Input 时用默认建模和 q < 0.05。使用前请按文库类型、片段长度和靶标复核，这些参数不适合直接套用到所有项目。若需要按双端片段或宽峰建模，先调整峰调用方式。

~~~bash
bash 00-workflow/peaks_shell/02_signal.sh 00-data/reference/regions.bed 00-data/raw/S1.bam 00-data/raw/S2.bam
bash 00-workflow/peaks_shell/03_HOMER.sh 00_peaks/atac/S1/S1_peaks.narrowPeak hg38
conda activate r-epigenomics
~~~

- 02 接受一个 BED 和一个或多个已建索引的 BAM，文件名需不同。以区域中心为锚点绘制上下游各 5 kb 的信号热图。使用带方向的基因区域时可设置 `ANCHOR=TSS`。`00_signal/` 内包含覆盖度 bigWig、信号矩阵和 PNG/PDF。正好两个 BAM 时，另按传入次序计算第一个相对第二个的 log2 比值。
- 03 需要单独安装 HOMER 及相应参考，结果放在 `00_motif/`。可换用 `_summits.bed` 做基序和峰注释。
- 测试使用模拟 BAM，验证了 ATAC、CUT&Tag 和有 Input 的 ChIP 三个峰调用分支，并以 400 个区域核对了覆盖度轨道、比值、信号矩阵和热图。HOMER 和真实生物学数据尚未验证。

## DiffBind 差异峰

- [samples.tsv](config/samples.tsv) 每行一个样本。填写唯一 `SampleID`、`Condition`、`Factor`、组内唯一的 `Replicate`、坐标排序的 `bamReads` 及 `Peaks` 路径和 `PeakCaller`。例如 narrowPeak 文件填 `narrow`。BAM 旁要有索引，各样本统一参考版本和染色体命名。
- [diffbind.yaml](config/diffbind.yaml) 中 `group_by` 选择 `Condition` 或 `Factor`，`case` 和 `control` 各至少两个生物学重复。默认 `min_overlap: 2`，`summits: 200`。更改样本、峰文件或计数设置后重跑 01。
- 当前设计为单因素。配对、批次或其他协变量需要先修改 02 的设计公式。

~~~bash
Rscript 00-workflow/DiffBind_R/01_count_QC.R
Rscript 00-workflow/DiffBind_R/02_differential.R
~~~

01 建立共识峰并计数，将对象保存到 `00-data/processed/<case>_vs_<control>/`。先在 `01_count_QC/` 查看样本信息、PCA 和样本相关性。

02 用 edgeR 和 DESeq2 分别分析，在 `02_differential/<case>_vs_<control>/` 输出比较定义、两套统计表、显著峰 BED 和交集图。默认 FDR < 0.05。正 Fold 表示 case 较高。TSV 坐标从 1 开始，两端均计入。BED 从 0 开始，右端不计入。

使用 8 个模拟 BAM 和 400 个峰实跑 DiffBind。两种方法各检出 61 个峰，包括预设的全部 60 个差异峰，方向一致。已逐行核对 BED 坐标。此测试未包含真实物种的黑名单。

图形默认采用 [Nature/NPG](config/palette.yaml)。把版本、参数和执行结果记入 [操作总记录](logs/README.md)。重跑会覆盖同路径文件。若改变比较组或关闭某项输出，旧文件可能仍在，请按本次记录取用。
