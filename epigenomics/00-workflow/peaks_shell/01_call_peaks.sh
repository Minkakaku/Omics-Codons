#!/usr/bin/env bash
# 保留原脚本的单端位置模式，输入为已经按实验设计完成过滤和去重复的 BAM。
set -euo pipefail
assay=${1:?请指定 atac、cut_tag 或 chip}
id=${2:?请指定样本名}
bam=${3:?请指定 BAM}
genome=${4:?请指定有效基因组大小或 MACS 物种代码}
control=${5:-}
[[ "$id" =~ ^[[:alnum:]_.-]+$ && "$id" != . && "$id" != .. && -f "$bam" ]] || exit 1
case "$assay" in
  atac) opts=(--shift -75 --extsize 150 --nomodel --call-summits --nolambda --keep-dup all -p 0.01) ;;
  cut_tag) opts=(--nomodel --nolambda --keep-dup all --call-summits -q 0.01) ;;
  chip) opts=(-B -q 0.05) ;;
  *) echo "assay 应为 atac、cut_tag 或 chip" >&2; exit 1 ;;
esac
out=00-Peaks/$assay/$id
mkdir -p "$out"
samtools flagstat "$bam" > "$out/${id}_flagstat.txt"
if [[ "$assay" == chip ]]; then
  input=(-t "$bam" -f BAM)
  if [[ -n "$control" ]]; then
    [[ -f "$control" ]] || exit 1
    input+=(-c "$control")
    opts=(-B -p 1e-3 --nomodel --shift 37 --extsize 73)
  fi
else
  [[ -z "$control" ]] || { echo "此 ATAC 或 CUT&Tag 方案仅支持单样本" >&2; exit 1; }
  mkdir -p "00-data/processed/$assay"
  bed="00-data/processed/$assay/$id.bed"
  bedtools bamtobed -i "$bam" > "$bed"
  input=(-t "$bed" -f BED)
fi
macs3 callpeak "${input[@]}" -g "$genome" -n "$id" --outdir "$out" "${opts[@]}"
