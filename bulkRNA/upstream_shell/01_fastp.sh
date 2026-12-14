#!/usr/bin/env bash
# 只读取本地 FASTQ，样本名与 config/samples.tsv 一致。
set -euo pipefail
awk -F '\t' 'NR>1 && ($1 !~ /^[[:alnum:]_.-]+$/ || $1=="." || $1==".." || seen[$1]++) {bad=1}
  END {exit (bad || NR<2)}' config/reads.tsv || { echo "请填写唯一的样本名" >&2; exit 1; }
threads=${THREADS:-4}
mkdir -p data/processed/fastp results/00_upstream/01_fastp
tail -n +2 config/reads.tsv | tr -d '\r' | while IFS=$'\t' read -r id layout read1 read2 || [[ -n "$id" ]]; do
  [[ -f "$read1" ]] || { echo "检查样本或 read1: $id" >&2; exit 1; }
  stem=data/processed/fastp/$id
  qc=results/00_upstream/01_fastp/$id
  mates=()
  case "$layout" in
    PE) [[ -f "$read2" ]] || { echo "$id 缺少 read2" >&2; exit 1; }
        mates=(-I "$read2" -O "$stem.2.fq.gz") ;;
    SE) [[ -z "$read2" ]] || { echo "$id 是 SE，read2 应留空" >&2; exit 1; } ;;
    *) echo "layout 应为 SE 或 PE" >&2; exit 1 ;;
  esac
  fastp -w "$threads" -i "$read1" -o "$stem.1.fq.gz" "${mates[@]}" -j "$qc.json" -h "$qc.html"
done
