#!/usr/bin/env bash
# 使用 HOMER 已安装的参考版本。仅提取标准 BED 列，保留原来的起止坐标。
set -euo pipefail
peaks=${1:?请指定 narrowPeak 或 summits.bed}
genome=${2:?请指定已安装的 HOMER 参考版本}
[[ -s "$peaks" ]] || exit 1
id=$(basename "$peaks")
out=results/00_motif/$id
mkdir -p "$out"
cut -f1-6 "$peaks" > "$out/regions.bed"
findMotifsGenome.pl "$out/regions.bed" "$genome" "$out" -size 200 -mask -p "${THREADS:-4}"
annotatePeaks.pl "$out/regions.bed" "$genome" > "$out/peak_annotation.tsv" 2> "$out/annotation.log"
