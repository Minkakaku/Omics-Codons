#!/usr/bin/env bash
# 以给定 BED 区域为锚点，比较多个样本的覆盖度。每条命令传入同一组全部 BAM。
set -euo pipefail
regions=${1:?请指定 BED}
shift
[[ -s "$regions" && $# -gt 0 ]] || { echo "请提供参考区域和 BAM" >&2; exit 1; }
threads=${THREADS:-4}
anchor=${ANCHOR:-center}
out=results/00_signal
mkdir -p "$out"
tracks=()
for bam in "$@"; do
  name=$(basename "$bam" .bam)
  track="$out/$name.bw"
  [[ -f "$bam" ]] || exit 1
  for prev in "${tracks[@]}"; do
    [[ "$track" != "$prev" ]] || { echo "BAM 文件名重复" >&2; exit 1; }
  done
  bamCoverage -p "$threads" -b "$bam" -o "$track"
  tracks+=("$track")
done
if [[ $# -eq 2 ]]; then
  bamCompare -p "$threads" -b1 "$1" -b2 "$2" -o "$out/log2_ratio.bw"
fi
computeMatrix reference-point -p "$threads" --referencePoint "$anchor" -b 5000 -a 5000 \
  -R "$regions" -S "${tracks[@]}" -o "$out/signal.mat.gz"
colors=$(python -c 'import yaml; print(",".join(yaml.safe_load(open("config/palette.yaml"))["sequential"]))')
for ext in png pdf; do
  plotHeatmap -m "$out/signal.mat.gz" --heatmapHeight 10 --colorList "$colors" \
    --legendLocation upper-right -out "$out/signal.$ext"
done
