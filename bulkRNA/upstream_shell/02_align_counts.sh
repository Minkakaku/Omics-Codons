#!/usr/bin/env bash
# RSEM 直接用配套参考做转录本比对和定量。
set -euo pipefail
awk -F '\t' 'NR>1 && ($1 !~ /^[[:alnum:]_.-]+$/ || $1=="." || $1==".." || seen[$1]++) {bad=1}
  END {exit (bad || NR<2)}' config/reads.tsv || { echo "请填写唯一的样本名" >&2; exit 1; }
mode=${1:?请选择 star、hisat2 或 rsem}
[[ "$mode" =~ ^(star|hisat2|rsem)$ ]] || { echo "请选择 star、hisat2 或 rsem" >&2; exit 1; }
index=${2:?请指定索引目录或前缀}
gtf=${3:-}
threads=${THREADS:-4}
strand=${STRAND:-0}
case "$strand" in
  0) direction=none ;;
  1) direction=forward ;;
  2) direction=reverse ;;
  *) echo "STRAND 应为 0、1 或 2" >&2; exit 1 ;;
esac
aln=data/processed/align/$mode
out=results/00_upstream/02_counts/$mode
mkdir -p "$aln" "$out" logs
tail -n +2 config/reads.tsv | tr -d '\r' | while IFS=$'\t' read -r id layout rest || [[ -n "$id" ]]; do
  fq=data/processed/fastp/$id
  reads=("$fq.1.fq.gz")
  hisat=(-U "$fq.1.fq.gz")
  paired=()
  count=()
  case "$layout" in
    PE) reads+=("$fq.2.fq.gz")
        hisat=(-1 "$fq.1.fq.gz" -2 "$fq.2.fq.gz")
        paired=(--paired-end)
        count=(-p --countReadPairs) ;;
    SE) ;;
    *) echo "layout 应为 SE 或 PE" >&2; exit 1 ;;
  esac
  if [[ "$mode" == rsem ]]; then
    rsem-calculate-expression --star --star-gzipped-read-file --strandedness "$direction" \
      -p "$threads" "${paired[@]}" "${reads[@]}" "$index" "$out/$id" 2> "logs/$id.rsem.log"
    continue
  fi
  [[ -f "$gtf" ]] || { echo "请指定 GTF" >&2; exit 1; }
  case "$mode" in
    star)
      STAR --runThreadN "$threads" --genomeDir "$index" --readFilesCommand zcat \
        --readFilesIn "${reads[@]}" --outSAMtype BAM SortedByCoordinate \
        --outFileNamePrefix "$aln/$id." 2> "logs/$id.star.log"
      bam="$aln/$id.Aligned.sortedByCoord.out.bam" ;;
    hisat2)
      bam="$aln/$id.sorted.bam"
      hisat2 -p "$threads" -x "$index" "${hisat[@]}" 2> "logs/$id.hisat2.log" |
        samtools sort -@ "$threads" -o "$bam" - ;;
  esac
  samtools index -@ "$threads" "$bam"
  featureCounts -T "$threads" -s "$strand" "${count[@]}" -t exon -g gene_id -a "$gtf" \
    -o "$out/$id.featureCounts.txt" "$bam" 2> "logs/$id.$mode.featureCounts.log"
done
