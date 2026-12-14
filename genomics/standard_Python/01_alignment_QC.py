"""从每个样本的 BAM 及索引汇总比对记录数，保留 TSV 和 HTML 报告。"""
import csv
from html import escape
from pathlib import Path

import pysam

out = Path("results/01_alignment_QC")
out.mkdir(parents=True, exist_ok=True)
columns = ["sample_id", "bam", "references", "mapped", "unmapped", "mapped_percent"]
rows = []
with open("config/samples.tsv", encoding="utf-8-sig", newline="") as sheet:
    for sample in csv.DictReader(sheet, delimiter="\t"):
        with pysam.AlignmentFile(sample["bam"], "rb", require_index=True) as bam:
            mapped, unmapped = bam.mapped, bam.unmapped
            total = mapped + unmapped
            pct = f"{100 * mapped / total:.3f}" if total else "NA"
            rows.append([sample["sample_id"], sample["bam"], bam.nreferences, mapped, unmapped, pct])
if not rows or len({row[0] for row in rows}) != len(rows) or any(not row[0] for row in rows):
    raise ValueError("请填写 config/samples.tsv，每个样本一行，sample_id 不可为空或重复")

with (out / "alignment.tsv").open("w", encoding="utf-8", newline="") as dest:
    csv.writer(dest, delimiter="\t", lineterminator="\n").writerows([columns, *rows])
with (out / "alignment.html").open("w", encoding="utf-8") as report:
    report.write('<!doctype html><meta charset="utf-8"><title>BAM QC</title>')
    report.write("<style>body{font:16px sans-serif}th,td{padding:.6em}th{background:#3C5488;color:white}</style>")
    report.write("<h1>BAM 比对记录统计</h1><table><tr>")
    report.write("".join(f"<th>{key}</th>" for key in columns) + "</tr>")
    for row in rows:
        report.write("<tr>" + "".join(f"<td>{escape(str(x))}</td>" for x in row) + "</tr>")
    report.write("</table>")
