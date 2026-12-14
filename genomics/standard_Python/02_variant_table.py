"""按样本名提取 SnpEff ANN 的每条转录本注释，沿用旧版 16 列。"""
import csv
import gzip
from pathlib import Path

out = Path("results/02_variant_table")
out.mkdir(parents=True, exist_ok=True)
columns = "CHROM POS REF ALT QUAL DP AD GT GeneID GeneName FeatureID Biotype HGVS.c HGVS.p Effect Impact".split()


def annotations(vcf, sample_id):
    opener = gzip.open if vcf.endswith(".gz") else open
    with opener(vcf, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#CHROM\t"):
                header = line.rstrip("\r\n").split("\t")
                if sample_id not in header[9:]:
                    raise ValueError(f"{vcf} 缺少样本 {sample_id}")
                idx = header.index(sample_id, 9)
                break
        else:
            raise ValueError(f"{vcf} 未找到 #CHROM 表头")
        for line in stream:
            if line.startswith("#") or not line.strip():
                continue
            row = line.rstrip("\r\n").split("\t")
            fmt = dict(zip(row[8].split(":"), row[idx].split(":")))
            genotype = [fmt.get(key, ".") for key in ("DP", "AD", "GT")]
            ann = next((x[4:] for x in row[7].split(";") if x.startswith("ANN=")), "")
            for hit in ann.split(","):
                if hit in ("", "."):
                    continue
                fields = hit.split("|")
                # 多等位点保留原始 ALT 和 AD 的相同顺序。
                feature = [fields[i] if i < len(fields) else "" for i in (4, 3, 6, 7, 9, 10, 1, 2)]
                yield row[:2] + row[3:6] + genotype + feature


with open("config/samples.tsv", encoding="utf-8-sig", newline="") as sheet:
    samples = list(csv.DictReader(sheet, delimiter="\t"))
ids = [s["sample_id"] for s in samples]
if not ids or len(set(ids)) != len(ids) or any(not x or Path(x).name != x or "\\" in x for x in ids):
    raise ValueError("请填写唯一且不含路径的 sample_id")
for sample in samples:
    name = sample["sample_id"]
    target = out / f"{name}.tsv"
    tmp = target.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(annotations(sample["vcf"], name))
    tmp.replace(target)
