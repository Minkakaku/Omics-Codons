"""对 05 的正向 marker 做 GO 富集。默认仅用本地注释。"""
import argparse
from pathlib import Path
from textwrap import fill

import gseapy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from settings import NPG_COLORS, results, safe_label, save_figure, write_result_readme

libraries = {"GO_Biological_Process_2023": "BP", "GO_Cellular_Component_2023": "CC",
             "GO_Molecular_Function_2023": "MF"}
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--online", choices=("human", "mouse"), help="将 marker 基因列表发送给 Enrichr")
args = parser.parse_args()
folder = results / "04-Marker_gene_analysis"
markers = pd.read_table(folder / "all_cluster_positive_markers.tsv", dtype={"cluster": str})
out = folder / "GO"
if args.online:
    organism = args.online.title()
    background = "hsapiens_gene_ensembl" if organism == "Human" else "mmusculus_gene_ensembl"
    source = f"Enrichr GO 2023，{organism}，背景为 {background}。"
else:
    ref = pd.read_table(Path("00-data/reference/GO.tsv"), dtype=str)[["GO", "term", "gene"]].drop_duplicates()
    if ref.empty or ref.isna().any().any() or not ref["GO"].isin(libraries.values()).all():
        raise ValueError("GO.tsv 需要 GO（BP、CC 或 MF）、term 和 gene 三列，且均不能为空。")
    sets = {go: data.groupby("term")["gene"].agg(list).to_dict() for go, data in ref.groupby("GO")}
    background = sorted(set(ref["gene"]))
    source = "本地 00-data/reference/GO.tsv，背景为表内所有基因。"

write_result_readme(out, "逐群 GO 富集", source + "每类取校正 P 值小于 0.05 的前 5 项。无显著条目时仅输出表格。")
summary = []
for cluster, frame in markers.groupby("cluster", sort=False):
    genes = frame["names"].dropna().unique().tolist()
    target = out / f"cluster_{safe_label(cluster)}"
    target.mkdir(exist_ok=True)
    pd.Series(genes, name="gene").to_csv(target / "genes.tsv", index=False, sep="\t")
    if args.online:
        analysis = gp.enrichr(gene_list=genes, gene_sets=list(libraries), organism=organism,
                              background=background, outdir=None, no_plot=True, cutoff=0.05)
        table = analysis.results.rename(columns={"Gene_set": "GO"})
        table["GO"] = table["GO"].replace(libraries)
    else:
        tables = []
        for go, terms in sets.items():
            if not any(set(genes).intersection(values) for values in terms.values()):
                continue
            analysis = gp.enrich(gene_list=genes, gene_sets=terms, background=background,
                                 outdir=None, no_plot=True, cutoff=0.05)
            tables.append(analysis.results.drop(columns="Gene_set", errors="ignore").assign(GO=go))
        table = pd.concat(tables, ignore_index=True) if tables else pd.DataFrame(columns=["GO", "Term", "Adjusted P-value"])
    table.to_csv(target / "enrichment.tsv", sep="\t", index=False)
    sig = table[table["Adjusted P-value"] < 0.05]
    summary.append((cluster, len(genes), len(table), len(sig)))
    top = sig.sort_values(["GO", "Adjusted P-value"]).groupby("GO").head(5)
    top.to_csv(target / "barplot.tsv", sep="\t", index=False)
    if top.empty:
        continue
    colors = dict(zip(libraries.values(), NPG_COLORS))
    fig, ax = plt.subplots(figsize=(7, 1.7 + 0.55 * len(top)))
    score = -np.log10(top["Adjusted P-value"].clip(lower=np.finfo(float).tiny))
    ax.barh(range(len(top)), score, color=top["GO"].map(colors))
    ax.set_yticks(range(len(top)), [fill(f"{go}  {term}", 48) for go, term in zip(top["GO"], top["Term"])])
    ax.invert_yaxis()
    ax.set(xlabel="−log₁₀(adjusted P)", title=f"GO enrichment · Cluster {cluster}")
    ax.spines[["top", "right"]].set_visible(False)
    save_figure(target / "GO_Enrichment", fig, dpi=300)
pd.DataFrame(summary, columns=["cluster", "markers", "tested", "significant"]).to_csv(
    out / "clusters.tsv", sep="\t", index=False)
