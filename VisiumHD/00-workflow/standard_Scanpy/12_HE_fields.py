"""在 Space Ranger 组织图上叠加 06 的细胞标签和表达量。坐标和边长均用 µm。"""
import argparse
import json
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image

from settings import cfg, palette, processed, results, safe_label, set_adata_palette, write_result_readme
from spatial_plot_helpers import (
    add_scalebar, gene_vmax, inside_roi, load_he_roi, manual_fields, random_fields, save_label_variants,
)


def tissue_image(info):
    outs = Path(info["outs"])
    if info["analysis_unit"] == "square_bin":
        dirs = [outs / "binned_outputs" / f"square_{int(info['bin_size_um']):03d}um" / "spatial"]
    else:
        dirs = [outs / "segmented_outputs/spatial", *sorted(outs.glob("binned_outputs/square_*um/spatial"))]
    for folder in dirs:
        path = folder / "scalefactors_json.json"
        if not path.exists():
            continue
        scales = json.loads(path.read_text(encoding="utf-8"))
        for quality in ("hires", "lowres"):
            image = folder / f"tissue_{quality}_image.png"
            scale = scales.get(f"tissue_{quality}_scalef")
            if image.exists() and scale and np.isfinite(scale) and scale > 0:
                return image, info["microns_per_unit"] / scale
    raise FileNotFoundError(f"{outs} 缺少匹配的组织图和缩放系数。")


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--sample", help="只画指定切片，默认全部")
parser.add_argument("--genes", nargs="+", default=cfg["spatial_genes"])
parser.add_argument("--side-um", type=float, help="留空展示整张切片")
mode = parser.add_mutually_exclusive_group()
mode.add_argument("--fields", type=int, help="随机选择的非空视野数")
mode.add_argument("--center", nargs=2, type=float, action="append", metavar=("X", "Y"), help="手动指定视野中心，可重复")
args = parser.parse_args()
if (args.fields is not None or args.center) and args.side_um is None:
    parser.error("选择局部视野需给出 --side-um。")
if args.center and not args.sample:
    parser.error("手动指定中心时请同时指定 --sample。")

adata = ad.read_h5ad(processed / "04_adata_annotated.h5ad")
colors = set_adata_palette(adata, "celltype", palette["cell_types"])
samples = adata.obs["sample"].unique().tolist()
if args.sample:
    if args.sample not in samples:
        parser.error(f"切片可选 {samples}")
    samples = [args.sample]

# 全部切片共用同一基因的色阶。仅提取所选基因，保留全部单元。
source = adata.raw if adata.raw is not None else adata
expression = {}
for gene in dict.fromkeys(args.genes):
    if gene not in source.var_names:
        parser.error(f"未找到基因 {gene}，请核对基因名。")
    x = source[:, gene].X
    values = (x.toarray() if hasattr(x, "toarray") else np.asarray(x)).ravel()
    expression[gene] = (values, gene_vmax([values], 0.99))

for sample in samples:
    info = adata.uns["visium_hd_samples"][sample]
    image, mpp = tissue_image(info)
    with Image.open(image) as tissue:
        bounds = (0, tissue.width * mpp, 0, tissue.height * mpp)
    index = np.flatnonzero(adata.obs["sample"] == sample)
    xy = np.asarray(adata.obsm["spatial_um"])[index]
    if args.center:
        boxes = manual_fields(args.center, bounds, args.side_um, len(args.center))
        method = "manual"
    elif args.side_um is not None:
        count = 1 if args.fields is None else args.fields
        boxes, _ = random_fields(xy, bounds, args.side_um, count, cfg["random_seed"])
        method = "random"
    else:
        boxes, method = [bounds], "whole"

    out = results / "05-Bin_annotation/HE_fields" / safe_label(sample) / method
    write_result_readme(out, "组织图和空间表达", (
        f"图像 {image}，每像素 {mpp:g} µm，随机种子 {cfg['random_seed']}。"
        "左上角为原点，x 向右、y 向下。按中心点选取，右边界和下边界不计入。"
        "同一基因共用全部切片的第 99 百分位上限，分位数为零时改用非零表达。"
        "分割单元显示质心。两个版本仅改变标签可见性。"
    ))
    rows = []
    for number, box in enumerate(boxes, 1):
        keep = inside_roi(xy, box)
        if not keep.any():
            raise ValueError(f"{sample} 视野 {number} 没有保留的单元，请检查坐标和图像比例。")
        ids = index[keep]
        points = xy[keep]
        groups = adata.obs["celltype"].to_numpy()[ids]
        he, extent = load_he_roi(image, box, mpp, max_pixels=2000, white_mix=0)
        width = box[1] - box[0]
        scale = 10 ** np.floor(np.log10(width * 0.2))
        length = max(n * scale for n in (1, 2, 5) if n * scale <= width * 0.25)
        size = np.clip(15000 / len(ids), 0.1, 38)
        rows.append([number, *box, len(ids), mpp, length])
        # 每个基因使用同一窗口，与组织原图、细胞类型图并排输出。
        for gene in list(expression) or [None]:
            n = 3 if gene else 2
            fig, axes = plt.subplots(1, n, figsize=(4.1 * n, 4.5))
            fig.subplots_adjust(wspace=0.05, bottom=0.18)
            for ax in axes:
                ax.imshow(he, extent=extent, origin="upper", alpha=1 if ax is axes[0] else 0.38)
                ax.set(xlim=box[:2], ylim=box[3:1:-1], aspect="equal")
                ax.set_axis_off()
                add_scalebar(ax, box, length, 8)
            axes[0].set_title(f"{sample} · H&E")
            axes[1].set_title("Cell type")
            for label in pd.unique(groups):
                p = points[groups == label]
                axes[1].scatter(*p.T, color=colors[label], label=label, s=size, linewidths=0, rasterized=True)
            legend = axes[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=4,
                                    fontsize=8, frameon=False, markerscale=4 / np.sqrt(size))
            if gene:
                values, vmax = expression[gene]
                axes[2].set_title(gene)
                layer = axes[2].scatter(*points.T, c=values[ids], cmap="npg_sequential", s=size,
                                        vmin=0, vmax=vmax, linewidths=0, rasterized=True)
                fig.colorbar(layer, cax=axes[2].inset_axes([1.02, 0.15, 0.035, 0.7]))
            name = f"Field_{number:02d}" + (f"_{safe_label(gene)}" if gene else "")
            save_label_variants(fig, out / name, [legend, *(ax.title for ax in axes)], dpi=300)
            plt.close(fig)
    pd.DataFrame(rows, columns=["field", "xmin_um", "xmax_um", "ymin_um", "ymax_um", "n_units",
                                "um_per_pixel", "scale_bar_um"]).to_csv(out / "Fields.tsv", sep="\t", index=False)
