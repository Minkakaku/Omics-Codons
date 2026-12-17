# 正向差异 marker 和注释参考面板分开选择，统一按当前 cluster 展示。
marker_dotplots <- function(obj, markers, assay, out_dir, colours,
                            panel = "config/annotation_markers.tsv", prefix = "") {
  top <- list()
  if (nrow(markers)) {
    positive <- markers[is.finite(markers$avg_log2FC) & markers$avg_log2FC > 0, ]
    positive <- positive[order(-positive$avg_log2FC, positive$gene), ]
    top <- lapply(split(as.character(positive$gene), positive$cluster), function(g) head(unique(g), 3))
    top <- top[intersect(levels(Idents(obj)), names(top))]
  }
  draw_marker_panel(obj, top, assay, colours, file.path(out_dir, paste0(prefix, "dotplot_top3_marker_gene")))

  tab <- read.delim(panel, colClasses = "character", na.strings = character(), check.names = FALSE)
  if (!nrow(tab)) {
    message("未填写 ", panel, "，跳过注释参考 DotPlot。")
    return(invisible(NULL))
  }
  stopifnot(all(c("label", "genes") %in% names(tab)), !anyDuplicated(tab$label), all(nzchar(trimws(tab$label))))
  reference <- setNames(strsplit(tab$genes, ";", fixed = TRUE), tab$label)
  draw_marker_panel(obj, reference, assay, colours, file.path(out_dir, paste0(prefix, "dotplot_annotation_markers")))
}

draw_marker_panel <- function(obj, groups, assay, colours, stem) {
  groups <- lapply(groups, function(x) unique(trimws(x)[nzchar(trimws(x))]))
  groups <- groups[lengths(groups) > 0]
  genes <- as.character(unlist(groups, use.names = FALSE))
  mapping <- data.frame(label = rep(as.character(names(groups)), lengths(groups)),
                        rank = sequence(lengths(groups)), gene = genes,
                        matched = genes %in% rownames(obj[[assay]]))
  write.table(mapping, paste0(stem, "_genes.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  keep <- mapping$matched & !duplicated(mapping$gene)
  if (!any(keep)) {
    message(basename(stem), " 没有可绘制的基因，检查 marker 阈值、物种和基因名。")
    return(invisible(NULL))
  }
  labels <- factor(mapping$label[keep], levels = unique(mapping$label[keep]))
  selected <- split(mapping$gene[keep], labels)
  p <- Seurat::DotPlot(obj, features = selected, assay = assay) + Seurat::RotatedAxis()
  p$data$feature.groups <- factor(p$data$feature.groups, levels = names(selected))
  write.table(p$data, paste0(stem, "_data.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  # 只画整张图的四条外边，不给每组 marker 单独描边。
  sides <- data.frame(feature.groups = factor(names(selected)[c(1, length(selected))],
                                               levels = names(selected)), edge = c(-Inf, Inf))
  p <- p + scale_colour_gradientn(colours = colours) +
    geom_hline(yintercept = c(-Inf, Inf), linewidth = 0.7, colour = "#444444") +
    geom_vline(data = sides, aes(xintercept = edge), linewidth = 0.7, colour = "#444444") +
    theme_bw() + theme(panel.grid = element_blank(), panel.border = element_blank(),
      strip.background = element_blank(), axis.ticks = element_blank(),
      panel.spacing.x = grid::unit(0, "pt"),
      strip.clip = "off",
      strip.text.x = element_text(angle = if (any(lengths(selected) < 3)) 90 else 45,
                                  size = 9, hjust = 0.5, vjust = 0.5),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1)) +
    labs(x = NULL, y = "Cluster", colour = "Scaled expression", size = "Percent expressed")
  save_plot(p, stem, max(6, 0.29 * sum(keep) + 3), max(4, 0.32 * nlevels(Idents(obj)) + 2.8))
}
