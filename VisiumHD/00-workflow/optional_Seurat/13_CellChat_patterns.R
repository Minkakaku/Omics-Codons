# 独立运行通信模式、功能相似性与结构相似性分析。
source("00-workflow/standard_Seurat/00_setup.R")
suppressPackageStartupMessages({
  library(CellChat)
  library(NMF)
  library(ggalluvial)
})
params <- yaml::read_yaml("config/CellChat.yaml")
folder <- file.path("00-data/processed/CellChat", params$analysis)
chat <- readRDS(file.path(folder, "netP.rds"))
out <- file.path("10-Spatial_CellChat", params$analysis, "patterns")
colors <- npg_palette(levels(chat@idents))
n <- length(chat@netP$pathways)
k <- as.integer(params$patterns)
if (k < 2 || k > min(n, length(colors))) stop("请将 patterns 设为 2 至标签数与通路数中的较小值。")
for (role in c("outgoing", "incoming")) {
  role_stem <- tools::toTitleCase(role)
  chat <- identifyCommunicationPatterns(chat, pattern = role, k = k, heatmap.show = FALSE)
  x <- chat@netP$pattern[[role]]$pattern
  save_table(x$cell, file.path(out, paste0(role_stem, "_labels.tsv")))
  save_table(x$signaling, file.path(out, paste0(role_stem, "_pathways.tsv")))
  # 另存两张 NMF 贡献热图，供核对模式与标签、通路的对应关系。
  for (feature in c("CellGroup", "Signaling")) {
    mat <- if (feature == "CellGroup") x$cell else x$signaling
    p <- ggplot(mat, aes(Pattern, .data[[feature]], fill = Contribution)) +
      geom_tile() + scale_fill_gradientn(colours = HONGF_NPG_SEQUENTIAL) +
      labs(x = NULL, y = NULL) + theme_classic()
    save_plot(p, file.path(out, paste0(role_stem, "_", feature, "_heatmap")),
              3 + 0.85 * k, max(4, 1.2 + 0.25 * length(unique(mat[[feature]]))), dpi = 300)
  }
  river <- netAnalysis_river(chat, pattern = role, color.use = unname(colors),
                             color.use.pattern = unname(npg_palette(seq_len(k))))
  dots <- netAnalysis_dot(chat, pattern = role, color.use = unname(colors)) +
    theme(panel.grid = element_blank(), panel.border = element_rect(colour = "black", fill = NA))
  save_plot(river, file.path(out, paste0(role_stem, "_river")), 10, 7, dpi = 300)
  save_plot(dots, file.path(out, paste0(role_stem, "_DotPlot")), 10, 7, dpi = 300)
}
save_object(chat, file.path(folder, "patterns.rds"))
if (n >= 5L) {
  for (kind in c("functional", "structural")) {
  kind_stem <- tools::toTitleCase(kind)
    chat <- computeNetSimilarity(chat, type = kind)
    chat <- netEmbedding(chat, type = kind, umap.method = "uwot", n_neighbors = min(n - 1L, ceiling(sqrt(n)) + 1L))
    chat <- netClustering(chat, type = kind, do.parallel = FALSE, do.plot = FALSE, k = min(k, n - 1L))
    cls <- chat@netP$similarity[[kind]]$group$single
    coords <- chat@netP$similarity[[kind]]$dr$single
    save_table(data.frame(pathway = rownames(coords), coords, cluster = cls),
               file.path(out, paste0(kind_stem, "_embedding.tsv")))
    pal <- unname(npg_palette(sort(unique(cls))))
    whole <- netVisual_embedding(chat, type = kind, color.use = pal, label.size = 3.5)
    zoom <- netVisual_embeddingZoomIn(chat, type = kind, color.use = pal, nCol = 2)
    save_plot(whole, file.path(out, kind_stem), 8, 6, dpi = 300)
    save_plot(zoom, file.path(out, paste0(kind_stem, "_zoom")), 10, 8, dpi = 300)
  }
  save_object(chat, file.path(folder, "similarity.rds"))
} else {
  message("检出通路少于 5 条，仅导出通信模式，跳过相似性嵌入。")
}
