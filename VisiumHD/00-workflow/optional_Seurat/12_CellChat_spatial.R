# 每片独立导出通路聚合图、配体受体连续表达和二值图。
source("00-workflow/standard_Seurat/00_setup.R")
suppressPackageStartupMessages(library(CellChat))
params <- yaml::read_yaml("config/CellChat.yaml")
chat <- readRDS(file.path("00-data/processed/CellChat", params$analysis, "netP.rds"))
out <- file.path("10-spatial_CellChat", params$analysis)
links <- read.csv(file.path(out, "interactions.csv"), check.names = FALSE)
pathways <- unlist(params$pathways) %||% chat@netP$pathways
pairs <- unlist(params$pairs) %||% unique(links$interaction_name)
stopifnot(all(pathways %in% chat@netP$pathways), all(pairs %in% links$interaction_name))
colors <- npg_palette(levels(chat@idents))
# CellChat 2.2 的两个空间绘图函数内部将行列转为 x、y。对象使用全分辨率 x、y。
chat@images$coordinates <- chat@images$coordinates[, 2:1, drop = FALSE]
for (sample in levels(chat@meta$samples)) {
  dot_size <- min(2.5, max(0.3, 70 / sqrt(sum(chat@meta$samples == sample))))
  for (path in pathways) {
    p <- netVisual_aggregate(chat, signaling = path, layout = "spatial", sample.use = sample,
                             color.use = colors, edge.width.max = 2, vertex.size.max = 1,
                             alpha.image = 0.1, vertex.label.cex = 3.5)
    p <- p + theme_void() + theme(plot.title = element_text(hjust = 0.5), plot.margin = margin(8, 8, 8, 8))
    save_plot(p, file.path(out, "aggregate", sample, utils::URLencode(path, reserved = TRUE)), 8, 8, dpi = 300)
  }
  for (pair in pairs) {
    item <- links[match(pair, links$interaction_name), ]
    simple <- all(c(item$ligand, item$receptor) %in% rownames(chat@data))
    for (binary in if (simple) c(FALSE, TRUE) else FALSE) {
      p <- spatialFeaturePlot(chat, pairLR.use = pair, sample.use = sample,
                              do.binary = binary, cutoff = 0.05, enriched.only = FALSE,
                              color.heatmap = HONGF_NPG_SEQUENTIAL, direction = 1,
                              color.use = c(HONGF_NPG[1:3], "grey90"), point.size = dot_size)
      p <- p & theme_void() & theme(plot.title = element_text(hjust = 0.5), plot.margin = margin(8, 8, 8, 8))
      stem <- paste0(if (binary) "binary_" else "expression_", utils::URLencode(pair, reserved = TRUE))
      save_plot(p, file.path(out, "pairs", sample, stem), 12, 6, dpi = 300)
    }
  }
}
