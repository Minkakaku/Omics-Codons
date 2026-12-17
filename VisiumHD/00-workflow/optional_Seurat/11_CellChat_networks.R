# 从 10 的对象重画总网络、每类发送者和收发信号热图。
source("00-workflow/standard_Seurat/00_setup.R")
suppressPackageStartupMessages(library(CellChat))
params <- yaml::read_yaml("config/CellChat.yaml")
chat <- readRDS(file.path("00-data/processed/CellChat", params$analysis, "netP.rds"))
out <- file.path("10-Spatial_CellChat", params$analysis, "networks")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
labels <- levels(chat@idents)
colors <- npg_palette(labels)
size <- as.numeric(table(chat@idents))

# CellChat 的网络环图使用基础图形设备，打开设备后显式绘制。
draw_circles <- function(stem, matrices, titles, common_max = FALSE) {
  n <- length(matrices)
  cols <- min(n, 3L)
  rows <- ceiling(n / cols)
  for (ext in c("png", "pdf")) {
    path <- file.path(out, paste0(stem, ".", ext))
    if (ext == "png") {
      png(path, width = 5 * cols, height = 5 * rows, units = "in", res = 300)
    } else {
      pdf(path, width = 5 * cols, height = 5 * rows)
    }
    tryCatch({
      par(mfrow = c(rows, cols), xpd = TRUE, mar = rep(1, 4))
      for (i in seq_along(matrices)) {
        netVisual_circle(matrices[[i]], vertex.weight = size, weight.scale = TRUE, margin = 0.55,
                         text.y = 1.36, vertex.label.cex = 0.95,
                         color.use = colors, title.name = titles[i],
                         edge.weight.max = if (common_max) max(chat@net$weight) else max(matrices[[i]]))
      }
    }, finally = dev.off())
  }
}
draw_circles("interactions", list(chat@net$count, chat@net$weight),
             c("Number of interactions", "Interaction strength"))
# 分页以控制大图内存。每一页使用相同的权重上限。
for (start in seq(1, length(labels), by = 9)) {
  idx <- start:min(length(labels), start + 8)
  mats <- lapply(idx, function(i) {
    x <- chat@net$weight
    x[-i, ] <- 0
    x
  })
  draw_circles(sprintf("senders_%02d", (start - 1) %/% 9 + 1), mats, labels[idx], TRUE)
}

# 沿用 CellChat 的收发中心性定义，逐通路归一化并保留原数值表。
roles <- lapply(names(chat@netP$centr), function(pathway) {
  x <- chat@netP$centr[[pathway]]
  data.frame(pathway, label = labels, outgoing = x$outdeg, incoming = x$indeg)
})
roles <- do.call(rbind, roles)
save_table(roles, file.path(out, "signaling_roles.tsv"))
roles <- tidyr::pivot_longer(roles, c("outgoing", "incoming"), names_to = "role") |>
  group_by(pathway, role) |>
  mutate(score = if (max(value) > 0) value / max(value) else 0) |>
  ungroup()
p <- ggplot(roles, aes(label, pathway, fill = score)) +
  geom_tile() + facet_wrap(~role) + scale_fill_gradientn(colours = HONGF_NPG_SEQUENTIAL) +
  labs(x = NULL, y = NULL, fill = "Relative\nstrength") +
  theme_classic() + theme(axis.text.x = element_text(angle = 60, hjust = 1))
save_plot(p, file.path(out, "outgoing_incoming"), max(8, length(labels) * 0.65),
          max(5, 1.6 + length(chat@netP$pathways) * 0.22), dpi = 300)
