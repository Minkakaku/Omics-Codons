cfg <- yaml::read_yaml("config/tsRNA.yaml")
samples <- read.delim("config/samples.tsv", colClasses="character", check.names=FALSE)
stopifnot(nrow(samples)>0, !anyNA(samples$Sample_ID), all(nzchar(samples$Sample_ID)),
          !anyDuplicated(samples$Sample_ID), !anyNA(samples$Group), all(nzchar(samples$Group)))
ids <- samples$Sample_ID
dir.create("00-data/processed", recursive=TRUE, showWarnings=FALSE)
# 项目内统一使用 Nature/NPG。对照与实验的颜色可按名称设定。
palette_config <- yaml::read_yaml("config/palette.yaml")
npg <- unlist(palette_config$categorical)
diverging <- unlist(palette_config$diverging)
sequential <- unlist(palette_config$sequential)
npg_colors <- function(n) {
  if (n <= length(npg)) return(npg[seq_len(n)])
  extra <- n - length(npg)
  c(npg, grDevices::colorRampPalette(npg)(2 * extra + 1)[2 * seq_len(extra)])
}
group_colors <- function(groups) {
  groups <- unique(as.character(groups))
  colors <- setNames(npg_colors(length(groups)), groups)
  fixed <- unlist(palette_config$groups)
  shared <- intersect(groups, names(fixed))
  colors[shared] <- fixed[shared]
  colors
}
options(
  ggplot2.discrete.colour = function(...) ggplot2::discrete_scale("colour", palette = npg_colors, ...),
  ggplot2.discrete.fill = function(...) ggplot2::discrete_scale("fill", palette = npg_colors, ...)
)
save_pair <- function(plot, stem, width = 7, height = 5) {
  ggplot2::ggsave(paste0(stem, ".png"), plot = plot, width = width, height = height, bg = "white", dpi = 300)
  ggplot2::ggsave(paste0(stem, ".pdf"), plot = plot, width = width, height = height, bg = "white")
}
