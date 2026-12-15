library(DiffBind)
BiocParallel::register(BiocParallel::SerialParam())
cfg <- yaml::read_yaml("config/diffbind.yaml")
samples <- read.delim("config/samples.tsv", colClasses = "character", check.names = FALSE)
stopifnot(cfg$group_by %in% c("Condition", "Factor"), cfg$case != cfg$control,
          cfg$fdr > 0, cfg$fdr < 1, !anyDuplicated(samples$SampleID))
groups <- c(cfg$control, cfg$case)
use <- samples[[cfg$group_by]] %in% groups
samples <- samples[use, , drop = FALSE]
stopifnot(all(table(factor(samples[[cfg$group_by]], levels = groups)) >= 2),
          !anyDuplicated(samples[c(cfg$group_by, "Replicate")]))
group_key <- if (cfg$group_by=="Condition") DBA_CONDITION else DBA_FACTOR
label <- paste(cfg$case, cfg$control, sep="_vs_")
object_dir <- file.path("00-data/processed",label)
dir.create(object_dir, recursive=TRUE, showWarnings=FALSE)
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

# DiffBind 直接绘图，每种设备各调用一次。
draw_pair <- function(stem, draw) {
  for (ext in c("png","pdf")) {
    path <- file.path(out, paste0(stem,".",ext))
    if (ext=="png") png(path, width=8, height=7, units="in", res=300) else pdf(path, width=8, height=7)
    tryCatch(draw(), finally=dev.off())
  }
}
