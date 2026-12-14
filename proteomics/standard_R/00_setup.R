cfg <- yaml::read_yaml("config/protein.yaml")
stopifnot(cfg$level %in% c("protein", "PTM"))
root <- file.path("results", cfg$level)
quant_file <- if (nzchar(cfg$matrix)) cfg$matrix else file.path(root, "01_quantification",
  if (cfg$level == "PTM") "Table 1a. MS identified modification site detail.xls" else
  "Table 1a. MS identified protein detail.xls")
# 03–05、07、08 每次读取一个比较，默认为比较表的首行。
if (exists("per_contrast") && per_contrast) {
  contrasts_table <- read.delim("config/contrasts.tsv", colClasses = "character")
  args <- commandArgs(trailingOnly = TRUE)
  i <- if (length(args)) as.integer(args[1]) else 1L
  stopifnot(i >= 1L, i <= nrow(contrasts_table))
  compare <- paste(contrasts_table$Case[i], contrasts_table$Control[i], sep = "-vs-")
  dep_file <- file.path(root, "02_differential", paste0("Table 2. DEPs list of ", compare, ".xls"))
}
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
