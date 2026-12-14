# 从本地项目根目录运行。这里只放跨步骤设置、固定路径和保存图形的工具。
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(qs2)
})
set.seed(1001)
options(future.globals.maxSize = 24 * 1024^3)

objects <- "data/processed/rds"
qc_dir <- "results/01_qc"
cluster_dir <- "results/02_global_clustering"
marker_dir <- "results/03_markers"
annotation_dir <- "results/04_annotation"
proportion_dir <- "results/05_proportion"
for (path in c(objects, qc_dir, cluster_dir, marker_dir, annotation_dir, proportion_dir, "logs")) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}

# 每次注释和统计都按样本名读取当前分组，保留两套流程所用的列名。
sample_groups <- function(obj, required = TRUE) {
  samples <- read.delim("config/samples.tsv", colClasses = "character")
  groups <- samples$group[match(obj$orig.ident, samples$sample)]
  if (anyDuplicated(samples$sample) || (required && (anyNA(groups) || any(!nzchar(trimws(groups)))))) {
    stop("请在 config/samples.tsv 为每个样本填写唯一分组。")
  }
  order <- unique(c(intersect(names(group_cols), groups), groups))
  obj$group <- factor(groups, levels = order)
  obj$sample <- factor(obj$orig.ident, levels = samples$sample)
  obj$samples <- obj$sample
  obj
}

palette_cfg <- yaml::read_yaml("config/palette.yaml")
npg <- unlist(palette_cfg$categorical, use.names = FALSE)
group_cols <- unlist(palette_cfg$groups)
sequential <- unlist(palette_cfg$sequential)
# 固定前十色，再按需扩展。给定的名称映射优先于类别顺序。
npg_colors <- function(labels, mapping = palette_cfg$cell_types) {
  n <- length(labels)
  extra <- max(0, n - length(npg))
  colors <- c(npg, grDevices::colorRampPalette(npg)(2 * extra + 1)[2 * seq_len(extra)])
  colors <- setNames(colors[seq_len(n)], labels)
  fixed <- intersect(names(mapping), labels)
  if (length(fixed)) colors[fixed] <- unlist(mapping[fixed])
  colors
}
# 新标签只追加颜色，已有标签换序或取子集时颜色保持不变。
project_colors <- function(labels, key = "cell_types") {
  cfg <- yaml::read_yaml("config/palette.yaml")
  saved <- cfg[[key]]
  missing <- setdiff(labels, names(saved))
  if (length(missing)) {
    keys <- c(names(saved), missing)
    saved <- as.list(npg_colors(keys, saved))
    cfg[[key]] <- saved
    yaml::write_yaml(cfg, "config/palette.yaml")
  }
  unlist(saved[labels])
}
options(
  ggplot2.discrete.colour = function(...) discrete_scale("colour", palette = function(n) unname(npg_colors(seq_len(n))), ...),
  ggplot2.discrete.fill = function(...) discrete_scale("fill", palette = function(n) unname(npg_colors(seq_len(n))), ...)
)
save_plot <- function(plot, stem, width = 8, height = 6, aliases = character()) {
  for (ext in c(".png", ".pdf")) {
    ggsave(paste0(stem, ext), plot, width = width, height = height, dpi = 300,
           limitsize = FALSE, bg = "white")
    for (alias in aliases) file.copy(paste0(stem, ext), paste0(alias, ext), overwrite = TRUE)
  }
}

# 过滤前后使用同一套图，便于对照。
plot_qc <- function(obj, stage) {
  fields <- c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.hb", "log10GenesPerUMI")
  stem <- function(name) file.path(qc_dir, paste0("QC_", name, "_", stage))
  colors <- npg_colors(levels(Idents(obj)))
  save_plot(VlnPlot(obj, features = fields, ncol = 5, pt.size = 0.1, cols = colors), stem("violin"), 16, 5)
  save_plot(FeatureScatter(obj, "nCount_RNA", "nFeature_RNA", cols = colors), stem("scatter_gene_umi"), 10, 5)
  save_plot(FeatureScatter(obj, "nCount_RNA", "percent.mt", cols = colors), stem("scatter_mt"), 10, 5)
  rotate <- theme(axis.text.x = element_text(angle = 45, hjust = 1))
  p <- ggplot(obj[[]], aes(orig.ident)) + geom_bar() + theme_classic() + rotate
  save_plot(p, stem("cells_per_sample"), 10, 5)
  if ("doublet_class" %in% names(obj[[]])) {
    p <- ggplot(obj[[]], aes(orig.ident, fill = doublet_class)) + geom_bar(position = "fill") +
      scale_y_continuous(labels = scales::percent) + theme_classic() + rotate
    save_plot(p, stem("doublet_ratio"), 10, 5)
  }
  if ("Contamination" %in% names(obj[[]])) {
    save_plot(VlnPlot(obj, "Contamination", group.by = "orig.ident", pt.size = 0, cols = colors) + rotate,
              stem("contamination"), 10, 5)
  }
}

# PCA 拐点只作参考，实际用哪些主成分由聚类脚本指定。
save_elbow <- function(sc, folder, prefix = "PCA_elbow") {
  variance <- Stdev(sc, reduction = "pca")^2
  pct <- variance / sum(variance) * 100
  stats <- data.frame(pc = seq_along(pct), variance, variance_percent = pct,
                      cumulative_percent = cumsum(pct))
  scree <- nFactors::nScree(x = variance)
  selected <- data.frame(method = c("PCAtools", "nFactors_noc", "nFactors_naf"),
    pc = c(PCAtools::findElbowPoint(pct), scree$Components$noc, scree$Components$naf))
  write.csv(stats, file.path(folder, paste0(prefix, "_variance.csv")), row.names = FALSE)
  write.csv(selected, file.path(folder, paste0(prefix, "_selection.csv")), row.names = FALSE)
  p <- ggplot(stats, aes(pc, variance_percent)) +
    geom_line(linewidth = 0.55, color = "#4D4D4D") + geom_point(size = 1.6, color = "#4D4D4D") +
    geom_vline(data = selected, aes(xintercept = pc, colour = method, linetype = method), linewidth = 0.7) +
    scale_colour_manual(values = setNames(npg[1:3], selected$method)) +
    labs(x = "Principal component", y = "Explained variance (%)", color = NULL, linetype = NULL,
         title = "PCA variance and automatic elbow",
         subtitle = paste0("PCAtools recommendation: PC", selected$pc[1])) +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5), plot.subtitle = element_text(hjust = 0.5))
  save_plot(p, file.path(folder, prefix))
}

# 标注表只刷新 top_markers。重新聚类后需逐行复核旧标签。
write_annotation_sheet <- function(ids, markers, path, key = "cluster", label = "cell_type", top_n = 10L) {
  sheet <- data.frame(id = as.character(ids), type = "", top_markers = "")
  names(sheet)[1:2] <- c(key, label)
  if (nrow(markers)) {
    top <- vapply(split(markers$gene, markers$cluster), function(x) {
      paste(head(unique(x), top_n), collapse = ";")
    }, character(1))
    sheet$top_markers <- unname(top[sheet[[key]]])
  }
  if (file.exists(path)) {
    old <- read.csv(path, colClasses = "character")
    stopifnot(all(c(key, label) %in% names(old)), !anyDuplicated(old[[key]]))
    sheet[[label]] <- old[[label]][match(sheet[[key]], old[[key]])]
  }
  write.csv(sheet, path, row.names = FALSE, na = "")
  message("请逐群核对并填写 ", path)
}

# 两个比例步骤沿用相同的桑基图。宽度按细胞数，颜色按目标细胞类型。
plot_sankey <- function(group, cell_type, colors, label, min_count, stem) {
  if (!requireNamespace("ggalluvial", quietly = TRUE)) {
    warning("未安装 ggalluvial，跳过桑基图。")
    return(invisible(NULL))
  }
  flows <- as.data.frame(table(Source = group, Target = cell_type))
  flows <- flows[flows$Freq >= min_count, ]
  if (!nrow(flows)) {
    warning("没有达到最小细胞数的连线，跳过 ", stem)
    return(invisible(NULL))
  }
  p <- ggplot(flows, aes(axis1 = Source, axis2 = Target, y = Freq)) +
    ggalluvial::geom_alluvium(aes(fill = Target), width = 1 / 12, alpha = 0.85) +
    ggalluvial::geom_stratum(width = 1 / 12, fill = "grey95", color = "grey45") +
    ggalluvial::stat_stratum(geom = "text", aes(label = after_stat(stratum)), size = 3) +
    scale_x_discrete(limits = c("group", label), expand = c(0.08, 0.08)) +
    scale_fill_manual(values = colors) + theme_bw() +
    theme(axis.title = element_blank(), axis.text.y = element_blank(),
          axis.ticks = element_blank(), panel.grid = element_blank())
  save_plot(p, stem, 12, 8)
}
