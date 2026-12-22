# 在项目根目录运行。每个编号脚本只加载这一份设置和通用绘图代码。
suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})
cfg <- yaml::read_yaml("config/Seurat.yaml")
palette_config <- yaml::read_yaml("config/palette.yaml")
violin_style <- palette_config$violin
source("00-workflow/standard_Seurat/violin.R")
HONGF_NPG <- unlist(palette_config$categorical)
HONGF_NPG_SEQUENTIAL <- unlist(palette_config$sequential)
HONGF_NPG_DIVERGING <- unlist(palette_config$diverging)
SEED <- as.integer(cfg$seed)
set.seed(SEED)
options(future.globals.maxSize = cfg$future_globals_max_size_gb * 1024^3)
PROJECT_DIR <- getwd()
PLATFORM <- "visium_hd"
VISIUM_HD <- cfg$visium_hd
VISIUM_HD$assay <- sprintf("Spatial.%03dum", as.integer(VISIUM_HD$bin_size))
QC_FEATURE_PATTERNS <- cfg$qc_feature_patterns
QC_DEFAULT <- cfg$qc_default
CLUSTER <- cfg$cluster
CLUSTER$regress_vars <- unlist(CLUSTER$regress_vars)
MARKERS <- cfg$markers
MARKERS$assay <- VISIUM_HD$assay
SPATIAL_PLOT <- cfg$spatial_plot
SPATIAL_FEATURES <- unlist(cfg$spatial_features)
BANKSY <- cfg$banksy
BANKSY$use_agf <- isTRUE(BANKSY$use_agf)
RCTD <- cfg$rctd
SPATIAL_STATS <- cfg$spatial_stats
NEIGHBORHOOD <- cfg$neighborhood

SAMPLE_SHEET_PATH <- "config/samples.tsv"
QC_THRESHOLD_PATH <- "config/qc_thresholds_Seurat.tsv"
ANNOTATION_PATH <- "config/cluster_annotation_Seurat.tsv"
REFERENCE_RDS <- file.path("00-data/reference", cfg$reference_rds_name)
OBJECT_QC <- "00-data/processed/01.visium_hd_qc.rds"
OBJECT_CLUSTERED <- "00-data/processed/02.visium_hd_clustered.rds"
OBJECT_ANNOTATED <- "00-data/processed/03.visium_hd_annotated.rds"
OBJECT_RCTD <- "00-data/processed/04.visium_hd_rctd.rds"
OBJECT_BANKSY <- "00-data/processed/05.visium_hd_banksy.rds"
RCTD_RESULT_RDS <- "00-data/processed/04.rctd_results.rds"
QC_DIR <- "01-QC"
CLUSTER_DIR <- "02-Clustering"
MARKER_DIR <- "03-Markers"
ANNOTATION_DIR <- "04-Annotation"
SPATIAL_DIR <- "05-Spatial"
RCTD_DIR <- "06-RCTD"
BANKSY_DIR <- "07-BANKSY_domains"
SPATIAL_STATS_DIR <- "08-Spatial_statistics"
NEIGHBORHOOD_DIR <- "09-Neighborhood"

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0) y else x

# 按固定 NPG 顺序生成分类配色；超过 10 类时从 NPG 锚点扩展。
npg_palette <- function(labels) {
  labels <- as.character(labels)
  colors <- HONGF_NPG
  if (length(labels) > length(colors)) {
    extra_n <- length(labels) - length(colors)
    extra <- grDevices::colorRampPalette(HONGF_NPG)(2L * extra_n + 1L)[seq.int(2L, 2L * extra_n, by = 2L)]
    colors <- c(colors, extra)
  }
  stats::setNames(colors[seq_along(labels)], labels)
}

options(
  ggplot2.discrete.colour = function(...) ggplot2::discrete_scale("colour", palette = function(n) unname(npg_palette(seq_len(n))), ...),
  ggplot2.discrete.fill = function(...) ggplot2::discrete_scale("fill", palette = function(n) unname(npg_palette(seq_len(n))), ...)
)

# 输出带时间戳的运行信息，便于在服务器日志中定位步骤。
log_msg <- function(...) {
  message("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", ...)
}

# 将 Seurat 或其他 R 对象保存到 00-data/processed/。
save_object <- function(obj, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(obj, path)
  log_msg("Saved ", path)
  invisible(path)
}

# 将结果表保存为 UTF-8 CSV；配置模板使用 TSV。
save_table <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (tolower(tools::file_ext(path)) == "tsv") {
    write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, fileEncoding = "UTF-8")
  } else {
    write.csv(x, path, row.names = FALSE, fileEncoding = "UTF-8")
  }
  invisible(path)
}

# 同时保存 600 dpi PNG 和矢量 PDF；正式图只调用这一入口。
save_plot <- function(p, path_no_ext, width = 8, height = 6, dpi = 600) {
  dir.create(dirname(path_no_ext), recursive = TRUE, showWarnings = FALSE)
  if (inherits(p, "patchwork")) {
    p <- p & ggplot2::theme(plot.subtitle = ggplot2::element_blank())
  } else if (inherits(p, "ggplot")) {
    p <- p + ggplot2::labs(subtitle = NULL) + ggplot2::theme(plot.subtitle = ggplot2::element_blank())
  }
  ggplot2::ggsave(
    paste0(path_no_ext, ".png"), p,
    width = width, height = height, dpi = dpi,
    limitsize = FALSE, bg = "white"
  )
  ggplot2::ggsave(
    paste0(path_no_ext, ".pdf"), p,
    width = width, height = height,
    limitsize = FALSE, bg = "white"
  )
  invisible(path_no_ext)
}

# 默认输出非栅格 UMAP，并以标签的稳定顺序应用 NPG 分类色。
npg_dimplot <- function(object, group.by = NULL, ..., raster = FALSE) {
  values <- if (is.null(group.by)) Seurat::Idents(object) else object[[group.by, drop = TRUE]]
  labels <- if (is.factor(values)) levels(droplevels(values)) else sort(unique(as.character(values)))
  Seurat::DimPlot(object, group.by = group.by, ..., raster = raster, cols = npg_palette(labels))
}

# 写入当前分析点的中文结果说明。
save_results_note <- function(path, lines) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, path, useBytes = TRUE)
  invisible(path)
}

# 仅在执行可选分析点时检查其依赖包。
require_optional <- function(package) {
  if (!requireNamespace(package, quietly = TRUE)) {
    stop("Install optional package before this step: ", package, call. = FALSE)
  }
}

# 根据完整 bins 的 cluster_full 生成待填写的注释模板。
write_annotation_template <- function(obj, path = ANNOTATION_PATH) {
  clusters <- sort(unique(as.character(obj$cluster_full)))
  template <- data.frame(cluster = clusters, cell_type = "")
  save_table(template, path)
  invisible(path)
}


# 统一使用 NPG 浅红到深酒红连续表达梯度。
feature_cols <- HONGF_NPG_SEQUENTIAL

# 统一提取空间坐标和 cell_id，兼容 VisiumV2 行名与 FOV 的 cell 列。
spatial_coordinates <- function(obj, image) {
  coords <- Seurat::GetTissueCoordinates(obj[[image]])
  if ("cell" %in% colnames(coords)) {
    cell_id <- as.character(coords$cell)
    coords$cell <- NULL
  } else {
    cell_id <- rownames(coords)
  }
  coords$cell_id <- cell_id
  coords
}

# 合并一个图像的组织坐标和 Seurat metadata，作为空间图支撑表。
spatial_image_table <- function(obj, image, group_by = "cell_type") {
  coords <- spatial_coordinates(obj, image)
  meta <- obj[[]]
  if (!isTRUE(SPATIAL_PLOT$export_full_metadata)) {
    fields <- c(VISIUM_HD$sample_col, VISIUM_HD$group_col, "cluster_full", "cell_type", group_by)
    meta <- meta[, intersect(fields, names(meta)), drop = FALSE]
  }
  meta$cell_id <- rownames(meta)
  dplyr::left_join(coords, meta, by = "cell_id")
}

# 按图像保存注释、RCTD 或 BANKSY 等离散标签的空间分布。
save_spatial_annotation_plots <- function(
  obj,
  group_by = "cell_type",
  output_dir = SPATIAL_DIR,
  stem_prefix = "Spatial"
) {
  for (image in Seurat::Images(obj)) {
    labels <- obj[[group_by, drop = TRUE]]
    labels <- if (is.factor(labels)) levels(droplevels(labels)) else sort(unique(as.character(labels)))
    p <- Seurat::SpatialDimPlot(
      obj,
      images = image,
      group.by = group_by,
      pt.size.factor = SPATIAL_PLOT$point_size_factor,
      cols = npg_palette(labels)
    ) +
      ggplot2::ggtitle(sub("\\.[0-9]{3}um$", "", image))

    save_plot(
      p,
      file.path(
        output_dir,
        paste0(stem_prefix, "_", group_by, "_", image)
      ),
      width = SPATIAL_PLOT$width,
      height = SPATIAL_PLOT$height
    )
    save_table(
      spatial_image_table(obj, image, group_by),
      file.path(
        output_dir,
        paste0(stem_prefix, "_metadata_", image, ".csv")
      )
    )
  }
}

# 按指定图像保存连续基因表达图；q05/q95 降低极端值对色阶的影响。
save_spatial_feature_plots <- function(
  obj,
  features = SPATIAL_FEATURES,
  images = Seurat::Images(obj),
  output_dir = SPATIAL_DIR,
  stem_prefix = "Spatial_features"
) {
  Seurat::DefaultAssay(obj) <- VISIUM_HD$assay
  features <- intersect(features, rownames(obj))
  if (!length(features)) {
    message("没有匹配的空间绘图基因，请检查 config/Seurat.yaml。")
    return(invisible(NULL))
  }

  for (image in images) {
    p <- Seurat::SpatialFeaturePlot(
      obj,
      images = image,
      features = features,
      pt.size.factor = SPATIAL_PLOT$point_size_factor,
      keep.scale = "all",
      min.cutoff = "q05",
      max.cutoff = "q95",
      ncol = 2
    ) +
      patchwork::plot_annotation(
        title = sub("\\.[0-9]{3}um$", "", image)
      ) &
      ggplot2::scale_fill_gradientn(colours = feature_cols)

    save_plot(
      p,
      file.path(output_dir, paste0(stem_prefix, "_", image)),
      width = 12,
      height = max(7, ceiling(length(features) / 2) * 5)
    )
  }
}
