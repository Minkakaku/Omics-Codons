source("00-workflow/standard_Seurat/00_setup.R")

# 平台识别与 Visium HD 输入
# 本文件只负责识别 Space Ranger/Xenium 目录、读取样本表和合并样本。

# 接受样本目录或直接的 outs/；如果子目录 outs/ 存在则自动进入。
resolve_outs_dir <- function(path) {
  path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  candidate <- file.path(path, "outs")
  # basename(path) 会提取路径的最后一层文件夹名
  if (basename(path) == "outs" || !dir.exists(candidate)) path else candidate
}

# 根据官方输出文件结构区分 Visium HD、Xenium 和普通 Visium。
detect_spatial_platform <- function(path) {
  outs <- resolve_outs_dir(path)
  binned <- file.path(outs, "binned_outputs")
  xenium_files <- c(
    "cell_feature_matrix.h5", "cells.csv.gz",
    "transcripts.csv.gz", "transcripts.zarr.zip"
  )

  if (dir.exists(binned) &&
      any(grepl("^square_[0-9]+um$", list.files(binned)))) {
    return("visium_hd")
  }
  if (any(file.exists(file.path(outs, xenium_files)))) return("xenium")
  if (dir.exists(file.path(outs, "spatial")) &&
      file.exists(file.path(outs, "filtered_feature_bc_matrix.h5"))) {
    return("visium")
  }
  "unknown"
}

# 读取样本、分组和 Space Ranger 路径；相对路径以项目目录为起点。
read_spatial_sample_sheet <- function(path = SAMPLE_SHEET_PATH) {
  sheet <- read.delim(path, colClasses = "character", check.names = FALSE, stringsAsFactors = FALSE)
  required <- c("sample", "group", "spaceranger_dir")
  if (!all(required %in% names(sheet))) {
    stop(
      "samples.tsv requires: ", paste(required, collapse = ", "),
      call. = FALSE
    )
  }
  if (!nrow(sheet) || anyNA(sheet[required]) || any(!nzchar(as.matrix(sheet[required]))) ||
      anyDuplicated(sheet$sample) || any(grepl("[/\\\\]", sheet$sample))) {
    stop("请填写完整的样本表，每张切片使用唯一的样本名。")
  }
  if ("input_mode" %in% names(sheet) && any(!is.na(sheet$input_mode) & !sheet$input_mode %in% c("", "bins"))) {
    stop("此路线读取方形 bins。分割单元请使用 Scanpy 路线。")
  }
  is_absolute <- grepl("^([A-Za-z]:[/\\\\]|/)", sheet$spaceranger_dir)
  sheet$spaceranger_dir[!is_absolute] <- file.path(
    PROJECT_DIR,
    sheet$spaceranger_dir[!is_absolute]
  )
  sheet
}

# 在加载大矩阵前记录每个样本的平台判定，防止误把 Xenium 混入主流程。
audit_sample_platforms <- function(sheet) {
  data.frame(
    sample = sheet$sample,
    spaceranger_dir = sheet$spaceranger_dir,
    detected_platform = vapply(
      sheet$spaceranger_dir, detect_spatial_platform, character(1)
    ),
    stringsAsFactors = FALSE
  )
}

# 读取一个样本的 Space Ranger binned output，并选择 对应的空间 assay。
load_visium_hd_sample <- function(sample_row) {
  sample_name <- as.character(sample_row[["sample"]])
  group_name <- as.character(sample_row[["group"]])
  outs_dir <- resolve_outs_dir(sample_row[["spaceranger_dir"]])
  detected <- detect_spatial_platform(outs_dir)

  if (detected != "visium_hd") {
    stop(
      sample_name, " detected as ", detected,
      "; this formal entry expects Visium HD.",
      call. = FALSE
    )
  }

  obj <- Seurat::Load10X_Spatial(
    data.dir = outs_dir,
    bin.size = VISIUM_HD$bin_size,
    slice = sample_name
  )
  Seurat::DefaultAssay(obj) <- VISIUM_HD$assay
  obj[[VISIUM_HD$sample_col]] <- sample_name
  obj[[VISIUM_HD$group_col]] <- group_name
  obj$platform <- PLATFORM

  # 加样本前缀保证合并后每个 bin 的条形码唯一。
  Seurat::RenameCells(obj, add.cell.id = sample_name)
}

# 按样本表逐行加载，返回以样本名命名的 Seurat 对象列表。
load_visium_hd_samples <- function(sheet) {
  objects <- lapply(seq_len(nrow(sheet)), function(i) {
    load_visium_hd_sample(sheet[i, , drop = FALSE])
  })
  names(objects) <- sheet$sample
  objects
}

# 合并已经完成 QC 过滤的对象；单样本直接返回原对象。
merge_spatial_samples <- function(objects) {
  if (length(objects) == 1) return(objects[[1]])
  merged <- merge(objects[[1]], y = objects[-1], merge.data = TRUE)
  SeuratObject::JoinLayers(merged, assay = VISIUM_HD$assay)
}

# Visium HD bin 质量控制
#空间 bin 不是 Xenium 分割细胞，因此这里检查表达复杂度和组织覆盖，不做细胞边界 QC。

# 返回当前 assay 对应的 Seurat metadata 列名。
spatial_qc_columns <- function(assay = VISIUM_HD$assay) {
  list(
    feature = paste0("nFeature_", assay),
    count = paste0("nCount_", assay),
    mt = "percent.mt",
    ribo = "percent.ribo",
    complexity = "log10GenesPerUMI"
  )
}

# 计算线粒体、核糖体比例和每个 UMI 对应的基因复杂度。
add_spatial_qc <- function(obj, assay = VISIUM_HD$assay) {
  Seurat::DefaultAssay(obj) <- assay
  cols <- spatial_qc_columns(assay)
  obj[[cols$mt]] <- Seurat::PercentageFeatureSet(
    obj, pattern = QC_FEATURE_PATTERNS$mitochondrial
  )
  obj[[cols$ribo]] <- Seurat::PercentageFeatureSet(
    obj, pattern = QC_FEATURE_PATTERNS$ribosomal
  )
  meta <- obj[[]]
  obj[[cols$complexity]] <-
    log10(pmax(meta[[cols$feature]], 1)) /
    log10(pmax(meta[[cols$count]], 2))
  obj
}

# 生成默认阈值，并用 qc_thresholds_Seurat.tsv 中的逐样本设置覆盖。
read_qc_thresholds <- function(sheet, path = QC_THRESHOLD_PATH) {
  thresholds <- data.frame(
    sample = sheet$sample,
    nFeature_min = QC_DEFAULT$nFeature_min,
    nFeature_max = QC_DEFAULT$nFeature_max,
    nCount_min = QC_DEFAULT$nCount_min,
    nCount_max = QC_DEFAULT$nCount_max,
    percent_mt_max = QC_DEFAULT$percent_mt_max,
    log10GenesPerUMI_min = QC_DEFAULT$log10GenesPerUMI_min,
    stringsAsFactors = FALSE
  )
  if (!file.exists(path)) return(thresholds)

  custom <- read.delim(path, colClasses = c(sample = "character"), stringsAsFactors = FALSE, na.strings = c("", "NA"))
  if (anyDuplicated(custom$sample)) stop("阈值表中有重复样本。")
  value_cols <- setdiff(names(thresholds), "sample")
  for (i in seq_len(nrow(custom))) {
    idx <- match(custom$sample[i], thresholds$sample)
    if (is.na(idx)) next
    for (column in intersect(value_cols, names(custom))) {
      value <- custom[[column]][i]
      if (!is.na(value)) thresholds[[column]][idx] <- value
    }
  }
  thresholds
}

# 使用显式逻辑向量过滤一个样本，避免动态 eval(parse())。
filter_visium_hd_sample <- function(obj, threshold) {
  cols <- spatial_qc_columns()
  meta <- obj[[]]
  keep <-
    meta[[cols$feature]] >= threshold$nFeature_min &
    meta[[cols$feature]] <= threshold$nFeature_max &
    meta[[cols$count]] >= threshold$nCount_min &
    meta[[cols$count]] <= threshold$nCount_max &
    meta[[cols$mt]] <= threshold$percent_mt_max &
    meta[[cols$complexity]] >= threshold$log10GenesPerUMI_min
  if (!any(keep, na.rm = TRUE)) stop("样本 ", threshold$sample, " 过滤后无剩余 bin，请检查阈值。")
  subset(obj, cells = rownames(meta)[which(keep)])
}

# 汇总过滤前后 bin 数量和主要 QC 指标。
spatial_qc_summary <- function(obj, sample_name, stage) {
  cols <- spatial_qc_columns()
  meta <- obj[[]]
  data.frame(
    sample = sample_name,
    stage = stage,
    bins = ncol(obj),
    median_nFeature = median(meta[[cols$feature]], na.rm = TRUE),
    median_nCount = median(meta[[cols$count]], na.rm = TRUE),
    median_percent_mt = median(meta[[cols$mt]], na.rm = TRUE),
    median_percent_ribo = median(meta[[cols$ribo]], na.rm = TRUE),
    median_log10GenesPerUMI = median(
      meta[[cols$complexity]], na.rm = TRUE
    )
  )
}

# 绘制单样本过滤前/后 QC 分布；超大对象只抽样用于作图。
save_spatial_qc_plot <- function(obj, sample_name, stage) {
  cols <- spatial_qc_columns()
  plot_obj <- if (ncol(obj) > 100000) {
    subset(obj, downsample = 100000)
  } else {
    obj
  }

  stem <- paste0(sample_name, "_", stage, "_QC")
  panels <- lapply(unlist(cols, use.names = FALSE), function(field) {
    qc_violin(Seurat::Idents(plot_obj), plot_obj[[field, drop = TRUE]],
              paste0(stem, "/", field), field)
  })
  p <- patchwork::wrap_plots(panels, ncol = 5, guides = "collect") +
    patchwork::plot_annotation(title = paste(sample_name, stage))

  save_plot(
    p, file.path(QC_DIR, stem),
    width = 18, height = 5
  )
}

# 对所有样本执行 QC、保存图表，并返回过滤后的对象列表。
run_visium_hd_qc <- function(objects, sheet) {
  thresholds <- read_qc_thresholds(sheet)
  if (!file.exists(QC_THRESHOLD_PATH)) save_table(thresholds, QC_THRESHOLD_PATH)
  filtered <- vector("list", length(objects))
  names(filtered) <- names(objects)
  summaries <- list()

  for (sample_name in names(objects)) {
    obj <- add_spatial_qc(objects[[sample_name]])
    save_spatial_qc_plot(obj, sample_name, "before_filter")
    summaries[[length(summaries) + 1]] <-
      spatial_qc_summary(obj, sample_name, "before_filter")

    threshold <- thresholds[
      match(sample_name, thresholds$sample), , drop = FALSE
    ]
    obj <- filter_visium_hd_sample(obj, threshold)
    save_spatial_qc_plot(obj, sample_name, "after_filter")
    summaries[[length(summaries) + 1]] <-
      spatial_qc_summary(obj, sample_name, "after_filter")
    filtered[[sample_name]] <- obj
  }

  save_table(do.call(rbind, summaries), file.path(QC_DIR, "QC_summary.csv"))
  save_table(
    thresholds,
    file.path(QC_DIR, "QC_thresholds_used.csv")
  )
  filtered
}

sheet <- read_spatial_sample_sheet()

# 先写平台审计表，再加载大表达矩阵。
platform_table <- audit_sample_platforms(sheet)
save_table(
  platform_table,
  file.path(QC_DIR, "Platform_detection.csv")
)
if (any(platform_table$detected_platform != PLATFORM)) {
  stop(
    "All formal inputs must be detected as visium_hd. See ",
    file.path(QC_DIR, "Platform_detection.csv"), ".",
    call. = FALSE
  )
}

# 逐样本过滤后再合并，避免把未过滤对象错误并入。
objects <- load_visium_hd_samples(sheet)
objects <- run_visium_hd_qc(objects, sheet)
merged <- merge_spatial_samples(objects)
save_object(merged, OBJECT_QC)

save_results_note(
  file.path(QC_DIR, "README_results_CN.md"),
  c(
    "# Visium HD QC 结果说明",
    "",
    "- 输入：Space Ranger outs/ 或其上级样本目录。",
    paste0(
      "- 平台：Visium HD；bin size = ",
      VISIUM_HD$bin_size,
      " µm；assay = ", VISIUM_HD$assay, "。"
    ),
    "- Platform_detection.csv 记录每个样本的平台判定。",
    "- QC_summary.csv 记录过滤前后 bin 数和主要 QC 指标。",
    "- QC_thresholds_used.csv 记录本次实际使用的逐样本阈值。",
    "- 每个 QC 图同时保存 600 dpi PNG 和矢量 PDF。"
  )
)
