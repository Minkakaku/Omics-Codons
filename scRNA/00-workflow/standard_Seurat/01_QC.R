# 逐样本读取 10x 矩阵，计算质控指标，输出过滤前对象和待确认阈值表。
source("00-workflow/standard_Seurat/00_setup.R")

min_cells <- 3
min_features <- 200
min_sample_cells <- 1000
run_doublet <- TRUE
run_decontx <- TRUE
qc_seed <- 1001L
reuse_qc_cache <- TRUE  # 设为 FALSE 可强制重算全部样本
cache_dir <- file.path(objects, "qc_samples")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
thresholds <- data.frame(
  nFeature_RNA_min = 300, nFeature_RNA_max = 10000, percent_mt_max = 10,
  percent_hb_max = 1, nCount_RNA_max = 60000, log10GenesPerUMI_min = 0.8,
  keep_singlet_only = TRUE, contamination_max = 0.2
)

# 样本表为空时优先发现 Cell Ranger 的 H5，其次为 MTX 目录。分组留待人工填写。
samples <- read.delim("config/samples.tsv", colClasses = "character", check.names = FALSE)
if (!nrow(samples)) {
  inputs <- c(list.files("00-data/raw", "^filtered_feature_bc_matrix[.]h5$", recursive = TRUE, full.names = TRUE),
              list.dirs("00-data/raw", recursive = TRUE))
  inputs <- inputs[basename(dirname(inputs)) == "outs" &
                   basename(inputs) %in% c("filtered_feature_bc_matrix.h5", "filtered_feature_bc_matrix")]
  if (!length(inputs)) stop("请填写 config/samples.tsv，或将 Cell Ranger 数据放入 00-data/raw/。")
  ids <- basename(dirname(dirname(inputs)))
  samples <- data.frame(sample = ids, group = "", input = inputs)
  samples <- samples[!duplicated(samples$sample), ]
  write.table(samples, "config/samples.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
}
stopifnot(all(c("sample", "group", "input") %in% names(samples)), !anyNA(samples$sample),
          !anyDuplicated(samples$sample), all(nzchar(trimws(samples$sample))), all(file.exists(samples$input)))

hb_pattern <- "^(HBA[0-9]*|HBB|HBD|HBE[0-9]*|HBG[0-9]*|HBM|HBQ[0-9]*|HBZ|Hba-[[:alnum:]]+|Hbb-[[:alnum:]]+|Hba[0-9]*|Hbb[0-9]*|Hbd|Hbe[0-9]*|Hbg[0-9]*|Hbm|Hbq[0-9]*|Hbz)$"
objects_by_sample <- list()
for (i in seq_len(nrow(samples))) {
  id <- samples$sample[i]
  path <- samples$input[i]
  if (grepl("[/\\\\]", id) || id %in% c(".", "..")) stop("sample 只能填样本名称。")
  cache <- file.path(cache_dir, paste0(id, ".qs2"))
  files <- if (dir.exists(path)) list.files(path, full.names = TRUE) else path
  cache_key <- list(input = file.info(normalizePath(files))[, c("size", "mtime")],
                    min_cells = min_cells, min_features = min_features, min_sample_cells = min_sample_cells,
                    doublet = run_doublet, decontx = run_decontx, seed = qc_seed + i - 1L)
  if (reuse_qc_cache && file.exists(cache)) {
    obj <- qs_read(cache)
    if (identical(obj@misc$qc_input, cache_key)) {
      message("复用 ", cache)
      objects_by_sample[[id]] <- obj
      next
    }
  }
  # 避免复用前面样本的缓存时改变后面样本的随机结果。
  set.seed(cache_key$seed)
  message("读取 ", id)
  counts <- if (dir.exists(path)) Read10X(path) else Read10X_h5(path)
  if (is.list(counts)) counts <- if ("Gene Expression" %in% names(counts)) counts[["Gene Expression"]] else counts[[1]]
  obj <- CreateSeuratObject(counts, project = id, min.cells = min_cells, min.features = min_features)
  if (ncol(obj) < min_sample_cells) {
    warning("样本细胞数不足，跳过 ", id)
    next
  }
  obj$orig.ident <- id
  obj$sample <- id
  obj$samples <- id
  obj$group <- samples$group[i]
  mito <- if (any(grepl("^MT-", rownames(obj)))) "^MT-" else if (any(grepl("^mt-", rownames(obj)))) "^mt-" else "^[Mm][Tt]-"
  obj$percent.mt <- PercentageFeatureSet(obj, pattern = mito)
  obj$percent.hb <- PercentageFeatureSet(obj, pattern = hb_pattern)
  obj$log10GenesPerUMI <- ifelse(obj$nCount_RNA > 1, log10(obj$nFeature_RNA) / log10(obj$nCount_RNA), NA_real_)

  if (run_doublet) {
    obj <- NormalizeData(obj, verbose = FALSE)
    obj <- FindVariableFeatures(obj, nfeatures = 3000, verbose = FALSE)
    sce <- scDblFinder::scDblFinder(as.SingleCellExperiment(obj))
    obj$doublet_class <- sce$scDblFinder.class
    obj$doublet_score <- sce$scDblFinder.score
  }
  if (run_decontx) {
    decont <- celda::decontX(GetAssayData(obj, assay = "RNA", layer = "counts"))
    obj$Contamination <- decont$contamination
  }
  obj@misc$qc_input <- cache_key
  qs_save(obj, cache)
  objects_by_sample[[id]] <- obj
}
# Report post-screening counts for loaded samples. Skipped samples have NA counts.
dir.create(result_dirs$data, recursive = TRUE, showWarnings = FALSE)
input_summary <- samples[c("sample", "group")]
input_summary$cells_after_preselection <- vapply(objects_by_sample, ncol, numeric(1))[samples$sample]
input_summary$status <- ifelse(is.na(input_summary$cells_after_preselection), "skipped", "loaded")
write.csv(input_summary, file.path(result_dirs$data, "Seurat_input_summary.csv"), row.names = FALSE)
if (!length(objects_by_sample)) stop("所有样本均低于 min_sample_cells，请核对样本。")
sc <- objects_by_sample[[1]]
if (length(objects_by_sample) > 1) {
  sc <- merge(sc, y = objects_by_sample[-1], add.cell.ids = names(objects_by_sample))
}
rm(objects_by_sample)
sc <- sample_groups(sc, required = FALSE)
qs_save(sc, file.path(objects, "00.sc_before_QC_merged.qs2"))

# 根据本轮数据刷新统计列，已确认的阈值按样本名保留。
summary_rows <- lapply(split(sc[[]], sc$orig.ident, drop = TRUE), function(x) {
  q <- function(v, p, digits = 2) round(quantile(v, p, na.rm = TRUE, names = FALSE), digits)
  row <- data.frame(sample = x$orig.ident[1], cells_before_qc = nrow(x),
    obs_nFeature_RNA_p01 = q(x$nFeature_RNA, .01), obs_nFeature_RNA_p99 = q(x$nFeature_RNA, .99),
    obs_nCount_RNA_p99 = q(x$nCount_RNA, .99), obs_percent_mt_p95 = q(x$percent.mt, .95),
    obs_percent_hb_p95 = q(x$percent.hb, .95), obs_log10GenesPerUMI_p01 = q(x$log10GenesPerUMI, .01, 3))
  if (run_decontx) {
    for (p in c(50, 75, 95, 99)) row[[paste0("obs_contamination_p", p)]] <- q(x$Contamination, p / 100, 4)
  }
  cbind(row, thresholds)
})
sheet <- do.call(rbind, summary_rows)
file <- "config/qc_thresholds.csv"
if (file.exists(file)) {
  old <- read.csv(file, colClasses = c(sample = "character"))
  stopifnot(!anyDuplicated(old$sample))
  idx <- match(sheet$sample, old$sample)
  cols <- intersect(names(thresholds), names(old))
  sheet[!is.na(idx), cols] <- old[idx[!is.na(idx)], cols]
}
write.csv(sheet, file, row.names = FALSE)

dir.create(result_dirs$qc, recursive = TRUE, showWarnings = FALSE)
plot_qc(sc, "before", result_dirs$qc)
message("请检查 config/qc_thresholds.csv，确认后再过滤。")
