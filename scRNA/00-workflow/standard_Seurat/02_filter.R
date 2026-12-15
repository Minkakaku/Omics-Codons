# 确认 config/qc_thresholds.csv 后执行。每个细胞使用所属样本的阈值。
source("00-workflow/standard_Seurat/00_setup.R")
filter_dir <- result_dirs$filter
dir.create(filter_dir, recursive = TRUE, showWarnings = FALSE)
sc <- qs_read(file.path(objects, "00.sc_before_QC_merged.qs2"))
thresholds <- read.csv("config/qc_thresholds.csv", colClasses = c(sample = "character"))
stopifnot(!anyDuplicated(thresholds$sample), all(sc$orig.ident %in% thresholds$sample))
th <- thresholds[match(sc$orig.ident, thresholds$sample), ]
limits <- c("nFeature_RNA_min", "nFeature_RNA_max", "percent_mt_max", "percent_hb_max",
            "nCount_RNA_max", "log10GenesPerUMI_min", "contamination_max")
if (anyNA(th[limits]) || !all(vapply(th[limits], is.numeric, logical(1)))) {
  stop("请检查 config/qc_thresholds.csv 中的数值阈值。")
}
flag <- tolower(trimws(as.character(th$keep_singlet_only)))
if (!all(flag %in% c("true", "t", "1", "yes", "y", "false", "f", "0", "no", "n"))) {
  stop("请确认 keep_singlet_only 列为 TRUE 或 FALSE。")
}
checks <- data.frame(
  nFeature_min = sc$nFeature_RNA > th$nFeature_RNA_min,
  nFeature_max = sc$nFeature_RNA < th$nFeature_RNA_max,
  percent_mt = sc$percent.mt < th$percent_mt_max,
  percent_hb = sc$percent.hb < th$percent_hb_max,
  nCount_max = sc$nCount_RNA < th$nCount_RNA_max,
  complexity = sc$log10GenesPerUMI > th$log10GenesPerUMI_min
)
if ("doublet_class" %in% names(sc[[]])) {
  checks$singlet <- !flag %in% c("true", "t", "1", "yes", "y") | sc$doublet_class == "singlet"
}
if ("Contamination" %in% names(sc[[]])) {
  sc$qc_contamination_max <- th$contamination_max
  checks$contamination <- !is.finite(th$contamination_max) | sc$Contamination < th$contamination_max
}
checks[is.na(checks)] <- FALSE
pass <- colSums(checks)
criteria <- data.frame(criterion = names(pass), pass_cells = pass,
                       fail_cells = ncol(sc) - pass, pass_pct = round(100 * pass / ncol(sc), 1))
write.csv(criteria, file.path(filter_dir, "QC_filter_criteria_pass_rate.csv"), row.names = FALSE)

before <- table(sc$orig.ident)
keep <- rowSums(checks) == ncol(checks)
if (!any(keep)) stop("没有细胞通过过滤，请核对阈值。")
sc <- sample_groups(sc[, keep], required = FALSE)
after <- table(factor(sc$orig.ident, levels = names(before)))
retention <- data.frame(sample = names(before), cells_before = as.integer(before),
                        cells_after = as.integer(after), retention_pct = round(100 * as.numeric(after / before), 1))
write.csv(retention, file.path(filter_dir, "QC_filter_retention_by_sample.csv"), row.names = FALSE)
write.csv(retention, file.path(filter_dir, "QC_predicted_retention_current_thresholds.csv"), row.names = FALSE)
qs_save(sc, file.path(objects, "01.sc_after_QC_merged.qs2"))

plot_qc(sc, "after", filter_dir)
