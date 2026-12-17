# 每次分析只在这里指定母群。相同目标复用同一份注释表和结果目录。
target <- character(0)  # 填写本项目已注释的一个或多个 cell_type 名称
target <- trimws(target)
if (!length(target) || anyNA(target) || any(!nzchar(target))) {
  stop("请先在 00_target.R 的 target 中填写母群名称。", call. = FALSE)
}
source("00-workflow/standard_Seurat/00_setup.R")
name <- gsub("[^[:alnum:]_-]+", "_", paste(target, collapse = "_"))
out <- file.path(result_dirs$subcluster, name)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
sheet <- paste0("config/subcluster_annotation_", name, ".csv")
clustered <- file.path(objects, paste0("06.", name, ".subcluster_clustered.qs2"))
markers_file <- file.path(objects, paste0("07.", name, ".subcluster_markers.qs2"))
annotated <- file.path(objects, paste0("08.", name, ".subcluster_annotated.qs2"))
