source("00-workflow/standard_Seurat/00_setup.R")

# 应用人工 cluster→cell_type 映射，并保存实际使用的映射表。
apply_spatial_annotation <- function(obj, path = ANNOTATION_PATH) {
  if (!file.exists(path)) {
    write_annotation_template(obj, path)
    stop("Edit ", path, " and run the annotation step again.", call. = FALSE)
  }

  mapping <- read.delim(path, colClasses = "character", strip.white = TRUE)
  if (anyDuplicated(mapping$cluster)) stop("注释表含重复 cluster。")
  if (any(is.na(mapping$cell_type) | mapping$cell_type == "")) {
    stop("Fill every cell_type in ", path, " before annotation.", call. = FALSE)
  }

  obj$cell_type <- mapping$cell_type[
    match(as.character(obj$cluster_full), as.character(mapping$cluster))
  ]
  if (any(is.na(obj$cell_type))) {
    stop("Some cluster_full values are missing from ", path, ".", call. = FALSE)
  }

  Seurat::Idents(obj) <- "cell_type"
  save_table(
    mapping[mapping$cluster %in% obj$cluster_full, , drop = FALSE],
    file.path(ANNOTATION_DIR, "Cluster_celltype_mapping.csv")
  )
  obj
}

# 优先使用完整 bins 的投射 UMAP；非 sketch 对象使用聚类阶段记录的 UMAP。
default_annotation_reduction <- function(obj) {
  settings <- obj@misc$spatial_pipeline
  reduction <- settings$full_umap %||% "umap"
  if (reduction %in% Seurat::Reductions(obj)) reduction else "umap"
}

# 保存以生物学标签显示的完整数据 UMAP。
save_annotation_umap <- function(obj) {
  reduction <- default_annotation_reduction(obj)
  p <- npg_dimplot(
    obj,
    reduction = reduction,
    group.by = "cell_type",
    label = TRUE,
    repel = TRUE,
    raster = FALSE
  ) + ggplot2::coord_fixed()

  save_plot(
    p,
    file.path(ANNOTATION_DIR, "UMAP_cell_type"),
    width = 10,
    height = 8
  )
}

obj <- readRDS(OBJECT_CLUSTERED)
obj <- apply_spatial_annotation(obj)
save_object(obj, OBJECT_ANNOTATED)
save_annotation_umap(obj)

# 按样本、分组和注释汇总；这里只做描述，不把 bins 当作重复检验。
meta <- obj[[]]
summary <- dplyr::count(
  meta,
  dplyr::across(dplyr::all_of(c(
    VISIUM_HD$sample_col,
    VISIUM_HD$group_col,
    "cell_type"
  ))),
  name = "bins"
)
save_table(
  summary,
  file.path(ANNOTATION_DIR, "Annotation_bin_counts.csv")
)

save_results_note(
  file.path(ANNOTATION_DIR, "README_results_CN.md"),
  c(
    "# Visium HD 人工注释结果说明",
    "",
    paste0("- 输入对象：", OBJECT_CLUSTERED, "。"),
    paste0("- 人工映射表：", ANNOTATION_PATH, "。"),
    "- Cluster_celltype_mapping.csv 保存 cluster 到细胞类型的映射。",
    "- Annotation_bin_counts.csv 保存各样本、分组和标签的空间 bin 数。",
    "- UMAP_cell_type.png/.pdf 使用完整投射 UMAP。",
    "-空间 bin 不等同于单细胞；标签应结合 marker 和组织位置复核。"
  )
)
