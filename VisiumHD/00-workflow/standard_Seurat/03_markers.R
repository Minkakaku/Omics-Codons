source("00-workflow/standard_Seurat/00_setup.R")

# 投射后完整 bins 的 marker 分析
# Seurat Visium HD 官方教程在完整 Spatial assay 和投射 cluster 上找 marker，而不是只分析 sketch assay。

# 按 cluster 分层抽样完整 bins，兼顾代表性和运行速度。
prepare_visium_hd_marker_object <- function(obj) {
  assay <- MARKERS$assay
  Seurat::DefaultAssay(obj) <- assay
  Seurat::Idents(obj) <- MARKERS$cluster_col

  marker_obj <- subset(
    obj,
    downsample = MARKERS$downsample_per_cluster
  )
  SeuratObject::JoinLayers(marker_obj, assay = assay)
}

# 在抽样后的完整 Spatial assay 上计算每个投射 cluster 的正向 marker。
find_visium_hd_markers <- function(marker_obj) {
  Seurat::DefaultAssay(marker_obj) <- MARKERS$assay
  Seurat::Idents(marker_obj) <- MARKERS$cluster_col
  Seurat::FindAllMarkers(
    marker_obj,
    assay = MARKERS$assay,
    only.pos = MARKERS$only_pos,
    test.use = MARKERS$test_use,
    min.pct = MARKERS$min_pct,
    logfc.threshold = MARKERS$logfc_threshold
  )
}

source("00-workflow/standard_Seurat/marker_dotplots.R")

obj <- readRDS(OBJECT_CLUSTERED)

# 与 Seurat Visium HD 官方教程一致：完整 bins 分层抽样后找 marker。
marker_obj <- prepare_visium_hd_marker_object(obj)
markers <- find_visium_hd_markers(marker_obj)
save_table(markers, file.path(MARKER_DIR, "all_markers.csv"))
positive <- markers
if (nrow(markers)) {
  positive <- markers |>
    dplyr::filter(p_val_adj < 0.05, avg_log2FC > 0) |>
    dplyr::arrange(cluster, dplyr::desc(avg_log2FC), gene) |>
    dplyr::distinct(cluster, gene, .keep_all = TRUE) |>
    dplyr::group_by(cluster) |>
    dplyr::slice_head(n = 3L) |>
    dplyr::ungroup()
}
save_table(positive, file.path(MARKER_DIR, "top_markers.csv"))
marker_dotplots(marker_obj, positive, MARKERS$assay, MARKER_DIR, HONGF_NPG_SEQUENTIAL)

# 首次运行 marker 后生成待填写的人工注释表。
if (!file.exists(ANNOTATION_PATH)) {
  write_annotation_template(obj, ANNOTATION_PATH)
}

save_results_note(
  file.path(MARKER_DIR, "README_results_CN.md"),
  c(
    "# Visium HD marker 结果说明",
    "",
    paste0("- marker assay：", MARKERS$assay, "。"),
    paste0(
      "- cluster 列：", MARKERS$cluster_col,
      "；每群最多抽样 ",
      MARKERS$downsample_per_cluster, " 个 bins。"
    ),
    paste0(
      "- min.pct = ", MARKERS$min_pct,
      "；logFC threshold = ",
      MARKERS$logfc_threshold, "。"
    ),
    "- all_markers.csv 保存完整 marker 表。",
    "- top_markers.csv 保存每群 Top 3。注释参考基因来自 config/annotation_markers.tsv，两张 DotPlot 附各自的基因清单和绘图表。",
    paste0(
      "- 根据 marker 编辑 ",
      ANNOTATION_PATH,
      " 后再执行注释步骤。"
    )
  )
)
