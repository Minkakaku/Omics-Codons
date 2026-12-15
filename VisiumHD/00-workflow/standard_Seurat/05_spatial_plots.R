source("00-workflow/standard_Seurat/00_setup.R")

# 记录空间图所用对象、降维、PC 和解释边界。
write_spatial_results_note <- function(obj) {
  settings <- obj@misc$spatial_pipeline
  save_results_note(
    file.path(SPATIAL_DIR, "README_results_CN.md"),
    c(
      "# Visium HD 空间图结果说明",
      "",
      paste0(
        "- 平台：Visium HD；Space Ranger bin size = ",
        settings$bin_size, " µm。"
      ),
      paste0("- 表达 assay：", settings$full_assay, "。"),
      paste0(
        "- 聚类 assay：", settings$cluster_assay,
        "；聚类降维：", settings$cluster_reduction, "。"
      ),
      paste0(
        "- 使用 PC：", paste(settings$dims, collapse = ", "),
        "；resolution = ", settings$resolution, "。"
      ),
      "- 每张正式图均成对保存为 600 dpi PNG 和矢量 PDF。",
      "- spatial_metadata_*.csv 保存坐标、样本、cluster 和细胞类型。",
      "- Visium HD 的观测单位为空间 bins，不等同于 Xenium 单细胞边界。"
    )
  )
}

obj <- readRDS(OBJECT_ANNOTATED)
save_spatial_annotation_plots(
  obj,
  group_by = "cell_type",
  output_dir = SPATIAL_DIR,
  stem_prefix = "spatial"
)
save_spatial_feature_plots(obj)
write_spatial_results_note(obj)
