# 找每个 cluster 的正向 marker。按组织和物种修改 config/annotation_markers.tsv。
source("00-workflow/standard_Seurat/00_setup.R")
marker_dir <- result_dirs$markers
dir.create(marker_dir, recursive = TRUE, showWarnings = FALSE)
source("00-workflow/standard_Seurat/marker_dotplots.R")

sc <- qs_read(file.path(objects, "02.sc_global_clustered.qs2"))
assay <- if ("SCT" %in% Assays(sc)) "SCT" else "RNA"
DefaultAssay(sc) <- assay
Idents(sc) <- "seurat_clusters"
if (assay == "SCT") {
  sc <- PrepSCTFindMarkers(sc)
} else {
  sc <- JoinLayers(sc, assay = "RNA")
}
markers <- FindAllMarkers(sc, assay = assay, only.pos = TRUE, test.use = "wilcox",
                          min.pct = 0.25, logfc.threshold = 0.25, return.thresh = 0.05)
if (nrow(markers)) markers <- markers[order(markers$cluster, -markers$avg_log2FC), ]
write.csv(markers, file.path(marker_dir, "Seurat_all_cluster_markers.csv"), row.names = FALSE)
qs_save(markers, file.path(objects, "03.all_markers.qs2"))
write_annotation_sheet(levels(Idents(sc)), markers, "config/cell_annotation.csv")

marker_dotplots(sc, markers, assay, marker_dir, sequential, prefix = "Seurat_")
