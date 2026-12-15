# 找每个 cluster 的正向 marker。按组织和物种修改这里的参考基因。
source("00-workflow/standard_Seurat/00_setup.R")
marker_dir <- result_dirs$markers
dir.create(marker_dir, recursive = TRUE, showWarnings = FALSE)
BROAD_MARKER_GENES <- list(
  Epithelial = c("EPCAM", "KRT18", "KRT19"),
  Endothelial = c("PECAM1", "CLDN5", "FLT1"),
  Fibroblast = c("COL1A1", "DCN", "PDGFRA"),
  Myeloid = c("TYROBP", "AIF1", "LST1"),
  T_cell = c("CD3D", "CD3E", "TRAC"),
  NK = c("NKG7", "KLRD1", "GNLY"),
  B_cell = c("CD79A", "MS4A1", "CD74"),
  Plasma = c("JCHAIN", "MZB1", "SDC1"),
  Mast = c("MS4A2", "KIT", "CPA3"),
  Pericyte = c("RGS5", "PDGFRB", "CSPG4"),
  SMC = c("ACTA2", "TAGLN", "MYH11")
)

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
write.csv(markers, file.path(marker_dir, "AllClusters_markers.csv"), row.names = FALSE)
qs_save(markers, file.path(objects, "03.all_markers.qs2"))
write_annotation_sheet(levels(Idents(sc)), markers, "config/cell_annotation.csv")

broad_markers <- lapply(BROAD_MARKER_GENES, intersect, y = rownames(sc))
broad_markers <- broad_markers[lengths(broad_markers) > 0]
if (length(broad_markers)) {
  p <- DotPlot(sc, features = broad_markers, assay = assay) + RotatedAxis()
  save_plot(p, file.path(marker_dir, "cell_markers"), 18, 6)
}
