source("00-workflow/subcluster_Seurat/00_target.R")
sub <- qs_read(clustered)
Idents(sub) <- "cluster_id"
assay <- if ("SCT" %in% Assays(sub)) "SCT" else "RNA"
DefaultAssay(sub) <- assay
if (assay == "SCT") {
  sub <- PrepSCTFindMarkers(sub, assay = "SCT")
} else {
  sub <- JoinLayers(sub, assay = "RNA")
}
if (nlevels(Idents(sub)) < 2) stop("只有一个亚群，无法做群间比较。请复核目标和分辨率。")
markers <- FindAllMarkers(sub, only.pos = TRUE, test.use = "wilcox", min.pct = 0.25,
                          logfc.threshold = 0.25, return.thresh = 0.05)
if (nrow(markers)) markers <- markers[order(markers$cluster, -markers$avg_log2FC), ]
write.csv(markers, file.path(out, "subcluster_markers.csv"), row.names = FALSE)
qs_save(markers, markers_file)
write_annotation_sheet(levels(Idents(sub)), markers, sheet, "cluster_id", "sub_cell_type")

source("00-workflow/standard_Seurat/marker_dotplots.R")
panel <- paste0("config/subcluster_markers_", name, ".tsv")
if (!file.exists(panel)) panel <- "config/subcluster_markers.tsv"
marker_dotplots(sub, markers, assay, out, sequential, panel)
