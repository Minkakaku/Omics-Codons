# 在 config/cell_annotation.csv 逐群填写 cell_type，多个群可以用同一个名称。
source("standard_Seurat/00_setup.R")
remove_clusters <- character(0)  # 例如 c("8", "12")
rerun_umap <- FALSE
export_rds <- TRUE               # 下游 R 方法的通用输入

sc <- qs_read(file.path(objects, "02.sc_global_clustered.qs2"))
mapping <- read.csv("config/cell_annotation.csv", colClasses = "character", strip.white = TRUE)
if (length(remove_clusters)) {
  stopifnot(all(remove_clusters %in% sc$seurat_clusters))
  sc <- sc[, !sc$seurat_clusters %in% remove_clusters]
  sc$seurat_clusters <- droplevels(sc$seurat_clusters)
  if (rerun_umap) {
    sc <- RunUMAP(sc, reduction = sc@misc$pipeline$global_reduction,
                  dims = sc@misc$pipeline$global_dims, verbose = FALSE)
  }
}
stopifnot(all(c("cluster", "cell_type") %in% names(mapping)), !anyDuplicated(mapping$cluster))
labels <- trimws(mapping$cell_type[match(sc$seurat_clusters, mapping$cluster)])
if (anyNA(labels) || any(!nzchar(labels))) stop("请为所有保留的 cluster 填写 cell_type。")
sc$cell_type <- factor(labels, levels = unique(trimws(mapping$cell_type)[mapping$cluster %in% sc$seurat_clusters]))
Idents(sc) <- "cell_type"
colors <- project_colors(levels(sc$cell_type))
sc@misc$cell_type_colors <- colors

mapping <- unique(data.frame(cluster = sc$seurat_clusters, cell_type = sc$cell_type))
write.csv(mapping[order(mapping$cluster), ], file.path(annotation_dir, "cluster_celltype_mapping.csv"), row.names = FALSE)
counts <- table(cluster = sc$seurat_clusters, cell_type = sc$cell_type)
write.csv(as.data.frame(counts), file.path(annotation_dir, "cluster_celltype_count.csv"), row.names = FALSE)
p <- DimPlot(sc, reduction = "umap", group.by = "cell_type", cols = colors, label = TRUE, repel = TRUE)
save_plot(p + coord_fixed(), file.path(annotation_dir, "UMAP_cell_type"), 12, 9)
for (field in c("sample", "group")) {
  p <- DimPlot(sc, reduction = "umap", group.by = "cell_type", cols = colors, split.by = field, ncol = 4)
  save_plot(p & coord_fixed(), file.path(annotation_dir, paste0("UMAP_split_by_", field)), 15, 9)
}

# 合并 v5 RNA 层，让后续方法可以直接取 counts 和 log-normalized data。
sc <- JoinLayers(sc, assay = "RNA")
if (!"data" %in% Layers(sc[["RNA"]])) sc <- NormalizeData(sc, assay = "RNA")
qs_save(sc, file.path(objects, "04.sc_annotated.qs2"))
if (export_rds) saveRDS(sc, "data/processed/annotated.rds")
