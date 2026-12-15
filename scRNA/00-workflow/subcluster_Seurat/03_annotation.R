# 先填写 config/subcluster_annotation_<母群>.csv 中的 sub_cell_type。
source("00-workflow/subcluster_Seurat/00_target.R")
remove_clusters <- character(0)
rerun_neighbors_clusters <- FALSE
rerun_umap <- FALSE
rerun_resolution <- 0.5
rerun_dims <- NULL  # 默认沿用聚类时实际用到的主成分

sub <- sample_groups(qs_read(clustered))
mapping <- read.csv(sheet, colClasses = "character")
stopifnot(all(c("cluster_id", "sub_cell_type") %in% names(mapping)), !anyDuplicated(mapping$cluster_id))
if (length(remove_clusters)) {
  removed <- sub$cluster_id %in% remove_clusters
  if (!any(removed) || all(removed)) stop("请检查要移除的亚群编号。")
  sub$subcluster_before_annotation_cleanup <- as.character(sub$cluster_id)
  summary <- as.data.frame(table(as.character(sub$cluster_id[removed])))
  names(summary) <- c("removed_cluster", "cell_count")
  write.csv(summary, file.path(out, "subcluster_removed_clusters.csv"), row.names = FALSE)
  sub <- sub[, !removed]
  sub$cluster_id <- factor(sub$cluster_id)
  sub$seurat_clusters <- factor(sub$seurat_clusters)
}
labels <- trimws(mapping$sub_cell_type[match(sub$cluster_id, mapping$cluster_id)])
if (anyNA(labels) || any(!nzchar(labels))) stop("请核对 ", sheet, " 中每个亚群的 sub_cell_type。")
sub$sub_cell_type <- factor(labels)
# 保留注释时的 cluster_id。可选的重聚类只更新 seurat_clusters。
if (length(remove_clusters) && (rerun_neighbors_clusters || rerun_umap)) {
  reduction <- sub@misc$pipeline$subcluster_reduction
  if (is.null(reduction)) reduction <- intersect(c("subcluster.integrated.cca", "harmony", "pca"), Reductions(sub))[1]
  if (is.null(rerun_dims)) rerun_dims <- sub@misc$pipeline$subcluster_dims
  available <- seq_len(ncol(Embeddings(sub, reduction)))
  dims <- if (is.null(rerun_dims)) available else intersect(rerun_dims, available)
  if (!length(dims)) stop("重跑维数超出降维对象范围。")
  if (rerun_neighbors_clusters) {
    sub <- FindNeighbors(sub, reduction = reduction, dims = dims)
    sub <- FindClusters(sub, resolution = rerun_resolution, random.seed = 1001)
  }
  if (rerun_umap) sub <- RunUMAP(sub, reduction = reduction, dims = dims, verbose = FALSE)
  sub@misc$pipeline$subcluster_reduction <- reduction
  sub@misc$pipeline$subcluster_dims <- dims
}
Idents(sub) <- "sub_cell_type"
colors <- project_colors(levels(sub$sub_cell_type), "sub_cell_types")
sub@misc$sub_cell_type_colors <- colors
qs_save(sub, annotated)
p <- DimPlot(sub, reduction = "umap", group.by = "sub_cell_type", cols = colors, label = TRUE, repel = TRUE)
save_plot(p + coord_fixed(), file.path(out, "UMAP_by_sub_cell_type"), 12, 9, file.path(out, "UMAP_sub_cell_type"))
for (field in c("group", "samples")) {
  p <- DimPlot(sub, reduction = "umap", group.by = "sub_cell_type", split.by = field, ncol = 3, cols = colors)
  save_plot(p & coord_fixed(), file.path(out, paste0("UMAP_split_by_", field)), 12, 9)
}
used <- data.frame(cluster_id = sub$cluster_id, sub_cell_type = sub$sub_cell_type)
if (length(remove_clusters) && rerun_neighbors_clusters) used$current_cluster <- sub$seurat_clusters
counts <- dplyr::count(used, dplyr::across(dplyr::everything()), name = "cells")
write.csv(counts, file.path(out, "subcluster_celltype_mapping.csv"), row.names = FALSE)
