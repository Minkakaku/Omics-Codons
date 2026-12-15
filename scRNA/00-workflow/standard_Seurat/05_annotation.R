# 在 config/cell_annotation.csv 逐群填写 cell_type，多个群可以用同一个名称。
source("00-workflow/standard_Seurat/00_setup.R")
annotation_dir <- result_dirs$annotation
dir.create(annotation_dir, recursive = TRUE, showWarnings = FALSE)
remove_clusters <- character(0)  # 例如 c("8", "12")
rerun_neighbors_clusters <- FALSE
rerun_umap <- FALSE
rerun_resolution <- 0.4
rerun_dims <- NULL                # 默认沿用全局聚类的主成分
export_rds <- TRUE               # 下游 R 方法的通用输入

sc <- sample_groups(qs_read(file.path(objects, "02.sc_global_clustered.qs2")))
mapping <- read.csv("config/cell_annotation.csv", colClasses = "character", strip.white = TRUE)
stopifnot(all(c("cluster", "cell_type") %in% names(mapping)), !anyDuplicated(mapping$cluster))
if (length(remove_clusters)) {
  removed <- sc$seurat_clusters %in% remove_clusters
  if (!any(removed) || all(removed)) stop("请检查要移除的群编号。")
  sc$global_cluster_before_annotation_cleanup <- as.character(sc$seurat_clusters)
  summary <- as.data.frame(table(as.character(sc$seurat_clusters[removed])))
  names(summary) <- c("removed_cluster", "cell_count")
  write.csv(summary, file.path(annotation_dir, "global_removed_clusters.csv"), row.names = FALSE)
  sc <- sc[, !removed]
  sc$seurat_clusters <- factor(sc$seurat_clusters)
}

# 先用原始群编号注释，避免重聚类后编号变化导致标签错位。
labels <- trimws(mapping$cell_type[match(sc$seurat_clusters, mapping$cluster)])
if (anyNA(labels) || any(!nzchar(labels))) stop("请为所有保留的 cluster 填写 cell_type。")
sc$cell_type <- factor(labels, levels = unique(trimws(mapping$cell_type)[mapping$cluster %in% sc$seurat_clusters]))
if (length(remove_clusters) && (rerun_neighbors_clusters || rerun_umap)) {
  reduction <- sc@misc$pipeline$global_reduction
  if (is.null(rerun_dims)) rerun_dims <- sc@misc$pipeline$global_dims
  dims <- intersect(rerun_dims, seq_len(ncol(Embeddings(sc, reduction))))
  if (!length(dims)) stop("重跑维数超出降维对象范围。")
  if (rerun_neighbors_clusters) {
    sc <- FindNeighbors(sc, reduction = reduction, dims = dims)
    sc <- FindClusters(sc, resolution = rerun_resolution, random.seed = 1001)
  }
  if (rerun_umap) sc <- RunUMAP(sc, reduction = reduction, dims = dims, verbose = FALSE)
  sc@misc$pipeline$global_dims <- dims
}
Idents(sc) <- "cell_type"
colors <- project_colors(levels(sc$cell_type))
sc@misc$cell_type_colors <- colors

# 按保留细胞汇总。重聚类后同时记录注释依据的原群号和当前群号。
used <- data.frame(cluster = sc$seurat_clusters, cell_type = sc$cell_type)
if (length(remove_clusters) && rerun_neighbors_clusters) {
  used$current_cluster <- sc$seurat_clusters
  used$cluster <- sc$global_cluster_before_annotation_cleanup
}
counts <- dplyr::count(used, dplyr::across(dplyr::everything()), name = "cells")
write.csv(counts, file.path(annotation_dir, "cluster_celltype_mapping.csv"), row.names = FALSE)
p <- DimPlot(sc, reduction = "umap", group.by = "cell_type", cols = colors, label = TRUE, repel = TRUE)
save_plot(p + coord_fixed(), file.path(annotation_dir, "UMAP_by_celltype"), 12, 9, file.path(annotation_dir, "UMAP_cell_type"))
for (field in c("sample", "group")) {
  p <- DimPlot(sc, reduction = "umap", group.by = "cell_type", cols = colors, split.by = field,
               ncol = if (field == "sample") 4 else 3)
  save_plot(p & coord_fixed(), file.path(annotation_dir, paste0("UMAP_split_by_", field)), 12, 9)
}

# 合并 v5 RNA 层，让后续方法可以直接取 counts 和 log-normalized data。
sc <- JoinLayers(sc, assay = "RNA")
if (!"data" %in% Layers(sc[["RNA"]])) sc <- NormalizeData(sc, assay = "RNA")
qs_save(sc, file.path(objects, "04.sc_annotated.qs2"))
if (export_rds) saveRDS(sc, "00-data/processed/annotated.rds")
