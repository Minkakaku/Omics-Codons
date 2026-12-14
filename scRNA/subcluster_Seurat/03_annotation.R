# 先填写 config/subcluster_annotation_<母群>.csv 中的 sub_cell_type。
source("subcluster_Seurat/00_target.R")
remove_clusters <- character(0)
sub <- qs_read(clustered)
if (length(remove_clusters)) sub <- sub[, !sub$cluster_id %in% remove_clusters]
mapping <- read.csv(sheet, colClasses = "character")
stopifnot(all(c("cluster_id", "sub_cell_type") %in% names(mapping)), !anyDuplicated(mapping$cluster_id))
labels <- trimws(mapping$sub_cell_type[match(sub$cluster_id, mapping$cluster_id)])
if (anyNA(labels) || any(!nzchar(labels))) stop("请核对 ", sheet, " 中每个亚群的 sub_cell_type。")
sub$sub_cell_type <- factor(labels)
Idents(sub) <- "sub_cell_type"
colors <- project_colors(levels(sub$sub_cell_type), "sub_cell_types")
sub@misc$sub_cell_type_colors <- colors
qs_save(sub, annotated)
p <- DimPlot(sub, reduction = "umap", group.by = "sub_cell_type", cols = colors, label = TRUE, repel = TRUE)
save_plot(p + coord_fixed(), file.path(out, "UMAP_sub_cell_type"), 12, 9)
p <- DimPlot(sub, reduction = "umap", group.by = "sub_cell_type", split.by = "group", cols = colors)
save_plot(p & coord_fixed(), file.path(out, "UMAP_split_by_group"), 14, 8)
write.csv(unique(data.frame(cluster_id = sub$cluster_id, sub_cell_type = sub$sub_cell_type)),
          file.path(out, "subcluster_celltype_mapping.csv"), row.names = FALSE)
