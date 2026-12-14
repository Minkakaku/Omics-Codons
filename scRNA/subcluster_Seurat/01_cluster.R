# 先在 00_target.R 修改母群，从全局注释结果取出这些细胞。
source("subcluster_Seurat/00_target.R")
normalization <- "SCT"       # SCT 或 NormalizeData
batch_method <- "harmony"    # harmony 或 none
dims <- 1:30
resolution <- 0.5
sc <- qs_read(file.path(objects, "04.sc_annotated.qs2"))
if (!all(target %in% sc$cell_type)) stop("请检查母群名称，可选值为 ", paste(unique(sc$cell_type), collapse = ", "))
cells <- colnames(sc)[sc$cell_type %in% target]
metadata <- sc[[]][cells, , drop = FALSE]
metadata$global_cluster <- metadata$seurat_clusters
# 仅从 RNA counts 重新建对象，避免沿用全局降维和 SCT 模型。
counts <- LayerData(sc, assay = "RNA", layer = "counts")[, cells, drop = FALSE]
sub <- CreateSeuratObject(counts, meta.data = metadata, project = name)
rm(sc, counts, metadata)
if (normalization == "SCT") {
  sub <- SCTransform(sub, variable.features.n = 3000, vars.to.regress = "percent.mt",
                     vst.flavor = "v2", conserve.memory = TRUE)
} else if (normalization == "NormalizeData") {
  sub <- NormalizeData(sub)
  sub <- FindVariableFeatures(sub, nfeatures = 3000)
  sub <- ScaleData(sub, vars.to.regress = "percent.mt")
} else stop("请检查 normalization。")
sub <- RunPCA(sub, npcs = max(dims), verbose = FALSE)
save_elbow(sub, out)
reduction <- "pca"
stopifnot(batch_method %in% c("none", "harmony"))
if (batch_method == "harmony" && length(unique(sub$orig.ident)) > 1) {
  sub <- harmony::RunHarmony(sub, group.by.vars = "orig.ident", reduction.use = "pca", dims.use = dims)
  reduction <- "harmony"
}
sub <- FindNeighbors(sub, reduction = reduction, dims = dims)
sub <- FindClusters(sub, resolution = resolution, random.seed = 1001)
sub <- RunUMAP(sub, reduction = reduction, dims = dims, seed.use = 1001, verbose = FALSE)
sub$cluster_id <- sub$seurat_clusters
qs_save(sub, clustered)
p <- DimPlot(sub, reduction = "umap", label = TRUE, repel = TRUE, cols = npg_colors(levels(Idents(sub))))
save_plot(p + coord_fixed(), file.path(out, "UMAP_subclusters"), 10, 8)
write.csv(as.data.frame(table(cluster_id = sub$cluster_id, sample = sub$sample)),
          file.path(out, "cluster_by_sample_counts.csv"), row.names = FALSE)
