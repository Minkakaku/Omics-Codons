# 归一化、PCA、批次校正与全局聚类。默认逐样本 SCT，再用 Harmony。
source("standard_Seurat/00_setup.R")
normalization <- "SCT"    # SCT 或 NormalizeData
batch_method <- "harmony" # harmony、none、cca 或 sct_integration
batch_col <- "orig.ident"
per_sample_sct <- TRUE
nfeatures <- 3000
regress <- "percent.mt"
dims <- 1:20
resolution <- 0.4

sc <- qs_read(file.path(objects, "01.sc_after_QC_merged.qs2"))
samples <- read.delim("config/samples.tsv", colClasses = "character")
groups <- samples$group[match(sc$orig.ident, samples$sample)]
if (anyDuplicated(samples$sample) || anyNA(groups) || any(!nzchar(groups))) {
  stop("请在 config/samples.tsv 为每个样本填写唯一分组。")
}
group_order <- unique(c(intersect(names(group_cols), groups), groups))
group_cols <- project_colors(group_order, "groups")
sc$group <- factor(groups, levels = group_order)
sc$sample <- factor(sc$orig.ident, levels = samples$sample)
sc$samples <- sc$sample
sc <- JoinLayers(sc, assay = "RNA")
batches <- sc[[batch_col, drop = TRUE]]
if (length(unique(batches)) < 2) batch_method <- "none"
if (batch_method == "sct_integration" && (normalization != "SCT" || !per_sample_sct)) {
  stop("锚点整合需要逐样本 SCT。")
}
regress <- intersect(regress, names(sc[[]]))
if (!length(regress)) regress <- NULL

# SCT 路线保留每个样本独立拟合的模型，也可选择 RPCA 锚点整合。
if (normalization == "SCT") {
  if (per_sample_sct && length(unique(batches)) > 1) {
    parts <- SplitObject(sc, split.by = batch_col)
    parts <- lapply(parts, SCTransform, assay = "RNA", variable.features.n = nfeatures,
                    vars.to.regress = regress, vst.flavor = "v2", conserve.memory = TRUE)
    genes <- SelectIntegrationFeatures(parts, nfeatures = nfeatures)
    parts <- PrepSCTIntegration(parts, anchor.features = genes)
    if (batch_method == "sct_integration") {
      parts <- lapply(parts, RunPCA, features = genes, npcs = max(dims), verbose = FALSE)
      anchors <- FindIntegrationAnchors(parts, normalization.method = "SCT", anchor.features = genes,
                                        reduction = "rpca", dims = dims)
      sc <- IntegrateData(anchors, normalization.method = "SCT", dims = dims)
      DefaultAssay(sc) <- "integrated"
    } else {
      sc <- merge(parts[[1]], y = parts[-1], merge.data = TRUE)
      DefaultAssay(sc) <- "SCT"
    }
    VariableFeatures(sc) <- genes
    rm(parts)
  } else {
    sc <- SCTransform(sc, assay = "RNA", variable.features.n = nfeatures,
                      vars.to.regress = regress, vst.flavor = "v2", conserve.memory = TRUE)
  }
} else if (normalization == "NormalizeData") {
  if (batch_method == "cca") sc[["RNA"]] <- split(sc[["RNA"]], f = batches)
  sc <- NormalizeData(sc)
  sc <- FindVariableFeatures(sc, nfeatures = nfeatures)
  sc <- ScaleData(sc, features = VariableFeatures(sc), vars.to.regress = regress)
} else stop("normalization 请选择 SCT 或 NormalizeData。")

# 先保留原始 PCA 的 UMAP，供校正前后比较。
sc <- RunPCA(sc, npcs = max(dims), verbose = FALSE)
save_elbow(sc, cluster_dir)
sc <- RunUMAP(sc, reduction = "pca", dims = dims, reduction.name = "umap.pca",
              reduction.key = "UMAPPCA_", seed.use = 1001, verbose = FALSE)
reduction <- "pca"
if (batch_method == "harmony") {
  sc <- harmony::RunHarmony(sc, group.by.vars = batch_col, reduction.use = "pca", dims.use = dims)
  reduction <- "harmony"
} else if (batch_method == "cca") {
  sc <- IntegrateLayers(sc, method = CCAIntegration, orig.reduction = "pca",
                        normalization.method = if (normalization == "SCT") "SCT" else "LogNormalize",
                        new.reduction = "integrated.cca")
  reduction <- "integrated.cca"
} else if (!batch_method %in% c("none", "sct_integration")) stop("请核对 batch_method。")

sc <- FindNeighbors(sc, reduction = reduction, dims = dims)
sc <- FindClusters(sc, resolution = resolution, random.seed = 1001)
sc <- RunUMAP(sc, reduction = reduction, dims = dims, verbose = FALSE)
sc@misc$pipeline <- list(global_reduction = reduction, global_dims = dims, normalization = normalization)
qs_save(sc, file.path(objects, "02.sc_global_clustered.qs2"))

# 统计各群的样本构成，标出贡献最多的样本。
counts <- table(cluster = sc$seurat_clusters, sample = sc$samples)
coverage <- data.frame(cluster = rownames(counts), samples_present = rowSums(counts > 0),
                       cells = rowSums(counts), top_sample = colnames(counts)[max.col(counts, "first")],
                       top_sample_cells = apply(counts, 1, max))
params <- list(cells = ncol(sc), samples = ncol(counts), normalization = normalization,
               features = nfeatures, regress_vars = paste(regress, collapse = ","),
               batch_method = batch_method, batch_group = batch_col, pca_dims = max(dims),
               clustering_dims = paste(dims, collapse = ","), resolution = resolution, clusters = nrow(counts))
write.csv(data.frame(parameter = names(params), value = unlist(params)),
          file.path(cluster_dir, "clustering_parameters.csv"), row.names = FALSE)
write.csv(as.data.frame(table(cluster = sc$seurat_clusters)), file.path(cluster_dir, "cluster_cell_counts.csv"), row.names = FALSE)
write.csv(as.data.frame(counts), file.path(cluster_dir, "cluster_by_sample_counts.csv"), row.names = FALSE)
write.csv(coverage, file.path(cluster_dir, "cluster_sample_coverage.csv"), row.names = FALSE)

cluster_colors <- npg_colors(levels(sc$seurat_clusters))
p <- DimPlot(sc, reduction = "umap", label = TRUE, repel = TRUE, cols = cluster_colors)
save_plot(p + coord_fixed(), file.path(cluster_dir, "UMAP_clusters"), 12, 9)
for (stage in c("before", "after")) {
  use <- if (stage == "before") "umap.pca" else "umap"
  stem <- file.path(cluster_dir, paste0("UMAP_", stage, "_batch_correction"))
  p <- DimPlot(sc, reduction = use, group.by = batch_col, pt.size = 1,
               cols = npg_colors(unique(as.character(batches))))
  save_plot(p + coord_fixed(), paste0(stem, "_by_sample"), 12, 9)
  p <- DimPlot(sc, reduction = use, group.by = "seurat_clusters", split.by = batch_col,
               ncol = 5, pt.size = 1.5, cols = cluster_colors)
  save_plot(p & coord_fixed(), paste0(stem, "_split_by_sample"), 15, 9)
}
for (suffix in c("by_sample", "split_by_sample")) {
  for (ext in c(".png", ".pdf")) {
    file.copy(paste0(stem, "_", suffix, ext), file.path(cluster_dir, paste0("UMAP_", suffix, ext)), overwrite = TRUE)
  }
}
if ("Contamination" %in% names(sc[[]])) {
  contamination <- sc$Contamination
  summary_table <- data.frame(cells = length(contamination), minimum = min(contamination),
    p05 = quantile(contamination, .05), median = median(contamination), mean = mean(contamination),
    p95 = quantile(contamination, .95), p99 = quantile(contamination, .99), maximum = max(contamination))
  write.csv(summary_table, file.path(cluster_dir, "Contamination_summary.csv"), row.names = FALSE)
  p <- FeaturePlot(sc, features = "Contamination", reduction = "umap", order = TRUE, pt.size = .2) +
    scale_color_gradientn(colours = sequential, limits = c(0, 1), oob = scales::squish) + coord_fixed()
  save_plot(p, file.path(cluster_dir, "Feature_Contamination"), 12, 9)
}
