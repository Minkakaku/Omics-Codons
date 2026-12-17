# 默认从过滤后对象做逐样本 SCT 和 Harmony。分步、重聚类和补图模式见 README。
source("00-workflow/standard_Seurat/00_setup.R")
cluster_dir <- result_dirs$cluster
dir.create(cluster_dir, recursive = TRUE, showWarnings = FALSE)
mode <- "full"            # full、pca、from_pca、recluster、batch_umap、redraw、contamination
normalization <- "SCT"    # SCT 或 NormalizeData
batch_method <- "harmony" # harmony、none、cca 或 sct_integration
batch_col <- "orig.ident"
per_sample_sct <- TRUE
anchor_reduction <- "rpca" # sct_integration 可选 cca
sct_method <- ""           # 可指定 glmGamPoi
nfeatures <- 3000
regress <- "percent.mt"
scale_features <- "variable" # NormalizeData 可选 all
npcs <- 20  # PCA 计算上限，Harmony 使用实际算出的全部 PC
dims <- 1:20  # 建图和 UMAP 选维，锚点整合和 CCA 也使用此设置
resolution <- 0.4
stopifnot(mode %in% c("full", "pca", "from_pca", "recluster", "batch_umap", "redraw", "contamination"),
          normalization %in% c("SCT", "NormalizeData"), batch_method %in% c("harmony", "none", "cca", "sct_integration"))

cluster_file <- file.path(objects, "02.sc_global_clustered.qs2")
route <- if (normalization == "SCT") "sct_global" else "normalize_global"
plot_route <- sub("^sct", "SCT", sub("^normalize", "Normalize", route))
step_obj <- file.path(objects, "stepwise")
step_fig <- file.path(cluster_dir, "stepwise")
pca_file <- file.path(step_obj, paste0(route, if (normalization == "SCT") "_01_integrate_pca.qs2" else "_01_preprocess_pca.qs2"))
input <- switch(mode, full = , pca = file.path(objects, "01.sc_after_QC_merged.qs2"),
                from_pca = pca_file, cluster_file)
sc <- sample_groups(qs_read(input))
group_cols <- project_colors(levels(sc$group), "groups")
batches <- sc[[batch_col, drop = TRUE]]
if (length(unique(batches)) < 2) batch_method <- "none"
if (mode %in% c("from_pca", "recluster") &&
    (batch_method == "sct_integration") != (DefaultAssay(sc) == "integrated")) {
  stop("切换 SCT 锚点整合方式时，请从 full 或 pca 重新运行。")
}
regress <- intersect(regress, names(sc[[]]))
if (!length(regress)) regress <- NULL

# 归一化。逐样本 SCT 可直接合并，也可基于锚点整合。
if (mode %in% c("full", "pca")) {
  sc <- JoinLayers(sc, assay = "RNA")
  if (batch_method == "sct_integration" && (normalization != "SCT" || !per_sample_sct)) {
    stop("锚点整合需要逐样本 SCT。")
  }
  if (normalization == "SCT") {
    sct <- list(assay = "RNA", variable.features.n = nfeatures, vars.to.regress = regress,
                vst.flavor = "v2", return.only.var.genes = TRUE, conserve.memory = TRUE)
    if (nzchar(sct_method)) sct$method <- sct_method
    if (per_sample_sct && length(unique(batches)) > 1) {
      parts <- SplitObject(sc, split.by = batch_col)
      parts <- lapply(parts, function(x) do.call(SCTransform, c(list(object = x), sct)))
      genes <- SelectIntegrationFeatures(parts, nfeatures = nfeatures)
      parts <- PrepSCTIntegration(parts, anchor.features = genes)
      if (batch_method == "sct_integration") {
        if (anchor_reduction == "rpca") {
          parts <- lapply(parts, RunPCA, features = genes, npcs = npcs, verbose = FALSE)
        }
        anchors <- FindIntegrationAnchors(parts, normalization.method = "SCT", anchor.features = genes,
                                          reduction = anchor_reduction, dims = dims)
        sc <- IntegrateData(anchors, normalization.method = "SCT", dims = dims)
        DefaultAssay(sc) <- "integrated"
        sc@misc$pipeline$per_sample_sct_integration <- list(batch_group = batch_col, source_assay = "RNA",
          sct_assay = "SCT", integrated_assay = "integrated", anchor_features = length(genes),
          anchor_reduction = anchor_reduction, dims = dims)
      } else {
        sc <- merge(parts[[1]], y = parts[-1], merge.data = TRUE)
        DefaultAssay(sc) <- "SCT"
        sc@misc$pipeline$per_sample_sct_harmony <- list(batch_group = batch_col, source_assay = "RNA",
                                                        sct_assay = "SCT", features = length(genes))
      }
      VariableFeatures(sc) <- genes
      rm(parts)
    } else {
      if (batch_method == "cca") sc[["RNA"]] <- split(sc[["RNA"]], f = factor(batches))
      sc <- do.call(SCTransform, c(list(object = sc), sct))
    }
  } else {
    if (batch_method == "cca") sc[["RNA"]] <- split(sc[["RNA"]], f = factor(batches))
    sc <- NormalizeData(sc)
    sc <- FindVariableFeatures(sc, nfeatures = nfeatures)
    genes <- switch(scale_features, variable = VariableFeatures(sc), all = rownames(sc),
                    stop("scale_features 请选择 variable 或 all。"))
    sc <- ScaleData(sc, features = genes, vars.to.regress = regress)
  }
}

# 已有归一化结果时，可只更新主成分和分辨率。
if (mode == "recluster") {
  if (normalization != sc@misc$pipeline$normalization) stop("切换归一化方法请用 full。")
  for (key in intersect(c("pca", "harmony", "integrated.cca", "umap", "umap.pca"), Reductions(sc))) {
    sc[[key]] <- NULL
  }
  sc@graphs <- list()
}
if (mode %in% c("full", "recluster", "pca")) {
  npcs <- min(npcs, length(VariableFeatures(sc)) - 1L, ncol(sc) - 1L)
  sc <- RunPCA(sc, npcs = npcs, verbose = FALSE)
  elbow_alias <- character()
  if (mode == "pca") {
    dir.create(step_obj, recursive = TRUE, showWarnings = FALSE)
    dir.create(step_fig, recursive = TRUE, showWarnings = FALSE)
    elbow_alias <- file.path(step_fig, paste0(plot_route, "_PCA_elbow"))
    qs_save(sc, pca_file)
  }
  save_elbow(sc, cluster_dir, aliases = elbow_alias)
}

# 记录校正前 UMAP，批次补图时保留原有聚类与校正后坐标。
run_cluster <- mode %in% c("full", "recluster", "from_pca")
if (run_cluster || mode == "batch_umap") {
  all_pcs <- seq_len(ncol(Embeddings(sc, "pca")))
  dims <- intersect(dims, all_pcs)
  if (!length(dims)) stop("请检查 PCA 维数。")
  sc <- RunUMAP(sc, reduction = "pca", dims = dims, reduction.name = "umap.pca",
                reduction.key = "UMAPPCA_", seed.use = 1001, verbose = FALSE)
  if (mode == "batch_umap") qs_save(sc, cluster_file)
}
if (run_cluster) {
  reduction <- "pca"
  if (batch_method == "harmony") {
    sc <- harmony::RunHarmony(sc, group.by.vars = batch_col, reduction.use = "pca", dims.use = all_pcs)
    reduction <- "harmony"
  } else if (batch_method == "cca") {
    reduction <- "integrated.cca"
    if (normalization == "NormalizeData" && length(Layers(sc[["RNA"]], search = "^counts")) == 1) {
      sc[["RNA"]] <- split(sc[["RNA"]], f = factor(batches))
    }
    sc <- IntegrateLayers(sc, method = CCAIntegration, orig.reduction = "pca", dims = dims,
                          normalization.method = if (normalization == "SCT") "SCT" else "LogNormalize",
                          new.reduction = reduction)
    sc <- JoinLayers(sc, assay = "RNA")
  }
  sc <- FindNeighbors(sc, reduction = reduction, dims = dims)
  sc <- FindClusters(sc, resolution = resolution, random.seed = 1001)
  sc <- RunUMAP(sc, reduction = reduction, dims = dims, verbose = FALSE)
  sc@misc$pipeline$global_reduction <- reduction
  sc@misc$pipeline$global_dims <- dims
  sc@misc$pipeline$normalization <- normalization
  qs_save(sc, cluster_file)
  if (mode == "from_pca") qs_save(sc, file.path(step_obj, paste0(route, "_02_cluster_umap.qs2")))

  counts <- table(cluster = sc$seurat_clusters, sample = sc$samples)
  coverage <- data.frame(cluster = rownames(counts), samples_present = rowSums(counts > 0),
                         cells = rowSums(counts), top_sample = colnames(counts)[max.col(counts, "first")],
                         top_sample_cells = apply(counts, 1, max))
  dim_range <- if (all(diff(dims) == 1)) paste0(min(dims), ":", max(dims)) else paste(dims, collapse = ",")
  params <- list(cells = ncol(sc), samples = length(unique(sc$orig.ident)), normalization = normalization,
                 sct_features = nfeatures, regress_vars = paste(regress, collapse = ","),
                 batch_method = batch_method, batch_group = batch_col, pca_dims = length(all_pcs),
                 clustering_dims = dim_range, resolution = resolution, clusters = nrow(counts))
  if (reduction == "harmony") params$harmony_dims <- ncol(Embeddings(sc, "harmony"))
  write.csv(data.frame(parameter = names(params), value = unlist(params)),
            file.path(cluster_dir, "Clustering_parameters.csv"), row.names = FALSE)
  write.csv(as.data.frame(counts), file.path(cluster_dir, "Cluster_by_sample_counts.csv"), row.names = FALSE)
  write.csv(coverage, file.path(cluster_dir, "Cluster_sample_coverage.csv"), row.names = FALSE)
}

# 每个阶段用统一坐标范围输出样本着色和按样本分面两张图。
if (run_cluster || mode %in% c("redraw", "batch_umap")) {
  cluster_colors <- npg_colors(levels(sc$seurat_clusters), NULL)
  sample_colors <- npg_colors(levels(factor(sc$samples)), NULL)
  if (mode != "batch_umap") {
    p <- DimPlot(sc, reduction = "umap", group.by = "seurat_clusters", label = TRUE, repel = TRUE, cols = cluster_colors)
    alias <- if (mode == "from_pca") file.path(step_fig, paste0(plot_route, "_UMAP_clusters")) else character()
    save_plot(p + coord_fixed(), file.path(cluster_dir, "UMAP_clusters"), 12, 9, alias)
  }
  for (stage in c("before", "after")) {
    use <- if (stage == "before") "umap.pca" else "umap"
    coords <- Embeddings(sc, use)
    fixed <- coord_fixed(xlim = range(coords[, 1]), ylim = range(coords[, 2]))
    stem <- file.path(cluster_dir, paste0("UMAP_", stage, "_batch_correction"))
    p <- DimPlot(sc, reduction = use, group.by = "samples", pt.size = 1, raster = TRUE, cols = sample_colors) +
      ggtitle(paste(stage, "batch correction"))
    alias <- if (stage == "after") file.path(cluster_dir, "UMAP_by_sample") else character()
    if (stage == "after" && mode == "from_pca") alias <- c(alias, file.path(step_fig, paste0(plot_route, "_UMAP_by_sample")))
    save_plot(p + fixed, paste0(stem, "_by_sample"), 12, 9, alias)
    p <- DimPlot(sc, reduction = use, group.by = "seurat_clusters", split.by = "samples",
                 ncol = 5, pt.size = 1.5, raster = TRUE, cols = cluster_colors)
    alias <- if (stage == "after") file.path(cluster_dir, "UMAP_split_by_sample") else character()
    save_plot(p & fixed, paste0(stem, "_split_by_sample"), 15, 9, alias)
  }
}

# 逐样本阈值也可能不同，逐细胞核对后再标注图例，避免误报统一阈值。
if ((run_cluster || mode %in% c("redraw", "contamination")) && "Contamination" %in% names(sc[[]])) {
  contamination <- sc$Contamination
  if ("qc_contamination_max" %in% names(sc[[]])) {
    cutoff <- sc$qc_contamination_max
  } else if (file.exists("config/qc_thresholds.csv")) {
    th <- read.csv("config/qc_thresholds.csv", colClasses = c(sample = "character"))
    cutoff <- th$contamination_max[match(sc$orig.ident, th$sample)]
    warning("旧对象没有记录过滤阈值，使用当前 qc_thresholds.csv，请核对。")
  } else {
    stop("旧对象缺少污染阈值，请提供原始 config/qc_thresholds.csv。")
  }
  stopifnot(!anyNA(cutoff))
  threshold <- if (length(unique(cutoff)) == 1) sprintf("%.2f", cutoff[1]) else "per sample"
  above <- sum(contamination >= cutoff, na.rm = TRUE)
  summary_table <- data.frame(cells = length(contamination), minimum = min(contamination),
    p05 = quantile(contamination, .05), median = median(contamination), mean = mean(contamination),
    p95 = quantile(contamination, .95), p99 = quantile(contamination, .99), maximum = max(contamination),
    filter_threshold = threshold, cells_ge_filter_threshold = above)
  write.csv(summary_table, file.path(cluster_dir, "Contamination_summary.csv"), row.names = FALSE)
  title <- if (threshold == "per sample") "Contamination after QC (per-sample cutoffs)" else
    paste0("Contamination after QC (cutoff < ", threshold, ")")
  p <- FeaturePlot(sc, features = "Contamination", reduction = "umap", order = TRUE, pt.size = .2,
                   raster = TRUE, min.cutoff = 0, max.cutoff = 1, cols = sequential[c(1, length(sequential))]) +
    scale_color_gradientn(colours = sequential, limits = c(0, 1), breaks = seq(0, 1, 0.25),
                          labels = scales::label_number(accuracy = 0.01), oob = scales::squish) +
    labs(title = title, color = "Contamination",
         subtitle = sprintf("Median %.3f | P95 %.3f | %d of %d cells below cutoff",
                            summary_table$median, summary_table$p95, ncol(sc) - above, ncol(sc)))
  save_plot(p + coord_fixed(), file.path(cluster_dir, "Feature_contamination"), 12, 9)
}
