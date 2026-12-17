# 先在 00_target.R 修改母群。mode 还可选 pca、from_pca 或 redraw。
source("00-workflow/subcluster_Seurat/00_target.R")
mode <- "full"
normalization <- "SCT"       # SCT 或 NormalizeData
batch_method <- "harmony"    # harmony、cca 或 none
batch_col <- "orig.ident"
nfeatures <- 3000
regress <- "percent.mt"
scale_features <- "variable"  # NormalizeData 可选 all
sct_method <- ""              # 可指定 glmGamPoi
npcs <- 30  # PCA 计算上限，Harmony 使用实际算出的全部 PC
dims <- 1:30  # 建图和 UMAP 选维，CCA 也使用此设置
resolution <- 0.5
stopifnot(mode %in% c("full", "pca", "from_pca", "redraw"),
          normalization %in% c("SCT", "NormalizeData"), batch_method %in% c("none", "harmony", "cca"))

# 仅分步运行时保存两份中间对象，母群和归一化方法分别命名。
route <- if (normalization == "SCT") "sct_subcluster" else "normalize_subcluster"
plot_route <- sub("^sct", "SCT", sub("^normalize", "Normalize", route))
step_fig <- file.path(out, "stepwise")
step_obj <- file.path(objects, "stepwise", name)
pca_file <- file.path(step_obj, paste0(route, if (normalization == "SCT") "_01_integrate_pca.qs2" else "_01_preprocess_pca.qs2"))
if (mode == "redraw") {
  sub <- sample_groups(qs_read(clustered))
} else if (mode == "from_pca") {
  sub <- sample_groups(qs_read(pca_file))
} else {
  sc <- sample_groups(qs_read(file.path(objects, "04.sc_annotated.qs2")))
  missing_targets <- setdiff(target, as.character(sc$cell_type))
  if (length(missing_targets)) stop("全局注释中找不到母群：", paste(missing_targets, collapse = ", "))
  cells <- colnames(sc)[sc$cell_type %in% target]
  metadata <- sc[[]][cells, , drop = FALSE]
  metadata$global_cluster <- metadata$seurat_clusters
  # 仅从 RNA counts 重新建对象，避免沿用全局降维和 SCT 模型。
  counts <- LayerData(sc, assay = "RNA", layer = "counts")[, cells, drop = FALSE]
  sub <- CreateSeuratObject(counts, meta.data = metadata, project = name)
  rm(sc, counts, metadata)
  regress <- intersect(regress, names(sub[[]]))
  if (!length(regress)) regress <- NULL
  batches <- sub[[batch_col, drop = TRUE]]
  if (length(unique(batches)) < 2) batch_method <- "none"
  # Seurat v5 的 CCA 需要在归一化之前将 RNA 分层，SCT 会按层拟合模型。
  if (batch_method == "cca") sub[["RNA"]] <- split(sub[["RNA"]], f = factor(batches))
  if (normalization == "SCT") {
    sct <- list(variable.features.n = nfeatures, vars.to.regress = regress, vst.flavor = "v2",
                return.only.var.genes = TRUE, conserve.memory = TRUE)
    if (nzchar(sct_method)) sct$method <- sct_method
    sub <- do.call(SCTransform, c(list(object = sub), sct))
  } else {
    sub <- NormalizeData(sub)
    sub <- FindVariableFeatures(sub, nfeatures = nfeatures)
    genes <- switch(scale_features, variable = VariableFeatures(sub), all = rownames(sub),
                    stop("scale_features 请选择 variable 或 all。"))
    sub <- ScaleData(sub, features = genes, vars.to.regress = regress)
  }
  npcs <- min(npcs, length(VariableFeatures(sub)) - 1L, ncol(sub) - 1L)
  sub <- RunPCA(sub, npcs = npcs, verbose = FALSE)
  elbow_alias <- character()
  if (mode == "pca") {
    dir.create(step_obj, recursive = TRUE, showWarnings = FALSE)
    dir.create(step_fig, recursive = TRUE, showWarnings = FALSE)
    elbow_alias <- file.path(step_fig, paste0(plot_route, "_PCA_elbow"))
    qs_save(sub, pca_file)
  }
  save_elbow(sub, out, aliases = elbow_alias)
}

if (mode != "pca") {
  all_pcs <- seq_len(ncol(Embeddings(sub, "pca")))
  dims <- intersect(dims, all_pcs)
  if (!length(dims)) stop("请检查 PCA 维数。")
  if (mode != "redraw" || !"umap.pca" %in% Reductions(sub)) {
    sub <- RunUMAP(sub, reduction = "pca", dims = dims, reduction.name = "umap.pca",
                   reduction.key = "UMAPPCA_", verbose = FALSE)
  }
  sample_colors <- npg_colors(levels(factor(sub$samples)), NULL)
  p <- DimPlot(sub, reduction = "umap.pca", group.by = "samples", pt.size = 0.2, cols = sample_colors)
  save_plot(p + coord_fixed(), file.path(out, "UMAP_raw_by_sample"), 12, 9)

  if (mode != "redraw") {
    reduction <- "pca"
    if (length(unique(sub[[batch_col, drop = TRUE]])) < 2) batch_method <- "none"
    if (batch_method == "harmony") {
      sub <- harmony::RunHarmony(sub, group.by.vars = batch_col, reduction.use = "pca", dims.use = all_pcs)
      reduction <- "harmony"
    } else if (batch_method == "cca") {
      reduction <- "subcluster.integrated.cca"
      sub <- IntegrateLayers(sub, method = CCAIntegration, orig.reduction = "pca", dims = dims,
                             normalization.method = if (normalization == "SCT") "SCT" else "LogNormalize",
                             new.reduction = reduction)
      sub <- JoinLayers(sub, assay = "RNA")
    }
    sub <- FindNeighbors(sub, reduction = reduction, dims = dims)
    sub <- FindClusters(sub, resolution = resolution, random.seed = 1001)
    sub <- RunUMAP(sub, reduction = reduction, dims = dims, verbose = FALSE)
    sub@misc$pipeline <- list(subcluster_reduction = reduction, subcluster_dims = dims,
                               normalization = normalization, resolution = resolution)
    sub$subcluster_parent <- paste(target, collapse = ",")
    sub$cluster_id <- sub$seurat_clusters
    qs_save(sub, clustered)
    if (mode == "from_pca") qs_save(sub, file.path(step_obj, paste0(route, "_02_cluster_umap.qs2")))
  }

  group_colors <- project_colors(levels(factor(sub$group)), "groups")
  plots <- list(
    UMAP_clusters = DimPlot(sub, reduction = "umap", group.by = "cluster_id", label = TRUE,
                            repel = TRUE, cols = npg_colors(levels(factor(sub$cluster_id)), NULL)),
    UMAP_by_sample = DimPlot(sub, reduction = "umap", group.by = "samples", cols = sample_colors),
    UMAP_by_group = DimPlot(sub, reduction = "umap", group.by = "group", cols = group_colors)
  )
  for (key in names(plots)) {
    aliases <- if (key == "UMAP_clusters") file.path(out, "UMAP_subclusters") else character()
    if (mode == "from_pca") aliases <- c(aliases, file.path(step_fig, paste0(plot_route, "_", key)))
    save_plot(plots[[key]] + coord_fixed(), file.path(out, key), 12, 9, aliases)
  }
  write.csv(as.data.frame(table(cluster_id = sub$cluster_id, sample = sub$sample)),
            file.path(out, "Cluster_by_sample_counts.csv"), row.names = FALSE)
}
