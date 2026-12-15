source("00-workflow/standard_Seurat/00_setup.R")

# 每张切片在原始坐标系中独立计算邻域。所有切片使用同一批高变基因，再联合降维。
run_banksy_domains <- function(obj) {
  require_optional("Banksy")
  full_assay <- VISIUM_HD$assay
  DefaultAssay(obj) <- full_assay
  features <- VariableFeatures(obj[[full_assay]])
  if (!length(features)) stop("缺少完整 assay 的高变基因，请检查 02 的结果。")
  expr <- SeuratObject::LayerData(obj, assay = full_assay, layer = "data")
  slices <- lapply(Images(obj), function(image) {
    xy <- spatial_coordinates(obj, image)
    cells <- xy$cell_id
    if (length(cells) <= BANKSY$k_geom) stop(image, " 的 bin 数必须大于 k_geom。")
    rownames(xy) <- cells
    # Banksy 的公开接口按切片处理选定基因，避免稀疏矩阵直接与复数权重相乘。
    se <- SummarizedExperiment::SummarizedExperiment(
      assays = list(expr = expr[features, cells, drop = FALSE]), colData = xy[c("x", "y")]
    )
    se <- Banksy::computeBanksy(se, assay_name = "expr", coord_names = c("x", "y"),
                                k_geom = BANKSY$k_geom, compute_agf = BANKSY$use_agf)
    harmonic <- as.integer(BANKSY$use_agf)
    data <- Banksy::getBanksyMatrix(se, M = harmonic, lambda = BANKSY$lambda)
    scaled <- Banksy::getBanksyMatrix(se, M = harmonic, lambda = BANKSY$lambda, scale = TRUE)
    rownames(data) <- rownames(scaled) <- sub("_H([0-9]+)$", ".m\\1", rownames(data))
    list(data = data, scaled = scaled, coords = xy)
  })
  xy <- do.call(rbind, lapply(slices, "[[", "coords"))
  cells <- colnames(obj)
  stopifnot(!anyDuplicated(xy$cell_id), setequal(cells, xy$cell_id))
  obj$banksy_x <- xy[cells, "x"]
  obj$banksy_y <- xy[cells, "y"]
  data <- do.call(cbind, lapply(slices, "[[", "data"))[, cells, drop = FALSE]
  scaled <- do.call(cbind, lapply(slices, "[[", "scaled"))[, cells, drop = FALSE]
  rm(slices)
  banksy <- SeuratObject::CreateAssayObject(data = data)
  SeuratObject::LayerData(banksy, layer = "scale.data") <- scaled
  obj[["BANKSY"]] <- banksy
  DefaultAssay(obj) <- "BANKSY"
  npcs <- min(BANKSY$npcs, nrow(banksy) - 1L, ncol(banksy) - 1L)
  dims <- intersect(BANKSY$dims, seq_len(npcs))
  if (length(dims) < 2) stop("BANKSY 可用 PC 数不足，请核对维度配置。")
  obj <- Seurat::RunPCA(
    obj,
    assay = "BANKSY",
    reduction.name = "pca.banksy",
    features = rownames(obj[["BANKSY"]]),
    npcs = npcs,
    verbose = FALSE
  )
  obj <- Seurat::FindNeighbors(
    obj,
    reduction = "pca.banksy",
    dims = dims,
    verbose = FALSE
  )
  original_clusters <- obj$seurat_clusters
  original_idents <- Seurat::Idents(obj)
  obj <- Seurat::FindClusters(
    obj,
    cluster.name = BANKSY$cluster_col,
    resolution = BANKSY$resolution,
    random.seed = SEED,
    verbose = FALSE
  )

  obj$seurat_clusters <- original_clusters
  Seurat::Idents(obj) <- original_idents
  Seurat::DefaultAssay(obj) <- full_assay
  obj@misc$banksy <- BANKSY
  obj
}

# 保存 BANKSY 空间域图、每样本域数量表和中文说明。
save_banksy_outputs <- function(obj) {
  save_spatial_annotation_plots(
    obj,
    group_by = BANKSY$cluster_col,
    output_dir = BANKSY_DIR,
    stem_prefix = "spatial_domain"
  )

  meta <- obj[[]]
  summary <- dplyr::count(
    meta,
    dplyr::across(dplyr::all_of(c(
      VISIUM_HD$sample_col,
      VISIUM_HD$group_col,
      BANKSY$cluster_col
    ))),
    name = "bins"
  )
  save_table(
    summary,
    file.path(BANKSY_DIR, "banksy_domain_bin_counts.csv")
  )

  save_results_note(
    file.path(BANKSY_DIR, "README_results_CN.md"),
    c(
      "# BANKSY 空间组织域结果说明",
      "",
      paste0("- 输入 assay：", VISIUM_HD$assay, "。"),
      paste0(
        "- lambda = ", BANKSY$lambda,
        "；k_geom = ", BANKSY$k_geom,
        "；resolution = ", BANKSY$resolution, "。"
      ),
      "- lambda 控制邻域信息权重；k_geom 越大，得到的组织域通常越大。",
      "- banksy_domain_bin_counts.csv 保存每个样本的域组成。",
      "- BANKSY domain 是空间组织域，不应直接当作单细胞类型。"
    )
  )
}

obj <- readRDS(OBJECT_ANNOTATED)
obj <- run_banksy_domains(obj)
save_banksy_outputs(obj)
save_object(obj, OBJECT_BANKSY)
