# 对接 04 的完整空间对象。一个对象汇总所选切片的 Secreted Signaling 网络。
source("00-workflow/standard_Seurat/00_setup.R")
suppressPackageStartupMessages(library(CellChat))
params <- yaml::read_yaml("config/CellChat.yaml")
stopifnot(params$species %in% c("mouse", "human"),
          grepl("^[[:alnum:]_-][[:alnum:]_.-]*$", params$analysis))
out <- file.path("10-Spatial_CellChat", params$analysis)
obj <- readRDS(OBJECT_ANNOTATED)
meta <- obj[[]]
ids <- as.character(meta[[VISIUM_HD$sample_col]])
samples <- as.character(unlist(params$samples))
if (!length(samples)) samples <- unique(ids)
stopifnot(!anyDuplicated(samples), all(samples %in% ids))
keep <- ids %in% samples
cells <- rownames(meta)[keep]
labels <- as.character(meta$cell_type[keep])
if (anyNA(labels) || any(!nzchar(labels)) || length(unique(labels)) < 2L) {
  stop("先完成 04 的人工注释，所选切片至少需要两类有效标签")
}
meta <- data.frame(labels = factor(labels), samples = factor(ids[keep], levels = samples),
                   row.names = cells)
expr <- SeuratObject::LayerData(obj, assay = VISIUM_HD$assay, layer = "data")[, cells, drop = FALSE]

# 先按图像提取全分辨率像素坐标，按条形码重排，避免把不同切片拼成一个空间。
positions <- lapply(Seurat::Images(obj), function(image) {
  coords <- spatial_coordinates(obj, image)
  coords <- coords[coords$cell_id %in% cells, , drop = FALSE]
  if (!nrow(coords)) return(NULL)
  coords$sample <- as.character(meta[coords$cell_id, "samples"])
  coords$um_per_pixel <- VISIUM_HD$bin_size / Seurat::ScaleFactors(obj[[image]])$spot
  coords
})
positions <- do.call(rbind, positions)
stopifnot(!anyDuplicated(positions$cell_id), setequal(cells, positions$cell_id))
rownames(positions) <- positions$cell_id
positions <- positions[cells, ]
scales <- unique(positions[c("sample", "um_per_pixel")])
stopifnot(!anyDuplicated(scales$sample), all(is.finite(scales$um_per_pixel)), all(scales$um_per_pixel > 0))
factors <- data.frame(ratio = scales$um_per_pixel[match(samples, scales$sample)],
                      tol = VISIUM_HD$bin_size / 2, row.names = samples)
coords <- as.matrix(positions[c("x", "y")])
stopifnot(identical(rownames(coords), colnames(expr)), all(is.finite(coords)))
save_table(cbind(positions, label = labels), file.path(out, "Bin_coordinates.tsv"))

chat <- createCellChat(object = expr, meta = meta, group.by = "labels",
                       datatype = "spatial", coordinates = coords, spatial.factors = factors)
db <- if (params$species == "human") CellChatDB.human else CellChatDB.mouse
chat@DB <- subsetDB(db, search = "Secreted Signaling", key = "annotation")
chat <- subsetData(chat)
chat <- identifyOverExpressedGenes(chat, do.fast = requireNamespace("presto", quietly = TRUE))
chat <- identifyOverExpressedInteractions(chat, variable.both = FALSE)
# 复用原脚本的范围筛选和截尾均值，不使用连续距离衰减。
chat <- computeCommunProb(chat, type = "truncatedMean", trim = 0.1, distance.use = FALSE,
                          interaction.range = params$interaction_range_um, contact.knn.k = 6,
                          nboot = params$nboot, seed.use = SEED)
chat <- filterCommunication(chat, min.cells = params$min_bins)
if (!any(chat@net$prob > 0 & chat@net$pval < 0.05)) {
  stop("所选切片没有通过阈值的互作，请核对物种、基因名、分组和表达量")
}
chat <- computeCommunProbPathway(chat)
chat <- aggregateNet(chat)
chat <- netAnalysis_computeCentrality(chat, slot.name = "netP")
save_object(chat, file.path("00-data/processed/CellChat", params$analysis, "netP.rds"))
save_table(subsetCommunication(chat), file.path(out, "Interactions.csv"))
save_table(data.frame(pathway = chat@netP$pathways), file.path(out, "Pathways.tsv"))
for (stat in c("count", "weight")) {
  mat <- chat@net[[stat]]
  save_table(data.frame(source = rownames(mat), mat, check.names = FALSE),
             file.path(out, paste0(tools::toTitleCase(stat), ".tsv")))
}
save_results_note(file.path(out, "README_results_CN.md"), c(
  "# 空间通信",
  paste("切片", paste(samples, collapse = ", ")),
  paste("范围（µm）", params$interaction_range_um, "，最小 bin 数", params$min_bins),
  "各切片独立计算空间距离。通信强度按所选切片共同估计，空间图在各切片上展示同一网络。",
  "bin 可以混合多种细胞，通信为模型推断。组间推断还需要独立的生物学重复。"
))
