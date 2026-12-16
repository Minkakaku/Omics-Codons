# 由 score_all.py 调用。矩阵按基因 × 细胞传递，不修改原始对象。
args <- commandArgs(trailingOnly = TRUE)
work <- args[2]
path <- function(name) file.path(work, name)
write_tab <- function(x, name) write.table(x, path(name), sep = "\t", quote = FALSE, row.names = FALSE)
suppressPackageStartupMessages(library(Matrix))

if (args[1] == "export") {
  input <- args[3]
  assay <- args[4]
  layer <- args[5]
  suppressPackageStartupMessages(library(Seurat))
  obj <- if (grepl("\\.qs2$", input, ignore.case = TRUE)) qs2::qs_read(input) else readRDS(input)
  if (inherits(obj[[assay]], "Assay5")) obj <- JoinLayers(obj, assay = assay)
  if (!layer %in% Layers(obj[[assay]])) stop("Requested expression layer is missing")
  x <- LayerData(obj, assay = assay, layer = layer)
  stopifnot(nrow(x) > 0, ncol(x) > 0, !anyDuplicated(rownames(x)))
  md <- obj[[]][colnames(x), args[6:8], drop = FALSE]
  names(md) <- c("sample", "group", "cell_type")
  if (anyNA(md)) stop("Incomplete sample, group or cell type metadata")
  if ("umap" %in% Reductions(obj)) {
    coords <- Embeddings(obj, "umap")[colnames(x), 1:2, drop = FALSE]
    md$u1 <- coords[, 1]
    md$u2 <- coords[, 2]
  }
  write_tab(data.frame(cell_id = colnames(x), md), "cells.tsv")
  writeLines(rownames(x), path("genes.txt"), useBytes = TRUE)
  writeMM(as(x, "CsparseMatrix"), path("expr.mtx"))
  quit(save = "no")
}

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])),
                 "aucell_scores.R"))
methods <- strsplit(args[3], ",", fixed = TRUE)[[1]]
seed <- as.integer(args[4])
block <- as.integer(args[5])
min_size <- as.integer(args[6])
x <- as(readMM(path("expr.mtx")), "CsparseMatrix")
rownames(x) <- readLines(path("genes.txt"), encoding = "UTF-8")
colnames(x) <- paste0("C", seq_len(ncol(x)))
sets <- strsplit(readLines(path("sets.tsv"), encoding = "UTF-8"), "\t", fixed = TRUE)
names(sets) <- vapply(sets, "[", "", 1)
sets <- lapply(sets, "[", -1)
idx <- scan(path("sample_index.txt"), quiet = TRUE, what = integer())
stopifnot(length(idx) == ncol(x))
design <- sparseMatrix(i = seq_along(idx), j = idx, x = 1)
averages <- x %*% design %*% Diagonal(x = 1 / colSums(design))
colnames(averages) <- paste0("P", seq_len(ncol(averages)))
blocks <- split(seq_len(ncol(x)), ceiling(seq_len(ncol(x)) / block))
if (length(blocks) > 1 && length(tail(blocks, 1)[[1]]) == 1) {
  n <- length(blocks)
  blocks[[n - 1]] <- c(blocks[[n - 1]], blocks[[n]])
  blocks[[n]] <- NULL
}
# 所有返回矩阵均为基因集 × 细胞，按原始 ID 对齐。
by_block <- function(fun) {
  do.call(cbind, lapply(blocks, function(i) {
    part <- x[, i, drop = FALSE]
    result <- fun(part)
    result[names(sets), colnames(part), drop = FALSE]
  }))
}

gsva_scores <- function(mat, method) {
  constructor <- switch(method, GSVA = GSVA::gsvaParam, ssGSEA = GSVA::ssgseaParam,
                        ssGSEA_cell = GSVA::ssgseaParam, PLAGE = GSVA::plageParam,
                        Zscore = GSVA::zscoreParam)
  options <- list(exprData = as.matrix(mat), geneSets = sets, minSize = min_size)
  if (method == "GSVA") options$kcdf <- "Gaussian"
  # 按块时不使用各块独立的范围归一化，最后在全体细胞上统一处理。
  if (method == "ssGSEA_cell") options$normalize <- FALSE
  GSVA::gsva(do.call(constructor, options), verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
}

run_method <- function(method) {
  set.seed(seed)
  if (method == "AddModuleScore") {
    # Seurat 会改写含下划线的基因名，内部使用稳定位次 ID。
    ids <- paste0("F", seq_len(nrow(x)))
    features <- lapply(sets, function(g) ids[match(g, rownames(x))])
    rownames(x) <- ids
    obj <- SeuratObject::CreateSeuratObject(SeuratObject::CreateAssayObject(data = x))
    bins <- max(2L, min(24L, nrow(x) %/% 10L))
    ctrl <- min(100L, max(1L, nrow(x) %/% bins - 2L))
    obj <- Seurat::AddModuleScore(obj, features = features, name = "Signature", nbin = bins,
                                  ctrl = ctrl, seed = seed, search = FALSE)
    scores <- t(as.matrix(obj[[]][, paste0("Signature", seq_along(sets)), drop = FALSE]))
    rownames(scores) <- names(sets)
    return(scores)
  }
  if (method == "UCell") {
    scores <- UCell::ScoreSignatures_UCell(matrix = x, features = sets, name = NULL,
                 maxRank = min(1500L, nrow(x)), chunk.size = block, BPPARAM = BiocParallel::SerialParam())
    return(t(as.matrix(scores)))
  }
  if (method == "AUCell") {
    cutoff <- max(2L, ceiling(nrow(x) * 0.05))
    return(by_block(function(mat) aucell_score_block(mat, sets, cutoff)))
  }
  if (method == "singscore") {
    return(by_block(function(mat) {
      ranks <- singscore::rankGenes(as.matrix(mat))
      ans <- lapply(sets, function(g) {
        z <- singscore::simpleScore(ranks, upSet = g, centerScore = TRUE)
        setNames(z$TotalScore, rownames(z))
      })
      do.call(rbind, ans)
    }))
  }
  if (method == "VIPER") {
    # GMT 仅提供成员，构建正向等权集合，无调控方向推断。
    regulons <- lapply(sets, function(g) list(tfmode = setNames(rep(1, length(g)), g),
                                               likelihood = setNames(rep(1, length(g)), g)))
    class(regulons) <- "regulon"
    return(by_block(function(mat) viper::viper(as.matrix(mat), regulons, method = "none",
                  minsize = min_size, eset.filter = FALSE, cores = 1, verbose = FALSE)))
  }
  if (method == "ssGSEA_cell") {
    scores <- by_block(function(mat) gsva_scores(mat, method))
    span <- diff(range(scores, finite = TRUE))
    if (span > 0) scores <- scores / span
    return(scores)
  }
  if (ncol(averages) < 2 && method != "ssGSEA") stop("Need at least two sample x cell-type profiles")
  gsva_scores(averages, method)
}

for (method in methods) {
  tryCatch({
    scores <- as.matrix(run_method(method))
    units <- if (method %in% c("GSVA", "ssGSEA", "Zscore", "PLAGE")) colnames(averages) else colnames(x)
    stopifnot(nrow(scores) > 0L, all(rownames(scores) %in% names(sets)),
              !is.null(rownames(scores)), setequal(colnames(scores), units))
    write_tab(as.data.frame(t(scores[, units, drop = FALSE])), paste0(method, ".tsv"))
  }, error = function(e) writeLines(conditionMessage(e), path(paste0(method, ".error"))))
}
