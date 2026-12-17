# 从 03 的 marker 做逐群富集。默认读取本地长表，联网下载 KEGG 注释需明确指定物种。
source("00-workflow/standard_Seurat/00_setup.R")
require_optional("clusterProfiler")
args <- commandArgs(trailingOnly = TRUE)
online <- length(args) > 0
if (online) {
  if (length(args) != 2L || args[1] != "--online" || !args[2] %in% c("human", "mouse")) {
    stop("联网模式请使用 --online human 或 --online mouse")
  }
  human <- args[2] == "human"
  org_db <- if (human) "org.Hs.eg.db" else "org.Mm.eg.db"
  require_optional(org_db)
} else {
  ref <- read.delim("00-data/reference/KEGG.tsv", colClasses = "character", quote = "")
  ref <- unique(ref[c("pathway", "term", "gene")])
  if (!nrow(ref) || anyNA(ref) || any(ref == "") || anyDuplicated(unique(ref[1:2])$pathway)) {
    stop("请为每个 pathway 提供一个 term 和非空的 gene 符号")
  }
}
markers <- read.csv(file.path(MARKER_DIR, "All_markers.csv"))
filtered <- subset(markers, p_val_adj < 0.05 & pct.1 > 0.25 & abs(avg_log2FC) > 1)
out <- file.path(MARKER_DIR, "KEGG")
save_results_note(file.path(out, "README_results_CN.md"), c(
  "# 逐群 KEGG 富集",
  if (online) paste("使用 KEGG 在线注释，物种", args[2]) else "使用 00-data/reference/KEGG.tsv 的基因符号与通路。",
  "输入为 03 的 marker，要求 p_val_adj < 0.05、pct.1 > 0.25、|avg_log2FC| > 1。",
  "背景为参考中有注释的基因。通路包含 10 至 500 个基因，使用 BH 校正。仅为有显著结果的群画图。"
))
counts <- list()
for (id in unique(as.character(markers$cluster))) {
  genes <- unique(filtered$gene[filtered$cluster == id])
  folder <- file.path(out, paste0("cluster_", utils::URLencode(id, reserved = TRUE)))
  save_table(data.frame(gene = genes), file.path(folder, "Genes.tsv"))
  counts[[id]] <- data.frame(cluster = id, markers = length(genes), tested = 0, significant = 0)
  if (!length(genes)) next
  if (online) {
    symbols <- intersect(genes, AnnotationDbi::keys(getExportedValue(org_db, org_db), keytype = "SYMBOL"))
    if (!length(symbols)) next
    ids <- clusterProfiler::bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org_db)
    save_table(ids, file.path(folder, "Entrez_ids.tsv"))
    if (!nrow(ids)) next
    x <- clusterProfiler::enrichKEGG(
      unique(ids$ENTREZID), organism = if (human) "hsa" else "mmu", keyType = "ncbi-geneid",
      pvalueCutoff = 0.05, pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500, qvalueCutoff = 0.2
    )
  } else {
    if (!any(genes %in% ref$gene)) next
    x <- clusterProfiler::enricher(
      genes, TERM2GENE = unique(ref[c("pathway", "gene")]), TERM2NAME = unique(ref[1:2]),
      pvalueCutoff = 0.05, pAdjustMethod = "BH", minGSSize = 10, maxGSSize = 500, qvalueCutoff = 0.2
    )
  }
  if (is.null(x)) next
  save_table(x@result, file.path(folder, "Enrichment.csv"))
  sig <- as.data.frame(x)
  counts[[id]]$tested <- nrow(x@result)
  counts[[id]]$significant <- nrow(sig)
  if (!nrow(sig)) next
  top <- head(sig[order(sig$p.adjust, sig$pvalue), ], 10)
  top$ratio <- as.numeric(sub("/.*", "", top$GeneRatio)) / as.numeric(sub(".*/", "", top$GeneRatio))
  save_table(top, file.path(folder, "DotPlot.tsv"))
  top$ID <- factor(top$ID, levels = rev(top$ID))
  lab <- vapply(top$Description, function(x) paste(strwrap(x, width = 50), collapse = "\n"), character(1))
  p <- ggplot(top, aes(ratio, ID, size = Count, colour = p.adjust)) +
    geom_point() + scale_y_discrete(labels = setNames(lab, top$ID)) +
    scale_colour_gradientn(colours = rev(HONGF_NPG_SEQUENTIAL)) +
    labs(x = "Gene ratio", y = NULL, title = paste("Cluster", id)) +
    theme_classic() + theme(panel.grid = element_blank(), axis.line = element_blank(),
                            panel.border = element_rect(fill = NA, colour = "black"))
  save_plot(p, file.path(folder, "DotPlot"), 9, max(4, 1.8 + 0.5 * nrow(top)), dpi = 300)
}
if (length(counts)) save_table(do.call(rbind, counts), file.path(out, "Clusters.tsv"))
