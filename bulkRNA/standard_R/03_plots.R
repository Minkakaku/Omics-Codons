source("standard_R/00_setup.R")
library(ggplot2)
cfg <- yaml::read_yaml("config/counts.yaml")
method <- tolower(cfg$method)
pairs <- read.delim("config/contrasts.tsv", colClasses = "character")
for (i in seq_len(nrow(pairs))) {
  label <- paste(pairs$case[i], pairs$control[i], sep = "_vs_")
  input <- file.path("results/02_differential", method, label)
  out <- file.path("results/03_plots", method, label)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  table <- read.delim(file.path(input, "all_results.tsv"), check.names = FALSE)
  table$fc <- if (method == "deseq2") table$log2FoldChange else table$logFC
  table$q <- switch(method, deseq2 = table$padj, edger = table$FDR, limma = table$adj.P.Val)
  table <- table[is.finite(table$fc) & is.finite(table$q), ]
  hit <- table$q <= cfg$padj & abs(table$fc) >= cfg$log2fc
  table$direction <- ifelse(hit, ifelse(table$fc > 0, "Up", "Down"), "Other")
  cols <- c(Up = npg[1], Down = npg[4], Other = palette_config$missing)
  p <- ggplot(table, aes(fc, -log10(pmax(q, 1e-300)), color = direction)) +
    geom_point(size = 1) + scale_color_manual(values = cols) + theme_classic() +
    geom_vline(xintercept = c(-1, 1) * cfg$log2fc, linetype = 2) +
    geom_hline(yintercept = -log10(cfg$padj), linetype = 2) +
    labs(x = "log2 fold change", y = "-log10 adjusted p", title = label)
  save_pair(p, file.path(out, "volcano"))
  counts <- read_counts_matrix(file.path(input, "counts_matrix.filtered.tsv"), "gene_id")
  storage.mode(counts) <- "numeric"
  x <- calc_log2_cpm(counts)
  table$mean <- rowMeans(x)[as.character(table$gene_id)]
  ma <- ggplot(table, aes(mean, fc, color = direction)) + geom_point(size = 1) +
    geom_hline(yintercept = 0) + scale_color_manual(values = cols) + theme_classic() +
    labs(x = "Mean log2(CPM + 1)", y = "log2 fold change", title = label)
  save_pair(ma, file.path(out, "MA"))
  genes <- as.character(head(table$gene_id[hit][order(table$q[hit])], 50))
  mat <- x[genes, , drop = FALSE]
  mat <- mat[apply(mat, 1, sd) > 0, , drop = FALSE]
  if (nrow(mat)) {
    hm <- pheatmap::pheatmap(mat, scale = "row", cluster_rows = nrow(mat) > 1,
                            color = colorRampPalette(diverging)(101), silent = TRUE)
    save_pair(hm$gtable, file.path(out, "top_genes"), 8, max(5, nrow(mat) * 0.2))
  }
}
