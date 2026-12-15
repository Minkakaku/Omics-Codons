source("00-workflow/standard_R/00_setup.R")
library(ggplot2)
cfg <- yaml::read_yaml("config/counts.yaml")
samples <- read.delim("config/samples.tsv", colClasses = "character", check.names = FALSE)
samples <- validate_sample_sheet(samples, "sample_id", "group")
if (!nrow(samples) || anyNA(samples) || any(!nzchar(samples$sample_id)) || any(!nzchar(samples$group))) {
  stop("请补全样本表。")
}
ids <- samples$sample_id
if (cfg$input_type == "matrix") {
  counts <- read_counts_matrix(cfg$matrix, cfg$gene_column)
} else {
  counts <- build_counts_from_dir(cfg$input_dir, ids, cfg$input_type, NULL,
                                  cfg$gene_column, cfg$count_column)
}
counts <- as.matrix(order_counts_by_samples(counts, ids))
storage.mode(counts) <- "numeric"
if (any(!is.finite(counts)) || any(counts < 0) || any(colSums(counts) == 0)) {
  stop("需要非负原始计数，每个样本至少有一个非零计数。")
}
out <- "01_expression_qc"
write_counts_matrix(counts, out, "counts_matrix.raw.tsv")
qc <- data.frame(sample_id = ids, group = samples$group, library_size = colSums(counts),
                 detected_genes = colSums(counts > 0))
write.table(qc, file.path(out, "sample_qc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(samples, file.path(out, "sample_metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
filtered <- filter_counts(counts, cfg$min_counts, cfg$min_samples)
if (any(colSums(filtered) == 0)) stop("过滤后有空样本，请核对阈值。")
write_counts_matrix(filtered, out, "counts_matrix.filtered.tsv")
expr <- calc_log2_cpm(filtered)
write_matrix(expr, out, "log2cpm.filtered.tsv")
dir.create("00-data/processed", recursive = TRUE, showWarnings = FALSE)
saveRDS(list(counts = counts, samples = samples), "00-data/processed/01_counts.rds")

colors <- group_colors(samples$group)
for (key in c("library_size", "detected_genes")) {
  p <- ggplot(qc, aes(sample_id, .data[[key]], fill = group)) + geom_col() +
    scale_fill_manual(values = colors) + labs(x = NULL, y = key) + theme_classic() +
    theme(axis.text.x = element_text(angle = 60, hjust = 1))
  save_pair(p, file.path(out, key), max(6, length(ids) * 0.45))
}
if (ncol(expr) >= 3 && nrow(expr) >= 2) {
  fit <- prcomp(t(expr))
  variance <- round(100 * fit$sdev^2 / sum(fit$sdev^2), 1)
  scores <- cbind(samples, fit$x[, 1:2, drop = FALSE])
  write.table(scores, file.path(out, "PCA.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  p <- ggplot(scores, aes(PC1, PC2, color = group)) + geom_point(size = 3) +
    ggrepel::geom_text_repel(aes(label = sample_id), seed = 10) +
    scale_color_manual(values = colors) + theme_classic() +
    labs(x = paste0("PC1 (", variance[1], "%)"), y = paste0("PC2 (", variance[2], "%)"))
  save_pair(p, file.path(out, "PCA"))
  mat <- cor(expr)
  write.table(mat, file.path(out, "sample_correlations.tsv"), sep = "\t", quote = FALSE, col.names = NA)
  if (all(is.finite(mat))) {
    hm <- pheatmap::pheatmap(mat, color = colorRampPalette(diverging)(100), silent = TRUE)
    save_pair(hm$gtable, file.path(out, "sample_correlations"), 7, 7)
  }
}
