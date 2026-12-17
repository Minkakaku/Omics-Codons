source("00-workflow/standard_R/00_setup.R")
library(ggplot2)
meta <- read.delim("config/samples.tsv", colClasses = "character", check.names = FALSE)
stopifnot(nrow(meta)>0, !anyNA(meta$SampleID), all(nzchar(meta$SampleID)), !anyNA(meta$Group), all(nzchar(meta$Group)), !anyDuplicated(meta$SampleID))
counts <- as.matrix(read.delim(cfg$counts, row.names = 1, check.names = FALSE))
counts <- counts[, meta$SampleID, drop = FALSE]
stopifnot(is.numeric(counts), all(is.finite(counts)), all(counts >= 0),
          all(counts == round(counts)), all(colSums(counts) > 0))
counts <- counts[rowSums(counts) > 0, , drop = FALSE]
out <- "01-ASV"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create("00-data/processed", recursive = TRUE, showWarnings = FALSE)
saveRDS(list(counts = counts, samples = meta), "00-data/processed/01_ASV.rds")
qc <- transform(meta, reads = colSums(counts), observed = colSums(counts > 0))
write.table(qc, file.path(out,"Sample_QC.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
for (metric in c("reads", "observed")) {
  p <- ggplot(qc, aes(factor(SampleID, levels = meta$SampleID), .data[[metric]], fill = Group)) +
    geom_col() + theme_classic() + scale_fill_manual(values = group_colors(meta$Group)) +
    labs(x = NULL, y = metric) + theme(axis.text.x = element_text(angle = 55, hjust = 1))
  save_pair(p, file.path(out, tools::toTitleCase(metric)), 9, 5)
}

if (file.exists(cfg$taxonomy)) {
  taxonomy <- read.delim(cfg$taxonomy, row.names = 1, check.names = FALSE, quote = "")
  taxa <- taxonomy[match(rownames(counts), rownames(taxonomy)), , drop = FALSE]
  genus <- as.character(taxa$Genus)
  stopifnot(length(genus) == nrow(counts))
  genus[is.na(genus) | !nzchar(genus)] <- "Unassigned"
  sums <- rowsum(counts, group = genus)
  relative <- sweep(sums, 2, colSums(sums), "/")
  labels <- if ("Taxonomy" %in% names(taxa)) as.character(taxa$Taxonomy) else genus
  tab <- data.frame(Genus = rownames(sums), Taxonomy = labels[match(rownames(sums), genus)],
                    relative, check.names = FALSE)
  write.table(tab, file.path(out,"Genus_relative.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  keep <- head(order(rowMeans(relative), decreasing = TRUE), 10)
  main <- relative[keep, , drop = FALSE]
  if (nrow(relative)>10) main <- rbind(main, Others = pmax(0, 1-colSums(main)))
  d <- as.data.frame(as.table(main), responseName = "Abundance")
  names(d) <- c("Genus", "SampleID", "Abundance")
  p <- ggplot(d, aes(SampleID, Abundance, fill = Genus)) + geom_col() + theme_classic() +
    scale_fill_manual(values = npg_colors(nrow(main))) + labs(x = NULL, y = "Relative abundance") +
    theme(axis.text.x = element_text(angle = 55, hjust = 1))
  save_pair(p, file.path(out,"Genus_composition"), 10, 5)
}
