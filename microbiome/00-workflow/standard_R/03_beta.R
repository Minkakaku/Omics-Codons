source("00-workflow/standard_R/00_setup.R")
library(ggplot2)
library(vegan)
obj <- readRDS("00-data/processed/01_ASV.rds")
meta <- obj$samples
x <- t(obj$counts)
stopifnot(nrow(x) >= 3)
out <- "03-Beta"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
colors <- group_colors(meta$Group)
rel <- decostand(x, "total")
pc <- prcomp(sqrt(rel), center = TRUE)
axes <- list(PCA = pc$x[, 1:2, drop = FALSE])

for (method in c("bray", "jaccard")) {
  prefix <- tools::toTitleCase(method)
  d <- if (method == "bray") vegdist(rel, method = "bray") else vegdist(x, method = "jaccard", binary = TRUE)
  mat <- as.matrix(d)
  write.table(mat, file.path(out,paste0(prefix,".tsv")), sep = "\t", quote = FALSE, col.names = NA)
  if (max(d) == 0) next
  tree <- hclust(d, method = "average")
  ape::write.tree(ape::as.phylo(tree), file = file.path(out, paste0(prefix, ".nwk")))
  heat <- pheatmap::pheatmap(mat, cluster_rows = tree, cluster_cols = tree,
    color = colorRampPalette(sequential)(100), border_color = NA, silent = TRUE,
    annotation_col = data.frame(Group = meta$Group, row.names = meta$SampleID),
    annotation_colors = list(Group = colors))
  save_pair(heat$gtable, file.path(out, paste0(prefix, "_UPGMA")), 8, 7)
  axes[[paste0(method, "_PCoA")]] <- cmdscale(d, k = 2, eig = TRUE, add = TRUE)$points
  if (nrow(x) >= 5) {
    fit <- metaMDS(d, k = 2, trymax = 30, trace = FALSE)
    axes[[paste0(method, "_NMDS")]] <- fit$points
    writeLines(paste("stress", fit$stress), file.path(out, paste0(prefix, "_NMDS_stress.txt")))
  }
  if (length(colors) > 1 && min(table(meta$Group)) >= 2) {
    test <- anosim(d, meta$Group, permutations = cfg$permutations)
    write.table(data.frame(R = test$statistic, P = test$signif, permutations = test$permutations),
      file.path(out, paste0(prefix, "_ANOSIM.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
for (method in names(axes)) {
  coords <- axes[[method]]
  prefix <- paste0(toupper(substr(method, 1, 1)), substring(method, 2))
  if (ncol(coords) < 2) next
  d <- data.frame(SampleID = rownames(coords), Axis1 = coords[, 1], Axis2 = coords[, 2])
  d$Group <- meta$Group[match(d$SampleID, meta$SampleID)]
  write.table(d, file.path(out, paste0(prefix, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  p <- ggplot(d, aes(Axis1, Axis2, colour = Group)) + geom_point(size = 3) +
    ggrepel::geom_text_repel(aes(label = SampleID), show.legend = FALSE) +
    scale_colour_manual(values = colors) + coord_equal() + theme_classic() + ggtitle(method)
  save_pair(p, file.path(out, prefix))
}
