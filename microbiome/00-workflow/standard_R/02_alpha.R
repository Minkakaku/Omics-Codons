source("00-workflow/standard_R/00_setup.R")
library(ggplot2)
library(vegan)
obj <- readRDS("00-data/processed/01_ASV.rds")
meta <- obj$samples
x <- t(obj$counts)
out <- "02-Alpha"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

est <- estimateR(x)
indices <- data.frame(sample = rownames(x), observed_features = specnumber(x),
  shannon = diversity(x, "shannon"), simpson = diversity(x, "simpson"),
  chao1 = est["S.chao1", ], ace = est["S.ACE", ],
  goods_coverage = 1 - rowSums(x == 1) / rowSums(x))
write.table(indices, file.path(out, "indices.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
long <- tidyr::pivot_longer(indices, -sample, names_to = "metric", values_to = "value")
long <- long[is.finite(long$value), , drop = FALSE]
long$Group <- meta$Group[match(long$sample, meta$SampleID)]
p <- ggplot(long, aes(Group, value, fill = Group)) + geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.13, height = 0) + facet_wrap(~metric, scales = "free_y") +
  scale_fill_manual(values = group_colors(meta$Group)) + theme_classic() +
  theme(legend.position = "none") + labs(x = NULL, y = NULL)
save_pair(p, file.path(out, "alpha_diversity"), 10, 7)

# 抽平曲线仅用于评估测序深度，保留原始矩阵。
curves <- rarecurve(x, step = max(1, floor(max(rowSums(x))/80)), tidy = TRUE)
curves$Group <- meta$Group[match(curves$Site, meta$SampleID)]
write.table(curves, file.path(out, "rarefaction.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
p <- ggplot(curves, aes(Sample, Species, group = Site, colour = Group)) + geom_line() +
  scale_colour_manual(values = group_colors(meta$Group)) + theme_classic() +
  labs(x = "Reads sampled", y = "Observed ASVs")
save_pair(p, file.path(out, "rarefaction"), 8, 5)
