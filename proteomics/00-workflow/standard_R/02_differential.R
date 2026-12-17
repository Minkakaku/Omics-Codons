source("00-workflow/standard_R/00_setup.R")
library(limma)
library(ggplot2)
library(ggrepel)

samples <- read.delim("config/samples.tsv", colClasses = "character")
comparisons <- read.delim("config/contrasts.tsv", colClasses = "character")
quant <- data.table::fread(quant_file, data.table = FALSE, na.strings = c("", "NA"))
fields <- c("Protein accession", "Gene name", "Protein description")
if (cfg$level == "PTM") fields <- c(fields, "Position", "Amino acid")
stopifnot(nrow(comparisons) > 0, !anyDuplicated(samples$Sample),
          all(c(fields, samples$Sample) %in% names(quant)),
          cfg$diff_method %in% c("limma", "significance_B"), cfg$fc >= 1)
out <- file.path("02-differential", cfg$level)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

for (i in seq_len(nrow(comparisons))) {
  case <- comparisons$Case[i]
  control <- comparisons$Control[i]
  name <- paste(case, control, sep = "-vs-")
  s <- subset(samples, Group %in% c(control, case))
  s$Group <- factor(s$Group, levels = c(control, case))
  stopifnot(all(table(s$Group) > 0))
  x <- as.matrix(quant[s$Sample])
  stopifnot(is.numeric(x))
  keep <- rowSums(is.na(x)) < ncol(x) / 2
  for (g in c(control, case)) keep <- keep & rowSums(is.finite(x[, s$Group == g, drop = FALSE])) > 0
  if (cfg$paired) {
    stopifnot(cfg$diff_method == "limma", "Pair" %in% names(s), !anyNA(s$Pair),
              all(nzchar(s$Pair)), all(table(s$Pair, s$Group) == 1))
    s$Pair <- factor(s$Pair)
    keep <- keep & complete.cases(x)
  }
  if (cfg$diff_method == "significance_B") {
    stopifnot("Intensity" %in% names(quant))
    keep <- keep & is.finite(quant$Intensity) & quant$Intensity > 0
  }
  if (!any(keep)) stop("没有可比较的行，请检查分组与缺失值")
  x <- x[keep, , drop = FALSE]
  d <- quant[keep, c(fields, s$Sample), drop = FALSE]

  if (cfg$diff_method == "limma") {
    stopifnot(all(table(s$Group) >= 2))
    design <- if (cfg$paired) model.matrix(~ Pair + Group, s) else model.matrix(~ Group, s)
    fit <- eBayes(lmFit(x, design))
    d$log2FC <- fit$coefficients[, ncol(design)]
    d$P.Value <- fit$p.value[, ncol(design)]
  } else {
    # 归档中的强度加权 significance_B，PTM 使用固定的 5 个自由度。
    d$log2FC <- rowMeans(x[, s$Group == case, drop = FALSE], na.rm = TRUE) -
      rowMeans(x[, s$Group == control, drop = FALSE], na.rm = TRUE)
    intensity <- log2(quant$Intensity[keep])
    df <- if (cfg$level == "PTM") 5 else max(5, nrow(x) / 1000)
    q <- quantile(d$log2FC, c(0.5, 0.8413))
    if (diff(q) <= 0) stop("log2FC 分位数重合，无法估计 significance_B")
    z <- abs((d$log2FC - q[[1]]) / diff(q)) * (intensity - min(intensity) + 1) / 2
    d$P.Value <- 2 * pt(-z, df = df)
  }
  d$adj.P.Val <- p.adjust(d$P.Value, method = cfg$adjust)
  hit <- is.finite(d$adj.P.Val) & d$adj.P.Val < cfg$fdr & abs(d$log2FC) > log2(cfg$fc)
  d$Regulation <- ifelse(hit, ifelse(d$log2FC > 0, "up-regulated", "down-regulated"), "unchanged")
  data.table::fwrite(d, file.path(out, paste0("Table 2. DEPs list of ", name, ".xls")), sep = "\t")

  d$label <- ifelse(is.na(d[["Gene name"]]), d[["Protein accession"]], d[["Gene name"]])
  if (cfg$level == "PTM") d$label <- paste0(d$label, "_", d[["Amino acid"]], d$Position)
  best <- head(order(d$adj.P.Val[hit]), 10)
  v <- ggplot(d, aes(log2FC, -log10(pmax(adj.P.Val, 1e-300)), colour = Regulation)) +
    geom_point(alpha = 0.7) + theme_classic() +
    scale_colour_manual(values = setNames(c(npg[4], palette_config$missing, npg[1]),
      c("down-regulated", "unchanged", "up-regulated"))) +
    geom_hline(yintercept = -log10(cfg$fdr), linetype = 2) +
    geom_vline(xintercept = c(-1, 1) * log2(cfg$fc), linetype = 2) +
    geom_text_repel(data = d[which(hit)[best], ], aes(label = label), seed = 1) +
    labs(title = name, y = "-log10(adjusted P)")
  save_pair(v, file.path(out, paste0("Figure 2a. DEPs volcano of ", name)), 8, 8)
  rows <- which(hit & apply(x, 1, sd, na.rm = TRUE) > 0)
  if (length(rows) < 2) next
  h <- x[rows, , drop = FALSE]
  rownames(h) <- make.unique(d$label[rows])
  ann <- data.frame(Group = s$Group, row.names = s$Sample)
  heat <- pheatmap::pheatmap(h, scale = "row", cluster_cols = FALSE, cluster_rows = !anyNA(h),
    color = colorRampPalette(diverging)(101), annotation_col = ann, border_color = NA,
    annotation_colors = list(Group = group_colors(s$Group)), show_rownames = nrow(h) <= 60, silent = TRUE)
  save_pair(heat$gtable, file.path(out, paste0("Figure 2b. DEPs heatmap of ", name)), 6, 8)
}
