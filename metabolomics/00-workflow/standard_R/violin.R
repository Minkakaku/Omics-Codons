# x 是横轴类别。按样本展示定量值时，同组样本共用颜色。
qc_violin <- function(x, value, key, ylab, group = x, xlab = NULL, reference = NULL) {
  d <- data.frame(category = factor(x), value = value, series = factor(group))
  colors <- unlist(violin_style$colors, use.names = FALSE)
  n <- nlevels(d$series)
  if (!length(colors)) stop("请在 config/palette.yaml 中设置 violin.colors。")
  if (n > length(colors)) {
    more <- grDevices::colorRampPalette(colors)(2 * n + 1)
    colors <- c(colors, setdiff(more, toupper(colors)))
  }
  colors <- setNames(colors[seq_len(n)], levels(d$series))
  d <- d[is.finite(d$value) & !is.na(d$category) & !is.na(d$series), ]
  if (!nrow(d)) {
    return(ggplot() + annotate("text", x = 1, y = 1, label = "No finite values") +
             labs(y = ylab) + theme_classic() + theme(axis.text = element_blank()))
  }

  # 单值或恒定组只显示箱线，不人为添加噪声。
  varying <- tapply(d$value, d$category, function(z) min(z) < max(z))
  density <- d[d$category %in% names(which(varying)), ]
  categories <- levels(droplevels(d$category))
  angle <- if (length(categories) > 7 || any(nchar(categories, type = "width") > 7)) 45 else 0
  p <- ggplot(d, aes(category, value, fill = series, colour = series)) +
    geom_violin(data = density, trim = TRUE, width = 0.9, linewidth = 0.5) +
    geom_boxplot(width = 0.2, colour = "black", fill = "white", linewidth = 0.45,
                 outlier.shape = NA, show.legend = FALSE) +
    scale_x_discrete(limits = categories) +
    scale_colour_manual(aesthetics = c("colour", "fill"), values = colors,
                        limits = levels(droplevels(d$series)), name = NULL) +
    labs(x = xlab, y = ylab) + theme_classic(base_size = 16) +
    theme(axis.text = element_text(colour = "black"),
          axis.text.x = element_text(angle = angle, hjust = if (angle) 1 else 0.5),
          legend.position = "right", legend.title = element_blank())
  if (!is.null(reference)) {
    p <- p + geom_hline(yintercept = reference, linetype = 2, colour = "grey40")
  }

  # 只展示项目已核实的字母，按横轴名称匹配。QC 数据不自动做组间检验。
  labels <- unlist(violin_style$letters[[key]])
  if (length(labels)) {
    peaks <- aggregate(value ~ category + series, d, max)
    peaks$label <- unname(labels[as.character(peaks$category)])
    peaks <- peaks[!is.na(peaks$label) & nzchar(peaks$label), ]
    p <- p + geom_text(data = peaks, aes(label = label), vjust = -0.55,
                       size = 6.5, show.legend = FALSE) +
      scale_y_continuous(expand = expansion(mult = c(0.05, 0.18), add = 0))
  }
  p
}
