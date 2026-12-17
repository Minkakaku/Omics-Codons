# 全局和亚群共享同一套统计范围、配色和输出规则。
plot_composition <- function(df, field, label, colors, stem, write_table, aliases = character()) {
  counts <- table(unit = factor(df[[field]]), type = factor(df[[label]]))
  tab <- as.data.frame(counts, responseName = "cells")
  tab$total_cells <- unname(rowSums(counts)[as.character(tab$unit)])
  tab$fraction <- tab$cells / tab$total_cells
  if (field == "sample") tab$group <- df$group[match(tab$unit, df$sample)]
  background <- colSums(counts) / sum(counts)
  tab$expected <- tab$total_cells * unname(background[as.character(tab$type)])
  tab$roe <- ifelse(tab$expected > 0, tab$cells / tab$expected, NA_real_)
  if (write_table) {
    output <- tab
    names(output)[1:2] <- c(field, label)
    write.csv(output, paste0(stem, ".csv"), row.names = FALSE)
  }

  style <- theme_bw() + theme(panel.grid = element_blank(),
                              axis.text.x = element_text(angle = 45, hjust = 1))
  p <- ggplot(tab, aes(unit, fraction, fill = type)) +
    geom_col(colour = NA, linewidth = 0) + scale_fill_manual(values = colors) +
    scale_y_continuous(labels = scales::percent) + style +
    labs(x = field, y = "Cell fraction", fill = label)
  save_plot(p, stem, 12, 8, aliases = aliases)

  if (nrow(counts) < 2 || !any(is.finite(tab$roe))) return(invisible(NULL))
  upper <- max(2, ceiling(max(tab$roe, na.rm = TRUE)))
  heatmap <- ggplot(tab, aes(unit, type)) +
    geom_tile(aes(fill = roe), colour = NA, linewidth = 0) +
    geom_text(aes(label = sprintf("%.2f", roe), colour = roe < 0.4), size = 2.8, na.rm = TRUE) +
    scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
    scale_fill_gradientn(colours = unlist(palette_cfg$diverging), values = c(0, 1 / upper, 1),
                         limits = c(0, upper), breaks = c(0, 1, upper), na.value = palette_cfg$missing) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(limits = rev(colnames(counts)), expand = c(0, 0)) +
    labs(x = field, y = NULL, fill = "ROE") + style + theme(axis.ticks = element_blank())
  save_plot(heatmap, paste0(stem, "_ROE"), max(4, 0.7 * nrow(counts) + 2.5),
            max(3, 0.35 * ncol(counts) + 1.5))
}
