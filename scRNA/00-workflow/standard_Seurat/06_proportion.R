# 按样本、按组汇总，再分别画指定比较。组比例以该组所有保留细胞为分母。
source("00-workflow/standard_Seurat/00_setup.R")
proportion_dir <- result_dirs$proportion
dir.create(proportion_dir, recursive = TRUE, showWarnings = FALSE)
sc <- sample_groups(qs_read(file.path(objects, "04.sc_annotated.qs2")))
meta <- sc[[]]
colors <- sc@misc$cell_type_colors
prefix <- file.path(proportion_dir, "sc_proportion")

comparisons <- list(c("CON", "EXP"))  # 可继续添加比较，list() 表示只画全体
make_sankey <- TRUE
sankey_min_count <- 1L

for (groups in c(list(NULL), comparisons)) {
  df <- meta
  suffix <- ""
  if (length(groups)) {
    missing <- setdiff(groups, as.character(meta$group))
    if (length(missing)) {
      warning("跳过缺少分组的比较 ", paste(groups, collapse = " vs "))
      next
    }
    df <- meta[meta$group %in% groups, , drop = FALSE]
    df$group <- factor(df$group, levels = groups)
    tag <- gsub("[^[:alnum:]_]+", "_", paste(groups, collapse = "_vs_"))
    suffix <- paste0("_", gsub("^_+|_+$", "", tag))
  }
  for (field in c("sample", "group")) {
    counts <- table(unit = factor(df[[field]]), cell_type = factor(df$cell_type))
    stem <- paste0(prefix, "_by_", field, suffix)
    # 比较覆盖全体时复用全体表，比较图仍单独保存。
    if (!length(groups) || nrow(df) < nrow(meta)) {
      tab <- as.data.frame(counts, responseName = "cells")
      tab$total_cells <- unname(rowSums(counts)[as.character(tab$unit)])
      tab$fraction <- tab$cells / tab$total_cells
      if (field == "sample") tab$group <- df$group[match(tab$unit, df$sample)]
      names(tab)[1] <- field
      write.csv(tab, paste0(stem, ".csv"), row.names = FALSE)
    }
    p <- ggplot(as.data.frame(counts), aes(unit, Freq, fill = cell_type)) +
      geom_bar(stat = "identity", position = "fill") + scale_fill_manual(values = colors) +
      scale_y_continuous(labels = scales::percent) + theme_bw() +
      labs(x = field, y = "Cell fraction") + theme(axis.text.x = element_text(angle = 45, hjust = 1))
    save_plot(p, stem, 12, 8)
  }
  if (make_sankey) {
    plot_sankey(df$group, df$cell_type, colors, "cell_type", sankey_min_count,
                paste0(prefix, "_sankey_group_to_celltype", suffix))
  }
}
qs_save(sc, file.path(objects, "05.sc_final.qs2"))
