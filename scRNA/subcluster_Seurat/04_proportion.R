# 分母只包含本次选择的母群中保留的细胞。
source("subcluster_Seurat/00_target.R")
sub <- qs_read(annotated)
colors <- sub@misc$sub_cell_type_colors
for (field in c("sample", "group")) {
  counts <- table(unit = factor(sub[[field, drop = TRUE]]), sub_cell_type = sub$sub_cell_type)
  fractions <- prop.table(counts, margin = 1)
  stem <- file.path(out, paste0("subcluster_proportion_by_", field))
  write.csv(as.data.frame.matrix(counts), paste0(stem, "_count.csv"))
  write.csv(as.data.frame.matrix(fractions), paste0(stem, "_fraction.csv"))
  p <- ggplot(as.data.frame(fractions), aes(unit, Freq, fill = sub_cell_type)) +
    geom_col() + scale_fill_manual(values = colors) + scale_y_continuous(labels = scales::percent) +
    theme_classic() + labs(x = field, y = "Fraction within selected cells") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot(p, stem, 10, 6)
}
