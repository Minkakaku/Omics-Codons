# 按样本、按组分别统计。组比例按该组的所有细胞计算。
source("standard_Seurat/00_setup.R")
make_sankey <- TRUE
sc <- qs_read(file.path(objects, "04.sc_annotated.qs2"))
colors <- sc@misc$cell_type_colors

for (field in c("sample", "group")) {
  counts <- table(unit = factor(sc[[field, drop = TRUE]]), cell_type = sc$cell_type)
  fractions <- prop.table(counts, margin = 1)
  stem <- file.path(proportion_dir, paste0("sc_proportion_by_", field))
  write.csv(as.data.frame.matrix(counts), paste0(stem, "_count.csv"))
  write.csv(as.data.frame.matrix(fractions), paste0(stem, "_fraction.csv"))
  p <- ggplot(as.data.frame(fractions), aes(unit, Freq, fill = cell_type)) +
    geom_col() + scale_fill_manual(values = colors) +
    scale_y_continuous(labels = scales::percent) + theme_classic() +
    labs(x = field, y = "Cell fraction") + theme(axis.text.x = element_text(angle = 45, hjust = 1))
  save_plot(p, stem, 10, 6)
}
if (make_sankey) {
  flows <- as.data.frame(table(group = factor(sc$group), cell_type = sc$cell_type))
  p <- ggplot(subset(flows, Freq > 0), aes(axis1 = group, axis2 = cell_type, y = Freq)) +
    ggalluvial::geom_alluvium(aes(fill = cell_type), width = 0.15) +
    ggalluvial::geom_stratum(width = 0.15, fill = "white") +
    geom_text(stat = ggalluvial::StatStratum, aes(label = after_stat(stratum)), size = 3) +
    scale_fill_manual(values = colors) + scale_x_discrete(limits = c("Group", "Cell type")) +
    theme_classic() + labs(y = "Cells")
  save_plot(p, file.path(proportion_dir, "sc_proportion_sankey_group_to_celltype"), 12, 8)
}
qs_save(sc, file.path(objects, "05.sc_final.qs2"))
