# 分母只包含所选母群中保留的细胞。按样本、按组汇总，再分别画指定比较。
source("00-workflow/subcluster_Seurat/00_target.R")
source("00-workflow/standard_Seurat/proportion_plots.R")
sub <- sample_groups(qs_read(annotated))
meta <- sub[[]]
colors <- sub@misc$sub_cell_type_colors
prefix <- file.path(out, paste0(name, "_subtype"))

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
    stem <- paste0(prefix, "_by_", field, suffix)
    alias <- if (!length(groups)) file.path(out, paste0("subcluster_proportion_by_", field)) else character()
    plot_composition(df, field, "sub_cell_type", colors, stem,
                     write_table = !length(groups) || nrow(df) < nrow(meta), aliases = alias)
  }
  if (make_sankey) {
    plot_sankey(df$group, df$sub_cell_type, colors, "sub_cell_type", sankey_min_count,
                paste0(prefix, "_sankey_group_to_celltype", suffix))
  }
}
