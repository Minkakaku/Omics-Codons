cfg <- yaml::read_yaml("config/analysis.yaml")
stopifnot(cfg$workflow %in% c("Metabolomics", "Lipidomics"))
# Numbered stages live at the project root. Keep the two workflows separate within each stage.
result_dirs <- list(
  identified = file.path("01-MS_identified_summary", cfg$workflow),
  classification = file.path("02-Functional_classification", cfg$workflow),
  differential = file.path("03-Differential_abundance", cfg$workflow),
  enrichment = file.path("04-Functional_annotation_and_enrichment", cfg$workflow),
  network = file.path("05-Pathway_network_analysis", cfg$workflow),
  maps = file.path("06-KEGG_pathway_image", cfg$workflow)
)
cfg$data_final_table <- file.path(result_dirs$identified,
  if (cfg$workflow == "Metabolomics") "Table_1_2_MS_identified_metabolites_detail_normalized.xls" else
  "Table_1_2_MS_identified_lipids_detail_normalized.xlsx")
# 优先使用项目内的 KEGG 通路列表。联网时仅查询物种代码。
pathway_ids <- function() {
  src <- cfg$pathway_list
  if (!file.exists(src)) src <- paste0("https://rest.kegg.jp/list/pathway/", cfg$organism)
  sub(paste0("^(path:)?", cfg$organism), "map", data.table::fread(src, header = FALSE)[[1]])
}
# 项目内统一使用 Nature/NPG。对照与实验的颜色可按名称设定。
palette_config <- yaml::read_yaml("config/palette.yaml")
violin_style <- palette_config$violin
source("00-workflow/standard_R/violin.R")
npg <- unlist(palette_config$categorical)
diverging <- unlist(palette_config$diverging)
sequential <- unlist(palette_config$sequential)
npg_colors <- function(n) {
  if (n <= length(npg)) return(npg[seq_len(n)])
  extra <- n - length(npg)
  c(npg, grDevices::colorRampPalette(npg)(2 * extra + 1)[2 * seq_len(extra)])
}
group_colors <- function(groups) {
  groups <- unique(as.character(groups))
  colors <- setNames(npg_colors(length(groups)), groups)
  fixed <- unlist(palette_config$groups)
  shared <- intersect(groups, names(fixed))
  colors[shared] <- fixed[shared]
  colors
}
options(
  ggplot2.discrete.colour = function(...) ggplot2::discrete_scale("colour", palette = npg_colors, ...),
  ggplot2.discrete.fill = function(...) ggplot2::discrete_scale("fill", palette = npg_colors, ...)
)

save_pair <- function(plot, stem, width = 7, height = 5) {
  ggplot2::ggsave(paste0(stem, ".png"), plot = plot, width = width, height = height, bg = "white", dpi = 300)
  ggplot2::ggsave(paste0(stem, ".pdf"), plot = plot, width = width, height = height, bg = "white")
}
