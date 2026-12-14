# 单视野空间预览。使用 samples.tsv 里的 FOV，从项目根目录运行。
suppressPackageStartupMessages({
  library(Seurat)
  library(sf)
  library(ggplot2)
})
samples <- read.delim("config/samples.tsv", colClasses = "character", check.names = FALSE)
if (!nrow(samples) || anyDuplicated(samples$fov)) stop("请按每个视野一行填写 samples.tsv。")
fov <- samples$fov[1]  # 也可直接填指定视野名
if (!fov %in% samples$fov || grepl("[/\\\\]", fov) || fov %in% c("", ".", "..")) stop("请检查 FOV 名称。")
input <- samples$raw[match(fov, samples$fov)]
if (!grepl("^(/|[A-Za-z]:[/\\\\])", input)) input <- file.path("data/raw", input)
out <- file.path("results/01_Data_QC/Seurat", fov)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
colors <- unlist(yaml::read_yaml("config/palette.yaml")$sequential)

xenium.obj <- LoadXenium(input, fov = "fov", segmentations = "cell", flip.xy = TRUE)
metadata <- xenium.obj[[]]
print(head(metadata, n = 3))
write.table(metadata, file.path(out, "cell_metadata.tsv"), sep = "\t", quote = FALSE, col.names = NA)
p <- ImageFeaturePlot(xenium.obj, fov = "fov", features = "nCount_Xenium",
                      cols = colors, max.cutoff = "q95") + scale_y_reverse()
for (ext in c("png", "pdf")) {
  ggsave(file.path(out, paste0("nCount_Xenium.", ext)), p, width = 10, height = 16, dpi = 300)
}
