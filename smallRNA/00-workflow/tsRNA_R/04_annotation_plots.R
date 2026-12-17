source("00-workflow/tsRNA_R/00_setup.R")
library(seqpac)
library(ggplot2)
export_counts_only <- FALSE  # 另存不含注释的计数矩阵
out <- "04-Annotation"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
obj <- readRDS("00-data/processed/03_pac_trna.rds")
annotations <- anno(obj)
saveRDS(annotations,file.path(out,"PAC_tRNA_annotation.rds"))
write.csv(annotations,file.path(out,"PAC_tRNA_annotation.csv"))
trf <- annotations[grepl("tRF",annotations$class),,drop=FALSE]
trf$tRF_type <- rep("Other",nrow(trf))
trf$tRF_type[grepl("5'-tRF",trf$class)] <- "tRF-5"
trf$tRF_type[grepl("3'-tRF",trf$class)] <- "tRF-3"
trf$tRF_type[grepl("i'-tRF",trf$class)] <- "i-tRF"
saveRDS(trf,file.path(out,"tRF_annotation.rds"))
mat <- counts(obj)[rownames(trf),ids,drop=FALSE]
if (export_counts_only) write.csv(mat,file.path(out,"tRF_sequence_by_sample_counts.csv"))
write.csv(data.frame(sequence=rownames(trf),trf,mat,check.names=FALSE),
          file.path(out,"tRF_sequence_by_sample_counts_annotated.csv"),row.names=FALSE)
if (nrow(trf)) write.csv(rowsum(mat,group=trf$tRF_type),file.path(out,"tRF_type_by_sample.csv"))

# seqpac 的 log2FC 面板只比较列表的前两组，每行比较分别出图。
pairs <- read.delim("config/contrasts.tsv",colClasses="character")
if (!nrow(pairs)) stop("注释表已输出。请在 config/contrasts.tsv 指定绘图分组")
for (i in seq_len(nrow(pairs))) {
  groups <- c(pairs$Case[i],pairs$Control[i])
  stopifnot(length(unique(groups))==2, all(groups %in% samples$Group))
  result <- PAC_trna(PAC=obj, norm="cpm", filter=NULL, join=TRUE, top=cfg$top, log2fc=TRUE,
                     pheno_target=list("Group",groups), anno_target_1=list("type"),
                     anno_target_2=list("class"))
  plots <- result$plots
  panel <- cowplot::plot_grid(
    plots$Expression_Anno_1$Grand_means + scale_fill_discrete(),
    plots$Log2FC_Anno_1 + scale_fill_discrete() + labs(y="log2 fold change"),
    plots$Percent_bars$Grand_means + scale_fill_discrete(),nrow=1,ncol=3)
  save_pair(panel,file.path(out,paste0("PAC_tRNA_",paste(groups,collapse="_vs_"))),14,7)
}
