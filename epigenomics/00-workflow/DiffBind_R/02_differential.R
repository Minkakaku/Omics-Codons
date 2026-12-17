source("00-workflow/DiffBind_R/00_setup.R")
stopifnot(requireNamespace("edgeR", quietly=TRUE), requireNamespace("DESeq2", quietly=TRUE))
out <- file.path("02-differential",label)
dir.create(out, recursive=TRUE, showWarnings=FALSE)
obj <- readRDS(file.path(object_dir, "01_counts.rds"))
if (!identical(samples,obj$samples) || cfg$group_by != obj$group_by) stop("样本或分组已更改，请重跑 01")
db <- dba.contrast(obj$db, design=paste0("~",cfg$group_by),
                   contrast=c(cfg$group_by,cfg$case,cfg$control), minMembers=2)
db <- dba.analyze(db, method=DBA_ALL_METHODS, bParallel=FALSE)
saveRDS(db, file.path(object_dir,"02_differential.rds"))
write.table(dba.show(db, bContrasts=TRUE),file.path(out,"contrast.tsv"),
            sep="\t", quote=FALSE, row.names=FALSE)

hits <- list()
methods <- c(edgeR=DBA_EDGER, DESeq2=DBA_DESEQ2)
for (key in names(methods)) {
  res <- dba.report(db, method=methods[[key]], contrast=1, th=1, precision=0)
  tab <- as.data.frame(res)
  write.table(tab, file.path(out,paste0(key,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
  sig <- tab[is.finite(tab$FDR) & tab$FDR < cfg$fdr, ,drop=FALSE]
  # GRanges 是 1-based 闭区间，BED 用 0-based 半开区间。带方向的 Fold 保留在 TSV。
  bed <- data.frame(chrom=as.character(sig$seqnames), start=sig$start-1L, end=sig$end)
  write.table(bed, file.path(out,paste0(key,"_significant.bed")),sep="\t",quote=FALSE,
              row.names=FALSE, col.names=FALSE)
  hits[[key]] <- do.call(paste,c(bed,sep="_"))
}
# 使用同一显著性阈值和峰坐标绘制两种方法的交集。
draw_pair("overlap", function() {
  common <- length(intersect(hits$edgeR, hits$DESeq2))
  plot.new()
  plot.window(xlim=c(0,1),ylim=c(0,1),asp=1)
  symbols(c(0.34,0.66),c(0.5,0.5),circles=rep(0.32,2),inches=FALSE,
          fg=npg[1:2],bg=adjustcolor(npg[1:2],alpha.f=0.42),add=TRUE)
  text(c(0.2,0.5,0.8),0.5,c(length(hits$edgeR)-common,common,length(hits$DESeq2)-common))
  text(c(0.26,0.74),0.87,names(methods))
  title(main=label,sub=paste("FDR <", cfg$fdr))
})
