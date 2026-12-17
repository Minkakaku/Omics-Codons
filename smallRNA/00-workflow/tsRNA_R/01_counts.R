source("00-workflow/tsRNA_R/00_setup.R")
out <- "01-Counts"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
if (cfg$input=="matrix") {
  mat <- as.matrix(read.delim(cfg$matrix, row.names=1, check.names=FALSE))
  mat <- mat[,ids,drop=FALSE]
} else if (cfg$input=="union") {
  # 已去接头的单端 FASTQ。按序列并集合并，各样本未观察到的序列补零。
  tabs <- lapply(samples$fastq, function(path) {
    reads <- ShortRead::readFastq(path)
    table(as.character(ShortRead::sread(reads)))
  })
  seqs <- Reduce(union, lapply(tabs,names))
  mat <- matrix(0L, nrow=length(seqs), ncol=length(ids), dimnames=list(seqs,ids))
  for (i in seq_along(tabs)) mat[names(tabs[[i]]),i] <- as.integer(tabs[[i]])
} else if (cfg$input=="seqpac") {
  files <- samples$fastq
  library_names <- sub("[.]fastq([.]gz)?$", "", basename(files))
  stopifnot(!anyDuplicated(library_names))
  obj <- seqpac::make_counts(input=files, trimming="seqpac", threads=cfg$threads, parse=cfg$parse)
  mat <- as.matrix(obj$counts)
  keys <- gsub("-", "_", library_names)
  stopifnot(!anyDuplicated(keys), all(keys %in% colnames(mat)))
  mat <- mat[,keys,drop=FALSE]
  colnames(mat) <- ids
} else stop("请指定 matrix、union 或 seqpac")
stopifnot(is.numeric(mat),all(is.finite(mat)),all(mat>=0),all(mat==round(mat)),all(colSums(mat)>0))
mat <- mat[rowSums(mat)>0,,drop=FALSE]
saveRDS(mat, "00-data/processed/01_counts.rds")
write.table(data.frame(sequence=rownames(mat),mat,check.names=FALSE),
            file.path(out,"Counts.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
qc <- data.frame(Sample_ID=ids, Group=samples$Group, reads=colSums(mat),
                 observed=colSums(mat>0))
write.table(qc,file.path(out,"Sample_QC.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
library(ggplot2)
p <- ggplot(qc,aes(Sample_ID,reads,fill=Group))+geom_col()+theme_classic()+
  scale_fill_manual(values=group_colors(qc$Group))+theme(axis.text.x=element_text(angle=45,hjust=1))
save_pair(p,file.path(out,"Reads"))
