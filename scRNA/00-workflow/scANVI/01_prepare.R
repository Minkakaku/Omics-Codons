# 在单细胞项目根目录运行。对象必须保留 RNA counts，种子标签需人工审核。
suppressPackageStartupMessages(library(Seurat))
args <- commandArgs(trailingOnly=TRUE)
if(length(args)<3L || length(args)>4L) {
  stop("Usage: Rscript 01_prepare.R object.rds seeds.csv batch_column [features.csv]")
}
work <- "00-data/processed/scANVI"
out <- file.path(work,"input")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
obj <- readRDS(args[1])
if(!inherits(obj,"Seurat") || !"RNA"%in%Assays(obj)) stop("Expected a Seurat object with an RNA assay.")
ids <- colnames(obj)
if(!args[3] %in% colnames(obj[[]])) stop("Batch column not found.")
batch <- as.character(obj[[args[3],drop=TRUE]])
if(anyNA(batch) || any(!nzchar(trimws(batch)))) stop("Missing batch values.")
seeds <- read.csv(args[2],colClasses="character",na.strings="",check.names=FALSE)
stopifnot(all(c("cell_id","seed_label") %in% names(seeds)),!anyDuplicated(seeds$cell_id),
          !anyNA(seeds$cell_id),all(seeds$cell_id %in% ids),!anyNA(seeds$seed_label))
lab <- rep("Unknown",length(ids))
lab[match(seeds$cell_id,ids)] <- trimws(seeds$seed_label)
tab <- table(lab[lab!="Unknown"])
if(!any(lab=="Unknown") || any(!nzchar(lab)) || length(tab)<2L || min(tab)<2L)
  stop("Need unlabeled cells and at least two seed cells per class in at least two classes.")
if(!identical(Layers(obj[["RNA"]],search="^counts"),"counts"))
  stop("Join the RNA count layers in Seurat before export.")
a <- LayerData(obj,assay="RNA",layer="counts")
if(length(args)==4L) {
  g <- read.csv(args[4],colClasses="character",na.strings="",check.names=FALSE)$feature
} else {
  g <- head(VariableFeatures(obj[["RNA"]]),3000L)
}
if(length(g)<2L || anyNA(g) || anyDuplicated(g) || !all(g%in%rownames(a)))
  stop("Provide a feature column or select variable features on RNA.")
a <- as(a[g,ids,drop=FALSE],"dgCMatrix")
stopifnot(identical(rownames(a),g),identical(colnames(a),ids),all(is.finite(a@x)),
          all(a@x>=0),all(a@x==floor(a@x)),min(Matrix::colSums(a))>0)
obs <- data.frame(cell_id=ids,batch=batch,seed_label=lab,library_size=Matrix::colSums(a))
write.csv(obs,file.path(out,"obs.csv"),row.names=FALSE)
write.csv(data.frame(feature=g,total=Matrix::rowSums(a)),file.path(out,"features.csv"),row.names=FALSE)
invisible(Matrix::writeMM(a,file.path(out,"counts.mtx")))
print(table(batch,lab))
message(ncol(a)," cells, ",nrow(a)," genes, ",sum(a)," counts")
