# 使用潜变量建图。保留原始 RNA、降维、聚类、身份与注释。
suppressPackageStartupMessages({library(Seurat);library(ggplot2)})
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L) stop("Usage: Rscript 03_umap.R object.rds")
seed <- 1001L
work <- "00-data/processed/scANVI"
dirs <- yaml::read_yaml("config/result_dirs.yaml")
palette <- yaml::read_yaml("config/palette.yaml")
out <- file.path(dirs$cluster,"scANVI")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
obj <- readRDS(args[1])
ids <- colnames(obj)
meta <- read.csv(file.path(work,"input/obs.csv"),colClasses="character",na.strings="")
pred <- read.csv(file.path(work,"latent.csv"),check.names=FALSE,na.strings="",
                 colClasses=c(cell_id="character",predicted="character",seed_label="character"))
stopifnot(!anyDuplicated(ids),identical(ids,pred$cell_id),identical(ids,meta$cell_id),
          identical(meta$seed_label,pred$seed_label),all(is.finite(pred$probability)),
          all(pred$probability>=0 & pred$probability<=1),all(pred$predicted%in%setdiff(meta$seed_label,"Unknown")))
dim_names <- grep("^SCANVI_[0-9]+$",names(pred),value=TRUE)
stopifnot(length(dim_names)>=2L,identical(dim_names,paste0("SCANVI_",seq_along(dim_names))))
z <- as.matrix(pred[,dim_names,drop=FALSE])
rownames(z) <- ids
stopifnot(all(is.finite(z)))
set.seed(seed)
obj[["scanvi"]] <- CreateDimReducObject(embeddings=z,key="SCANVI_",assay="RNA")
dims <- seq_len(ncol(z))
obj <- FindNeighbors(obj,reduction="scanvi",dims=dims,k.param=20,
                     graph.name=c("scanvi_nn","scanvi_snn"),verbose=FALSE)
# 只对新图分群，不替换已有 seurat_clusters 或 Idents。
cl <- FindClusters(obj[["scanvi_snn"]],resolution=0.4,random.seed=seed,verbose=FALSE)
stopifnot(identical(rownames(cl),ids))
obj$cluster_scANVI <- cl[[1]]
# 逐样本人工标签与预测分开保留。旧表与当前细胞集不一致时立即停止。
review_file <- file.path(dirs$data,"sample_annotations.csv")
if(file.exists(review_file)){
  ref <- read.csv(review_file,colClasses="character",na.strings="")
  stopifnot(!anyDuplicated(ref$cell_id),setequal(ref$cell_id,ids),
            all(c("cell_type","confidence","sample","cluster","seed_label") %in% names(ref)))
  ref <- ref[match(ids,ref$cell_id),]
  stopifnot(identical(ref$seed_label,pred$seed_label))
  obj$reviewed_scANVI <- ref$cell_type
  obj$confidence_scANVI <- ref$confidence
  obj$sample_cluster_scANVI <- paste(ref$sample,ref$cluster,sep=":")
}
obj$seed_scANVI <- pred$seed_label
obj$split_scANVI <- pred$split
obj$prediction_scANVI <- pred$predicted
obj$probability_scANVI <- pred$probability
obj <- RunUMAP(obj,reduction="scanvi",dims=dims,reduction.name="umap.scanvi",
               reduction.key="SCANVIUMAP_",seed.use=seed,verbose=FALSE)
xy <- Embeddings(obj,"umap.scanvi")
stopifnot(identical(rownames(xy),ids),all(is.finite(xy)))
write.csv(data.frame(cell_id=ids,batch=meta$batch,cluster=obj$cluster_scANVI,xy,
                     seed_label=pred$seed_label,split=pred$split,predicted=pred$predicted,
                     probability=pred$probability),file.path(out,"data_umap.csv"),row.names=FALSE)
fields <- c(if(file.exists(review_file)) "reviewed_scANVI","prediction_scANVI","cluster_scANVI")
for(field in fields) {
  names_used <- levels(factor(obj[[field,drop=TRUE]]))
  colors <- unlist(palette$categorical)
  if(length(names_used)>length(colors))
    colors <- c(colors,grDevices::colorRampPalette(colors)(2*length(names_used)+1)[2*seq_along(names_used)])
  colors <- setNames(colors[seq_along(names_used)],names_used)
  if(field!="cluster_scANVI") {
    fixed <- unlist(palette$cell_types)
    known <- intersect(names(fixed),names_used)
    colors[known] <- fixed[known]
  }
  p <- DimPlot(obj,reduction="umap.scanvi",group.by=field,cols=colors,
               shuffle=TRUE,seed=seed,raster=FALSE) +
    coord_fixed() + labs(title=NULL,x="UMAP 1",y="UMAP 2",colour=NULL)
  for(ext in c("png","pdf"))
    ggsave(file.path(out,paste0("UMAP_",field,".",ext)),p,width=12,height=9,dpi=300,bg="white")
}
saveRDS(obj,file.path(work,"annotated_scANVI.rds"))
