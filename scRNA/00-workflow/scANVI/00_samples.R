# 可选前置步骤。样本独立聚类后人工核对大类，再按大类抽取种子。
suppressPackageStartupMessages({library(Seurat);library(ggplot2)})
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L || !args[1] %in% c("cluster","annotate"))
  stop("Usage: Rscript 00_samples.R cluster|annotate samples.csv")
mode <- args[1]
samples <- read.csv(args[2],colClasses="character",na.strings="")
stopifnot(all(c("sample","path")%in%names(samples)),nrow(samples)>0,
          !anyNA(samples$sample),!anyDuplicated(samples$sample))
dirs <- yaml::read_yaml("config/result_dirs.yaml")
palette <- yaml::read_yaml("config/palette.yaml")
work <- "00-data/processed/scANVI"
dir.create(work,showWarnings=FALSE,recursive=TRUE)
review_path <- "config/scANVI_review.csv"
index <- file.path(work,"sample_clusters.csv")
dir.create(dirs$data,recursive=TRUE,showWarnings=FALSE)
seed <- 1001L
if(mode=="cluster"){
  if(file.exists(review_path)) stop("Back up the existing review before reclustering.")
  pieces <- marker_tables <- list()
  for(i in seq_len(nrow(samples))){
    id <- samples$sample[i]
    set.seed(seed)
    raw <- readRDS(samples$path[i])
    if(!identical(Layers(raw[["RNA"]],search="^counts"),"counts"))
      stop("Provide a single RNA counts layer per sample.")
    x <- CreateSeuratObject(LayerData(raw,assay="RNA",layer="counts"),project=id)
    stopifnot(identical(colnames(x),colnames(raw)),ncol(x)>30L)
    x <- NormalizeData(x,verbose=FALSE)
    x <- FindVariableFeatures(x,nfeatures=min(3000L,nrow(x)-1L),verbose=FALSE)
    # 仅在提供有效的 percent.mt 时回归此项。
    regress <- NULL
    if("percent.mt" %in% names(raw[[]]) && all(is.finite(raw$percent.mt)) && sd(raw$percent.mt)>0){
      x$percent.mt <- raw$percent.mt
      regress <- "percent.mt"
    }
    x <- ScaleData(x,vars.to.regress=regress,verbose=FALSE)
    x <- RunPCA(x,npcs=20,seed.use=seed,verbose=FALSE)
    x <- FindNeighbors(x,dims=1:20,k.param=20,verbose=FALSE)
    x <- FindClusters(x,resolution=.4,random.seed=seed,verbose=FALSE)
    x <- RunUMAP(x,dims=1:20,seed.use=seed,verbose=FALSE)
    cl <- as.character(x$seurat_clusters)
    if(length(unique(cl))<2L) stop("Only one cluster in ",id,". Review sample and resolution.")
    xy <- Embeddings(x,"umap")
    pieces[[i]] <- data.frame(sample=id,cell_id=colnames(x),cluster=cl,UMAP_1=xy[,1],UMAP_2=xy[,2])
    # 描述性标记排名，用于人工判读，不提供组间显著性。
    d <- as(LayerData(x,layer="data"),"dgCMatrix")
    d@x <- expm1(d@x)
    total <- Matrix::rowSums(d)
    detected <- Matrix::rowSums(d>0)
    marker_tables[[i]] <- do.call(rbind,lapply(levels(x$seurat_clusters),function(k){
      q <- d[,cl==k,drop=FALSE]
      n <- ncol(q)
      m <- ncol(d)-n
      hits <- Matrix::rowSums(q>0)
      u <- Matrix::rowSums(q)
      diff <- hits/n-(detected-hits)/m
      fc <- log2((u+1)/n)-log2((total-u+1)/m)
      keep <- which(hits/n>=.2 & diff>0 & fc>.25)
      score <- fc[keep]*sqrt(diff[keep])
      top <- head(keep[order(-score)],12)
      data.frame(sample=id,cluster=k,cells=n,markers=paste(rownames(d)[top],collapse=";"),
                 cell_type="",confidence="")
    }))
    rm(raw,x,d)
    invisible(gc())
  }
  tab <- do.call(rbind,pieces)
  if(anyDuplicated(tab$cell_id)) stop("Prefix cell IDs by sample in both individual and combined objects.")
  write.csv(tab,index,row.names=FALSE)
  write.csv(do.call(rbind,marker_tables),review_path,row.names=FALSE)
  message("Review each sample and cluster in ",review_path," before annotate.")
} else {
  rev <- read.csv(review_path,colClasses="character",na.strings="")
  tab <- read.csv(index,colClasses=c(sample="character",cell_id="character",cluster="character"))
  key <- function(d) paste(d$sample,d$cluster,sep="\r")
  stopifnot(setequal(samples$sample,tab$sample),!anyDuplicated(key(rev)),setequal(key(rev),key(tab)),
            !anyDuplicated(tab$cell_id),!anyNA(rev$cell_type),all(nzchar(trimws(rev$cell_type))),
            !any(trimws(rev$cell_type)=="Unknown"),
            all(rev$confidence %in% c("supported","provisional","uncertain")))
  tab$cell_type <- trimws(rev$cell_type[match(key(tab),key(rev))])
  tab$confidence <- rev$confidence[match(key(tab),key(rev))]
  ok <- which(tab$confidence=="supported")
  set.seed(seed)
  stratum <- interaction(tab$sample[ok],tab$cell_type[ok],drop=TRUE)
  strata <- split(ok,factor(stratum,levels=unique(stratum)))
  pick <- unlist(lapply(strata,function(ix)ix[sample.int(length(ix),min(200L,floor(.2*length(ix))))]))
  if(length(unique(tab$cell_type[pick]))<2L || any(table(tab$cell_type[pick])<2L))
    stop("Too few seeds. Review the number of confidently labeled cells per class.")
  tab$seed_label <- "Unknown"
  tab$seed_label[pick] <- tab$cell_type[pick]
  write.csv(tab,file.path(dirs$data,"sample_annotations.csv"),row.names=FALSE)
  write.csv(tab[pick,c("cell_id","seed_label")],file.path(dirs$data,"seeds.csv"),row.names=FALSE)
  print(table(tab$sample,tab$seed_label))
}
# 样本坐标独立，统一类别颜色。用原始 Seurat UMAP 坐标分样本作图。
field <- if(mode=="cluster") "cluster" else "cell_type"
out <- file.path(if(mode=="cluster") dirs$cluster else dirs$annotation,"by_sample")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
classes <- sort(unique(tab[[field]]))
colors <- unlist(palette$categorical)
if(length(classes)>length(colors))
  colors <- c(colors,grDevices::colorRampPalette(colors)(2*length(classes)+1)[2*seq_along(classes)])
colors <- setNames(colors[seq_along(classes)],classes)
if(mode=="annotate"){
  fixed <- unlist(palette$cell_types)
  known <- intersect(names(fixed),classes)
  colors[known] <- fixed[known]
}
for(i in seq_len(nrow(samples))){
  id <- samples$sample[i]
  d <- tab[tab$sample==id,]
  p <- ggplot(d,aes(UMAP_1,UMAP_2,colour=.data[[field]])) + geom_point(size=.35) +
    coord_fixed() + scale_colour_manual(values=colors) + theme_classic() +
    guides(colour=guide_legend(override.aes=list(size=3))) +
    labs(title=id,x="UMAP 1",y="UMAP 2",colour=NULL)
  for(ext in c("png","pdf")) ggsave(file.path(out,sprintf("UMAP_%03d_%s.%s",i,field,ext)),
                                    p,width=10,height=8,dpi=300,bg="white")
}
