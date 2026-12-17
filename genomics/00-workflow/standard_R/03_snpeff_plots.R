# SnpEff 汇总表为独立输入，保留原有三类堆叠图。
library(ggplot2)
library(tidyr)
out <- "03-SnpEff_plots"
dir.create(out, recursive=TRUE, showWarnings=FALSE)
npg <- unlist(yaml::read_yaml("config/palette.yaml")$categorical)
for (kind in c("var_region", "var_function", "var_impact")) {
  path <- file.path("00-data/raw",paste0(kind, ".tsv"))
  tab <- read.delim(path, check.names=FALSE)
  cols <- grep("_count$",names(tab),value=TRUE)
  stopifnot("var_type" %in% names(tab),length(cols)>0)
  long <- pivot_longer(tab,all_of(cols),names_to="sample",values_to="count")
  long$sample <- factor(sub("_count$","",long$sample),levels=sub("_count$","",cols))
  n <- length(unique(long$var_type))
  pal <- if (n <= length(npg)) npg[seq_len(n)] else grDevices::colorRampPalette(npg)(n)
  p <- ggplot(long,aes(sample,count,fill=var_type)) +
    geom_col() + scale_fill_manual(name=kind,values=pal) +
    labs(x="Sample",y="Variant Count") +
    scale_y_continuous(labels=function(x) format(x,scientific=FALSE)) +
    theme_bw() + theme(axis.title=element_text(face="bold"), panel.grid.minor=element_blank(),
      panel.grid.major=element_blank(), axis.text.y=element_text(face="bold"),
      axis.text.x=element_text(face="bold",angle=45,hjust=1))
  for (ext in c(".png",".pdf")) {
    ggsave(file.path(out,paste0(tools::toTitleCase(kind),ext)),p,width=9,height=8,bg="white",dpi=300)
  }
}
