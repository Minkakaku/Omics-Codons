source("00-workflow/standard_R/00_setup.R")
library(data.table)
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(purrr)
library(ggsci)
library(RColorBrewer)
library(ggrepel)
library(ggplot2)
library(igraph)
library(ggraph)

# Parameters

workflow = cfg$workflow
db_dir = cfg$db_dir

# Functions defined
network.plot = function(data.kegg, gsea.enrich, font=4){
  edge=data.kegg %>% filter(regulation!='unchanged',Terms %in% gsea.enrich$Terms[gsea.enrich$p.value<0.05]) %>% dplyr::select(Terms,`Metabolite name`) %>% distinct_all()
  node.p=gsea.enrich %>% filter(Terms %in% edge$Terms) %>% dplyr::select(Terms,Count,NES) %>% mutate(shape="pathway")
  colnames(node.p)=c("id","size","fill","shape")
  node.m=data.kegg %>% filter(`Metabolite name` %in% edge$`Metabolite name`) %>% dplyr::select(`Metabolite name`,VIP,log2fc) %>% mutate(shape="metabolite") %>% distinct_all()
  colnames(node.m)=c("id","size","fill","shape")
  node=rbind(node.m,node.p) %>% mutate(color=case_when(fill>0~"up",TRUE~'down')) %>% distinct(id,.keep_all = T)

  if (!nrow(edge)) return(NULL)
  node$size[is.na(node$size)] <- 1
  ig=graph_from_data_frame(edge,directed = F,vertices = node)
  if (!igraph::ecount(ig)) return(NULL)
  l <- igraph::layout_with_fr(ig)
  ggraph(ig,layout = l)+geom_edge_link(color='grey')+
    geom_node_point(aes(size=size,fill=fill,color=color,shape=shape))+
    geom_node_text(aes(label=stringr::str_wrap(name, width=40)),size=as.numeric(font),repel = T)+
    scale_shape_manual(values = c(metabolite=21,pathway=23))+
    scale_size(range=c(2,8))+theme_void()+
    scale_fill_gradientn(colours = c(npg[3],"white",npg[1]),limits=c(-1,1),oob=scales::squish)+
    scale_color_manual(values = c(up=npg[1],down=npg[3]))
}
l.network.plot=function(network,data,lion.data, font=4){
  node=data.frame(ChEBI=unique(c(network$source,network$target))) %>% merge(subset(lion.data,select=c("LION name","ChEBI")) %>% separate_rows(ChEBI,sep="\\|") %>% distinct(),by="ChEBI") %>%
    merge(data,by="LION name") %>% distinct(ChEBI,.keep_all = T) %>% dplyr::select(ChEBI,`Metabolite name`,log2fc,VIP,regulation) %>% distinct()
  network=network %>% filter(source %in% node$ChEBI & target %in% node$ChEBI)

  if (!nrow(network)) return(NULL)
  ig=graph_from_data_frame(network,directed = F,vertices = node)
  if (!igraph::ecount(ig)) return(NULL)
  l <- igraph::layout_with_fr(ig)
  ggraph(ig,layout = l)+geom_edge_link(aes(color=reaction_type))+
    geom_node_point(shape=21,aes(fill=regulation,size=ifelse(is.na(VIP),1,VIP)))+
    geom_node_text(aes(label=`Metabolite name`),size=as.numeric(font))+
    scale_fill_manual(values = c(up=npg[1],unchanged='grey',down=npg[3]))+
    theme_void() + theme(plot.margin=unit(c(5,5,5,5),'mm'))
}

# Network plot
values = list()
if (workflow =="Metabolomics"){
  files = list.files(path = result_dirs$enrichment,pattern = "^Table_4a_.*[.]xls$")
  data.kegg = lapply(files, function(x) fread(file.path(result_dirs$enrichment, x)))
  names(data.kegg) = sub("^Table_4a_KEGG_annotation_", "", tools::file_path_sans_ext(files))

  files = list.files(path = result_dirs$enrichment,pattern = "^Table_4c_.*[.]xls$")
  gsea.enrich = lapply(files, function(x) fread(file.path(result_dirs$enrichment, x)))
  names(gsea.enrich) = sub("^Table_4c_MSEA_enrichment_", "", tools::file_path_sans_ext(files))
  com = names(data.kegg)
  for (x in names(data.kegg)){
    if(!is.null(gsea.enrich[[x]])){
      values[[paste(x,"network.plot",sep=".")]]=network.plot(data.kegg[[x]],gsea.enrich[[x]], font=4)
    }
  }
}
if(workflow =="Lipidomics"){
  temp.dir=result_dirs$differential
  files = list.files(path = temp.dir, pattern = "^Table_3a_.*[.]xls$")
  diff.list = lapply(files, function(x) fread(paste(temp.dir,x,sep="/")))
  names(diff.list) = sub("^Table_3a_differentially_abundant_lipids_list_", "", tools::file_path_sans_ext(files))

  lion.anno=fread(paste0(db_dir, "/LION_data.txt"))
  network=fread(paste0(db_dir,"/Network.txt"),sep="\t")
  for (x in names(diff.list)){
    values[[paste(x,"network.plot",sep=".")]]=l.network.plot(network, diff.list[[x]], lion.anno %>% separate_rows(ChEBI,sep =" \\| "),font=4)
  }
  com = names(diff.list)
}

# Export plots
temp.dir=result_dirs$network
dir.create(temp.dir,recursive=TRUE,showWarnings=FALSE)

for (x in com){
  if(!is.null(values[[paste(x,"network.plot",sep=".")]])){
    if(workflow=="Metabolomics"){
      ggsave(values[[paste(x,"network.plot",sep=".")]], filename = paste0(temp.dir,"/Figure_5_pathway_network_plot_", x,".pdf"),width=12, height=12)
      ggsave(values[[paste(x,"network.plot",sep=".")]], filename = paste0(temp.dir,"/Figure_5_pathway_network_plot_", x,".png"),width=12, height=12, bg="white")
    }
    if(workflow=="Lipidomics"){
      ggsave(values[[paste(x,"network.plot",sep=".")]], filename = paste0(temp.dir,"/Figure_5_lipids_reactome_network_plot_", x,".pdf"),width=14, height=14)
      ggsave(values[[paste(x,"network.plot",sep=".")]], filename = paste0(temp.dir,"/Figure_5_lipids_reactome_network_plot_", x,".png"),width=14, height=14, bg="white")
    }
  }
}
