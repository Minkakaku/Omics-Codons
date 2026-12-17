source("00-workflow/standard_R/00_setup.R")
library(data.table)
library(dplyr)
library(XML)
library(stringr)
library(tidyr)
library(ggplot2)
library(tidyr)
library(tibble)
library(stringr)
library(purrr)

# Parameters
workflow = cfg$workflow
kegg_dir = cfg$kegg_dir

# Functions defined
pathway_color_plot=function(kegg.dir,kegg.data,out.dir){
  tag=kegg.data$`Pathway ID`[1]
  oufile=paste0(out.dir,"/image/",tag,".png")
  xmlfile=paste0(kegg.dir,tag,".xml")
  pngfile=paste0(kegg.dir,tag,".png")
  htmlfile=paste0(kegg.dir,tag,".html")
  out=rbindlist(lapply(getNodeSet(xmlParse(xmlfile),path = '//entry'),function(x){
    id=xmlAttrs(x)['name']
    if(xmlAttrs(x)['type']=='compound'){
      rbindlist(lapply(getNodeSet(x,path = 'graphics'),function(y){
          as.data.frame(t(xmlAttrs(y)))
      }),fill = T) %>%  mutate(cpd_id=sub("cpd:","",id))
    }
  }),fill = T) %>% separate_rows(cpd_id,sep=" ") %>% distinct(cpd_id,x,y,width,height,type) %>% merge(kegg.data,by="cpd_id") %>%
    mutate(x=as.numeric(x),y= -as.numeric(y),width=as.numeric(width),height=as.numeric(height))
  img=png::readPNG(pngfile)
  w=ncol(img);h=nrow(img)
  p=ggplot(data=out %>% distinct(x,y,.keep_all = T),aes(x=x+0.5,y = y))+
    annotation_custom(grid::rasterGrob(img,interpolate = T))+
    theme_void(base_family = 'DejaVu Serif')+geom_point(aes(fill=log2fc),shape = 21,stroke = 0.3)+
    # geom_text(aes(label=`Gene name`),size=1.5)+
    scale_fill_gradientn(colours = diverging,limits=c(-1,1),oob=scales::squish)+
    scale_x_continuous(expand = expansion(mult = 0),limits = c(0,w))+
    scale_y_continuous(expand = expansion(mult = 0),limits = c(-h,0))+
    theme(legend.position=c(0.8,0.95),legend.direction = 'horizontal',
          legend.title = element_blank(),legend.text = element_text(size = 4),
          legend.key.height = unit(3,'mm'),legend.key.width = unit(4,'mm'))
  ggsave(p,filename=oufile,width = w,height = h,units = 'px',dpi = 300)
  file.copy(htmlfile,out.dir,overwrite=TRUE)
}

# KEGG pathway images
if(workflow =="Metabolomics"){
  files = list.files(path = result_dirs$differential, pattern = "^Table_3a_.*[.]xls$")
  diff.list = lapply(files, function(x) fread(file.path(result_dirs$differential, x)))
  names(diff.list) = sub("^Table_3a_differentially_abundant_metabolites_list_", "", tools::file_path_sans_ext(files))

  files = list.files(path = result_dirs$enrichment,pattern = "^Table_4a_.*[.]xls$")
  kegg.data = lapply(files, function(x) fread(file.path(result_dirs$enrichment, x)))
  names(kegg.data) = sub("^Table_4a_KEGG_annotation_", "", tools::file_path_sans_ext(files))

  files = list.files(path = result_dirs$enrichment,pattern = "^Table_4b_.*[.]xls$")
  kegg.enrich = lapply(files, function(x) fread(file.path(result_dirs$enrichment, x)))
  names(kegg.enrich) = sub("^Table_4b_KEGG_enrichment_", "", tools::file_path_sans_ext(files))

  files = list.files(path = result_dirs$enrichment,pattern = "^Table_4c_.*[.]xls$")
  gsea.enrich = lapply(files, function(x) fread(file.path(result_dirs$enrichment, x)))
  names(gsea.enrich) = sub("^Table_4c_MSEA_enrichment_", "", tools::file_path_sans_ext(files))

  temp.dir=result_dirs$maps
  dir.create(temp.dir,recursive=TRUE,showWarnings=FALSE)
  total =length(diff.list)
  for (x in names(diff.list)){
    temp.dir2=paste(temp.dir,x,sep = "/")
    if(!dir.exists(temp.dir2)){dir.create(temp.dir2,recursive=TRUE,showWarnings=FALSE)}
    temp.dirx = paste(temp.dir2,"image",sep = "/")
    if(!dir.exists(temp.dirx)){dir.create(temp.dirx,recursive=TRUE,showWarnings=FALSE)}

    kegg.res <- kegg.enrich[[x]]
    if (NROW(kegg.res)) kegg.res <- filter(kegg.res, p.value < 0.05)
    gsea.res <- gsea.enrich[[x]]
    if (NROW(gsea.res)) gsea.res <- filter(gsea.res, p.value < 0.05)
    terms = unique(c(as.character(kegg.res$Terms),gsea.res$Terms))
    if(length(terms)>0){
      data.kegg = kegg.data[[x]] %>% filter(Terms %in% terms)
      data.kegg = subset(data.kegg, select=c("Pathway ID","cpd_id","Metabolite name","log2fc")) %>% distinct()
      lapply(split(data.kegg,data.kegg$`Pathway ID`),function(x){
        pathway_color_plot(kegg_dir,x,temp.dir2)
      })
    }
  }
}
