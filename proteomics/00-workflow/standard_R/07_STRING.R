per_contrast <- TRUE
source("00-workflow/standard_R/00_setup.R")
if (!isTRUE(cfg$allow_string)) stop("此步骤会把蛋白标识符发送给 STRING，确认可以提交后设置 allow_string 为 true")
out <- file.path("07_STRING", cfg$level)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

library(data.table)
library(dplyr)
library(tidyr)
library(RCurl)
library(visNetwork)
library(ggsci)

# parameter
db.dir=cfg$db_dir
diff.data.file=dep_file
out.dir=out

# function defined
get.ppi=function(annot.data,diff.list){
  diff.list=diff.list %>% mutate(score= -log10(adj.P.Val)*abs(log2FC)) %>% slice_max(score,n=500)
  data=merge(subset(diff.list,select = c("Protein accession","Regulation")),
             subset(annot.data,!is.na(`Cross-reference (STRING)`),select=c("Entry","Cross-reference (STRING)")),
             by.x="Protein accession",by.y="Entry")

  data=separate_rows(data,`Cross-reference (STRING)`,sep = ";")
  data=subset(data,select=c("Cross-reference (STRING)","Regulation")) %>% distinct(`Cross-reference (STRING)`,.keep_all = T)
  colnames(data)=c("Label","Regulation")
  data <- subset(data, !is.na(Label) & nzchar(Label))
  if (!nrow(data)) stop("未匹配到 STRING ID")
  data$ID=seq_len(nrow(data))
  string_api_url = "https://string-db.org/api"
  output_format = "tsv"
  method = "network"
  uri=paste(string_api_url,output_format,method,sep="/")
  species=names(sort(table(sub(data$Label,pattern = "\\..*",replacement = "")),decreasing = T)[1])
  params = list(
    "identifiers"=paste(collapse ="\r",data$Label),
    "species"=species,
    "required_score"=700
  )
  response=postForm(uri = uri,.params = params)
  out.data=fread(text=response)
  out.data=merge(out.data,data,by.x="stringId_A",by.y="Label")
  out.data=merge(out.data,data,by.x="stringId_B",by.y="Label")
  edge.data=subset(out.data,select=c("ID.x","ID.y"))
  colnames(edge.data)=c("from","to")
  node.data1=subset(out.data,select=c("ID.x","preferredName_A","Regulation.x"))
  node.data2=subset(out.data,select=c("ID.y","preferredName_B","Regulation.y"))
  colnames(node.data1)=c("id","label","group")
  colnames(node.data2)=c("id","label","group")
  node.data=data.table(rbind(node.data1,node.data2))
  node.data[,value:=length(label),by=id]
  node.data=unique(node.data)
  return(list(edge=edge.data,node=node.data))
}
ppi.top=function(ppi.data,topn){
  node=ppi.data$node
  edge=ppi.data$edge
  node=node[order(-value)]
  topid=head(node,topn)$id
  edge2=subset(edge, from %in% topid | to %in% topid)
  allid=unique(c(edge2$from,edge2$to))
  node=subset(node,id %in% allid)
  edge=subset(edge, from %in% allid & to %in% allid)
  return(list(node=node,edge=edge))
}

# Execute the main program

## load data
compare.name=sub(sub(diff.data.file,pattern=".*Table 2. DEPs list of ",replacement=""),pattern=".xls$",replacement="")
data.diff=fread(diff.data.file) %>% filter(Regulation!='unchanged')
annot.data=fread(paste(db.dir,"annotation.tsv",sep="/"))

ppi.data=ppi.top(get.ppi(annot.data,data.diff),50)

ppi.plot=visNetwork(ppi.data$node,ppi.data$edge) %>% visInteraction(hover = TRUE) %>%
  visIgraphLayout(layout = 'layout_with_kk') %>%
  visExport(background = "white",float = "left", label = "Save network",type = 'png') %>%
  visNodes(font=list(size=30,color="black")) %>%
  visGroups(groupname = 'up-regulated',color=npg[1]) %>%
  visGroups(groupname = 'down-regulated',color=npg[4]) %>%
  visOptions(highlightNearest = TRUE,width = "100%",height = "800px")

visSave(ppi.plot, file = file.path(out.dir, paste0("Figure 6. PPI of ",compare.name,".html")),selfcontained = T,background = 'white')
