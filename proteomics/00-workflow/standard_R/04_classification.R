per_contrast <- TRUE
source("00-workflow/standard_R/00_setup.R")
out <- file.path("04-Classification", cfg$level, compare)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

library(data.table)
library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(ggsci)

sub.go.list=c("GO:0009507","GO:0005737","GO:0005856","GO:0005783","GO:0005576","GO:0005794","GO:0005739","GO:0016604","GO:0005777","GO:0005886","GO:0005774")

classif.go=function(go.data,diff.list){
    go.data=merge(go.data,diff.list,by="Protein accession")
    go.data=subset(go.data,`GO levels`==2,select=c("Category","Terms","Regulation"))
    data=subset(as.data.frame(table(go.data)),Freq>0&nchar(as.character(Terms))<60)
    data=data[order(data$Category,data$Regulation,data$Freq),]
    data$Terms=factor(data$Terms,levels = unique(data$Terms))
    data
}

classif.nog=function(nog.data,diff.list){
    nog.data=merge(nog.data,diff.list,by="Protein accession")
    nog.data=subset(nog.data,select=c("Terms","Regulation"))
    data=subset(as.data.frame(table(nog.data)),Freq>0)
    data=data[order(data$Regulation,data$Freq),]
    data$Terms=factor(data$Terms,levels = unique(data$Terms))
    data
}

classif.subcell=function(go.data,diff.list){
    go.data=merge(go.data,diff.list,by="Protein accession")
    go.data=subset(go.data,ID %in% sub.go.list,select=c("Terms","Regulation"))
    data=subset(as.data.frame(table(go.data)),Freq>0)
    data=data[order(data$Regulation,data$Freq),]
    data$Terms=factor(data$Terms,levels = unique(data$Terms))
    return(data)
}

classif.kegg=function(kegg.data,diff.list){
    kegg.data=merge(kegg.data,diff.list,by="Protein accession")
    kegg.data=subset(kegg.data,select=c("Pathway level 1","Pathway level 2","Regulation"))
    data=dplyr::count(kegg.data, `Pathway level 1`, `Pathway level 2`, Regulation, name="Freq") %>% as.data.frame()
    data=data[order(data$`Pathway level 1`,data$Regulation,data$Freq),]
    data$`Pathway level 2`=factor(data$`Pathway level 2`,levels = unique(data$`Pathway level 2`))
    return(data)
}

message("读取蛋白注释文件...")
go.data=fread(paste(cfg$db_dir,'GO_annotation.tsv',sep="/"))
kegg.data=fread(paste(cfg$db_dir,'KEGG_annotation.tsv',sep="/"))
nog.data=fread(paste(cfg$db_dir,'NOG_annotation.tsv',sep="/"))

message("读取差异表达蛋白数据...")
diff.data <- fread(dep_file)
diff.list=subset(diff.data, Regulation!='unchanged') %>% distinct(`Protein accession`,Regulation,.keep_all = T)

goclass.data=classif.go(go.data,diff.list)
nogclass.data=classif.nog(nog.data,diff.list)
subcellclass.data=classif.subcell(go.data,diff.list)
keggclass.data=classif.kegg(kegg.data,diff.list)

fwrite(goclass.data,file=file.path(out, "GO_classification.tsv"),sep = "\t")
fwrite(nogclass.data,file=file.path(out, "KOG_classification.tsv"),sep = "\t")
fwrite(subcellclass.data,file=file.path(out, "Subcell_classification.tsv"),sep = "\t")
fwrite(keggclass.data,file=file.path(out, "KEGG_classification.tsv"),sep = "\t")

message("绘图...")
goclass.plot=ggplot(goclass.data,aes(x=Terms,y=Freq,fill=Category))+
                  geom_bar(stat="identity")+theme_test(base_size = 14)+
                  facet_grid(.~Regulation,scales = 'free_y',space = 'free')+coord_flip()+theme(legend.position = "top",legend.justification = c(1,1))+
                  geom_text(aes(label=Freq),hjust=0)+scale_y_continuous(expand = expansion(mult = c(0,0.2)))
if (nrow(goclass.data)) save_pair(goclass.plot, file.path(out, "GO_classification"), 8, 8)

nogclass.plot=ggplot(nogclass.data,aes(x=Terms,y=Freq,fill=Terms))+
                  geom_bar(stat="identity")+theme_test(base_size = 14)+facet_grid(.~Regulation,scales = 'free_y',space = 'free')+
                  coord_flip()+theme(legend.position = "none")+geom_text(aes(label=Freq),hjust=0)+
                  scale_y_continuous(expand = expansion(mult = c(0,0.2)))
if (nrow(nogclass.data)) save_pair(nogclass.plot, file.path(out, "KOG_classification"), 8, 8)

subcellclass.plot=ggplot(subcellclass.data,aes(x=Terms,y=Freq,fill=Terms))+
                  geom_bar(stat="identity")+theme_test(base_size = 14)+
                  facet_grid(.~Regulation,scales = 'free_y',space = 'free')+coord_flip()+theme(legend.position = "none")+
                  geom_text(aes(label=Freq),hjust=0)+scale_y_continuous(expand = expansion(mult = c(0,0.2)))
if (nrow(subcellclass.data)) save_pair(subcellclass.plot, file.path(out, "Subcell_classification"), 8, 8)

keggclass.plot=ggplot(keggclass.data,aes(x=`Pathway level 2`,y=Freq,fill=`Pathway level 1`))+
                  geom_bar(stat="identity")+theme_test(base_size = 14)+
                  facet_grid(.~Regulation,scales = 'free_y',space = 'free')+
                  coord_flip()+theme(legend.position = "top",legend.justification = c(1,1))+
                  guides(fill=guide_legend(nrow = 3))+geom_text(aes(label=Freq),hjust=0)+
                  scale_y_continuous(expand = expansion(mult = c(0,0.2)))
if (nrow(keggclass.data)) save_pair(keggclass.plot, file.path(out, "KEGG_classification"), 8, 8)
