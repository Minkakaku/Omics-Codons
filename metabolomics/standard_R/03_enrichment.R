source("standard_R/00_setup.R")
library(data.table)
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(purrr)
library(ggsci)
library(ggh4x)
library(RColorBrewer)
if (cfg$workflow == "Metabolomics") library(corto)
library(ggrepel)
library(ggplot2)
library(readxl)
if (cfg$workflow == "Lipidomics") library(igraph)
if (cfg$workflow == "Lipidomics") library(ggraph)
library(ggpubr)
library(reshape2)
# Parameters

workflow = cfg$workflow
organism = cfg$organism
sample_info = "config/samples.tsv"
comparison = "config/contrasts.tsv"
db_dir = cfg$db_dir
results_dir = cfg$results_dir

# Functions defined
diff.classy.plot1=function(data, font = 14,color.pal="Set3",  angle = 75, margin =15, margin2 = 10, type ="Metabolomics", label.font=4){
  if(type=="Metabolomics"){
    colors = npg_colors(length(unique(data$HMDB_SuperClass)))
    names(colors)=unique(data$HMDB_SuperClass)
    data=data %>% arrange(-Freq)
    data$HMDB_SuperClass = factor(data$HMDB_SuperClass, levels=unique(data$HMDB_SuperClass))
    p1 = ggplot(data,aes(reorder(HMDB_Class,-Freq),Freq,fill=HMDB_SuperClass))+geom_col()+facet_grid(.~HMDB_SuperClass,scales = 'free',space = 'free')+
      scale_fill_manual(values = colors)+
      theme_classic(base_size = font)+scale_y_continuous(expand = expansion(mult = c(0,0.1)))+
      theme(strip.text = element_blank(),axis.text.x=element_text(angle = angle,hjust=1),axis.text = element_text(color='black'),
            plot.margin=unit(c(margin2,5,5,margin),'mm'),
            legend.background=element_blank(), legend.box.background=element_blank())+
      geom_text(aes(label=Freq),size=label.font, vjust=0)+labs(x = "HMDB Category",y="Number of compounds")+
      theme(legend.position ="top",legend.title.position="top")+
      guides(fill=guide_legend(ncol=3))
  }else{
    colors = npg_colors(length(unique(data$Categories)))
    names(colors)=unique(data$Categories)
    p1 = ggplot(data, aes(reorder(Name,Freq),Freq,fill=Categories))+geom_col()+
      facet_grid(.~Categories,scales = 'free',space = 'free')+scale_fill_manual(values = colors)+theme_classic(base_size = font)+
      scale_y_continuous(expand = expansion(mult = c(0,0.1)))+
      theme(strip.text = element_blank(),axis.text.x=element_text(angle = angle,hjust=1),axis.text = element_text(color='black'),
            plot.margin=unit(c(margin2,5,5,margin),'mm'))+
      geom_text(aes(label=Freq),size=label.font, vjust=0)+theme(legend.background=element_blank(),
                                                                legend.box.background=element_blank())+labs(x = "Lipid category",y="Number of compounds")+
      theme(legend.position ="top",legend.title.position="top")+
      guides(fill=guide_legend(ncol = 2))
  }
  return(p1)
}
diff.classy.plot2=function(data, font=14, color.pal="Set2", angle = 60, margin = 15, margin2 = 10,label.font=4){
  colors = npg_colors(length(unique(data$Pathway.level.1)))
  names(colors)=unique(data$Pathway.level.1)
  p2 = ggplot(data,
              aes(reorder(Pathway.level.2,Freq),Freq,fill=Pathway.level.1))+geom_col()+
    facet_grid(.~Pathway.level.1,scales = 'free',space = 'free')+scale_fill_manual(values = colors)+theme_classic(base_size = 14)+
    scale_y_continuous(expand = expansion(mult = c(0,0.1)))+
    theme(strip.text = element_blank(),axis.text.x=element_text(angle = angle,hjust=1),axis.text = element_text(color='black'),
          plot.margin=unit(c(margin2,5,5,margin),'mm'))+
    geom_text(aes(label=Freq),vjust=0,size=label.font)+theme(legend.background=element_blank(),
                                                             legend.box.background=element_blank())+labs(x = "KEGG pathway",y="Number of compounds", fill ="Pathway Level 1")+
    theme(legend.position ="top", legend.title.position="top")+
    guides(fill=guide_legend(ncol = 2))
  return(p2)
}

enrich.test=function(x){a=x[1]; b=x[2]-a; c=x[3]-a; d=x[4]-a-b-c; p.value=fisher.test(matrix(c(a,b,c,d),nrow = 2),alternative = "greater")$p.value}
enrich.demo=function(go.data,diff.list){
  go.data <- distinct(go.data,Terms,`Metabolite name`,.keep_all=TRUE)
  go.data.diff=subset(go.data,`Metabolite name` %in% diff.list)
  empty <- data.frame(Terms=character(), mapping=integer(), `Fold enrich`=numeric(), p.value=numeric(), fdr=numeric(), Metabolites=character(),check.names=FALSE)
  if (!nrow(go.data.diff)) return(empty)
  mapping=data.frame(table(go.data.diff$Terms))
  background=data.frame(table(go.data$Terms))
  go.data.state=merge(mapping,background,by="Var1")
  colnames(go.data.state)=c("Terms","mapping","background")
  go.data.state$`All mapping`=length(unique(go.data.diff$`Metabolite name`))
  go.data.state$`All background`=length(unique(go.data$`Metabolite name`))
  go.data.state$`Fold enrich`=round(go.data.state$mapping/go.data.state$background/go.data.state$`All mapping`*go.data.state$`All background`,2)
  go.data.state=subset(go.data.state,mapping>1)
  if (!nrow(go.data.state)) return(empty)
  go.data.state$p.value=signif(apply(go.data.state[2:5],1,enrich.test),3)
  go.data.state$fdr=signif(p.adjust(go.data.state$p.value,method="BH"),3)
  go.data.state=subset(go.data.state,select=c("Terms","mapping","Fold enrich","p.value","fdr")) %>% merge(subset(go.data.diff, select=c("Terms","Metabolite name")), by="Terms") %>%
    group_by(Terms, mapping, `Fold enrich`,p.value, fdr) %>% summarize(Metabolites = paste(`Metabolite name`, collapse = " ; "))
  return(go.data.state)
}
gseaplot=function(t){
  temp.data=data.frame(`Runing Enrichment Score`=t$running_score,reflist=t$reflist,inSet=t$inSet,Rank=rank(-t$reflist))
  if(t$nes<0){line.color=npg[4]} else{line.color=npg[1]}
  ggarrange(
    ggplot(temp.data)+geom_col(aes(Rank,reflist),color=npg[4],fill=npg[4])+theme_classic()+theme(axis.text.x=element_blank(),axis.title.x=element_blank(),
                                                                                          axis.ticks.x=element_blank(),axis.line.x = element_blank())+
      annotate(geom="text",color=line.color,label=sprintf("P value=%.0e; ES=%.3f; NES=%.3f",t$p.value,t$es,t$nes),x = nrow(temp.data)/2,
               y=min(temp.data$reflist)/2)+
      labs(title = t$name,y="Log2fc")+theme(plot.title = element_text(hjust = 0.5,size =10)),
    ggplot(temp.data)+geom_line(aes(Rank,t$running_score),color=line.color)+geom_point(data=temp.data %>% filter(inSet==1),aes(x=Rank,y=0),shape=3,size=5)+
      theme_classic()+geom_hline(yintercept = 0)+labs(y="Running Enrichment Score"),
    nrow=2,heights = c(1,2),align = 'v'
  )
}
getpath=function(obo,term){
  p=obo$parents[[term]]
  if(length(p)>0){
    out.data=data.frame(source=p,target=term)
    out=rbindlist(lapply(obo$parents[[term]],function(x) getpath(obo,x)))
    return(rbind(out.data,out))
  }else{
    return(NULL)
  }
}
obo.plot=function(enrich.out, obo, col.1 = diverging[1], col.2=diverging[3]){
  enrich.out %>% slice_min(p.value,n = 5)
  network=rbindlist(lapply(enrich.out$ID[enrich.out$p.value<0.05],function(x) getpath(obo,x))) %>% distinct_all()
  if (!NROW(network)) return(NULL)
  node=data.frame(ID=unique(c(network$source,network$target))) %>% merge(enrich.out,by="ID",all.x=T)
  ig=graph_from_data_frame(network,directed = T,vertices = node)
  ggraph(ig)+geom_edge_link(color='black',arrow = arrow(length = unit(0.02, "npc")))+
    scale_fill_gradientn(colours =c(col.1,col.2),limits=c(0,5),oob=scales::squish)+theme_void()+
    geom_node_point(aes(size=`Fold enrich`,fill=-log10(p.value)),shape=21)+
    geom_node_text(aes(label=stringr::str_wrap(Terms, width=20)),size=4,repel = T)+
    labs(title = enrich.out$compare[1])+theme(plot.title = element_text(face = 'bold'))
}

# Functional enrichment
set.seed(123)
if(workflow=="Metabolomics"){
  temp.dir=paste(results_dir,"3-Differentially abundant metabolites",sep="/")
  files = list.files(path = temp.dir, pattern = "Table 3a")
  diff.list = lapply(files, function(x) fread(paste(temp.dir,x,sep="/")))
  names(diff.list) = gsub("Table 3a. Differentially abundant metabolites list of ","",gsub(".xls","", files))
  kegg.data=fread(paste0(db_dir,"/KEGG_compound_pathway_annotation.tsv")) %>%
    filter(`Pathway ID` %in% pathway_ids())

  values = list()
  values$data.kegg=list()
  values$kegg.enrich=list()
  values$gsea.enrich=list()
  for (x in names(diff.list)){
    #---------KEGG enrichment ---------#
    data.kegg=merge(kegg.data,diff.list[[x]],by="HMDB ID")
    values$data.kegg[[x]] = data.kegg
    if(length(data.kegg$`Metabolite name`[data.kegg$regulation!='unchanged'])>0){
      values$kegg.enrich[[x]]=enrich.demo(data.kegg %>% filter(`Pathway level 1`=='Metabolism'),data.kegg$`Metabolite name`[data.kegg$regulation!='unchanged'])
    }
    data.kegg.sub=data.kegg %>% group_by(Terms) %>% filter(length(Terms)>5,`Pathway level 1`=='Metabolism') %>% ungroup()
    data.kegg.anno=data.kegg %>% group_by(Terms) %>% summarise(Metabolites=paste(`Metabolite name`,collapse = "; "))
    if(NROW(values$kegg.enrich[[x]])>0){
      if(nrow(values$kegg.enrich[[x]])>30){
        kegg.tmp=values$kegg.enrich[[x]] %>% as.data.frame() %>% slice_min(p.value, n=30, with_ties = FALSE)
      }else{kegg.tmp =values$kegg.enrich[[x]]}
      xmax1=as.integer(max(kegg.tmp$`Fold enrich`))+1
      xmin1=as.integer(min(kegg.tmp$`Fold enrich`))-0.3
      values[[paste(x, "enrich.plot1", sep=".")]]=ggplot(kegg.tmp,aes(`Fold enrich`,reorder(Terms,`Fold enrich`)))+geom_point(aes(size=mapping,fill=p.value),shape=21)+
        theme_test(base_size=14)+scale_size(range=c(3,6))+scale_fill_gradientn(colours=rev(sequential))+ xlim(xmin1-0.05*xmin1, xmax1) +
        geom_text(aes(label=case_when(p.value<0.01~'**',p.value<0.05~'*')),hjust=2,vjust=0.8,size=5) + labs(y = "KEGG pathway",x="Fold enrich")
    }else{values[[paste(x, "enrich.plot1", sep=".")]]=NULL}

    #---------MSEA enrichment -----------#
    data.diff=diff.list[[x]]
    set.seed(123)
    gsea.res=lapply(split(data.kegg.sub,data.kegg.sub$Terms),function(x){t=gsea(setNames(data.diff$log2fc,data.diff$`Metabolite name`),x$`Metabolite name`,method = 'permutation',np = 500);t$name=x$Terms[1];t$N=sum(t$inSet);return(t)})
    if (length(gsea.res)) {
    values$gsea.res[[x]]=gsea.res
    values$gsea.enrich[[x]]=rbindlist(lapply(gsea.res,function(x){data.frame(NES=signif(x$nes,3),p.value=x$p.value,Count=x$N)}),idcol = "Terms") %>% merge(data.kegg.anno, by="Terms")
    tmp.data <- values$gsea.enrich[[x]] %>% filter(p.value < 0.05)
    if(nrow(tmp.data)>0){
      xmax2=as.integer(max(-log10(values$gsea.enrich[[x]]$p.value)))+1
      xmin2=0
      values[[paste(x, "enrich.plot2", sep=".")]]=ggplot(values$gsea.enrich[[x]] %>% filter(p.value<0.05),aes(-log10(p.value),reorder(Terms,-log10(p.value)),fill=NES))+geom_point(aes(size=Count),shape=21)+
        scale_fill_gradientn(colors = diverging,limits=c(-2,2),oob=scales::squish)+theme_test(base_size=14)+guides(color='none')+ xlim(xmin2, xmax2) +
        geom_text(aes(label=case_when(p.value<0.01~'**',p.value<0.05~'*')),hjust=2,vjust=0.8,size=5) + labs(y = "Terms",x="-log10(p.value)")
    }else{
      values[[paste(x, "enrich.plot2", sep=".")]]= NULL
    }
    if(nrow(tmp.data)>0){
      res.plot=lapply(gsea.res[sapply(gsea.res,function(x) x$p.value<0.05)],gseaplot)
      ncol=4;nrow=ceiling(length(res.plot)/ncol)
      values[[paste(x, "enrich.plot3", sep =".")]]=ggarrange(plotlist = res.plot,ncol = ncol,nrow=nrow)
      values[[paste(x,"enrich.plot3","nrow",sep=".")]]=nrow
      values[[paste(x,"gsea.plot",sep=".")]]=res.plot
    }
    }

  # Diff compound classification
  classify.data1=diff.list[[x]] %>% filter(regulation != "unchanged") %>% group_by(HMDB_SuperClass, HMDB_Class) %>% summarize(Freq= length(unique(`Metabolite name`)), Metabolites = paste(`Metabolite name`, collapse = " ; ")) %>% ungroup()
  if(nrow(classify.data1)>0){
    values[[paste(x, "comclass.plot1",sep=".")]]=diff.classy.plot1(classify.data1 %>% slice_max(Freq,n=40),font=14,color.pal="Set3",type=workflow, angle= 75, margin =16, margin2=10, label.font=4)
  }else{values[[paste(x, "comclass.plot1",sep=".")]]=NULL}

  classify.data2=data.kegg %>% filter(regulation!="unchanged") %>% group_by(`Pathway level 1`,`Pathway level 2`) %>% summarize(Freq=length(unique(`Metabolite name`)), HMDBs= paste(`HMDB ID`, collapse = ";"), Metabolites=paste(`Metabolite name`, collapse = " ; ")) %>% ungroup()
  if(nrow(classify.data2)>0){
    colnames(classify.data2)=gsub(" ",".", colnames(classify.data2))
    values[[paste(x, "comclass.plot2",sep=".")]]=diff.classy.plot2(classify.data2 %>% slice_max(Freq,n=40),font=14,color.pal="Set2", angle= 60, margin =18,margin2=14,label.font=4)
  }else{values[[paste(x, "comclass.plot2",sep=".")]]=NULL}}
}
if(workflow=="Lipidomics"){
    sample = fread(sample_info)
    if(all(sample$Sample == "-") == T){
      sample = sample %>% mutate(Sample = ID)
    } else {
      sample = sample
    }
    meta.data=read_excel(paste(results_dir,"1-MS_identified_summary/Table 1.2 MS identified lipids detail_normalized.xlsx",sep="/"))
    temp.dir=paste(results_dir,"3-Differentially abundant lipids",sep="/")
    files = list.files(path = temp.dir, pattern = "Table 3a")
    diff.list = lapply(files, function(x) fread(paste(temp.dir,x,sep="/")))
    names(diff.list) = gsub("Table 3a. Differentially abundant lipids list of ","",gsub(".xls","", files))

    obo=readRDS(paste0(db_dir, "/obo.RDS"))
    values = list()
    #----------LIMAPS enrichment-----------#
    values$limap.enrich=lapply(X=names(diff.list), function(x){enrich.demo(diff.list[[x]] %>% dplyr::rename(Terms="Name"), diff.list[[x]]$`Metabolite name`[diff.list[[x]]$regulation!="unchanged"])})
    names(values$limap.enrich)=names(diff.list)
    #----------LION enrichment-------------#
    LION.annot=rbindlist(lapply(split(meta.data, meta.data$`Metabolite name`), function(x){
      if (is.na(x$`LION ID`[1])) return(NULL)
      id=unique(getpath(obo,x$`LION ID`[1])$source)
      data.frame(ID=id, Name=unname(obo$name[id])) %>% filter(!is.na(Name))
    }),idcol="Metabolite name", fill = T)
    if (!nrow(LION.annot)) stop("没有可用于 LION 富集的映射，请核对 LION ID 和 obo.RDS")
    values$LION.enrich=lapply(X=names(diff.list), function(x){enrich.demo(LION.annot %>% dplyr::rename(Terms ="Name"), diff.list[[x]]$`Metabolite name`[diff.list[[x]]$regulation!="unchanged"]) %>% merge(LION.annot %>% distinct(Name, ID), by.x = "Terms", by.y="Name")})
    names(values$LION.enrich)=names(diff.list)

    for(x in names(diff.list)){
      s = unlist(str_split(x,"-vs-"))
      if(nrow(values$limap.enrich[[x]])>0){
        xmax1=as.integer(max(values$limap.enrich[[x]]$`Fold enrich`)+1)
        xmin1=as.integer(min(values$limap.enrich[[x]]$`Fold enrich`))
        values[[paste(x,"enrich.plot1",sep=".")]]=ggplot(values$limap.enrich[[x]],aes(`Fold enrich`,reorder(Terms,`Fold enrich`)))+geom_point(aes(size=mapping,fill=p.value),shape=21)+ theme_test(base_size = 14)+scale_size(range=c(3,6))+
          scale_fill_gradientn(colours=rev(sequential))+ geom_text(aes(label=case_when(p.value<0.01~'**',p.value<0.05~'*')),hjust=2,vjust=0.7,size=5)+
          labs(y = "LIMAPS Name",x="Fold enrich")+ xlim(xmin1-0.05*xmin1, xmax1)
      }else{values[[paste(x,"enrich.plot1",sep=".")]]=NULL}
        tmp = values$LION.enrich[[x]] %>% filter(p.value<0.05)
      if(nrow(tmp)>0){
        xmax2=as.integer(max(values$LION.enrich[[x]]$`Fold enrich`)+1)
        xmin2=as.integer(min(values$LION.enrich[[x]]$`Fold enrich`))
        values[[paste(x,"enrich.plot2",sep=".")]]=ggplot(values$LION.enrich[[x]] %>% filter(p.value<0.05) %>% slice_min(p.value,n=30),aes(`Fold enrich`,reorder(Terms,`Fold enrich`)))+geom_point(aes(size=mapping,fill=p.value),shape=21)+
          theme_test(base_size=14)+scale_size(range=c(3,6))+scale_fill_gradientn(colours=rev(sequential))+ geom_text(aes(label=case_when(p.value<0.0001~'***',p.value<0.01~'**',p.value<0.05~'*')),hjust=1.5,vjust=0.7,size=5)+
          labs(y = "Lipid ontology",x="Fold enrich")+ xlim(xmin2-0.05*xmin2, xmax2)
        values[[paste(x,"enrich.plot3",sep=".")]]=obo.plot(values$LION.enrich[[x]], obo=obo)
      }else{
        values[[paste(x,"enrich.plot2",sep=".")]]=NULL
        values[[paste(x,"enrich.plot3",sep=".")]]=NULL
      }
      # Diff compound classification
      classify.data1=diff.list[[x]] %>% filter(regulation!='unchanged') %>% ungroup() %>% group_by(Categories, Name) %>% summarize(Freq=length(unique(`Metabolite name`)), Metabolites = paste(`Metabolite name`, collapse = " ; "))
      if (!nrow(classify.data1)) next
      values[[paste(x,"comclass.plot1", sep=".")]]=diff.classy.plot1(classify.data1 %>% slice_max(Freq,n=40),font=14,color.pal="Set3",type=workflow, angle= 60, margin =10,margin2=10)
      classify.data2=diff.list[[x]] %>% melt(measure.vars = sample$Sample[sample$Group %in% s],variable.name = "Sample") %>% merge(sample, by="Sample") %>%  filter(Group %in% s) %>% filter(regulation !="unchanged") %>% group_by(Name, Group) %>%
        summarize(mean=mean(value), ymin=mean_se(value)[[2]], ymax=mean_se(value)[[3]])
      values[[paste(x,"comclass.plot2", sep=".")]]= classify.data2 %>% ggplot(aes(x=Name, y = mean, fill = Group))+geom_bar(stat="identity",position="dodge", color = "black") +
        geom_errorbar(aes(x=Name,ymin=ymin, ymax=ymax), stat="identity", position=position_dodge2(width = 0.4, padding = 0.5)) + theme_bw(base_size = 14) +
        scale_fill_manual(values = group_colors(s)) + theme(axis.text.x =element_text(angle = 60,hjust = 1),plot.margin=unit(c(5,5,5,10),'mm')) +
        labs(x= "Category", y = "Lipid Abundance")
    }
}


# Export results
out <- file.path(results_dir, "4-Functional Annotation and Enrichment")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
for (x in names(diff.list)) {
  if (workflow=="Metabolomics") {
    fwrite(values$data.kegg[[x]], file.path(out,paste0("Table 4a.KEGG Annotation of ",x,".xls")), sep="\t")
    if (NROW(values$kegg.enrich[[x]])) fwrite(values$kegg.enrich[[x]],
      file.path(out,paste0("Table 4b.KEGG Enrichment of ",x,".xls")), sep="\t")
    if (NROW(values$gsea.enrich[[x]])) fwrite(values$gsea.enrich[[x]],
      file.path(out,paste0("Table 4c.MSEA Enrichment of ",x,".xls")), sep="\t")
    titles <- c("Diff Metabolite Classification by Category", "Diff Metabolite Classification by Pathway",
                "KEGG enrichment", "MSEA enrichment1", "MSEA enrichment2")
    widths <- c(12,10,8,8,12)
    heights <- c(7,7,6,6,max(1,values[[paste0(x,".enrich.plot3.nrow")]])*4)
    plots <- values[[paste0(x,".gsea.plot")]]
    if (length(plots)) {
      individual <- file.path(out,"msea_ind",x)
      dir.create(individual, recursive=TRUE, showWarnings=FALSE)
      saveRDS(values$gsea.res[[x]], file.path(out,paste0("MSEA res of ",x,".RData")))
      for (term in names(plots)) {
        label <- gsub("[^[:alnum:]_. -]","_",term)
        save_pair(plots[[term]],file.path(individual,paste0("MSEA Enrichment plot for ",label)),8,8)
      }
    }
  } else {
    fwrite(values$limap.enrich[[x]],file.path(out,paste0("Table 4a.LIPID MAPS Enrichment of ",x,".xls")),sep="\t")
    fwrite(values$LION.enrich[[x]],file.path(out,paste0("Table 4b.LION Enrichment of ",x,".xls")),sep="\t")
    titles <- c("Diff Lipid Classification by Category", "Diff Lipid Abundance by Category",
                "LIPID MAPS enrichment", "LION enrichment1", "LION enrichment2")
    widths <- c(12,10,8,8,11)
    heights <- c(7,7,6,6,11)
  }
  keys <- c("comclass.plot1", "comclass.plot2", "enrich.plot1", "enrich.plot2", "enrich.plot3")
  for (i in seq_along(keys)) {
    p <- values[[paste(x,keys[i],sep=".")]]
    if (is.null(p)) next
    stem <- paste0("Figure 4",letters[i],". ",titles[i]," of ",x)
    save_pair(p, file.path(out,stem), widths[i], heights[i])
  }
}
