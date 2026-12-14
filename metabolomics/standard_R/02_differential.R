source("standard_R/00_setup.R")
library(data.table)
library(readxl)
library(pheatmap)
library(tidyr)
library(tibble)
library(stringr)
library(purrr)
library(dplyr)
library(ggsci)
library(ggh4x)

library(RColorBrewer)
library(ggrepel)
library(ggplot2)
library(ggpubr)
library(reshape2)

# Parameters

p.method = cfg$p_method
p.value = cfg$p_value
logfc = cfg$logfc
VIP = cfg$VIP
diff.method = cfg$diff_method
stopifnot(diff.method %in% c("T test", "Paired-T test", "significance_B"))
if (diff.method != "significance_B") library(ropls)
set.seed(123)

workflow = cfg$workflow
organism = cfg$organism
data.final.table.file = cfg$data_final_table
sample_info = "config/samples.tsv"
comparison = "config/contrasts.tsv"
results_dir = cfg$results_dir

# Functions defined
strip <- strip_themed(background_y = elem_list_rect(fill = npg),text_x = elem_list_text(face=2,size=12),background_x = elem_list_rect(fill = npg))
strip1 <- strip_themed(background_x = elem_list_rect(fill = npg[3:10]),text_x = elem_list_text(face=2,size=12))

significance_B=function(log2FC,intensity){
  df=length(log2FC)/1000
  if(df<5) df = 5
  intensity=log2(intensity)
  a=(intensity-min(intensity)+1)*0.5
  t=quantile(log2FC,probs = c(0.5,0.8413))
  if (!is.finite(diff(t)) || diff(t)<=0) stop("log2fc 分位数重合，无法估计 significance_B")
  sapply(seq_along(log2FC),function(x){
    z=abs((log2FC[x]-t[[1]])/(t[[2]]-t[[1]]))*a[x]
    2*pt(-z,df = df)
  },simplify = T)
}

my.diff=function(data,x,orthoI=NA,paired=F,diff.method,p.adjust = "BH", v=1, f=0.01, fc=0,type="Metabolomics"){
  data=data %>% filter(Group %in% c(x$Case,x$Control))
  sample=data %>% distinct(Sample,Group)
  stopifnot(all(c(x$Case, x$Control) %in% sample$Group))
  data.matrix=as.matrix(reshape2::dcast(as.data.frame(data),`Alignment ID`~Sample,value.var = "value") %>% column_to_rownames("Alignment ID"))

  data.matrix <- data.matrix[, as.character(sample$Sample), drop = FALSE]
  if (diff.method=="significance_B"){
    data.diff=data %>% group_by(`Alignment ID`) %>% arrange(Group,Sample) %>% mutate(log2fc=mean(value[Group==x$Case])-mean(value[Group==x$Control])) %>% dplyr::select(-value) %>% distinct() %>% ungroup() %>%
      distinct(`Alignment ID`, .keep_all=TRUE) %>% mutate(p.value=significance_B(log2fc,as.numeric(Intensity))) %>% ungroup()
    sacurine.plsda = NULL
    data.vip=data.frame(V1=unique(data.diff$`Alignment ID`),VIP=NA_real_)
    colnames(data.vip)[1]="Alignment ID"
  } else {
    #------------------- OPLS-DA -------------------#
    ci=7;if(nrow(sample)<7) ci=nrow(sample)
    sacurine.plsda <- opls(t(data.matrix),sample$Group,orthoI = orthoI, predI =1, crossvalI=ci)
    if(nrow(sacurine.plsda@modelDF)==0){sacurine.plsda <- opls(t(data.matrix),sample$Group,orthoI = 1, predI =1, crossvalI=ci) }
    if (!nrow(sacurine.plsda@modelDF)) stop("OPLS-DA 未得到可用模型，请检查数据和分组")
    data.vip=data.frame(VIP=getVipVn(sacurine.plsda)) %>% rownames_to_column("Alignment ID")

    #------------------- T-test -------------------#
    if(paired==T){
      stopifnot("Pair" %in% names(data), !anyNA(data$Pair), all(nzchar(as.character(data$Pair))))
      pairing <- distinct(data, Pair, Sample, Group)
      stopifnot(all(table(pairing$Pair, pairing$Group)==1))
      data.diff <- data %>% arrange(Pair) %>% group_by(`Alignment ID`) %>%
        mutate(p.value=t.test(value[Group==x$Case],value[Group==x$Control],paired=TRUE)$p.value,
               log2fc=mean(value[Group==x$Case])-mean(value[Group==x$Control])) %>% ungroup()
    }else{
      data.diff=data %>% group_by(`Alignment ID`) %>% arrange(Group,Sample) %>% mutate(p.value=t.test(value~Group)$p.value) %>%
        mutate(log2fc=mean(value[Group==x$Case])-mean(value[Group==x$Control])) %>% ungroup()
    }

  }
  if(type=="Metabolomics"){
    data.diff=data.diff %>% distinct(`Alignment ID`,`Metabolite name`, `HMDB_SuperClass`,`HMDB_Class`,`HMDB_SubClass`, `HMDB ID`,Intensity, log2fc, p.value) %>%
      mutate(fdr=p.adjust(p.value, method= p.adjust)) %>%
      merge(data.vip, by="Alignment ID") %>%
      mutate(regulation=case_when(fdr<f&(diff.method=="significance_B"|VIP>v)&log2fc>fc~'up',
                                  fdr<f&(diff.method=="significance_B"|VIP>v)&log2fc< -fc~'down',TRUE~'unchanged'))

    data.diff.long=subset(data,select=c("Alignment ID","Sample","Group","value")) %>%
      merge(data.diff %>% filter(regulation!='unchanged') %>%
      filter(nchar(`Metabolite name`)< 50) %>% group_by(regulation) %>%
      slice_min(p.value,n=15),by="Alignment ID") %>%
      filter(Group %in% c(x$Case,x$Control)) %>%
      group_by(`Metabolite name`) %>%
      mutate(value=value-mean(value))

  }
  if (type=="Lipidomics"){
    data.diff=data.diff %>% distinct(`Alignment ID`,`Metabolite name`,Abbreviation,Categories,`LION ID`,`LION name`,Name,Intensity,log2fc,p.value) %>%
      mutate(fdr=p.adjust(p.value,method= p.adjust)) %>%
      merge(data.vip,by="Alignment ID") %>%
      mutate(regulation=case_when(fdr<f&(diff.method=="significance_B"|VIP>v)&log2fc>fc~'up',fdr<f&(diff.method=="significance_B"|VIP>v)&log2fc< -fc~'down',TRUE~'unchanged'))

    data.diff.long=subset(data,select=c("Alignment ID","Sample","Group","value")) %>%
      merge(data.diff %>% filter(regulation!='unchanged') %>%
      filter(nchar(`Metabolite name`)< 50) %>% group_by(regulation) %>%
      slice_max(abs(log2fc),n= 50) %>%
      slice_min(p.value,n=25),by="Alignment ID") %>%
      filter(Group %in% c(x$Case,x$Control)) %>%
      group_by(`Metabolite name`) %>%
      mutate(value=value-mean(value))
  }

  return(list(model=sacurine.plsda,matrix = data.matrix, data=data.diff, data.diff.long=data.diff.long ))
}
plada.plot=function(sacurine.plsda,data.matrix,s.color=npg[1]){
  print(sacurine.plsda@modelDF)
  p1=ggplot(as.data.frame(sacurine.plsda@modelDF[,c(3,5)]) %>% rownames_to_column("Component") %>% filter(Component!='sum') %>% melt(id.vars=1) %>% mutate(Component=factor(Component,levels=unique(Component))) %>%mutate(variable=factor(variable,levels=c("R2Y","Q2"))),
            aes(Component,value*100,fill=variable))+geom_col(position = position_dodge2(width = 1))+theme_classic(base_size = 14)+scale_fill_manual(values=c(R2Y=npg[1],Q2=npg[2]))+labs(title = "Model Overview",y="% of total variance")+theme(plot.title = element_text(hjust = 0.5))
  p2=ggplot(data.frame(sacurine.plsda@suppLs$permMN[,c(2,3,7)]) %>% melt(id.vars="sim"),aes(sim,value,color=variable,shape=variable))+geom_point(size=3)+geom_smooth(method='lm',se=F)+theme_classic(base_size = 14)+
    labs(title = "Permutation testing",x="Similarity(Y,Yperm)",subtitle = paste0("pR2Y = ", sacurine.plsda@summaryDF$pR2Y," , pQ2 = ",sacurine.plsda@summaryDF$pQ2))+scale_color_manual(values=c(R2Y.cum.=npg[1],Q2.cum.=npg[2]))+theme(plot.title = element_text(hjust = 0.5))
  p3=ggplot(data.frame(P1.cov=cov(t(data.matrix),sacurine.plsda@scoreMN[,1],),VIP=sacurine.plsda@vipVn,P1.cor=cor(t(data.matrix),sacurine.plsda@scoreMN)[,1]),
            aes(P1.cov,P1.cor,color=VIP))+geom_point(size=2)+scale_color_gradientn(colours=sequential)+theme_classic(base_size = 14)+labs(title = 'Loading S-plot (OPLS-DA)',x="P1 Covariance",y="P1 Correlation")+theme(plot.title = element_text(hjust = 0.5))
  p4=ggplot(data.frame(P1=sacurine.plsda@scoreMN[,1],O1=sacurine.plsda@orthoScoreMN[,1],Group=sacurine.plsda@suppLs$y),
            aes(P1,O1,color=Group,shape=Group))+geom_point(size=3)+scale_color_manual(values=group_colors(sacurine.plsda@suppLs$y))+theme_classic(base_size = 14)+stat_ellipse()+
    labs(title = "Score (OPLS-DA) plot",x=sprintf("Component 1 (%.2f%%)",sacurine.plsda@modelDF["p1","R2X"]*100),y=sprintf("Orthogonal Component 1 (%.2f%%)",sacurine.plsda@modelDF["o1","R2X"]*100))+theme(plot.title = element_text(hjust = 0.5))
  return(ggarrange(p1,p2,p3,p4))
}
volcano.plot=function(data.diff,fdr=0.01,fc=0,xmax=as.integer(max(abs(data.diff$log2fc))),ymax=as.integer(max(abs(-log10(data.diff$fdr)))),p.adjust="none"){
  data.diff$VIP_size <- ifelse(is.na(data.diff$VIP), 1, data.diff$VIP)
  p=ggplot(data.diff, aes(log2fc, -log10(pmax(fdr, 1e-300))))+
    geom_point(aes(color=regulation, size = VIP_size))+
    scale_size(range=c(0.1, 4))+
    scale_color_manual(name = "Regulation",values=c(up=npg[1],down= npg[2],unchanged='grey'),labels=(data.frame(table(data.diff$regulation)) %>% mutate(label=paste(Var1,Freq,sep=": ")))$label)+
    theme_classic(base_size = 14)+labs(size=if (diff.method=="significance_B") NULL else "VIP")
  if(diff.method=="significance_B") p <- p + guides(size="none")
  if (p.adjust =="none"){p1=p+labs(y="-log10(p.value)")}else{p1=p+labs(y="-log10(adj.pvalue)")}
  if (fc==0){p1=p1+geom_hline(yintercept = -log10(fdr), linetype=2)}else{p1=p1+geom_hline(yintercept = -log10(fdr), linetype=2)+geom_vline(xintercept=c(-fc, fc),linetype=2)}
  return(p1)
}

# Differential analysis
group.data = fread(comparison)
group.data$Label <- paste(group.data$Case,group.data$Control,sep="-vs-")
stopifnot(nrow(group.data)>0, !anyDuplicated(group.data$Label), all(group.data$Case != group.data$Control))
if(workflow=="Metabolomics"){
  data.final.table = fread(data.final.table.file)
}
if(workflow=="Lipidomics"){
  data.final.table = read_excel(data.final.table.file)
}

sample = fread(sample_info)
if(all(sample$Sample == "-") == T){
  sample = sample %>% mutate(Sample = ID)
} else {
  sample = sample
}

data.long = as.data.frame(data.final.table) %>% reshape2::melt(measure.vars = sample$Sample, variable.name = "Sample") %>% merge(sample,by="Sample")

if(diff.method=="Paired-T test"){paired=T} else{paired=F}
diff.data=lapply(split(group.data, group.data$Label), function(x){my.diff(data.long, x, orthoI = NA,diff.method = diff.method, paired = paired, p.adjust = p.method,
                                                                                               v = VIP, f = p.value, fc = logfc, type = workflow)})
data.diff.combine=data.frame()
for (x in names(diff.data)){
  temp=diff.data[[x]]$data[,c("Alignment ID","log2fc","p.value","fdr","VIP","regulation")] %>% column_to_rownames(var ="Alignment ID")
  colnames(temp) = paste(colnames(temp),x, sep="_")
  if(nrow(data.diff.combine)==0){
    data.diff.combine=temp
  }else{
    data.diff.combine=cbind(data.diff.combine, temp[rownames(data.diff.combine),,drop=FALSE])
  }
}
data.diff.combine=data.diff.combine %>% rownames_to_column(var = "Alignment ID")

values = list()
for (x in group.data$Label){
  i1=paste(x,"table",sep=".")
  i2=paste(x,"plot1",sep=".")
  i3=paste(x,"plot2",sep=".")
  i4=paste(x,"plot3",sep=".")
  i5=paste(x,"table.list",sep=".")
  if(nrow(diff.data[[x]]$data)==0){
    values[[i2]]=NULL
    values[[i3]]=NULL
    values[[i4]]=NULL
    values[[i5]]=NULL
  }else{
    if(diff.method=="significance_B"){
      values[[i2]]= ggplot()+theme(panel.background = element_blank())
      values[[i5]]=NULL
    }else{
      values[[i2]]=plada.plot(diff.data[[x]]$model,diff.data[[x]]$matrix)
      values[[i5]]=list(
        oplsda.table1=as.data.frame(diff.data[[x]]$model@modelDF[,c(3,5)]) %>% rownames_to_column("Component") %>% filter(Component!='sum') %>% melt(id.vars=1) %>% mutate(Component=factor(Component,levels=unique(Component))) %>%mutate(variable=factor(variable,levels=c("R2Y","Q2"))),
        oplsda.table2=data.frame(diff.data[[x]]$model@suppLs$permMN[,c(2,3,7)]) %>% melt(id.vars="sim"),
        oplsda.table3=data.frame(P1.cov=cov(t(diff.data[[x]]$matrix),diff.data[[x]]$model@scoreMN[,1],),VIP=diff.data[[x]]$model@vipVn,P1.cor=cor(t(diff.data[[x]]$matrix),diff.data[[x]]$model@scoreMN)[,1]),
        oplsda.table4=data.frame(P1=diff.data[[x]]$model@scoreMN[,1],O1=diff.data[[x]]$model@orthoScoreMN[,1],Group=diff.data[[x]]$model@suppLs$y) %>% rownames_to_column(var = "Sample")
      )
    }
    values[[i3]]=volcano.plot(data.diff=diff.data[[x]]$data,fdr=p.value,fc=logfc,p.adjust=p.method)

    data.diff.long=diff.data[[x]]$data.diff.long

    if(nrow(data.diff.long)>0){
      c.angle <- 60
      data.diff.long$VIP_size <- ifelse(is.na(data.diff.long$VIP), 1, data.diff.long$VIP)
      if (workflow =="Metabolomics"){
        p6=ggplot(data.diff.long)+geom_tile(aes(Sample,reorder(`Metabolite name`,log2fc),fill=value),linewidth=0.1,color='white')+
          facet_grid2(HMDB_SuperClass~Group,scales = 'free',space = 'free',switch = "y",strip = strip)+
          scale_fill_gradientn(colors = diverging)+theme_test(base_size=14)+
          theme(axis.text.x = element_text(angle = c.angle,hjust=1),legend.position ="top" ,legend.justification = 0,axis.title.y=element_blank(),
                strip.text.y.left=element_text(angle = 0))
        p7=ggplot(data.diff.long,aes(log2fc,reorder(`Metabolite name`,log2fc)))+
          geom_segment(aes(x=0,xend=log2fc,y=reorder(`Metabolite name`,log2fc),yend=reorder(`Metabolite name`,log2fc)),linewidth=0.4,linetype=3)+
          geom_point(aes(size=VIP_size,color=-log10(fdr)))+scale_color_gradientn(colours=sequential,limits=c(1,5),oob=scales::squish)+theme_test(base_size = 14)+
          facet_grid2(HMDB_SuperClass~'Log2FC',scales = 'free',space = 'free',strip=strip1)+scale_size(range=c(1,4))+geom_vline(xintercept = 0,color='grey')+
          theme(axis.text.y = element_blank(),axis.title.y = element_blank(),axis.ticks.y=element_blank(),
                legend.position = "top",legend.justification = 1,strip.text.y=element_blank())+guides(size=guide_legend(ncol = 2))
      }
      if (workflow =="Lipidomics"){
        p6=ggplot(data.diff.long)+geom_tile(aes(Sample,reorder(`Metabolite name`,log2fc),fill=value),linewidth=0.1,color='white')+
          facet_grid2(Categories~Group,scales = 'free',space = 'free',switch = "y",strip = strip)+
          scale_fill_gradientn(colors = diverging,limits=c(-2,2),oob=scales::squish)+theme_test(base_size=14)+
          theme(axis.text.x = element_text(angle = c.angle,hjust=1),legend.position = "top",legend.justification = 0,axis.title.y=element_blank(),
                strip.text.y.left=element_text(angle = 0))
        p7=ggplot(data.diff.long,aes(log2fc,reorder(`Metabolite name`,log2fc)))+
          geom_segment(aes(x=0,xend=log2fc,y=reorder(`Metabolite name`,log2fc),yend=reorder(`Metabolite name`,log2fc)),linewidth=0.4,linetype=3)+
          geom_point(aes(size=VIP_size,color=-log10(fdr)))+scale_color_gradientn(colours=sequential,limits=c(1,5),oob=scales::squish)+theme_test(base_size=14)+
          facet_grid2(Categories~'Log2FC',scales = 'free',space = 'free',strip=strip1)+scale_size(range=c(1,4))+geom_vline(xintercept = 0,color='grey')+
          theme(axis.text.y = element_blank(),axis.title.y = element_blank(),axis.ticks.y=element_blank(),legend.position = "top",legend.justification = 1,
                strip.text.y=element_blank())+guides(size=guide_legend(ncol = 2))
      }
      p7 <- p7 + labs(size="VIP")
      if (diff.method=="significance_B") p7 <- p7 + guides(size="none")
      values[[i4]]=ggarrange(p6,p7,widths = c(4,1),align = 'h')}
  }
}

# Export Results
if(workflow=="Metabolomics"){temp.dir=paste(results_dir,"3-Differentially abundant metabolites",sep="/")}else{temp.dir=paste(results_dir,"3-Differentially abundant lipids",sep="/")}
dir.create(temp.dir,recursive=TRUE,showWarnings=FALSE)

diff.table=data.frame()
for(x in names(diff.data)){
  group = unlist(stringr::str_split(x,"-vs-"))
  data.diff.long.temp=data.long %>% filter(Group %in% group) %>% distinct(`Alignment ID`, Sample, value) %>% merge(diff.data[[x]]$data,by="Alignment ID")
  if (workflow =="Metabolomics"){
    values[[paste(x,"diff.table",sep=".")]]=reshape2::dcast(as.data.frame(data.diff.long.temp), `Alignment ID`+`Metabolite name` + HMDB_SuperClass + HMDB_Class + HMDB_SubClass + `HMDB ID` + log2fc + p.value + fdr + VIP + regulation ~ Sample) %>% arrange(regulation)
    fwrite(values[[paste(x,"diff.table",sep=".")]],file=paste0(temp.dir,"/Table 3a. Differentially abundant metabolites list of ",x,".xls"),sep = "\t")
  }
  if (workflow =="Lipidomics"){
    values[[paste(x,"diff.table",sep=".")]]=reshape2::dcast(as.data.frame(data.diff.long.temp), `Alignment ID`+`Metabolite name` + Abbreviation + Categories+`LION ID`+`LION name` + Name + log2fc + p.value + fdr + VIP + regulation ~ Sample) %>% arrange(regulation)
    fwrite(values[[paste(x,"diff.table",sep=".")]],file=paste0(temp.dir,"/Table 3a. Differentially abundant lipids list of ",x,".xls"),sep = "\t")
  }

  t=data.frame(Label=x,
               `up-regulated`=sum(values[[paste(x,"diff.table",sep=".")]]$regulation=='up'),
               `down-regulated`=sum(values[[paste(x,"diff.table",sep=".")]]$regulation=='down')
  )
  diff.table=rbind(diff.table,t)
  s=sample %>% filter(Group %in% group)
  if(max(nchar(s$Sample))>20){width1=14}else{width1=10}
  if(max(nchar(data.diff.long.temp$`Metabolite name`))>30){width2=16}else{width2=14}
  if(nrow(s)>30 & nrow(s)<50){width2=width2+nrow(s)*0.15}
  if(nrow(s)>50){width2=width2+nrow(s)*0.08}

  if(max(nchar(s$Group))>20){width=12}else{width=8}
  ggsave(values[[paste(x,"plot2",sep=".")]],filename = paste0(temp.dir,"/Figure 3b. Volcano plot of ",x,".pdf"),width = 6,height=6)
  ggsave(values[[paste(x,"plot2",sep=".")]],filename = paste0(temp.dir,"/Figure 3b. Volcano plot of ",x,".png"),width = 6,height=6)
  if (!is.null(values[[paste(x,"plot3",sep=".")]])) ggsave(values[[paste(x,"plot3",sep=".")]],filename = paste0(temp.dir,"/Figure 3c. Heatmap of ",x,".pdf"),width = width2,height=10)
  if (!is.null(values[[paste(x,"plot3",sep=".")]])) ggsave(values[[paste(x,"plot3",sep=".")]],filename = paste0(temp.dir,"/Figure 3c. Heatmap of ",x,".png"),width = width2,height=10)
  diff.table = diff.table
  if(is.null(values[[paste(x,"table.list",sep=".")]]) == F){
    ggsave(values[[paste(x,"plot1",sep=".")]],filename = paste0(temp.dir,"/Figure 3a. OPLS-DA plot of ",x,".pdf"),width = width1,height=8)
    ggsave(values[[paste(x,"plot1",sep=".")]],filename = paste0(temp.dir,"/Figure 3a. OPLS-DA plot of ",x,".png"),width = width1,height=8)

    openxlsx::write.xlsx(values[[paste(x,"table.list",sep=".")]],file = paste0(temp.dir,"/Table 3c. OPLS-DA results of ",x,".xlsx"))
    saveRDS(diff.data[[x]]$model, file = paste0(temp.dir, "/OPLSDA ",x, ".RData"))
  }
}
fwrite(as.data.frame(merge(data.final.table,data.diff.combine,by="Alignment ID")), file=paste0(temp.dir, "/Table 3b. Combined DEMs list.xls"), sep ="\t")
write.table(diff.table, file=paste0(temp.dir, "/diff.stats.txt"), sep = "\t", row.names = F, quote = F)
