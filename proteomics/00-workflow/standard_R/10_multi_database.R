per_contrast <- TRUE
source("00-workflow/standard_R/00_setup.R")
library(data.table)
library(dplyr)
library(ggplot2)
library(stringr)
out <- file.path("10_multi_database", cfg$level,compare)
dir.create(out, recursive=TRUE,showWarnings=FALSE)

enrich.test=function(x){
  a=x[1]; b=x[2]-a; c=x[3]-a; d=x[4]-a-b-c
  fisher.test(matrix(c(a,b,c,d),2), alternative="greater")$p.value
}


# enrich.single
enrich.single=function(db.data, diff.data, DBtype="Other"){

  db.diff = merge(db.data, as.data.frame(diff.data)[,c("Protein accession","Gene name","log2FC")],
                  by="Protein accession")

  if (!nrow(db.diff)) return(NULL)
  term.info = db.diff %>%
    group_by(Terms) %>%
    summarise(
      `Gene names` = paste(unique(`Gene name`), collapse=";"),
      Proteins = paste(unique(`Protein accession`), collapse=";"),
      up_count = sum(log2FC>0),
      down_count = sum(log2FC<0),
      hit_n = n_distinct(`Protein accession`)
    )

  mapping = data.frame(table(db.diff$Terms))
  background = data.frame(table(db.data$Terms))

  state = merge(mapping, background, by="Var1")
  colnames(state)=c("Terms","mapping","background")

  state$`All mapping`=length(unique(db.diff$`Protein accession`))
  state$`All background`=length(unique(db.data$`Protein accession`))

  state$`Fold enrich` = round(
    (state$mapping/state$background) /
      (state$`All mapping`/state$`All background`),2)



  state$p.value = apply(state[,c("mapping","background","All mapping","All background")],1,enrich.test)
  state$fdr = p.adjust(state$p.value,method="BH")
  state = subset(state, mapping>1 & `Fold enrich`>1)
  if (!nrow(state)) return(NULL)

  final = merge(state, term.info, by="Terms")

  if(DBtype=="GO"){
    ontology = db.data %>% distinct(Terms,Category) %>%
      mutate(ONTOLOGY = recode(Category,
                               "Biological process"="BP",
                               "Molecular function"="MF",
                               "Cellular component"="CC"))
    final = merge(final, as.data.frame(ontology)[,c("Terms","ONTOLOGY")], by="Terms", all.x=TRUE)
  }

  return(final)
}


# plot functions
plot_GO_facet=function(go_df, top_n=10, wrap_width=40){
  go_df$logFDR = -log10(go_df$fdr)
  topGO = go_df %>% group_by(ONTOLOGY) %>% arrange(fdr) %>% slice(1:top_n)
  topGO$Terms = str_wrap(topGO$Terms, wrap_width)
  topGO$ONTOLOGY=factor(topGO$ONTOLOGY,levels=c("BP","MF","CC"))

  ggplot(topGO,
         aes(x=`Fold enrich`, y=reorder(Terms,`Fold enrich`)))+
    geom_point(aes(size=mapping,color=logFDR))+
    scale_color_gradientn(colours=sequential)+
    scale_size(range=c(3,10))+
    facet_wrap(~ONTOLOGY, ncol=1, scales="free_y", strip.position="right")+
    theme_bw(14)
}

plot_DB_bubble=function(df, title_name="Enrichment", top_n=20, wrap_width=50){
  df$logFDR=-log10(df$fdr)
  df_top=df %>% arrange(fdr) %>% slice(1:top_n)
  df_top$Terms=str_wrap(df_top$Terms, wrap_width)

  ggplot(df_top,
         aes(x=`Fold enrich`, y=reorder(Terms,`Fold enrich`)))+
    geom_point(aes(size=mapping,color=logFDR))+
    scale_color_gradientn(colours=sequential)+
    scale_size(range=c(3,10))+
    labs(title=title_name)+
    theme_bw(14)
}

plot_DB_bar=function(df,title_name="Enrichment",top_n=20,wrap_width=50){
  df$logFDR=-log10(df$fdr)
  df_top=df %>% arrange(fdr) %>% slice(1:top_n)
  df_top$Terms=str_wrap(df_top$Terms,wrap_width)

  ggplot(df_top,
         aes(x=mapping, y=reorder(Terms,mapping), fill=logFDR))+
    geom_col(width=0.7)+
    scale_fill_gradientn(colours=sequential)+
    labs(title=title_name, x="Gene Count (mapping)")+
    theme_bw(14)
}



# PTM 中同一蛋白多个位点按校正 P 值选出一个代表位点。
diff <- fread(dep_file) %>% filter(Regulation!="unchanged") %>%
  arrange(adj.P.Val, desc(abs(log2FC))) %>% distinct(`Protein accession`, .keep_all=TRUE)
dbs <- c("GO","KEGG","Reactome","NOG","InterPro","Wikipathways")
paths <- file.path(cfg$db_dir, paste0(dbs,"_annotation.tsv"))
if (!any(file.exists(paths))) stop("没有找到注释文件")
for (i in which(file.exists(paths))) {
  name <- dbs[i]
  db <- fread(paths[i])
  if ("Protein_accession" %in% names(db)) setnames(db, "Protein_accession","Protein accession")
  db <- distinct(db, `Protein accession`,Terms,.keep_all=TRUE)
  res <- enrich.single(db, diff, name)
  if (!NROW(res)) {
    message(name, " 没有通过筛选的条目")
    next
  }
  dir.create(file.path(out,name),showWarnings=FALSE)
  prefix <- file.path(out,name,name)
  fwrite(res,paste0(prefix,"_enrichment_",compare,".xls"),sep="\t")
  if (name=="GO") {
    bubble <- plot_GO_facet(res)
    top <- res %>% group_by(ONTOLOGY) %>% slice_min(fdr, n=10, with_ties=FALSE) %>% ungroup()
    bars <- plot_DB_bar(top,"GO Enrichment",top_n=nrow(top)) +
      facet_wrap(~ONTOLOGY,ncol=1,scales="free_y")
  } else {
    bubble <- plot_DB_bubble(res,paste(name,"Enrichment"))
    bars <- plot_DB_bar(res,paste(name,"Enrichment"))
  }
  save_pair(bubble,paste0(prefix,"_bubble_",compare),9,if (name=="GO") 12 else 6)
  save_pair(bars,paste0(prefix,"_bar_",compare),9,if (name=="GO") 12 else 6)
}
