per_contrast <- TRUE
source("00-workflow/standard_R/00_setup.R")
out <- file.path("03-Annotation", cfg$level, compare)
dir.create(out, recursive = TRUE, showWarnings = FALSE)

library(data.table)
library(dplyr)

# 读取注释文件
message("读取蛋白注释文件...")
data.go=fread(paste(cfg$db_dir,'GO_annotation.tsv',sep="/"))
data.kegg=fread(paste(cfg$db_dir,'KEGG_annotation.tsv',sep="/"))
data.pfam=fread(paste(cfg$db_dir,'Pfam_annotation.tsv',sep="/"))
data.nog=fread(paste(cfg$db_dir,'NOG_annotation.tsv',sep="/"))

# 读取差异表达蛋白数据
message("读取差异表达蛋白数据...")
diff.data <- fread(dep_file)
diff.list=subset(diff.data, Regulation!='unchanged')
bp.diff=merge(subset(data.go,Category=='Biological process'),diff.list,by="Protein accession")
mf.diff=merge(subset(data.go,Category=='Molecular function'),diff.list,by="Protein accession")
cc.diff=merge(subset(data.go,Category=='Cellular component'),diff.list,by="Protein accession")
kegg.diff=merge(data.kegg,diff.list,by="Protein accession")
pfam.diff=merge(data.pfam,diff.list,by="Protein accession")
kog.diff=merge(data.nog,diff.list,by="Protein accession")

# 写出差异蛋白注释结果文件
message("保存注释结果...")
fwrite(bp.diff,file=(file.path(out, "bp_annotation.tsv")),sep="\t")
fwrite(cc.diff,file=file.path(out, "cc_annotation.tsv"),sep="\t")
fwrite(mf.diff,file=file.path(out, "mf_annotation.tsv"),sep="\t")
fwrite(kegg.diff,file=file.path(out, "kegg_annotation.tsv"),sep="\t")
fwrite(pfam.diff,file=file.path(out, "pfam_annotation.tsv"),sep="\t")
fwrite(kog.diff,file=file.path(out, "kog_annotation.tsv"),sep="\t")
