source("00-workflow/tsRNA_R/00_setup.R")
library(seqpac)
pac <- readRDS("00-data/processed/02_PAC.rds")
mapped <- PAC_mapper(pac,input=cfg$trna_fasta,mismatches=cfg$mismatches,
                     threads=cfg$threads,N_up="NNN",N_down="NNN",report_string=TRUE,override=TRUE)
sites <- map_rangetype(mapped,type="ss",ss=cfg$trna_ss,min_loop_width=cfg$min_loop_width)
sites <- sites[vapply(sites, function(z) NROW(z[[2]])>0 && !is.na(z[[2]][1,1]) &&
                        z[[2]][1,1]!="no_hits", logical(1))]
if (!length(sites)) stop("没有匹配到 tRNA，请核对 FASTA 和结构注释")
pac_trna <- tRNA_class(pac,map=sites,terminal=cfg$terminal)
anno(pac_trna)$type <- paste0(anno(pac_trna)$decoder,anno(pac_trna)$acceptor)
saveRDS(pac_trna,"00-data/processed/03_pac_trna.rds")
