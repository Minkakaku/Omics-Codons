source("00-workflow/DiffBind_R/00_setup.R")
out <- file.path("01-Count_QC",label)
dir.create(out, recursive=TRUE, showWarnings=FALSE)
stopifnot(all(file.exists(samples$bamReads)), all(file.exists(samples$Peaks)))
db <- dba(sampleSheet=samples, minOverlap=cfg$min_overlap)
db <- dba.count(db, minOverlap=cfg$min_overlap, summits=cfg$summits,
                bUseSummarizeOverlaps=TRUE, bParallel=FALSE)
saveRDS(list(db=db, samples=samples, group_by=cfg$group_by), file.path(object_dir,"01_counts.rds"))
write.table(dba.show(db), file.path(out,"samples.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
colors <- unname(group_colors(samples[[cfg$group_by]]))
draw_pair("PCA", function() dba.plotPCA(db, attributes=group_key, label=DBA_ID, vColors=colors))
draw_pair("sample_correlations", function() dba.plotHeatmap(db, correlations=TRUE,
          ColAttributes=group_key, colSideCols=colors, colScheme=colorRampPalette(sequential)(256)))
