source("00-workflow/standard_R/00_setup.R")
cfg <- yaml::read_yaml("config/counts.yaml")
obj <- readRDS("00-data/processed/01_counts.rds")
contrasts <- read.delim("config/contrasts.tsv", colClasses = "character")
if (!nrow(contrasts)) stop("请在 config/contrasts.tsv 填写 case 和 control。")
method <- tolower(cfg$method)
if (!method %in% c("deseq2", "edger", "limma")) stop("可选 deseq2、edger 或 limma。")

write_results <- function(res_df, deg, args, outdir, tool_name) {
    write.table(res_df, file.path(outdir, "All_results.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE
    )

    write.table(deg, file.path(outdir, "Differential_genes.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE
    )

    summary_df <- data.frame(
        tool = tool_name,
        total_genes = nrow(res_df),
        differential_genes = nrow(deg),
        padj_threshold = args$padj,
        logfc_threshold = args$log2fc,
        contrast = paste(args$contrast_parts, collapse = " vs ")
    )
    write.table(summary_df, file.path(outdir, "Summary.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE
    )
}

filter_deg <- function(res_df, padj_col, logfc_col, args) {
    keep <- !is.na(res_df[[padj_col]]) & res_df[[padj_col]] <= args$padj &
        abs(res_df[[logfc_col]]) >= args$log2fc
    res_df[keep, , drop = FALSE]
}

run_deseq2 <- function(counts, sample_metadata, args, outdir) {
    if (!requireNamespace("DESeq2", quietly = TRUE)) {
        stop("DESeq2 is required for --method deseq2")
    }

    if (any(counts != round(counts))) stop("DESeq2 需要整数计数，请改用合适的导入方法或选择其他模型。")
    dds <- DESeq2::DESeqDataSetFromMatrix(
        countData = counts,
        colData = sample_metadata,
        design = ~ group
    )
    dds <- DESeq2::DESeq(dds)
    res <- DESeq2::results(dds, contrast = c("group", args$contrast_parts[1], args$contrast_parts[2]))

    res_df <- as.data.frame(res)
    res_df$gene_id <- rownames(res_df)
    res_df <- res_df[order(res_df$pvalue), ]

    deg <- filter_deg(res_df, "padj", "log2FoldChange", args)
    write_results(res_df, deg, args, outdir, "DESeq2")
}

run_edger <- function(counts, sample_metadata, args, outdir) {
    if (!requireNamespace("edgeR", quietly = TRUE)) {
        stop("edgeR is required for --method edger")
    }

    y <- edgeR::DGEList(counts = counts, group = sample_metadata$group)
    keep <- rowSums(edgeR::cpm(y) >= args$min_counts) >= args$min_samples
    y <- y[keep, , keep.lib.sizes = FALSE]

    y <- edgeR::calcNormFactors(y)

    y <- edgeR::estimateDisp(y, model.matrix(~ group, data = sample_metadata))
    et <- edgeR::exactTest(y, pair = c(args$contrast_parts[2], args$contrast_parts[1]))
    res <- edgeR::topTags(et, n = Inf)$table

    res$gene_id <- rownames(res)
    res <- res[order(res$PValue), ]

    deg <- filter_deg(res, "FDR", "logFC", args)
    write_results(res, deg, args, outdir, "edgeR")
}

run_limma <- function(counts, sample_metadata, args, outdir) {
    if (!requireNamespace("edgeR", quietly = TRUE)) {
        stop("edgeR is required for --method limma")
    }
    if (!requireNamespace("limma", quietly = TRUE)) {
        stop("limma is required for --method limma")
    }

    y <- edgeR::DGEList(counts = counts)
    keep <- rowSums(edgeR::cpm(y) >= args$min_counts) >= args$min_samples
    y <- y[keep, , keep.lib.sizes = FALSE]

    y <- edgeR::calcNormFactors(y)

    design <- model.matrix(~0 + group, data = sample_metadata)
    colnames(design) <- levels(sample_metadata$group)

    v <- limma::voom(y, design, plot = FALSE)
    fit <- limma::lmFit(v, design)
    contrast_matrix <- matrix(c(-1, 1), ncol = 1, dimnames = list(colnames(design), "case_vs_control"))
    fit <- limma::contrasts.fit(fit, contrast_matrix)
    fit <- limma::eBayes(fit)

    res <- limma::topTable(fit, number = Inf, sort.by = "P")
    res$gene_id <- rownames(res)
    res <- res[order(res$P.Value), ]

    deg <- filter_deg(res, "adj.P.Val", "logFC", args)
    write_results(res, deg, args, outdir, "limma")
}


for (i in seq_len(nrow(contrasts))) {
    cfg$contrast_parts <- c(contrasts$case[i], contrasts$control[i])
    if (anyNA(cfg$contrast_parts) || length(unique(cfg$contrast_parts)) != 2L ||
        any(!grepl("^[[:alnum:]_.-]+$", cfg$contrast_parts))) stop("请核对比较组名。")
    sub <- obj$samples[obj$samples$group %in% cfg$contrast_parts, , drop = FALSE]
    meta <- data.frame(group = factor(sub$group, levels = rev(cfg$contrast_parts)), row.names = sub$sample_id)
    if (any(table(meta$group) < 2)) stop("每组至少需要两个独立样本。")
    counts <- filter_counts(obj$counts[, sub$sample_id, drop = FALSE], cfg$min_counts, cfg$min_samples)
    if (!nrow(counts)) stop("没有保留基因。")
    out <- file.path("02-Differential", method, paste(cfg$contrast_parts, collapse = "_vs_"))
    write_counts_matrix(counts, out, "Counts_matrix_filtered.tsv")
    switch(method, deseq2 = run_deseq2(counts, meta, cfg, out),
           edger = run_edger(counts, meta, cfg, out),
           limma = run_limma(counts, meta, cfg, out))
}
