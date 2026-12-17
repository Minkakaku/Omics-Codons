source("00-workflow/standard_R/00_setup.R")
source("00-workflow/optional_R/options.R")
set.seed(123)

suppressPackageStartupMessages({
  library(parallel)
  library(e1071)
})

core_alg_cibersort <- function(signature_matrix, mixture_vector) {
  svn_itor <- 3

  fit_one <- function(index_value) {
    nu_value <- c(0.25, 0.5, 0.75)[[index_value]]
    e1071::svm(
      signature_matrix,
      mixture_vector,
      type = "nu-regression",
      kernel = "linear",
      nu = nu_value,
      scale = FALSE
    )
  }

  fit_list <- if (Sys.info()[["sysname"]] == "Windows") {
    parallel::mclapply(seq_len(svn_itor), fit_one, mc.cores = 1)
  } else {
    parallel::mclapply(seq_len(svn_itor), fit_one, mc.cores = svn_itor)
  }

  rmse_values <- numeric(svn_itor)
  cor_values <- numeric(svn_itor)

  for (index_value in seq_len(svn_itor)) {
    weights <- t(fit_list[[index_value]]$coefs) %*% fit_list[[index_value]]$SV
    weights[weights < 0] <- 0
    weights <- weights / sum(weights)
    weighted_signature <- sweep(signature_matrix, MARGIN = 2, as.numeric(weights), "*")
    predicted <- apply(weighted_signature, 1, sum)
    rmse_values[[index_value]] <- sqrt(mean((predicted - mixture_vector)^2))
    cor_values[[index_value]] <- cor(predicted, mixture_vector)
  }

  best_index <- which.min(rmse_values)
  best_model <- fit_list[[best_index]]

  raw_weights <- t(best_model$coefs) %*% best_model$SV
  raw_weights[raw_weights < 0] <- 0
  normalized_weights <- raw_weights / sum(raw_weights)

  list(
    w = normalized_weights,
    mix_rmse = rmse_values[[best_index]],
    mix_r = cor_values[[best_index]]
  )
}

run_cibersort_permutations <- function(perm, signature_matrix, mixture_matrix) {
  iter <- 1
  gene_values <- as.list(data.matrix(mixture_matrix))
  dist_values <- numeric()

  while (iter <= perm) {
    random_mixture <- as.numeric(gene_values[sample(length(gene_values), nrow(signature_matrix))])
    random_mixture <- (random_mixture - mean(random_mixture)) / stats::sd(random_mixture)
    result <- core_alg_cibersort(signature_matrix, random_mixture)
    dist_values <- c(dist_values, result$mix_r)
    iter <- iter + 1
  }

  sort(dist_values)
}

run_cibersort_matrix <- function(signature_matrix, mixture_matrix, perm = 0, qn = TRUE, output_file = NULL) {
  signature_matrix <- data.matrix(signature_matrix)
  mixture_matrix <- data.matrix(mixture_matrix)

  signature_matrix <- signature_matrix[order(rownames(signature_matrix)), , drop = FALSE]
  mixture_matrix <- mixture_matrix[order(rownames(mixture_matrix)), , drop = FALSE]

  if (max(mixture_matrix, na.rm = TRUE) < 50) {
    mixture_matrix <- 2^mixture_matrix
  }

  if (isTRUE(qn)) {
    sample_names <- colnames(mixture_matrix)
    gene_names <- rownames(mixture_matrix)
    mixture_matrix <- preprocessCore::normalize.quantiles(mixture_matrix)
    colnames(mixture_matrix) <- sample_names
    rownames(mixture_matrix) <- gene_names
  }

  keep_mixture <- rownames(mixture_matrix) %in% rownames(signature_matrix)
  keep_signature <- rownames(signature_matrix) %in% rownames(mixture_matrix)
  mixture_matrix <- mixture_matrix[keep_mixture, , drop = FALSE]
  signature_matrix <- signature_matrix[keep_signature, , drop = FALSE]

  signature_matrix <- (signature_matrix - mean(signature_matrix)) / stats::sd(as.vector(signature_matrix))

  null_dist <- NULL
  if (perm > 0) {
    null_dist <- run_cibersort_permutations(perm, signature_matrix, mixture_matrix)
  }

  header <- c("Mixture", colnames(signature_matrix), "P-value", "Correlation", "RMSE")
  output <- NULL

  for (iter in seq_len(ncol(mixture_matrix))) {
    y <- mixture_matrix[, iter]
    y <- (y - mean(y)) / stats::sd(y)
    result <- core_alg_cibersort(signature_matrix, y)

    p_value <- if (!is.null(null_dist)) {
      1 - (which.min(abs(null_dist - result$mix_r)) / length(null_dist))
    } else {
      NA_real_
    }

    row_value <- c(colnames(mixture_matrix)[[iter]], result$w, p_value, result$mix_r, result$mix_rmse)
    output <- if (is.null(output)) row_value else rbind(output, row_value)
  }

  if (!is.null(output_file)) {
    write.table(
      rbind(header, output),
      file = output_file,
      sep = "\t",
      row.names = FALSE,
      col.names = FALSE,
      quote = FALSE
    )
  }

  result_matrix <- rbind(header, output)
  result_matrix <- result_matrix[, -1, drop = FALSE]
  result_matrix <- result_matrix[-1, , drop = FALSE]
  result_matrix <- matrix(as.numeric(unlist(result_matrix)), nrow = nrow(result_matrix))
  rownames(result_matrix) <- colnames(mixture_matrix)
  colnames(result_matrix) <- c(colnames(signature_matrix), "P-value", "Correlation", "RMSE")
  result_matrix
}

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

read_gene_matrix <- function(file_path) {
  df <- read_table_by_extension(file_path, header = TRUE)
  if (ncol(df) < 2) {
    stop("Matrix must contain at least one gene column and one sample column: ", file_path)
  }
  df <- df[!duplicated(df[[1]]) & !is.na(df[[1]]) & df[[1]] != "", , drop = FALSE]
  rownames(df) <- as.character(df[[1]])
  df[[1]] <- NULL
  df <- df[!duplicated(rownames(df)) & !is.na(rownames(df)) & rownames(df) != "", , drop = FALSE]
  as.data.frame(df, check.names = FALSE)
}

read_marker_list <- function(file_path) {
  df <- read_table_by_extension(file_path, header = TRUE)
  unique(as.character(df[[1]]))
}

args <- parse_cli_args()
sig_matrix_file <- cli_string(args, "sig-matrix")
mixture_file <- cli_string(args, "mixture-file")
mark_matrix_file <- cli_string(args, "mark-matrix")
out_dir <- ensure_dir(cli_string(args, "out-dir", "07-CIBERSORT"))
perm <- cli_numeric(args, "perm", 100)
qn <- cli_bool(args, "qn", FALSE)
min_nonzero_fraction <- cli_numeric(args, "min-nonzero-fraction", 0.5)

if (is.null(sig_matrix_file) || is.null(mixture_file)) {
  stop("Please provide --sig-matrix and --mixture-file.")
}

signature_df <- read_gene_matrix(sig_matrix_file)
if (!is.null(mark_matrix_file)) {
  marker_genes <- read_marker_list(mark_matrix_file)
  keep_genes <- intersect(rownames(signature_df), marker_genes)
  signature_df <- signature_df[keep_genes, , drop = FALSE]
}

mixture_df <- read_gene_matrix(mixture_file)

raw_output_file <- file.path(out_dir, "CIBERSORT_results.txt")
result_matrix <- run_cibersort_matrix(
  signature_matrix = signature_df,
  mixture_matrix = mixture_df,
  perm = perm,
  qn = qn,
  output_file = raw_output_file
)

save(result_matrix, file = file.path(out_dir, "CIBERSORT_output_obj.rdata"))

result_df <- as.data.frame(result_matrix, check.names = FALSE)
result_df <- tibble::rownames_to_column(result_df, "Mixture")

write.table(
  result_df,
  file.path(out_dir, "CIBERSORT_result_full.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

fraction_df <- result_df %>%
  select(-`P-value`, -Correlation, -RMSE)

rownames(fraction_df) <- fraction_df$Mixture
fraction_df$Mixture <- NULL

keep_cols <- apply(
  fraction_df,
  2,
  function(x) mean(as.numeric(x) == 0, na.rm = TRUE) < min_nonzero_fraction
)

filtered_df <- fraction_df[, keep_cols, drop = FALSE]
filtered_df <- cbind(Mixture = rownames(filtered_df), filtered_df)

write.table(
  filtered_df,
  file.path(out_dir, "CIBERSORT_result_matrix.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("CIBERSORT finished: ", out_dir)
