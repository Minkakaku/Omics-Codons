`%||%` <- function(lhs, rhs) {
  if (is.null(lhs) || length(lhs) == 0) {
    rhs
  } else {
    lhs
  }
}

parse_cli_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  parsed <- list()
  if (length(args) == 0) {
    return(parsed)
  }

  index <- 1
  while (index <= length(args)) {
    key <- args[[index]]
    if (!startsWith(key, "--")) {
      stop("Invalid argument format: ", key, ". Use --key value.")
    }

    key <- sub("^--", "", key)
    is_last <- index == length(args)
    next_is_flag <- !is_last && startsWith(args[[index + 1]], "--")

    if (is_last || next_is_flag) {
      parsed[[key]] <- TRUE
      index <- index + 1
    } else {
      parsed[[key]] <- args[[index + 1]]
      index <- index + 2
    }
  }

  parsed
}

cli_string <- function(args, key, default = NULL) {
  value <- args[[key]] %||% default
  if (is.null(value)) {
    return(NULL)
  }
  as.character(value)
}

cli_numeric <- function(args, key, default = NULL) {
  value <- cli_string(args, key, default)
  if (is.null(value)) {
    return(NULL)
  }
  as.numeric(value)
}

cli_bool <- function(args, key, default = FALSE) {
  value <- args[[key]]
  if (is.null(value)) {
    return(default)
  }
  if (is.logical(value)) {
    return(isTRUE(value))
  }
  tolower(as.character(value)) %in% c("1", "true", "t", "yes", "y")
}

cli_csv <- function(args, key, default = NULL) {
  value <- cli_string(args, key, default)
  if (is.null(value) || value == "") {
    return(character(0))
  }
  trimws(unlist(strsplit(value, ",", fixed = TRUE)))
}

ensure_dir <- function(path_value) {
  dir.create(path_value, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path_value, winslash = "/", mustWork = FALSE)
}

save_plot <- function(p, filename, width = 8, height = 6, dpi = 300) {
  ggplot2::ggsave(paste0(filename, ".png"), p, width = width, height = height, dpi = dpi)
  ggplot2::ggsave(paste0(filename, ".pdf"), p, width = width, height = height)
}

read_table_by_extension <- function(file_path, header = TRUE) {
  if (!file.exists(file_path)) {
    stop("File not found: ", file_path)
  }

  ext <- tolower(tools::file_ext(file_path))
  if (ext %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Please install readxl to read Excel files: ", file_path)
    }
    return(as.data.frame(readxl::read_excel(file_path)))
  }

  data.table::fread(
    file_path,
    header = header,
    data.table = FALSE,
    check.names = FALSE,
    fill = TRUE
  )
}

read_manifest_table <- function(file_path, required_columns) {
  manifest <- read_table_by_extension(file_path, header = TRUE)
  missing_cols <- setdiff(required_columns, colnames(manifest))
  if (length(missing_cols) > 0) {
    stop("Manifest is missing columns: ", paste(missing_cols, collapse = ", "))
  }
  manifest
}
