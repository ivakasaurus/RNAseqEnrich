check_file_exists <- function(path) {
  if (!is.character(path) || length(path) != 1 || !file.exists(path)) {
    stop("File not found ", path, call. = FALSE)
  }
  invisible(TRUE)
}

check_columns <- function(df, columns, table_name) {
  missing <- setdiff(columns, colnames(df))
  if (length(missing) > 0) {
    stop("Columns missing from ", table_name, ": ",
         paste(missing, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

check_dgelist <- function(dge) {
  if (!inherits(dge, "DGEList")) {
    stop("Input must be a DGE list.", call. = FALSE)
  }
  invisible(TRUE)
}

check_cutoff <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1 || value < 0) {
    stop("'", name, "' must be a single number greater than 0.", call. = FALSE)
  }
  invisible(TRUE)
}