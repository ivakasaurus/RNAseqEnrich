#' Export differentially expressed genes to Excel
#'
#' @description
#' Writes a table of differentially expressed genes to an Excel file.
#'
#' @param degs A data frame of genes, e.g. the \code{degs} element returned by \code{\link{find_degs}}.
#' @param file Path of the Excel file to create. Default \code{"DEGs.xlsx"}.
#' @param overwrite Whether to overwrite an existing file. Default \code{TRUE}.
#'
#' @returns The file path, invisibly.
#' @export
#'
#' @examples
#' degs <- data.frame(gene = c("GENE1", "GENE2"), logFC = c(2.1, -1.5),
#'                    FDR = c(0.001, 0.01))
#' export_degs(degs, file.path(tempdir(), "example_DEGs.xlsx"))
export_degs <- function(degs, file = "DEGs.xlsx", overwrite = TRUE) {
  if (!is.data.frame(degs)) {
    stop("'degs' must be a data frame.", call. = FALSE)
  }
  openxlsx::write.xlsx(degs, file = file, overwrite = overwrite)
  message("DEG table written to ", file)
  invisible(file)
}