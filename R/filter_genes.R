#' Filter low-expressed genes and normalize library sizes
#'
#' @description
#' Removes genes with too few counts to be tested reliably, using \code{edgeR::filterByExpr}, and calculates TMM normalization factors.
#'
#' @param dge A \code{DGEList}, as returned by \code{\link{import_counts}}.
#' @param min_count Minimum count required in a worthwhile number of samples. Passed to \code{filterByExpr}. Default 10.
#'
#' @returns The filtered and normalized \code{DGEList}.
#' @export
#'
#' @examples
#' counts_file <- system.file("extdata", "E-MTAB-2523.counts.txt",
#'                            package = "RNAseqEnrich")
#' samples_file <- system.file("extdata", "E-MTAB-2523_sample_table.txt",
#'                             package = "RNAseqEnrich")
#' dge <- import_counts(counts_file, samples_file)
#' dge <- filter_genes(dge)
filter_genes <- function(dge, min_count = 10) {
  check_dgelist(dge)
  check_cutoff(min_count, "min_count")
  
  keep <- edgeR::filterByExpr(dge, group = dge$samples$group,
                              min.count = min_count)
  message("Keeping ", sum(keep), " of ", length(keep), " genes.")
  
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  edgeR::calcNormFactors(dge, method = "TMM")
}