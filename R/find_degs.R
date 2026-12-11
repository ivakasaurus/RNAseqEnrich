#' Identify differentially expressed genes
#'
#' @description
#' Tests for differential expression between the two groups in \code{dge$samples$group} (non-reference group vs reference group). Genes are then filtered by false
#' discovery rate (FDR) and absolute log2 fold change.
#'
#' @param dge A filtered and normalized \code{DGEList}, as returned by \code{\link{filter_genes}}.
#' @param fdr FDR cutoff. Default 0.05.
#' @param lfc Absolute log2 fold change cutoff. Default 1 (a 2-fold change).
#' @param block Optional name of a column in \code{dge$samples} to include as a blocking factor, e.g. \code{"sex"}. Default \code{NULL} (no blocking).
#'
#' @returns A list with two data frames: \code{all_genes} (results for all tested genes) and \code{degs} (only the significant genes, sorted by FDR).
#' Both contain the columns \code{gene}, \code{logFC}, \code{logCPM}, \code{F}, \code{PValue} and \code{FDR}. A positive logFC means higher expression in the non-reference group.
#' @export
#'
#' @examples
#' counts_file <- system.file("extdata", "E-MTAB-2523.counts.txt",
#'                            package = "RNAseqEnrich")
#' samples_file <- system.file("extdata", "E-MTAB-2523_sample_table.txt",
#'                             package = "RNAseqEnrich")
#' dge <- filter_genes(import_counts(counts_file, samples_file))
#' res <- find_degs(dge, fdr = 0.05, lfc = 1)
#' head(res$degs)
find_degs <- function(dge, fdr = 0.05, lfc = 1, block = NULL) {
  check_dgelist(dge)
  check_cutoff(fdr, "fdr")
  check_cutoff(lfc, "lfc")
  
  design <- build_design(dge$samples, block)
  
  dge <- edgeR::estimateDisp(dge, design)
  fit <- edgeR::glmQLFit(dge, design)
  test <- edgeR::glmQLFTest(fit, coef = ncol(design))
  
  all_genes <- edgeR::topTags(test, n = Inf)$table
  all_genes <- data.frame(gene = rownames(all_genes), all_genes,
                          row.names = NULL)
  
  is_deg <- all_genes$FDR < fdr & abs(all_genes$logFC) > lfc
  message(sum(is_deg), " DEGs found (", sum(is_deg & all_genes$logFC > 0),
          " up, ", sum(is_deg & all_genes$logFC < 0), " down).")
  
  list(all_genes = all_genes, degs = all_genes[is_deg, ])
}

build_design <- function(samples, block) {
  if (is.null(block)) {
    return(stats::model.matrix(~ group, data = samples))
  }
  check_columns(samples, block, "dge$samples")
  samples$block <- factor(samples[[block]])
  stats::model.matrix(~ block + group, data = samples)
}