#' Plot enrichment analysis results
#'
#' @description
#' Visualizes an enrichment result as a dot plot, gene-concept network or tree plot, using the enrichplot package.
#'
#' @param enrich_result An \code{enrichResult} object, e.g. the \code{go} or \code{kegg} element returned by \code{\link{run_enrichment}}.
#' @param type Plot type: \code{"dotplot"}, \code{"cnetplot"} or \code{"treeplot"}. Default \code{"dotplot"}.
#' @param n_terms Number of top terms to show. Default 15 (5 for cnetplot, which becomes unreadable with many terms).
#' @param fold_change Optional named numeric vector of log2 fold changes (names = gene symbols), used to color genes in the cnetplot.
#' @param file Optional file path (e.g. \code{"dotplot.png"}) to save the plot. \code{NULL} by default.
#'
#' @returns A ggplot object.
#' @export
#'
#' @examples
#' \dontrun{
#' enr <- run_enrichment(res$degs$gene, universe = res$all_genes$gene)
#' plot_enrichment(enr$go, type = "dotplot")
#' plot_enrichment(enr$go, type = "treeplot", file = "treeplot.png")
#' }
plot_enrichment <- function(enrich_result, type = "dotplot",
                            n_terms = NULL, fold_change = NULL,
                            file = NULL) {
  if (!inherits(enrich_result, "enrichResult")) {
    stop("'enrich_result' must be an enrichResult object.", call. = FALSE)
  }
  if (nrow(as.data.frame(enrich_result)) == 0) {
    stop("The enrichment result contains no significant data for plot.",
         call. = FALSE)
  }
  type <- match.arg(type, c("dotplot", "cnetplot", "treeplot"))
  
  p <- switch(type,
              dotplot = enrichplot::dotplot(enrich_result,
                                            showCategory = n_terms %||% 15),
              cnetplot = plot_cnet(enrich_result, n_terms %||% 5, fold_change),
              treeplot = enrichplot::treeplot(enrichplot::pairwise_termsim(enrich_result),
                                              showCategory = n_terms %||% 15,
                                              hexpand = 0.4)
  )
  
  if (!is.null(file)) {
    ggplot2::ggsave(file, plot = p, width = 12, height = 8, bg = "white")
    message("Plot saved to ", file)
  }
  p
}

plot_cnet <- function(enrich_result, n_terms, fold_change) {
  tryCatch(
    enrichplot::cnetplot(enrich_result, showCategory = n_terms,
                         foldChange = fold_change),
    error = function(e) {
      enrichplot::cnetplot(enrich_result, showCategory = n_terms,
                           color.params = list(foldChange = fold_change))
    }
  )
}

`%||%` <- function(x, default) if (is.null(x)) default else x