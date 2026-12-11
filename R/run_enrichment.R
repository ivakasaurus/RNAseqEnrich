#' Over-representation analysis of GO terms and KEGG pathways
#'
#' @description
#' Tests if GO terms and KEGG pathways are over-represented among a set of genes, using \code{enrichGO} and
#' \code{enrichKEGG} from clusterProfiler. Gene symbols are converted to Entrez ID before the KEGG analysis, as KEGG uses Entrez ID.
#'
#' @param genes Character vector of gene symbols to test, e.g. the DEGs.
#' @param universe Character vector of gene symbols used as background. Default \code{NULL} uses all annotated genes.
#' @param ontology GO ontology: \code{"BP"} (biological process), \code{"MF"} (molecular function) or \code{"CC"} (cellular component). \code{"BP"} by default.
#' @param fdr Adjusted p-value cutoff for enriched terms. Default 0.05.
#' @param kegg Whether to also run the KEGG analysis. This requires an internet connection. \code{TRUE} by default.
#'
#' @returns A list with the elements \code{go} and \code{kegg}, each an \code{enrichResult} object (\code{kegg} is \code{NULL} if \code{kegg = FALSE}).
#' @export
#'
#' @examples
#' \dontrun{
#' res <- find_degs(dge)
#' enr <- run_enrichment(res$degs$gene, universe = res$all_genes$gene)
#' head(as.data.frame(enr$go))
#' }
run_enrichment <- function(genes, universe = NULL, ontology = "BP",
                           fdr = 0.05, kegg = TRUE) {
  if (!is.character(genes) || length(genes) == 0) {
    stop("'genes' must be a non-empty character vector of gene symbols.",
         call. = FALSE)
  }
  ontology <- match.arg(ontology, c("BP", "MF", "CC"))
  check_cutoff(fdr, "fdr")
  
  go <- clusterProfiler::enrichGO(gene = genes, universe = universe,
                                  OrgDb = org.Hs.eg.db::org.Hs.eg.db,
                                  keyType = "SYMBOL", ont = ontology,
                                  pAdjustMethod = "BH", pvalueCutoff = fdr,
                                  qvalueCutoff = 1)
  message("GO ", ontology, ": ", nrow(as.data.frame(go)), " enriched terms.")
  
  kegg_result <- NULL
  if (kegg) {
    entrez <- symbols_to_entrez(genes)
    entrez_universe <- if (is.null(universe)) NULL else symbols_to_entrez(universe)
    kegg_result <- clusterProfiler::enrichKEGG(gene = entrez,
                                               universe = entrez_universe,
                                               organism = "hsa",
                                               pAdjustMethod = "BH",
                                               pvalueCutoff = fdr,
                                               qvalueCutoff = 1)
    kegg_result <- clusterProfiler::setReadable(
      kegg_result, OrgDb = org.Hs.eg.db::org.Hs.eg.db, keyType = "ENTREZID")
    message("KEGG: ", nrow(as.data.frame(kegg_result)),
            " enriched pathways.")
  }
  
  list(go = go, kegg = kegg_result)
}

symbols_to_entrez <- function(symbols) {
  ids <- suppressWarnings(
    clusterProfiler::bitr(symbols, fromType = "SYMBOL", toType = "ENTREZID",
                          OrgDb = org.Hs.eg.db::org.Hs.eg.db))
  message(length(unique(ids$SYMBOL)), " of ", length(unique(symbols)),
          " gene symbols mapped to Entrez IDs.")
  unique(ids$ENTREZID)
}