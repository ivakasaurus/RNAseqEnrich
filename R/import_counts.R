#' Import RNA-seq count data and sample information
#'
#' @description
#' Reads a tab-separated count table (genes in rows, samples in columns) and a sample table, checks that the samples match, and combines them into an 
#' edgeR \code{DGEList}.
#'
#' @param counts_file Path to the count table. The first column must contain gene identifiers and the header must contain the sample names.
#' @param samples_file Path to the tab-separated sample table.
#' @param sample_col Name of the column in the sample table with sample names. \code{"sample"} by default.
#' @param group_col Name of the column in the sample table defining the groups to compare. \code{"disease"} by default.
#' @param ref_level Name of the reference group, which the other group is compared against. \code{"normal"} by default.
#'
#' @returns A \code{DGEList} with the counts and the sample table in \code{$samples}. The groups are a factor in \code{$samples$group},
#' with \code{ref_level} as the first level.
#' @export
#'
#' @examples
#' counts_file <- system.file("extdata", "E-MTAB-2523.counts.txt",
#'                            package = "RNAseqEnrich")
#' samples_file <- system.file("extdata", "E-MTAB-2523_sample_table.txt",
#'                             package = "RNAseqEnrich")
#' dge <- import_counts(counts_file, samples_file)
#' dge
import_counts <- function(counts_file, samples_file,
                          sample_col = "sample", group_col = "disease",
                          ref_level = "normal") {
  check_file_exists(counts_file)
  check_file_exists(samples_file)
  
  counts <- utils::read.table(counts_file, header = TRUE, sep = "\t",
                              row.names = 1, check.names = FALSE,
                              quote = "", comment.char = "")
  samples <- utils::read.table(samples_file, header = TRUE, sep = "\t",
                               quote = "", comment.char = "",
                               stringsAsFactors = FALSE)
  
  check_columns(samples, c(sample_col, group_col), "sample table")
  

  missing_samples <- setdiff(colnames(counts), samples[[sample_col]])
  if (length(missing_samples) > 0) {
    stop("Samples missing from the sample table ",
         paste(missing_samples, collapse = ", "), call. = FALSE)
  }
  samples <- samples[match(colnames(counts), samples[[sample_col]]), ]
  rownames(samples) <- samples[[sample_col]]
  

  groups <- samples[[group_col]]
  if (!ref_level %in% groups) {
    stop("Reference level '", ref_level, "' not found '",
         group_col, "'.", call. = FALSE)
  }
  group <- stats::relevel(factor(groups), ref = ref_level)
  
  edgeR::DGEList(counts = as.matrix(counts), group = group,
                 samples = samples[, setdiff(colnames(samples), "group"),
                                   drop = FALSE])
}