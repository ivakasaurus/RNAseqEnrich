library(RNAseqEnrich)

out_dir <- "case_study_output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

counts_file  <- system.file("extdata", "E-MTAB-2523.counts.txt", package = "RNAseqEnrich")
samples_file <- system.file("extdata", "E-MTAB-2523_sample_table.txt", package = "RNAseqEnrich")

dge <- import_counts(counts_file, samples_file, ref_level = "normal")
dge <- filter_genes(dge, min_count = 10)
res <- find_degs(dge, fdr = 0.05, lfc = 1)

export_degs(res$degs, file.path(out_dir, "E-MTAB-2523_DEGs.xlsx"))

enr <- run_enrichment(res$degs$gene, universe = res$all_genes$gene,
                      ontology = "BP", fdr = 0.05, kegg = TRUE)

fc <- setNames(res$degs$logFC, res$degs$gene)
plot_enrichment(enr$go, "dotplot", file = file.path(out_dir, "go_dotplot.png"))
plot_enrichment(enr$go, "treeplot", file = file.path(out_dir, "go_treeplot.png"))
plot_enrichment(enr$go, "cnetplot", n_terms = 3, fold_change = fc,
                file = file.path(out_dir, "go_cnetplot.png"))
plot_enrichment(enr$kegg, "dotplot", file = file.path(out_dir, "kegg_dotplot.png"))
plot_enrichment(enr$kegg, "treeplot", file = file.path(out_dir, "kegg_treeplot.png"))
plot_enrichment(enr$kegg, "cnetplot", n_terms = 3, fold_change = fc,
                file = file.path(out_dir, "kegg_cnetplot.png"))