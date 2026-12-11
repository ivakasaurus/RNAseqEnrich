# RNAseqEnrich

R package for differential expression and enrichment analysis of RNA-seq count data.

## Features

Import count data and sample information: `import_counts()`
Filter low-expressed genes and normalize: `filter_genes()`
Find differentially expressed genes with edgeR: `find_degs()`
Export the DEGs to Excel: `export_degs()`
GO and KEGG over-representation analysis with clusterProfiler: `run_enrichment()`
Plot the enrichment results (dotplot, cnetplot, treeplot): `plot_enrichment()`

## Installation

```r
install.packages(c("BiocManager", "remotes"))
BiocManager::install(c("edgeR", "clusterProfiler", "enrichplot", "org.Hs.eg.db"))
remotes::install_github("ivakasaurus/RNAseqEnrich", build_vignettes = TRUE)
```

## Usage

```r
library(RNAseqEnrich)
counts_file  <- system.file("extdata", "E-MTAB-2523.counts.txt", package = "RNAseqEnrich")
samples_file <- system.file("extdata", "E-MTAB-2523_sample_table.txt", package = "RNAseqEnrich")

dge <- filter_genes(import_counts(counts_file, samples_file))
res <- find_degs(dge, fdr = 0.05, lfc = 1)
export_degs(res$degs, "DEGs.xlsx")
enr <- run_enrichment(res$degs$gene, universe = res$all_genes$gene)
plot_enrichment(enr$go, type = "dotplot")
```

## Author

Ivan Karpenko a24ivaka@student.his.se