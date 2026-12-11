counts_file <- system.file("extdata", "E-MTAB-2523.counts.txt",
                           package = "RNAseqEnrich")
samples_file <- system.file("extdata", "E-MTAB-2523_sample_table.txt",
                            package = "RNAseqEnrich")

test_that("import_counts returns a DGEList with normal as reference", {
  dge <- import_counts(counts_file, samples_file)
  expect_s4_class(dge, "DGEList")
  expect_equal(ncol(dge), 18)
  expect_equal(levels(dge$samples$group)[1], "normal")
})

test_that("import_counts stops on a missing file", {
  expect_error(import_counts("no_such_file.txt", samples_file),
               "File not found")
})

test_that("filter_genes removes low-expressed genes", {
  dge <- import_counts(counts_file, samples_file)
  filtered <- suppressMessages(filter_genes(dge))
  expect_lt(nrow(filtered), nrow(dge))
})