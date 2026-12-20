# Self-contained package tests: no workflow files, ontology downloads, model
# fitting, or analysis outputs are required.

enrichment_fixture <- function() {
  counts <- matrix(
    c(1L, 0L, 0L, 0L, 2L, 0L, 0L, 0L,
      0L, 1L, 0L, 0L, 0L, 0L, 2L, 0L),
    nrow=4L,
    dimnames=list(c("shared", "rep4_only", "other", "zero"),
                  paste0("sample", 1:4))
  )
  dds <- DESeq2::DESeqDataSetFromMatrix(
    counts, data.frame(row.names=colnames(counts)), design=~1
  )
  list(
    dds_list=list(main=dds, no_rep4=dds[, 1:2], LRT=dds[, 3:4]),
    res_list=list(main=list(dds="no_rep4"), lrt=list(dds="LRT"),
                  shared_model=list(dds="no_rep4"))
  )
}

test_that("backgrounds follow each contrast's recorded source dds", {
  fixture <- enrichment_fixture()
  universe <- make_enrichment_backgrounds(fixture$res_list, fixture$dds_list)
  expect_identical(names(universe), names(fixture$res_list))
  # A contrast called main must not select the dds called main. The lrt/LRT
  # capitalization mismatch must not select a database-wide background either.
  expect_identical(universe$main, "shared")
  expect_identical(universe$lrt, c("rep4_only", "other"))
  expect_identical(universe$shared_model, universe$main)
})

test_that("background construction rejects invalid source dds references", {
  fixture <- enrichment_fixture()
  for (source in list("does_not_exist", NULL, NA_character_, character(),
                      c("main", "LRT"), 1L)) {
    fixture$res_list$main$dds <- source
    expect_error(
      make_enrichment_backgrounds(fixture$res_list, fixture$dds_list),
      "Invalid source dds for contrast: main", fixed=TRUE
    )
  }
})

test_that("nonzero_genes preserves gene IDs for a single detected gene", {
  fixture <- enrichment_fixture()
  expect_identical(nonzero_genes(fixture$dds_list$no_rep4), "shared")
  expect_identical(nonzero_genes(fixture$dds_list$main["zero", ]), character())
})

# Rebind only enrich_test in a private function environment. Keep the real
# run_enricher dispatch and reconstruction, including BiocParallel with one
# worker, while recording the universe instead of running clusterProfiler.
enricher_probe <- function() {
  run <- run_enricher
  env <- new.env(parent=environment(run))
  env$enrich_test <- function(res, direction, TERM2GENE, TERM2NAME,
                             config, universe, kind) {
    list(universe=universe, kind=kind)
  }
  environment(run) <- env
  run
}

enrichment_test_config <- function() {
  list(functional_enrichment=list(pvalueCutoff=1, qvalueCutoff=1,
    methods=list(OR=list(directions=c("up", "down", "changed"))), ontologies=list(BP="BP")
  ))
}

test_that("run_enricher retrieves supplied backgrounds by contrast name", {
  run <- enricher_probe()
  results <- list(main=list(dds="no_rep4"), lrt=list(dds="LRT"))
  # Deliberately reverse order to catch positional rather than named lookup.
  universe <- list(lrt=c("gene2", "gene3"), main="gene1")
  output <- run(results, list(), enrichment_test_config(), universe_list=universe)$OR
  for (name in names(results)) {
    for (direction in c("up", "down", "changed")) {
      expect_identical(output[[name]][[direction]]$BP$universe, universe[[name]])
    }
  }
})

test_that("run_enricher rejects incomplete or ambiguous supplied backgrounds", {
  run <- enricher_probe()
  results <- list(main=list(), lrt=list())
  invalid <- list(
    list(main="gene1"),
    list(main="gene1", wrong="gene2"),
    list("gene1", "gene2"),
    c(main="gene1", lrt="gene2"),
    list(main="gene1", lrt=NULL),
    structure(list("gene1", "gene2", "gene3"),
              names=c("main", "lrt", "main"))
  )
  for (universe in invalid) {
    expect_error(
      run(results, list(), enrichment_test_config(), universe_list=universe),
      "universe_list"
    )
  }
})

test_that("task reconstruction preserves NULL results and empty ontology lists", {
  run <- enricher_probe()
  environment(run)$enrich_test <- function(...) NULL
  config <- enrichment_test_config()
  output <- run(list(main=list()), list(), config)
  expect_named(output$OR$main$up, "BP")
  expect_null(output$OR$main$up$BP)
  config$functional_enrichment$ontologies <- list()
  output <- run(list(main=list()), list(), config)
  expect_identical(output$OR$main, list(up=list(), down=list(), changed=list()))
})

test_that("task keys respect the configured separator", {
  run <- enricher_probe()
  results <- list("first*contrast"=list())
  expect_error(run(results, list(), enrichment_test_config()), "must not contain")
  output <- run(results, list(), enrichment_test_config(), sep="|")
  expect_named(output$OR, "first*contrast")
  expect_identical(output$OR[["first*contrast"]]$up$BP$kind, "OR")
})

test_that("run_enricher supports explicit and default database-wide backgrounds", {
  run <- enricher_probe()
  results <- list(main=list())
  explicit <- run(results, list(), enrichment_test_config(), universe_list=NULL)$OR
  default <- run(results, list(), enrichment_test_config())$OR
  expect_identical(default, explicit)
  for (direction in c("up", "down", "changed")) {
    expect_null(default$main[[direction]]$BP$universe)
  }
})
