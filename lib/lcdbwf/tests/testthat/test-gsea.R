# Mock up some minimal results we can use for testing
gsea_fixture <- function() {
  ids <- sprintf("gene%03d", 1:240)
  res <- data.frame(
    stat=seq(6, -6, length.out=240),
    # Create this differently from stat to detect accidental fold-change ranking
    log2FoldChange=seq(-3, 3, length.out=240),
    # Nothing is significant, so this will help test that there's no
    # significance filter when running GSEA
    padj=1, symbol=paste0("symbol", seq_along(ids)), row.names=ids
  )

  # Fake annotation database
  term2gene <- data.frame(
    term=rep(c("positive", "negative", "middle"), each=30),
    gene=c(ids[c(1:8, round(seq(30, 230, length.out=22)))],
           ids[241 - c(1:8, round(seq(30, 230, length.out=22)))],
           ids[106:135])
  )
  list(
    res_list=list(contrast=list(res=res, dds="main")),
    ontology_list=list(
      term2gene=list(toy=term2gene),
      term2name=list(toy=data.frame(
        term=c("positive", "negative", "middle"),
        name=c("Positive pathway", "Negative pathway", "Middle pathway")
      ))
    ),
    config=list(
      main=list(alpha=0.05, lfc_thresh=100),
      annotation=list(label_column="symbol"),
      toggle=list(functional_enrichment=TRUE),
      functional_enrichment=list(
        kind=list("GSEA"), directions=list("changed"),
        ontologies=list(toy="Synthetic pathways"),
        pvalueCutoff=1, qvalueCutoff=1,
        limit_background_genes="no_filter"
      )
    )
  )
}

check_gsea_result <- function(result, fixture) {
  expect_s4_class(result, "gseaResult")
  tab <- result@result
  expect_true(all(c("positive", "negative") %in% tab$ID))
  expect_gt(tab$NES[match("positive", tab$ID)], 0)
  expect_lt(tab$NES[match("negative", tab$ID)], 0)
  expect_true(all(is.finite(tab$pvalue)))
  expect_identical(result@keytype, "symbol")
  expect_true(result@readable)
  expect_identical(unname(result@gene2Symbol),
                   fixture$res_list$contrast$res$symbol)
  expect_true(all(grepl("^symbol", tab$core_enrichment)))
  expect_false(any(grepl("gene[0-9]", tab$core_enrichment)))
  expect_identical(tab$Description[match("positive", tab$ID)], "Positive pathway")
}

test_that("GSEA ranks all finite Wald statistics and converts leading-edge IDs", {
  fixture <- gsea_fixture()
  res <- fixture$res_list$contrast
  res$res$stat[c(80, 90, 150)] <- c(NA, Inf, -Inf)

  # Shuffle entire rows, keeping IDs, values and labels aligned. (local_seed
  # resets after this test)
  withr::local_seed(42)
  res$res <- res$res[sample.int(nrow(res$res)), ]
  result <- enrich_test(
    res, fixture$ontology_list$term2gene$toy,
    fixture$ontology_list$term2name$toy, fixture$config,
    direction="changed", kind="GSEA",
    universe="should_not_be_used",
    verbose=FALSE, nPermSimple=1000
  )
  expected <- res$res$stat
  names(expected) <- rownames(res$res)

  expected <- sort(expected[is.finite(expected)], decreasing=TRUE)
  expect_identical(result@geneList, expected)
  expect_identical(result@params$ranking_column, "stat")
  # Use the scrambled input when checking the label lookup as well.
  fixture$res_list$contrast <- res
  check_gsea_result(result, fixture)
})

test_that("configuring GSEA takes the correct path", {
  fixture <- gsea_fixture()
  # Make the preserved scores disagree, so preferring them would fail the test.
  fixture$res_list$contrast$res$wald_stat <- -fixture$res_list$contrast$res$stat
  withr::local_seed(42)
  result <- run_enricher(fixture$res_list, fixture$ontology_list,
                         fixture$config, cores=1)
  expect_named(result, "contrast")
  expect_named(result$contrast, "changed")
  expect_named(result$contrast$changed, "toy")
  expect_identical(result$contrast$changed$toy@params$ranking_column, "stat")
  check_gsea_result(result$contrast$changed$toy, fixture)
  expect_identical(result$contrast$changed$toy@geneList,
                   gsea_ranked_genes(fixture$res_list$contrast, fixture$config))
})

test_that("method configuration is validated before parallel execution", {
  fixture <- gsea_fixture()
  for (kind in list(character(), c("OR", "GSEA"), "typo", NA_character_)) {
    fixture$config$functional_enrichment$kind <- kind
    expect_error(run_enricher(fixture$res_list, fixture$ontology_list,
                              fixture$config), "kind must select exactly one")
  }
  fixture$config$functional_enrichment$kind <- "GSEA"
  fixture$config$functional_enrichment$directions <- c("up", "down", "changed")
  expect_error(run_enricher(fixture$res_list, fixture$ontology_list,
                            fixture$config), "GSEA requires.*changed")
})

test_that("OR remains the default and supports the existing YAML list syntax", {
  fixture <- gsea_fixture()

  # mock enrich_test (which is run by run_enricher()) to be super fast, just
  # sending the selected kind back while keeping the rest of the helper
  # functions intact in the environment
  run <- run_enricher
  probe_env <- new.env(parent=environment(run))
  probe_env$enrich_test <- function(..., kind) list(kind=kind)
  environment(run) <- probe_env
  for (kind in list(NULL, "OR", list("OR"))) {
    fixture$config$functional_enrichment$kind <- kind
    result <- run(fixture$res_list, fixture$ontology_list, fixture$config)
    expect_identical(result$contrast$changed$toy$kind, "OR")
  }
})

test_that("GSEA runs with YAML configuration", {
  fixture <- gsea_fixture()
  config <- yaml::yaml.load("
main:
  alpha: 0.05
  lfc_thresh: 100
annotation:
  label_column: symbol
functional_enrichment:
  kind: [GSEA]
  directions: [changed]
  ranking_column: log2FoldChange
  ontologies:
    toy: Synthetic pathways
  pvalueCutoff: 1
  qvalueCutoff: 1
  limit_background_genes: no_filter
")
  withr::local_seed(42)
  result <- run_enricher(
    res_list=fixture$res_list,
    ontology_list=fixture$ontology_list,
    config=config,
    universe_list=NULL,
    cores=1
  )
  ranking <- result$contrast$changed$toy@geneList
  expected <- fixture$res_list$contrast$res$log2FoldChange
  names(expected) <- rownames(fixture$res_list$contrast$res)
  expect_identical(ranking, sort(expected, decreasing=TRUE))
  expect_s4_class(result$contrast$changed$toy, "gseaResult")
  expect_identical(result$contrast$changed$toy@params$ranking_column, "log2FoldChange")
})

test_that("GSEA records fallback and explicitly selected preserved Wald rankings", {
  fixture <- gsea_fixture()
  fixture$res_list$contrast$res$wald_stat <- fixture$res_list$contrast$res$stat
  for (explicit in c(FALSE, TRUE)) {
    if (explicit) {
      fixture$res_list$contrast$res$stat <- -fixture$res_list$contrast$res$wald_stat
      fixture$config$functional_enrichment$ranking_column <- "wald_stat"
    } else {
      fixture$res_list$contrast$res$stat <- NULL
    }
    withr::with_seed(42, {
      result <- run_enricher(fixture$res_list, fixture$ontology_list,
                             fixture$config, cores=1)$contrast$changed$toy
    })
    expect_identical(result@params$ranking_column, "wald_stat")
    expected <- fixture$res_list$contrast$res$wald_stat
    names(expected) <- rownames(fixture$res_list$contrast$res)
    expect_identical(result@geneList, sort(expected, decreasing=TRUE))
    check_gsea_result(result, fixture)
  }
})
