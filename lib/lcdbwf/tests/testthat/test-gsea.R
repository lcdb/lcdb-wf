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
      functional_enrichment=list(
        pvalueCutoff=1, qvalueCutoff=1,
        methods=list(GSEA=list(ranking_column=NULL)),
        ontologies=list(toy="Synthetic pathways"),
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

test_that("GSEA excludes zero-weight sets without dropping zero-ranked genes", {
  fixture <- gsea_fixture()
  fixture$res_list$contrast$res$stat[106:135] <- 0
  res <- fixture$res_list$contrast
  withr::local_seed(42)
  expect_warning(
    result <- enrich_test(res, fixture$ontology_list$term2gene$toy,
      fixture$ontology_list$term2name$toy, fixture$config,
      kind="GSEA", verbose=FALSE, nPermSimple=1000),
    "excluding 1 gene set.*middle"
  )
  expect_s4_class(result, "gseaResult")
  expect_false("middle" %in% names(result@geneSets))
  expect_true(all(c("positive", "negative") %in% result@result$ID))
  expect_identical(result@geneList, gsea_ranked_genes(res, fixture$config))
  expect_equal(sum(result@geneList == 0), 30)
})

test_that("GSEA returns NULL when every matched set has zero weight", {
  fixture <- gsea_fixture()
  fixture$res_list$contrast$res$stat[106:135] <- 0
  t2g <- subset(fixture$ontology_list$term2gene$toy, term == "middle")
  expect_warning(
    result <- enrich_test(fixture$res_list$contrast, t2g,
      fixture$ontology_list$term2name$toy, fixture$config, kind="GSEA"),
    "excluding 1 gene set.*middle"
  )
  expect_null(result)
})

test_that("zero-weight filtering preserves unmatched sets and unweighted GSEA", {
  genes <- c(a=1, b=0, c=-1)
  t2g <- data.frame(term=c("mixed", "mixed", "zero", "unmatched"),
                    gene=c("a", "b", "b", "absent"))
  expect_warning(filtered <- gsea_nonzero_sets(t2g, genes),
                 "excluding 1 gene set.*zero")
  expect_identical(filtered, t2g[c(1, 2, 4), ])
  expect_identical(gsea_nonzero_sets(t2g, genes, exponent=0), t2g)
})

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
    kind="GSEA",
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

test_that("GSEA resolves its ranking column only once per task", {
  fixture <- gsea_fixture()
  enrich <- enrich_test
  env <- new.env(parent=environment(enrich))
  calls <- 0L
  env$gsea_ranking_column <- function(res, config) {
    calls <<- calls + 1L
    gsea_ranking_column(res, config)
  }
  environment(enrich) <- env
  withr::local_seed(42)
  result <- enrich(fixture$res_list$contrast,
    fixture$ontology_list$term2gene$toy, fixture$ontology_list$term2name$toy,
    fixture$config, kind="GSEA", verbose=FALSE, nPermSimple=1000)
  expect_identical(calls, 1L)
  expect_identical(result@params$ranking_column, "stat")
})

test_that("configuring GSEA needs no direction and preserves the shared result shape", {
  fixture <- gsea_fixture()
  # Make the preserved scores disagree, so preferring them would fail the test.
  fixture$res_list$contrast$res$wald_stat <- -fixture$res_list$contrast$res$stat
  withr::local_seed(42)
  result <- run_enricher(fixture$res_list, fixture$ontology_list,
                         fixture$config, cores=1)$GSEA
  expect_named(result, "contrast")
  expect_named(result$contrast, "changed")
  expect_named(result$contrast$changed, "toy")
  expect_identical(result$contrast$changed$toy@params$ranking_column, "stat")
  check_gsea_result(result$contrast$changed$toy, fixture)
  expect_identical(result$contrast$changed$toy@geneList,
                   gsea_ranked_genes(fixture$res_list$contrast, fixture$config))
})

test_that("the OR q-value cutoff does not filter GSEA terms", {
  fixture <- gsea_fixture()
  run <- function(cutoff) {
    fixture$config$functional_enrichment$qvalueCutoff <- cutoff
    withr::local_seed(42)
    run_enricher(fixture$res_list, fixture$ontology_list,
                 fixture$config, cores=1)$GSEA$contrast$changed$toy
  }
  all_terms <- run(1)
  filtered <- run(0)
  without_cutoff <- run(NULL)
  expect_gt(nrow(all_terms@result), 0)
  expect_true(all(all_terms@result$qvalue > 0 | is.na(all_terms@result$qvalue)))
  expect_setequal(filtered@result$ID, all_terms@result$ID)
  expect_setequal(without_cutoff@result$ID, all_terms@result$ID)
  expect_identical(filtered@geneList, all_terms@geneList)
})

test_that("an empty YAML GSEA entry uses the default ranking", {
  fixture <- gsea_fixture()
  fixture$config$functional_enrichment$methods <- yaml::yaml.load("GSEA:")
  withr::local_seed(42)
  result <- run_enricher(fixture$res_list, fixture$ontology_list,
                         fixture$config, cores=1)$GSEA$contrast$changed$toy
  expect_identical(result@params$ranking_column, "stat")
  check_gsea_result(result, fixture)
})

test_that("legacy configuration keys give targeted migration errors", {
  fixture <- gsea_fixture()
  for (key in c("kind", "directions")) {
    config <- fixture$config
    config$functional_enrichment$methods <- NULL
    config$functional_enrichment[key] <- list(NULL)
    expect_error(run_enricher(fixture$res_list, fixture$ontology_list, config),
                 paste0("Legacy key functional_enrichment\\$", key, "; use .*methods"))
  }
  for (key in c("pvalueCutoff", "qvalueCutoff")) {
    config <- fixture$config
    config$functional_enrichment[[key]] <- NULL
    config$plotting$functional_enrichment[[key]] <- 1
    expect_error(run_enricher(fixture$res_list, fixture$ontology_list, config),
                 paste0("Legacy key plotting.*", key, "; move it to functional_enrichment"))
  }
})

test_that("method configuration is validated before parallel execution", {
  fixture <- gsea_fixture()
  for (methods in list(NULL, list(), list(typo=list()), list("GSEA"))) {
    fixture$config$functional_enrichment$methods <- methods
    expect_error(run_enricher(fixture$res_list, fixture$ontology_list,
                              fixture$config), "methods must be")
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
  pvalueCutoff: 1
  qvalueCutoff: 1
  methods:
    GSEA:
      ranking_column: log2FoldChange
  ontologies:
    toy: Synthetic pathways
  limit_background_genes: no_filter
")
  withr::local_seed(42)
  result <- run_enricher(
    res_list=fixture$res_list,
    ontology_list=fixture$ontology_list,
    config=config,
    universe_list=NULL,
    cores=1
  )$GSEA
  ranking <- result$contrast$changed$toy@geneList
  expected <- fixture$res_list$contrast$res$log2FoldChange
  names(expected) <- rownames(fixture$res_list$contrast$res)
  expect_identical(ranking, sort(expected, decreasing=TRUE))
  expect_s4_class(result$contrast$changed$toy, "gseaResult")
  expect_identical(result$contrast$changed$toy@params$ranking_column, "log2FoldChange")
})

test_that("direct GSEA supports explicit unsigned LRT rankings and scoreType", {
  fixture <- gsea_fixture()
  res <- fixture$res_list$contrast
  res$res <- DESeq2::DESeqResults(S4Vectors::DataFrame(res$res))
  S4Vectors::metadata(res$res)$test <- "LRT"
  res$res$stat <- seq(6, 0.1, length.out=nrow(res$res))
  fixture$config$functional_enrichment$methods$GSEA$ranking_column <- "stat"
  withr::local_seed(42)
  result <- enrich_test(res, fixture$ontology_list$term2gene$toy,
    fixture$ontology_list$term2name$toy, fixture$config,
    kind="GSEA", scoreType="pos", verbose=FALSE, nPermSimple=1000)
  expect_s4_class(result, "gseaResult")
  expect_identical(result@params$ranking_column, "stat")
  expect_identical(result@geneList, gsea_ranked_genes(res, fixture$config))
  expect_true(all(result@result$NES >= 0))
})

test_that("GSEA score_type is configurable and defaults to std", {
  fixture <- gsea_fixture()
  run <- function(score_type) {
    fixture$config$functional_enrichment$methods$GSEA$score_type <- score_type
    withr::local_seed(42)
    run_enricher(fixture$res_list, fixture$ontology_list,
                 fixture$config, cores=1)$GSEA$contrast$changed$toy
  }
  default <- run(NULL)
  expect_identical(default@params$score_type, "std")
  expect_true(any(default@result$NES > 0) && any(default@result$NES < 0))
  pos <- run("pos")
  expect_identical(pos@params$score_type, "pos")
  expect_true(all(pos@result$NES >= 0))
  neg <- run("neg")
  expect_identical(neg@params$score_type, "neg")
  expect_true(all(neg@result$NES <= 0))
})

test_that("OR and GSEA resolve defaults per contrast in mixed Wald/LRT runs", {
  fixture <- gsea_fixture()
  res <- fixture$res_list$contrast$res
  res$stat <- seq(6, 0.1, length.out=nrow(res))
  res$padj[1:40] <- 0.01
  res <- DESeq2::DESeqResults(S4Vectors::DataFrame(res))
  S4Vectors::metadata(res)$test <- "LRT"
  fixture$res_list$wald <- fixture$res_list$contrast
  fixture$res_list$contrast$res <- res
  fixture$config$functional_enrichment$methods <- list(
    OR=list(directions=c("up", "down", "changed")),
    GSEA=list(ranking_column=NULL, score_type=NULL))
  # This is the background for OR
  universe <- list(contrast=rownames(res), wald=rownames(res))
  withr::local_seed(42)
  result <- run_enricher(fixture$res_list, fixture$ontology_list,
                         fixture$config, cores=1, universe_list=universe)
  expect_s4_class(result$OR$contrast$changed$toy, "enrichResult")
  expect_named(result$OR$contrast, "changed")
  expect_named(result$OR$wald, c("up", "down", "changed"))
  expect_identical(result$GSEA$wald$changed$toy@params$score_type, "std")
  gsea <- result$GSEA$contrast$changed$toy
  expect_identical(gsea@params$ranking_column, "stat")
  expect_s4_class(gsea, "gseaResult")
  expect_identical(gsea@params$score_type, "pos")
  expect_true(all(gsea@result$NES >= 0))
})

test_that("the scoreType argument overrides the config", {
  fixture <- gsea_fixture()
  fixture$config$functional_enrichment$methods$GSEA$score_type <- "neg"
  withr::local_seed(42)
  result <- enrich_test(fixture$res_list$contrast,
    fixture$ontology_list$term2gene$toy, fixture$ontology_list$term2name$toy,
    fixture$config, kind="GSEA", scoreType="pos", verbose=FALSE,
    nPermSimple=1000)
  expect_identical(result@params$score_type, "pos")
  expect_true(all(result@result$NES >= 0))
})

test_that("invalid GSEA score types are rejected", {
  config <- gsea_fixture()$config
  for (value in list("positive", c("pos", "neg"), 1, NA_character_, character(0))) {
    config$functional_enrichment$methods$GSEA$score_type <- value
    expect_error(gsea_score_type(config), "must be one of")
  }
})

test_that("GSEA records fallback and explicitly selected preserved Wald rankings", {
  fixture <- gsea_fixture()
  fixture$res_list$contrast$res$wald_stat <- fixture$res_list$contrast$res$stat
  for (explicit in c(FALSE, TRUE)) {
    if (explicit) {
      fixture$res_list$contrast$res$stat <- -fixture$res_list$contrast$res$wald_stat
      fixture$config$functional_enrichment$methods$GSEA$ranking_column <- "wald_stat"
    } else {
      fixture$res_list$contrast$res$stat <- NULL
    }
    withr::with_seed(42, {
      result <- run_enricher(fixture$res_list, fixture$ontology_list,
                             fixture$config, cores=1)$GSEA$contrast$changed$toy
    })
    expect_identical(result@params$ranking_column, "wald_stat")
    expected <- fixture$res_list$contrast$res$wald_stat
    names(expected) <- rownames(fixture$res_list$contrast$res)
    expect_identical(result@geneList, sort(expected, decreasing=TRUE))
    check_gsea_result(result, fixture)
  }
})
