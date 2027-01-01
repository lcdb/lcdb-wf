# These tests exercise ranking policy without running the GSEA engine.
ranking_fixture <- function() {
  list(res=data.frame(
    stat=c(2, -4, 1), log2FoldChange=c(-3, 2, 1),
    row.names=c("a", "b", "c")
  ))
}

test_that("automatic ranking prefers final stat and falls back to preserved Wald scores", {
  res <- ranking_fixture()
  expect_identical(gsea_ranked_genes(res, list()), c(a=2, c=1, b=-4))
  res$res$wald_stat <- c(-5, 1, 3)
  expect_identical(gsea_ranked_genes(res, list()), c(a=2, c=1, b=-4))
  # Explicit selection means exactly that column, regardless of the default.
  config <- list(functional_enrichment=list(methods=list(GSEA=list(ranking_column="stat"))))
  expect_identical(gsea_ranked_genes(res, config), c(a=2, c=1, b=-4))
  config$functional_enrichment$methods$GSEA$ranking_column <- "wald_stat"
  expect_identical(gsea_ranked_genes(res, config), c(c=3, b=1, a=-5))
  res$res$stat <- NULL
  expect_identical(gsea_ranked_genes(res, list()), c(c=3, b=1, a=-5))
  config$functional_enrichment$methods$GSEA$ranking_column <- "stat"
  expect_error(gsea_ranked_genes(res, config), "ranking column 'stat' is missing")
  config$functional_enrichment$methods$GSEA$ranking_column <- "log2FoldChange"
  expect_identical(gsea_ranked_genes(res, config), c(b=2, c=1, a=-3))
  res$res$custom <- c(1, 3, -2)
  config$functional_enrichment$methods$GSEA$ranking_column <- "custom"
  expect_identical(gsea_ranked_genes(res, config), c(b=3, a=1, c=-2))
})

test_that("invalid or uninformative GSEA rankings fail clearly", {
  res <- ranking_fixture()
  for (column in list(NA_character_, character(), c("stat", "log2FoldChange"),
                      "", 1L, list("stat"))) {
    config <- list(functional_enrichment=list(methods=list(GSEA=list(ranking_column=column))))
    expect_error(gsea_ranked_genes(res, config), "single column name")
  }
  config <- list(functional_enrichment=list(methods=list(GSEA=list(ranking_column="missing"))))
  expect_error(gsea_ranked_genes(res, config), "ranking column 'missing' is missing")
  res$res$stat <- as.character(res$res$stat)
  expect_error(gsea_ranked_genes(res, list()), "must be numeric")
  for (values in list(c(0, 0, 0), c(2, 2, NA), c(NA, Inf, -Inf), c(1, NA, Inf))) {
    res$res$stat <- values
    expect_error(gsea_ranked_genes(res, list()), "two distinct finite")
  }
  res$res <- res$res[FALSE, ]
  expect_error(gsea_ranked_genes(res, list()), "two distinct finite")
})

ranking_deseq_result <- function() {
  res <- DESeq2::DESeqResults(S4Vectors::DataFrame(ranking_fixture()$res))
  S4Vectors::mcols(res)$description <- c("Wald statistic", "log2 fold change")
  res
}

test_that("shrunken results use final stat when available and fail if both scores are absent", {
  res <- ranking_deseq_result()
  S4Vectors::metadata(res)$type <- "normal"
  expect_identical(gsea_ranked_genes(list(res=res), list()), c(a=2, c=1, b=-4))
  res$stat <- NULL
  expect_error(gsea_ranked_genes(list(res=res), list()), "No stat or preserved wald_stat")
  config <- list(functional_enrichment=list(methods=list(GSEA=list(ranking_column="log2FoldChange"))))
  expect_identical(gsea_ranked_genes(list(res=res), config), c(b=2, c=1, a=-3))
})

test_that("LRT rankings default to stat, including legacy results", {
  for (legacy in c(FALSE, TRUE)) {
    res <- ranking_deseq_result()
    if (legacy) {
      S4Vectors::mcols(res)$description[1] <- "LRT statistic: full vs reduced"
    } else {
      S4Vectors::metadata(res)$test <- "LRT"
    }
    res$custom <- c(-2, 1, 3)
    expect_identical(gsea_ranked_genes(list(res=res), list()), c(a=2, c=1, b=-4))
    expect_identical(gsea_score_type(list(), res=list(res=res)), "pos")
    expect_identical(gsea_score_type(list(), "std", res=list(res=res)), "std")
    config <- list(functional_enrichment=list(methods=list(GSEA=list(score_type="neg"))))
    expect_identical(gsea_score_type(config, res=list(res=res)), "neg")
    expect_identical(gsea_score_type(config, "pos", res=list(res=res)), "pos")
    for (column in c("stat", "log2FoldChange", "custom")) {
      config <- list(functional_enrichment=list(methods=list(GSEA=list(ranking_column=column))))
      expected <- stats::setNames(res[[column]], rownames(res))
      expect_identical(gsea_ranked_genes(list(res=res), config),
                       sort(expected, decreasing=TRUE))
    }
    config$functional_enrichment$methods$GSEA$ranking_column <- "wald_stat"
    expect_error(gsea_ranked_genes(list(res=res), config), "ranking column.*missing")
    # Preserve LRT provenance after removing its legacy diagnostic column.
    S4Vectors::metadata(res)$test <- "LRT"
    res$stat <- NULL
    res$wald_stat <- c(1, 2, 3)
    expect_error(gsea_ranked_genes(list(res=res), list()), "ranking column 'stat' is missing")
  }
})

test_that("make_results preserves original signed Wald statistics through shrinkage", {
  withr::local_seed(42)
  dds <- DESeq2::makeExampleDESeqDataSet(n=100, m=6, betaSD=1)
  dds <- DESeq2::DESeq(dds, fitType="mean", quiet=TRUE)
  original <- DESeq2::results(dds)
  # Avoid depending on any workflow configuration or the caller's global config.
  make <- make_results
  env <- new.env(parent=environment(make))
  env$get_config <- function() list(parallel=list(parallel=FALSE))
  environment(make) <- env
  for (type in list(NULL, "normal", "ashr", "apeglm")) {
    out <- make("main", "Synthetic contrast", dds_list=list(main=dds),
                type=type, coef="condition_B_vs_A")
    expect_identical(out$res$wald_stat, original$stat)
    expect_identical(S4Vectors::metadata(out$res)$test, "Wald")
    expected <- stats::setNames(original$stat, rownames(original))
    expected <- sort(expected[is.finite(expected)], decreasing=TRUE)
    expect_identical(gsea_ranked_genes(out, list()), expected)
  }
  # Normal shrinkage with a threshold updates stat: default ranking should
  # reflect the final test, not the separately preserved pre-shrinkage test.
  out <- make("main", "Thresholded contrast", dds_list=list(main=dds),
              type="normal", coef="condition_B_vs_A", lfcThreshold=1)
  original_thresholded <- DESeq2::results(dds, lfcThreshold=1)
  expect_identical(out$res$wald_stat, original_thresholded$stat)
  expect_false(isTRUE(all.equal(out$res$stat, out$res$wald_stat)))
  expected <- stats::setNames(out$res$stat, rownames(out$res))
  expect_identical(gsea_ranked_genes(out, list()),
                   sort(expected[is.finite(expected)], decreasing=TRUE))
  config <- list(functional_enrichment=list(methods=list(GSEA=list(ranking_column="wald_stat"))))
  expected <- stats::setNames(out$res$wald_stat, rownames(out$res))
  expect_identical(gsea_ranked_genes(out, config),
                   sort(expected[is.finite(expected)], decreasing=TRUE))

  lrt <- DESeq2::nbinomLRT(dds, reduced=~1, quiet=TRUE)
  expect_warning(
    out <- make("main", "Synthetic LRT", dds_list=list(main=lrt), type=NULL),
    "All log2FoldChange values"
  )
  expect_identical(S4Vectors::metadata(out$res)$test, "LRT")
  expect_false("wald_stat" %in% colnames(out$res))
  expected <- stats::setNames(out$res$stat, rownames(out$res))
  expect_identical(gsea_ranked_genes(out, list()),
                   sort(expected[is.finite(expected)], decreasing=TRUE))
})
