# Self-contained fixtures: no workflow config, annotation downloads or fitting.
lrt_selection_fixture <- function(legacy=FALSE) {
  ids <- sprintf("gene%02d", 1:40)
  result <- DESeq2::DESeqResults(S4Vectors::DataFrame(
    log2FoldChange=rep(0, 40),
    padj=c(rep(0.001, 12), 0.05, NA, rep(1, 26)),
    stat=seq_len(40), symbol=paste0("symbol", seq_len(40)),
    row.names=ids
  ))
  if (legacy) {
    # Deliberately fewer than nine columns: detection cannot depend on position 9.
    S4Vectors::mcols(result)$description <- c(
      "log2 fold change", "LRT adjusted p-value", "LRT statistic", "symbol"
    )
  } else {
    S4Vectors::metadata(result)$test <- "LRT"
  }
  result
}

test_that("LRT detection uses explicit provenance before legacy descriptions", {
  expect_true(check_LRT(lrt_selection_fixture()))
  legacy <- lrt_selection_fixture(legacy=TRUE)
  expect_true(check_LRT(legacy))
  # Detection must survive annotation columns and arbitrary column ordering.
  legacy <- legacy[, c("symbol", "stat", "padj", "log2FoldChange")]
  expect_true(check_LRT(legacy))
  S4Vectors::metadata(legacy)$test <- "Wald"
  expect_false(check_LRT(legacy))
  S4Vectors::metadata(legacy)$test <- NULL
  S4Vectors::mcols(legacy)$description <- rep(NA_character_, ncol(legacy))
  expect_identical(check_LRT(legacy), FALSE)
  S4Vectors::mcols(legacy)$description <- NULL
  expect_identical(check_LRT(legacy), FALSE)
  S4Vectors::mcols(legacy)$description <- c("likelihood ratio statistic", NA, NA, NA)
  expect_true(check_LRT(legacy))
  expect_false(check_LRT(as.data.frame(lrt_selection_fixture())))
  expect_identical(check_LRT(NULL), FALSE)
})

test_that("changed LRT selection uses adjusted p-values alone in every return mode", {
  for (legacy in c(FALSE, TRUE)) {
    result <- lrt_selection_fixture(legacy)
    expected <- seq_len(nrow(result)) <= 12
    for (direction in c("changed", "ch")) {
      for (threshold in c(0, 100)) {
        expect_identical(
          get_sig(result, direction, alpha=0.05, lfc_thresh=threshold),
          rownames(result)[expected]
        )
        expect_identical(
          get_sig(result, direction, alpha=0.05, lfc_thresh=threshold,
                  return_type="bool"), expected
        )
        expect_identical(
          get_sig(result, direction, alpha=0.05, lfc_thresh=threshold,
                  return_type="results"), result[expected, ]
        )
      }
    }
    # Missing fold changes must not affect a non-directional LRT selection either.
    result$log2FoldChange <- rep(NA_real_, nrow(result))
    expect_identical(get_sig(result, "changed", alpha=0.05), rownames(result)[expected])
    result$padj <- rep(NA_real_, nrow(result))
    expect_identical(get_sig(result, "changed"), character())
  }
})

test_that("LRT directional selection fails instead of silently returning no genes", {
  for (legacy in c(FALSE, TRUE)) {
    result <- lrt_selection_fixture(legacy)
    for (direction in c("up", "down", "dn")) {
      expect_error(get_sig(result, direction), "no single direction.*changed")
    }
    expect_error(get_sig(result), "no single direction.*changed")
  }
})

test_that("Wald and plain-data-frame selection retain fold-change filtering", {
  result <- DESeq2::DESeqResults(S4Vectors::DataFrame(
    log2FoldChange=c(0, 2, -2, 1, 3, 4),
    padj=c(0.001, 0.001, 0.001, 0.001, 0.5, NA),
    row.names=letters[1:6]
  ))
  S4Vectors::metadata(result)$test <- "Wald"
  for (x in list(result, as.data.frame(result))) {
    expect_identical(get_sig(x, "up", alpha=0.05, lfc_thresh=1), "b")
    expect_identical(get_sig(x, "down", alpha=0.05, lfc_thresh=1), "c")
    expect_identical(get_sig(x, "changed", alpha=0.05, lfc_thresh=1), c("b", "c"))
    expect_identical(get_sig(x, "changed", alpha=0.05, lfc_thresh=0), c("b", "c", "d"))
  }
  # Conversion loses LRT provenance; never guess the test from zero effects.
  expect_identical(get_sig(as.data.frame(lrt_selection_fixture()), "changed"), character())
})

test_that("direct OR enrichment supports changed LRT results but not up/down", {
  config <- list(main=list(alpha=0.05, lfc_thresh=100),
    annotation=list(label_column="symbol"),
    functional_enrichment=list(pvalueCutoff=1, qvalueCutoff=1))
  for (legacy in c(FALSE, TRUE)) {
    res <- lrt_selection_fixture(legacy)
    term2gene <- data.frame(term=c(rep("selected", 12), rep("other", 28)),
                            gene=rownames(res))
    term2name <- data.frame(term=c("selected", "other"), name=c("Selected", "Other"))
    result <- enrich_test(list(res=res), term2gene, term2name, config,
                          direction="changed", kind="OR", universe=rownames(res))
    expect_s4_class(result, "enrichResult")
    expect_identical(result@gene, rownames(res)[1:12])
    expect_true("selected" %in% result@result$ID)
    for (direction in c("up", "down")) {
      expect_error(enrich_test(list(res=res), term2gene, term2name, config,
        direction=direction, kind="OR", universe=rownames(res)), "no single direction")
    }
  }
})
