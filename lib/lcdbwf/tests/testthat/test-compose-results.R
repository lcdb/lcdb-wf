test_that("compose_results accepts method-nested run_enricher output", {
  # compose_results() assumes DESeq2 is attached, as in the reports.
  withr::local_package("DESeq2")
  dds <- DESeq2::makeExampleDESeqDataSet(n=50, m=4)
  res <- as.data.frame(DESeq2::results(DESeq2::DESeq(dds, quiet=TRUE)))
  res$gene <- rownames(res)
  res$symbol <- paste0("sym", seq_len(nrow(res)))
  res_list <- list(contrast=list(res=res, dds="main", label="B vs A"))
  leaf <- new(getClass("enrichResult", where=asNamespace("DOSE")),
              result=data.frame(ID="t1"))
  empty <- new(getClass("gseaResult", where=asNamespace("DOSE")),
               result=data.frame(ID=character()))
  enrich_list <- list(
    OR=list(contrast=list(up=list(BP=leaf), changed=list(BP=leaf))),
    GSEA=list(contrast=list(changed=list(BP=leaf, CC=NULL, MF=empty))))

  # Skip the GeneTonic conversion; this test only covers name handling.
  compose <- compose_results
  env <- new.env(parent=environment(compose))
  env$enrich_to_genetonic <- function(eres, res) {
    stopifnot(!is.null(eres))
    if (nrow(eres@result) == 0L) return(enrich_to_genetonic(eres, res))
    "converted"
  }
  environment(compose) <- env

  rld <- DESeq2::varianceStabilizingTransformation(dds, blind=TRUE)
  obj <- suppressMessages(compose(res_list=res_list, dds_list=list(main=dds),
                                  rld_list=list(main=rld), all_dds=dds,
                                  all_rld=rld, enrich_list=enrich_list))
  expect_named(obj$enrich, c("OR: contrast", "GSEA: contrast"))
  expect_identical(obj$enrich[["OR: contrast"]]$res, "contrast")
  expect_named(obj$enrich[["OR: contrast"]], c("up", "changed", "res"))
  expect_identical(obj$genetonic[["GSEA: contrast"]]$changed$BP, "converted")
  expect_named(obj$enrich[["GSEA: contrast"]]$changed, c("BP", "CC", "MF"))
  expect_identical(obj$enrich[["GSEA: contrast"]]$changed$MF, empty@result)
  expect_null(obj$enrich[["GSEA: contrast"]]$changed$CC)
  expect_named(obj$genetonic[["GSEA: contrast"]]$changed, c("BP", "CC", "MF"))
  expect_null(obj$genetonic[["GSEA: contrast"]]$changed$MF)
  expect_null(obj$genetonic[["GSEA: contrast"]]$changed$CC)
})

test_that("GeneTonic conversion skips empty enrichment results", {
  for (kind in c("enrichResult", "gseaResult")) {
    empty <- new(getClass(kind, where=asNamespace("DOSE")),
                 result=data.frame(ID=character()))
    expect_null(enrich_to_genetonic(empty, NULL))
  }
  # Do not silently discard a malformed nonempty result.
  malformed <- new(getClass("gseaResult", where=asNamespace("DOSE")),
                   result=data.frame(ID="t1"))
  expect_error(enrich_to_genetonic(malformed, NULL), "core_enrichment")
})

test_that("GeneTonic conversion accepts absent results and rejects invalid types", {
  expect_null(enrich_to_genetonic(NULL, NULL))
  expect_error(enrich_to_genetonic(list(), NULL),
               "Expected an enrichResult, gseaResult, or NULL")
})
