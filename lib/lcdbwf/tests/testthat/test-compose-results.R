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
  enrich_list <- list(
    OR=list(contrast=list(up=list(BP=leaf), changed=list(BP=leaf))),
    GSEA=list(contrast=list(changed=list(BP=leaf))))

  # Skip the GeneTonic conversion; this test only covers name handling.
  compose <- compose_results
  env <- new.env(parent=environment(compose))
  env$enrich_to_genetonic <- function(eres, res) "converted"
  environment(compose) <- env

  rld <- DESeq2::varianceStabilizingTransformation(dds, blind=TRUE)
  obj <- suppressMessages(compose(res_list=res_list, dds_list=list(main=dds),
                                  rld_list=list(main=rld), all_dds=dds,
                                  all_rld=rld, enrich_list=enrich_list))
  expect_named(obj$enrich, c("OR: contrast", "GSEA: contrast"))
  expect_identical(obj$enrich[["OR: contrast"]]$res, "contrast")
  expect_named(obj$enrich[["OR: contrast"]], c("up", "changed", "res"))
  expect_identical(obj$genetonic[["GSEA: contrast"]]$changed$BP, "converted")
})
