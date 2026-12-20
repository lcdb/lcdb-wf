upset_result_fixture <- function(test) {
  result <- DESeq2::DESeqResults(S4Vectors::DataFrame(
    log2FoldChange=if (test == "LRT") c(0, 0, 0) else c(2, -2, 0),
    padj=c(0.001, 0.001, NA_real_),
    symbol=c("A", "B", "C"), row.names=c("a", "b", "c")
  ))
  S4Vectors::metadata(result)$test <- test
  list(res=result)
}

# Exercise selection and table construction without opening devices or writing files.
check_upset_selections <- function(results, expected) {
  tables <- list()
  testthat::local_mocked_bindings(
    mdcat=function(...) invisible(NULL),
    write.upset.plot.results=function(lldf, label) tables[[label]] <<- lldf,
    .package="lcdbwf"
  )
  plot <- plot_upsets
  env <- new.env(parent=environment(plot))
  env$upset <- function(...) invisible(NULL)
  env$`%>%` <- dplyr::`%>%`
  environment(plot) <- env
  invisible(capture.output(plot(results, label_column="symbol", alpha=0.05)))
  expect_setequal(as.character(names(tables)), as.character(names(expected)))
  for (direction in names(expected)) {
    expect_setequal(colnames(tables[[direction]]), c("names", "symbol", expected[[direction]]))
    expect_identical(tables[[direction]]$symbol,
                     unname(c(a="A", b="B")[tables[[direction]]$names]))
    for (contrast in expected[[direction]]) {
      selected <- tables[[direction]]$names[tables[[direction]][[contrast]] == 1]
      expect_setequal(selected, switch(direction, up="a", down="b", changed=c("a", "b")))
    }
  }
}

test_that("UpSet comparisons with only LRT results use changed genes", {
  check_upset_selections(
    list(lrt1=upset_result_fixture("LRT"), lrt2=upset_result_fixture("LRT")),
    list(changed=c("lrt1", "lrt2"))
  )
})

test_that("mixed UpSet comparisons exclude LRT results only from up/down", {
  check_upset_selections(
    list(wald1=upset_result_fixture("Wald"), lrt=upset_result_fixture("LRT"),
         wald2=upset_result_fixture("Wald")),
    list(up=c("wald1", "wald2"), down=c("wald1", "wald2"),
         changed=c("wald1", "lrt", "wald2"))
  )
})

test_that("Wald-only UpSet comparisons retain all directions", {
  check_upset_selections(
    list(wald1=upset_result_fixture("Wald"), wald2=upset_result_fixture("Wald")),
    list(up=c("wald1", "wald2"), down=c("wald1", "wald2"),
         changed=c("wald1", "wald2"))
  )
})

test_that("a single LRT contrast skips plots without requesting up/down genes", {
  check_upset_selections(list(lrt=upset_result_fixture("LRT")), list())
})
