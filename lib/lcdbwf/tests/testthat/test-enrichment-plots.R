test_that("enrichment iteration preserves NULL inputs and outputs", {
  input <- list(contrast=list(changed=list(missing=NULL, present="value")))
  for (send_names in c(FALSE, TRUE)) {
    calls <- 0L
    result <- enrich_list_lapply(input, function(x, ...) {
      calls <<- calls + 1L
      expect_identical(x, "value")
      if (send_names) {
        expect_identical(list(...),
          list(name="contrast", direction="changed", ont="present"))
      }
      NULL
    }, send_names=send_names)
    expect_identical(calls, 1L)
    expect_identical(result,
      list(contrast=list(changed=list(missing=NULL, present=NULL))))
  }
})

test_that("plot preparation skips absent and empty enrichment results", {
  for (kind in c("enrichResult", "gseaResult")) {
    empty <- new(getClass(kind, where=asNamespace("DOSE")),
                 result=data.frame(ID=character()))
    input <- list(contrast=list(changed=list(missing=NULL, empty=empty)))
    for (plotter in list(dotplots, emapplots, cnetplots)) {
      expect_null(plotter(NULL, config=NULL))
      expect_null(plotter(empty, config=NULL))
      result <- enrich_list_lapply(input, plotter, send_names=TRUE, config=NULL)
      expect_identical(result,
        list(contrast=list(changed=list(missing=NULL, empty=NULL))))
    }
  }
})
