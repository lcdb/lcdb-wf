direction_fixture <- function() {
  result <- DESeq2::DESeqResults(S4Vectors::DataFrame(
    log2FoldChange=c(2, -2, 0), stat=c(3, -3, 1), padj=rep(0.001, 3),
    row.names=c("up_gene", "down_gene", "neutral")
  ))
  S4Vectors::metadata(result)$test <- "Wald"
  lrt <- result
  lrt$log2FoldChange <- 0
  S4Vectors::metadata(lrt)$test <- "LRT"
  list(
    results=list(pairwise=list(res=result), omnibus=list(res=lrt)),
    config=list(main=list(alpha=0.05, lfc_thresh=1),
      functional_enrichment=list(
        pvalueCutoff=1, qvalueCutoff=1,
        methods=list(
          OR=list(directions=c("up", "down", "changed")),
          GSEA=list(ranking_column=NULL)),
        ontologies=list(BP="BP", MF="MF")))
  )
}

direction_probe <- function() {
  run <- run_enricher
  env <- new.env(parent=environment(run))
  env$enrich_test <- function(res, direction, TERM2GENE, TERM2NAME,
                             config, universe, kind) {
    list(genes=if (kind == "OR") get_sig(res$res, direction=direction,
      alpha=config$main$alpha, lfc_thresh=config$main$lfc_thresh) else
      gsea_ranked_genes(res, config), universe=universe, kind=kind,
      ontology=TERM2GENE)
  }
  environment(run) <- env
  run
}

test_that("report selection preserves Wald gene selection and result consumers", {
  fixture <- direction_fixture()
  # Match the report policy; run_enricher itself does not select contrasts.
  results <- fixture$results[
    !vapply(fixture$results, function(x) check_LRT(x$res), logical(1))]
  output <- direction_probe()(results, list(), fixture$config, cores=1,
    universe_list=list(pairwise="wald_background"))
  expect_named(output, c("OR", "GSEA"))
  for (method in names(output)) expect_named(output[[method]], "pairwise")
  expect_named(output$OR$pairwise, c("up", "down", "changed"))
  expect_named(output$GSEA$pairwise, "changed")
  expect_identical(output$OR$pairwise$up$BP$genes, "up_gene")
  expect_identical(output$OR$pairwise$down$BP$genes, "down_gene")
  expect_identical(output$OR$pairwise$changed$BP$genes, c("up_gene", "down_gene"))
  expect_identical(output$OR$pairwise$up$BP$universe, "wald_background")
  expect_identical(output$GSEA$pairwise$changed$BP$genes,
                   c(up_gene=3, neutral=1, down_gene=-3))
  plots <- lapply(output, enrich_list_lapply, func=function(x) x$kind)
  expect_identical(plots$GSEA$pairwise$changed$MF, "GSEA")
  app <- enrichment_for_app(output)
  expect_named(app, c("OR: pairwise", "GSEA: pairwise"))
  expect_identical(app[["GSEA: pairwise"]]$res, "pairwise")
  expect_identical(app[["GSEA: pairwise"]]$changed$BP,
                   output$GSEA$pairwise$changed$BP)
})

test_that("flat tasks cover both methods, contrasts, directions and ontologies", {
  fixture <- direction_fixture()
  fixture$config$functional_enrichment$methods$OR$directions <- yaml::yaml.load(
    '[up, down, changed]')
  results <- fixture$results[rep("pairwise", 2)]
  names(results) <- c("first", "second")
  ontology <- list(term2gene=list(BP="BP", MF="MF"))
  universe <- list(second="second_background", first="first_background")
  run <- direction_probe()
  serial <- run(results, ontology, fixture$config, cores=1, universe_list=universe)
  parallel <- run(results, ontology, fixture$config, cores=2, universe_list=universe)
  expect_identical(parallel, serial)
  expect_named(serial, c("OR", "GSEA"))
  for (kind in names(serial)) {
    expect_named(serial[[kind]], names(results))
    directions <- if (kind == "OR") c("up", "down", "changed") else "changed"
    for (name in names(results)) {
      expect_named(serial[[kind]][[name]], directions)
      for (direction in directions) {
        expect_named(serial[[kind]][[name]][[direction]], c("BP", "MF"))
        for (ont in c("BP", "MF")) {
          task <- serial[[kind]][[name]][[direction]][[ont]]
          expect_identical(task$kind, kind)
          expect_identical(task$ontology, ont)
          expect_identical(task$universe, universe[[name]])
        }
      }
    }
  }
})

test_that("directions require explicit known values", {
  fixture <- direction_fixture()
  for (value in list(NULL, list(), character(), NA_character_, "typo", 1L)) {
    config <- fixture$config
    config$functional_enrichment$methods$OR$directions <- value
    expect_error(enrichment_directions(config, "OR"), "directions")
  }
  fixture$config$functional_enrichment$methods$OR$directions <- list("up", "down")
  expect_identical(enrichment_directions(fixture$config, "OR"), c("up", "down"))
  expect_identical(enrichment_directions(fixture$config, "GSEA"), "changed")
  # Old direction settings cannot restrict the ranked input.
  fixture$config$functional_enrichment$methods$GSEA$directions <- "up"
  expect_identical(enrichment_directions(fixture$config, "GSEA"), "changed")
})

test_that("the runner leaves rankings and cutoffs to enrichment tasks", {
  fixture <- direction_fixture()
  fixture$config$functional_enrichment$methods$GSEA$ranking_column <- "missing"
  fixture$config$functional_enrichment$pvalueCutoff <- NULL
  run <- direction_probe()
  environment(run)$enrich_test <- function(...) "task ran"
  output <- run(fixture$results, list(), fixture$config)
  expect_identical(output$GSEA$pairwise$changed$BP, "task ran")
  expect_identical(output$OR$omnibus$up$BP, "task ran")
})

test_that("the runner processes explicitly supplied LRT contrasts for both methods", {
  for (legacy in c(FALSE, TRUE)) {
    fixture <- direction_fixture()
    fixture$config$functional_enrichment$methods$OR$directions <- "changed"
    fixture$config$functional_enrichment$methods$GSEA$ranking_column <- "stat"
    if (legacy) {
      S4Vectors::metadata(fixture$results$omnibus$res)$test <- NULL
      S4Vectors::mcols(fixture$results$omnibus$res)$description <- c(
        "log2 fold change", "LRT statistic", "adjusted p-value")
    }
    output <- direction_probe()(fixture$results, list(), fixture$config,
      universe_list=list(omnibus="lrt_background", pairwise="wald_background"))
    for (method in names(output)) expect_named(output[[method]], names(fixture$results))
    expect_identical(output$OR$omnibus$changed$BP$genes,
                     c("up_gene", "down_gene", "neutral"))
    expect_identical(output$OR$omnibus$changed$BP$universe, "lrt_background")
    expect_identical(output$GSEA$omnibus$changed$BP$genes,
                     c(up_gene=3, neutral=1, down_gene=-3))
  }
})

test_that("invalid LRT selections fail in enrichment tasks", {
  fixture <- direction_fixture()
  run <- direction_probe()
  expect_error(run(fixture$results, list(), fixture$config), "no single direction")
  fixture$config$functional_enrichment$methods$OR$directions <- "changed"
  expect_error(run(fixture$results, list(), fixture$config), "explicit ranking_column")
})

test_that("empty inputs return empty results for both methods", {
  fixture <- direction_fixture()
  for (universe in list(NULL, make_enrichment_backgrounds(list(), list()))) {
    expect_identical(direction_probe()(list(), list(), fixture$config,
                                       universe_list=universe),
                     list(OR=list(), GSEA=list()))
  }
})
