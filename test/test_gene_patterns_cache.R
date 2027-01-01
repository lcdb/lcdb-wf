# Lightweight test of the gene-patterns report's cache invalidation: editing
# any dpsettings value must re-run the cached finalclusters chunk (and excel,
# which depends on it).
# Run from the repository root: env-r/bin/Rscript test/test_gene_patterns_cache.R
# Cached chunks are replaced by stubs that log when they run, so no clustering
# happens. Everything runs in a temp dir.
source_lines <- readLines(normalizePath('workflows/rnaseq/downstream/gene-patterns.Rmd'))
chunk <- function(label) {
    start <- grep(paste0('^```\\{r ', label, '[,}]'), source_lines)
    stopifnot(length(start) == 1L)
    end <- start + which(source_lines[-seq_len(start)] == '```')[1]
    source_lines[start:end]
}

# The downsampling must be seeded from the settings before genes are sampled.
clusters_code <- chunk('finalclusters')
stopifnot(length(grep('^set\\.seed\\(seed\\)$', clusters_code)) == 1L,
          grep('^set\\.seed\\(seed\\)$', clusters_code) <
              grep('sample\\(genes, lim\\)', clusters_code))

work <- tempfile('gene-patterns-cache-test-')
dir.create(work)
old_wd <- setwd(work)
run_test <- function() {
    on.exit(setwd(old_wd), add=TRUE)
    on.exit(unlink(work, recursive=TRUE), add=TRUE)
    saveRDS(list(res_list=list(a=1), rld_list=list(a=2)), 'obj.rds')

    settings <- chunk('dpsettings')
    labels <- c('finalclusters', 'excel')
    stub <- function(label) {
        c(chunk(label)[1],
          sprintf("cat('%s\\n', file='runs.txt', append=TRUE)", label),
          '```')
    }
    document <- function() {
        c(chunk('global_options'),
          '```{r test_setup, cache=FALSE}',
          "knitr::opts_chunk$set(cache.path='cache/')",
          "obj <- readRDS('obj.rds')",
          'res_list <- obj$res_list',
          'rld_list <- obj$rld_list', '```',
          settings,
          unlist(lapply(labels, stub), use.names=FALSE))
    }
    counts <- function() {
        runs <- if (file.exists('runs.txt')) readLines('runs.txt') else character()
        as.integer(table(factor(runs, levels=labels)))
    }
    render <- function(expected, description) {
        before <- counts()
        knitr::knit(text=document(), output='report.md',
                    envir=new.env(parent=globalenv()), quiet=TRUE)
        delta <- counts() - before
        if (!identical(delta, as.integer(labels %in% expected))) {
            stop(description, ': unexpected chunk runs: ',
                 paste(labels, delta, sep='=', collapse=', '))
        }
        message('PASS: ', description)
    }
    edit_setting <- function(from, to) {
        i <- which(settings == from)
        stopifnot(length(i) == 1L)
        settings[i] <<- to
    }

    render(labels, 'first render')
    render(character(), 'unchanged render reuses caches')

    edits <- list(
        c('lim <- 2000', 'lim <- 1000'),
        c('lower.lim <- 10', 'lower.lim <- 5'),
        c('cutoff <- 0.5', 'cutoff <- 0.7'),
        c('time <- "group"', 'time <- "dose"'),
        c('col <- NULL', 'col <- "batch"'),
        c('minc <- 15', 'minc <- 5'),
        c('low.minc <- 1', 'low.minc <- 2'),
        c('seed <- 1', 'seed <- 2'))
    for (e in edits) {
        edit_setting(e[1], e[2])
        render(labels, paste('setting changed:', e[2]))
        render(character(), paste('unchanged after:', e[2]))
    }

    saveRDS(list(res_list=list(a=3), rld_list=list(a=2)), 'obj.rds')
    render(labels, 'res_list changed')
    saveRDS(list(res_list=list(a=3), rld_list=list(a=4)), 'obj.rds')
    render(labels, 'rld_list changed')
}
run_test()
