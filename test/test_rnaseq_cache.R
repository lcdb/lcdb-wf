# Lightweight test of the main report's cache invalidation (cache_inputs chunk).
# Run from the repository root: env-r/bin/Rscript test/test_rnaseq_cache.R
# Cached chunks are replaced by stubs that log when they run, so no DESeq2
# fitting or AnnotationHub downloads happen. Everything runs in a temp dir.
source_lines <- readLines(normalizePath('workflows/rnaseq/downstream/rnaseq.Rmd'))
chunk <- function(label) {
    start <- grep(paste0('^```\\{r ', label, '[,}]'), source_lines)
    stopifnot(length(start) == 1L)
    end <- start + which(source_lines[-seq_len(start)] == '```')[1]
    source_lines[start:end]
}

work <- tempfile('rnaseq-cache-test-')
dir.create(work)
old_wd <- setwd(work)
run_test <- function() {
    on.exit(setwd(old_wd), add=TRUE)
    on.exit(unlink(work, recursive=TRUE), add=TRUE)
    dir.create('inputs')
    samples <- paste0('sample', 1:4)
    write.table(data.frame(samplename=samples,
                           group=c('wing', 'wing', 'haltere', 'haltere')),
                'inputs/samples.tsv', sep='\t', quote=FALSE, row.names=FALSE)
    writeLines('counts', 'inputs/counts.txt')
    for (sample in samples) writeLines('salmon', paste0('inputs/', sample, '.sf'))
    config <- list(main=list(sampletable='inputs/samples.tsv'),
                   toggle=list(salmon=FALSE),
                   annotation=list(txdb_key_override='TxDb1'))
    saveRDS(config, 'config.rds')

    inputs <- chunk('cache_inputs')
    inputs <- sub("'../data/rnaseq_aggregation/featurecounts.txt'",
                  "'inputs/counts.txt'", inputs, fixed=TRUE)
    inputs <- sub("'../data/rnaseq_samples/__SAMPLENAME__/__SAMPLENAME__.salmon/quant.sf'",
                  "'inputs/__SAMPLENAME__.sf'", inputs, fixed=TRUE)
    stopifnot(any(grepl('inputs/counts.txt', inputs)),
              any(grepl('inputs/__SAMPLENAME__.sf', inputs)))
    metadata <- chunk('coldata_setup')
    labels <- c('dds_initial', 'dds_list', 'results_01', 'results_02',
                'assemble_variables', 'combined_rds')
    edited <- character()
    stub <- function(label) {
        c(chunk(label)[1],
          if (label %in% edited) '# edited',
          sprintf("cat('%s\\n', file='runs.txt', append=TRUE)", label),
          '```')
    }
    document <- function() {
        c(chunk('global_options'),
          '```{r test_setup, cache=FALSE}',
          "knitr::opts_chunk$set(cache.path='cache/')",
          "config <- readRDS('config.rds')", '```',
          metadata, inputs,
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
    set_config <- function(cfg) { config <<- cfg; saveRDS(cfg, 'config.rds') }

    render(labels, 'first render')
    render(character(), 'unchanged render reuses caches')

    file.copy('inputs/samples.tsv', 'inputs/alternative.tsv')
    set_config(within(config, main$sampletable <- 'inputs/alternative.tsv'))
    render(labels, 'configured sample table path')
    cat('sample5\twing\n', file='inputs/alternative.tsv', append=TRUE)
    render(labels, 'sample table contents')

    cat('changed\n', file='inputs/counts.txt', append=TRUE)
    render(labels, 'featureCounts timestamp')
    cat('changed\n', file='inputs/sample1.sf', append=TRUE)
    render(labels, 'Salmon timestamp')
    writeLines('salmon', 'inputs/sample5.sf')
    render(labels, 'added Salmon file')

    metadata <- append(metadata,
                       "colData$group <- factor(colData$group, levels=c('wing', 'haltere'))",
                       after=length(metadata) - 1L)
    render(labels, 'metadata prepared in coldata_setup')
    set_config(within(config, toggle$salmon <- TRUE))
    render(labels, 'Salmon toggle')
    set_config(within(config, annotation$txdb_key_override <- 'TxDb2'))
    render(labels, 'annotation settings')
    set_config(within(config, main$strip_dotted_version <- TRUE))
    render(labels, 'main settings')

    edited <- 'dds_list'
    render(c('dds_list', 'results_01', 'results_02', 'assemble_variables', 'combined_rds'),
           'dds_list edit re-runs dependents only')
    edited <- c('dds_list', 'results_01')
    render(c('results_01', 'assemble_variables', 'combined_rds'), 'contrast edit preserves other caches')

    unlink('inputs/counts.txt')
    render(labels, 'missing featureCounts file invalidates caches')
}
run_test()
