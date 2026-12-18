#' Function to run enrichment on a res_list
#'
#' @param res_list list of DESeq2 results objects
#' @param config Config object. `functional_enrichment$kind` selects one of
#'   "OR" (default) or "GSEA". GSEA only allows "changed" as a directions.
#'   `functional_enrichment$ranking_column` optionally selects a numeric
#'   results column for GSEA. By default, use the final `stat`, falling back to
#'   `wald_stat` (which is preserved from the original test). LRT results need
#'   an explicit custom ranking, since their LRT stat is unsigned and LFC is
#'   set to zero by convention. The column used here will be recorded in the
#'   GSEA result's `params$ranking_column`. OR with any LRT contrasts requires
#'   `directions` to contain only "changed" and selects LRT genes by adjusted
#'   p-value alone (ignoring the fold-change threshold).
#' @param cores Number of cores to run it on
#' @param sep Character to separate res_list names
#' @param universe_list List of vectors for background genes, or NULL to use
#'                      default of "all annotated genes in database" as
#'                      background. Used only for OR, not GSEA.
#' @return nested list of enrichResult or gseaResult objects
run_enricher <- function(res_list, ontology_list, config,
                         cores=1, sep='*', universe_list=NULL){
    kind <- unlist(config$functional_enrichment$kind, use.names=FALSE)
    if (is.null(kind)) kind <- "OR" # Backward compatibility with older configs not listing "kind"
    if (length(kind) != 1L || is.na(kind) || !kind %in% c("OR", "GSEA")) {
        stop("functional_enrichment$kind must select exactly one of OR or GSEA")
    }
    if (kind == "GSEA" &&
        !identical(unlist(config$functional_enrichment$directions,
                          use.names=FALSE), "changed")) {
        stop("GSEA requires functional_enrichment$directions to be 'changed'")
    }

    # Until we support per-contrast functional enrichment, a single LRT
    # requires using "changed" for *all* contrasts.
    if (kind == "OR") {
        is_lrt <- vapply(res_list, function(x) check_LRT(x$res), logical(1))
        if (any(is_lrt) &&
            !identical(unlist(config$functional_enrichment$directions,
                              use.names=FALSE), "changed")) {
            stop("OR with LRT results requires functional_enrichment$directions ",
                 "to be 'changed'; LRT has no single direction. LRT contrasts: ",
                 paste(names(res_list)[is_lrt], collapse=", "))
        }
    }

    # This function supports running in parallel which works best with a flat
    # list; however for organizational purposese we want a nested structure. So
    # we convert between the two by collapsing nested keys for flat list, and
    # splitting the collapsed keys to reconstruct the nested.

    # make sure the sep character is not in res_list names
    if(sum(grepl(sep, names(res_list), fixed=TRUE)) > 0){
        stop(
             paste0("'res_list' names must not contain '",
                    sep, "'. Try running lcdbwf::run_enricher ",
                    "with a different 'sep' parameter."))
    }

    # If universe is a list, make sure it has the same entries as res_list
    if (!is.null(universe_list)) {
        if (!is.list(universe_list) || 
            is.null(names(universe_list)) ||
            anyDuplicated(names(universe_list)) ||
            !setequal(names(universe_list), names(res_list))) {
        stop("universe_list names must match those of res_list")
        }
        if (any(vapply(universe_list, is.null, logical(1)))){
            stop("universe_list values cannot be NULL")
        }
    }


    # Collapse names of nested res_list & ontologies
    # These will be used as keys to create a flat list structure
    n <- collapse_names(res_list=res_list,
                        config=config,
                        sep=sep)

    # run enrichment on flattened res_list
    enrich_list_flat <- BiocParallel::bplapply(n,
        function(x){
            # split name into 3 fields:
            #   comparison, direction, ontology
            toks <- unlist(strsplit(x, split=sep, fixed=TRUE))
            name <- toks[1]
            direction <- toks[2]
            ont <- toks[3]

            enrich_res <- enrich_test(
              res_list[[name]],
              direction=direction,
              TERM2GENE=ontology_list[['term2gene']][[ont]],
              TERM2NAME=ontology_list[['term2name']][[ont]],
              config=config,
              kind=kind,
              universe=universe_list[[name]]
            )
            enrich_res
        }, BPPARAM=BiocParallel::MulticoreParam(cores))

    # create nested list structure keyed by
    # comparison, direction, ontology
    enrich_list <- list()
    for(name in names(res_list)){
        enrich_list[[name]] <- list()
        for(direction in config$functional_enrichment$directions){
            enrich_list[[name]][[direction]] <- list()
            for(ont in names(config$functional_enrichment$ontologies)){
                key <- paste(name, direction, ont, sep=sep)
                enrich_list[[name]][[direction]][[ont]] <- enrich_list_flat[[key]]
            }
        }
    }
    return(enrich_list)
}

#' Function to collapse res_list names with ontologies
#'
#' Used for converting from nested form to flattened form.
#'
#' @param res_list list of DESeq2 results objects
#' @param config Config object
#' @param collapse character string to separate the res_list names
#'
#' @return vector of strings with collapsed res_list names
collapse_names <- function(res_list, config, sep='*'){
    names <- NULL
    for(comp in names(res_list)){
        for(ch in config$functional_enrichment$directions){
            for(ont in names(config$functional_enrichment$ontologies)){
                names <- c(names,
                           paste(comp, ch, ont, sep=sep))
            }
        }
    }
    names(names) <- names
    return(names)
}


#' Build contrast-specific enrichment backgrounds
#'
#' @param res_list Named list of results, each containing a `dds` key identifying
#'   its source object in `dds_list`.
#' @param dds_list Named list of DESeqDataSet objects.
#'
#' @return A list of gene ID vectors named by contrast, containing genes with
#'   non-zero raw counts in at least one sample of the source object.
make_enrichment_backgrounds <- function(res_list, dds_list) {
    universe_list <- lapply(names(res_list), function(name) {
        dds_name <- res_list[[name]]$dds
        if (!is.character(dds_name) || length(dds_name) != 1L ||
            is.na(dds_name) || !dds_name %in% names(dds_list)) {
            stop("Invalid source dds for contrast: ", name)
        }
        nonzero_genes(dds_list[[dds_name]])
    })
    names(universe_list) <- names(res_list)
    universe_list
}

#' Function to retrieve genes with non-zero raw counts in one or more samples
#'
#' @param dds DESeqDataSet object
#'
#' @return a vector containing gene IDs with raw counts are greater than 0 in one or more samples
nonzero_genes <- function(dds) {
    # Extract raw count matrix
    counts <- DESeq2::counts(dds, normalized=FALSE)

    # Subset IDs directly to preserve things like character(0) or single-gene
    # results.
    return(rownames(counts)[rowSums(counts) > 0])
}

# Keep track of the ranking column we use so we can record it in the results
gsea_ranking_column <- function(res, config) {
  result <- res$res
  is_lrt <- check_LRT(result)

  column <- config$functional_enrichment$ranking_column
  if (!is.null(column) &&
      (!is.character(column) || length(column) != 1L ||
       is.na(column) || !nzchar(column))) {
    stop("functional_enrichment$ranking_column must be a single column name")
  }
  if (is_lrt &&
      (is.null(column) || column %in% c("stat", "wald_stat", "log2FoldChange"))) {
    stop("GSEA on LRT results requires an explicit custom ranking_column; ",
         "LRT stat is unsigned and log2FoldChange is not the omnibus effect. ",
         "Use a separate Wald contrast for directional GSEA, supply a ",
         "custom ranking column, or switch to OR instead of GSEA.")
  }
  if (is.null(column)) {
    if ("stat" %in% colnames(result)) {
      column <- "stat"
    } else if ("wald_stat" %in% colnames(result)) {
      column <- "wald_stat"
    } else {
      stop("No stat or preserved wald_stat for GSEA. ",
           "Re-run make_results() or explicitly select ranking_column.")
    }
  }
  if (!column %in% colnames(result)) {
    stop("GSEA ranking column '", column, "' is missing. ",
         "Re-run make_results() to preserve Wald statistics, or select ",
         "functional_enrichment$ranking_column explicitly.")
  }
  column
}

# Build a GSEA ranking
gsea_ranked_genes <- function(res, config) {
  column <- gsea_ranking_column(res, config)
  result <- res$res
  genes <- result[[column]]
  if (!is.numeric(genes)) {
    stop("GSEA ranking column '", column, "' must be numeric")
  }
  ids <- rownames(result)
  if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    stop("GSEA requires non-empty, unique gene IDs in result rownames")
  }
  names(genes) <- ids
  genes <- genes[is.finite(genes)]
  if (length(genes) < 2L || length(unique(genes)) < 2L) {
    stop("GSEA requires at least two distinct finite ranking values; ",
         "the ranking is empty, too short, or all tied")
  }
  sort(genes, decreasing=TRUE)
}

#' All-in-one enrichment function.
#'
#' Designed to not require an orgdb, and instead requires dataframes of
#' term2gene and optionally term2name.
#'
#' @param res DESeq2 results object
#' @param TERM2GENE A data.frame, first column GO ID, second column gene name.
#'   It is assumed that the gene names are the same format as those in
#'   rownames(res).
#' @param TERM2NAME A data.frame, first column GO ID, second column description.
#' @param config Config object. Cutoffs and optional GSEA `ranking_column`
#'   are taken from `functional_enrichment` section of the config. GSEA
#'   defaults to ranking by `stat`, falling back to preserved `wald_stat` if
#'   that doesn't exist. The resolved column is recorded in the result's
#'   `params$ranking_column`.
#' @param direction One of "up", "down", or "changed". OR uses alpha and
#'   lfc_thresh from the config for Wald results. Detected LRT results allow
#'   only "changed"/"ch" and use adjusted p-values alone. Must be "changed" if
#'   kind is GSEA.
#' @param kind One of "OR" for overrepresentation or "GSEA" for gene set
#'   enrichment analysis.
#' @param universe background genes. If missing, all genes listed in the database 
#'   (e.g. TERM2GENE table) will be used as background. Ignored for GSEA.
#' @param ... Additional arguments are passed on to enricher() for kind="OR" or
#'   GSEA() for kind="GSEA".
#'
#' @return An enrichResults object from
enrich_test <- function(res, TERM2GENE, TERM2NAME, config, direction, kind='OR', universe, ...){

  if (is.null(config$main$lfc_thresh)){
    lfc_thresh <- 0
  } else {
    lfc_thresh <- config$main$lfc_thresh
  }

  if (kind == "OR"){
    genes <- get_sig(
      res$res,
      alpha=config$main$alpha,
      lfc_thresh=lfc_thresh,
      direction=direction,
      return_type="rownames"
    )

    e <- clusterProfiler::enricher(
      genes,
      TERM2GENE=TERM2GENE,
      TERM2NAME=TERM2NAME,
      pvalueCutoff=config$functional_enrichment$pvalueCutoff,
      qvalueCutoff=config$functional_enrichment$qvalueCutoff,
      universe=universe,
      ...
    )
  } else if (kind == "GSEA"){
    genes <- gsea_ranked_genes(res, config)

    e <- clusterProfiler::GSEA(
      genes,
      TERM2GENE=TERM2GENE,
      TERM2NAME=TERM2NAME,
      pvalueCutoff=config$functional_enrichment$pvalueCutoff,
      ...
    )

    # Store the ranking column in the results
    if (!is.null(e)) {
      e@params$ranking_column <- gsea_ranking_column(res, config)
    }

  } else {
    stop(paste0("Don't know how to handle enrichment type '", kind, "'."))
  }
  if (is.null(e)){
    return(e)
  }

  # portions of this copied and simplified from clusterProfiler::setReadable(),
  # but written here to avoid needing an orgdb. Also, comments added for
  # clarity.

  # keys are term IDs, values are lists of gene IDs.
  gc <- clusterProfiler::geneInCategory(e)

  # create a lookup of keytype -> label_column
  gn <- res$res[[config$annotation$label_column]]
  names(gn) <- rownames(res$res)

  # rebuild geneID column after ID conversion
  geneID <- lapply(gc, function(x){
                       paste0(gn[x], collapse='/')
            })

  # plug back into enrichResult
  eres <- e@result

  if (is(e, "gseaResult")){
    eres$core_enrichment <- unlist(geneID)
  } else {
    eres$geneID <- unlist(geneID)
  }
  e@gene2Symbol <- gn
  e@keytype <- config$annotation$label_column
  e@readable <- TRUE
  e@result <- eres
  return(e)
}


#' Get the MSigDB data for the organism provided in the config.
get_msigdb_df <- function(config){
  x <- msigdbr::msigdbr(config$annotation$genus_species)
  return(x)
}


#' Return a list of MSigDB gene sets, one per subcategory
#'
#' Note that the names of the list are concatenated gs_cat and gs_subcat, so
#' that there is a single unique key for each subcategory. We can't use just
#' subcategory because some categories (like "H") don't have subcategories.
#'
#' @param msigdb_df data.frame of MSigDB for the species, likely from
#'   get_msigdb_df() or msigdbr::msigdbr().
#'
#' @return List of dataframes, item per unique category+subcategory
#'   combination.
get_msigdb_term2gene_list <- function(msigdb_df){
  x <- msigdb_df %>%
    dplyr::mutate(geneset_key=paste(gs_cat, gs_subcat, sep="_") %>% stringr::str_replace("_$", "")) %>%
    dplyr::group_by(geneset_key)
  keys <- x %>% dplyr::group_keys()
  pieces <- x %>% dplyr::group_split()
  names(pieces) <- keys$geneset_key
  pieces <- lapply(
    pieces, function(x) {
      x %>%
        dplyr::distinct(gs_name, ensembl_gene) %>%
        as.data.frame
    }
  )
  return(pieces)
}

#' TERM2NAME for MSigDB
#'
#' @param msigdb_df data.frame of MSigDB for the species, likely from
#'   get_msigdb_df() or msigdbr::msigdbr().
get_msigdb_term2name <- function(msigdb_df){
  x <- msigdb_df %>% dplyr::distinct(gs_name, gs_description) %>% as.data.frame
  return(x)
}



#' Alternative implementation of get_go_term2gene, stored here for historical
#' comparison purposes.
get_go_term2gene_alt <- function(orgdb, keytype){
  kk <- keys(orgdb, keytype=keytype)
  goAnno <- AnnotationDbi::select(orgdb, keys=kk, keytype=keytype, columns=c("GOALL", "ONTOLOGYALL"))
  goAnno <- unique(goAnno[!is.na(goAnno[,1]), ])
  lst <- list(
      MF=goAnno %>% dplyr::filter(ONTOLOGYALL=="MF") %>% dplyr::select(GOALL, !!keytype),
      CC=goAnno %>% dplyr::filter(ONTOLOGYALL=="CC") %>% dplyr::select(GOALL, !!keytype),
      BP=goAnno %>% dplyr::filter(ONTOLOGYALL=="BP") %>% dplyr::select(GOALL, !!keytype)
  )
  return(lst)

}

#' Get the species name that works with the KEGG database
#'
#' The KEGG pathway needs the species name in a
#' specific format, e.g. for 'Homo sapiens' the
#' KEGG version would be 'hsa'.
#'
#' @param config Config object
#'
#' @return KEGG-compatible species name
get_kegg_species <- function(config){
    species <- config$annotation$genus_species
    species_split <- unlist(strsplit(species, "\\s+"))
    kegg_species <- paste0(tolower(substr(species_split[1],1,1)),
                           substr(species_split[2],1,2))
    return(kegg_species)
}

#' Get information only for the ontologies configured for enrichment
#'
#' @param config Config object.
#'
#' @return List of lists where top-level elements are ontology
#'      names. Each element is a list with TERM2GENE & TERM2NAME
#'      data frames
get_ontology_list <- function(config){

    ontologies <- names(config$functional_enrichment$ontologies)
    go_ontologies <- intersect(ontologies, c("MF", "CC", "BP"))
    msigdb_ontologies <- setdiff(ontologies, c(go_ontologies, "KEGG", "Reactome"))
    keytype <- config$annotation$keytype
    ontology_list <- list(term2gene=list(), term2name=list())

    # MSigDB-only analyses do not need an OrgDb. Reactome already uses Entrez IDs.
    if (length(go_ontologies) > 0 || "KEGG" %in% ontologies ||
        ("Reactome" %in% ontologies && keytype != "ENTREZID")){
      orgdb <- lcdbwf:::get_orgdb(config)
    }

    if (length(go_ontologies) > 0){
      # This is the method used by clusterProfiler internally. See
      # get_go_term2gene_alt for a different implementation.

      goterms <- AnnotationDbi::Ontology(GO.db::GOTERM)
      #  GO:0000001  GO:0000002  GO:0000003  GO:0000006  GO:0000007  GO:0000009
      #        "BP"        "BP"        "BP"        "MF"        "MF"        "MF"
      #  GO:0000010  GO:0000011  GO:0000012  GO:0000014  GO:0000015  GO:0000016
      #        "MF"        "BP"        "BP"        "MF"        "CC"        "MF"

      goterms <- goterms[goterms %in% go_ontologies]
      go2gene <- suppressMessages(
        AnnotationDbi::mapIds(
          orgdb, keys=names(goterms), column=keytype, keytype="GOALL",
          multiVals='list')
      )
      # $`GO:0000001`
      # [1] "FBgn0029891" "FBgn0004406" "FBgn0033690" "FBgn0261618"
      #
      # $`GO:0000002`
      #  [1] "FBgn0003116" "FBgn0263987" "FBgn0031359" "FBgn0032154" "FBgn0032154"
      #  [6] "FBgn0032154" "FBgn0004406" "FBgn0004406" "FBgn0040268" "FBgn0023171"
      # [11] "FBgn0286075" "FBgn0010438" "FBgn0010438" "FBgn0010438" "FBgn0039930"
      # [16] "FBgn0261618" "FBgn0004407" "FBgn0004407"

      goAnno <- stack(go2gene)
      #        values        ind
      # 1 FBgn0029891 GO:0000001
      # 2 FBgn0004406 GO:0000001
      # 3 FBgn0033690 GO:0000001
      # 4 FBgn0261618 GO:0000001
      # 5 FBgn0003116 GO:0000002
      # 6 FBgn0263987 GO:0000002

      colnames(goAnno) <- c(keytype, "GOALL")
      goAnno <- unique(goAnno[!is.na(goAnno[,1]), ])
      goAnno$ONTOLOGYALL <- goterms[goAnno$GOALL]

      # get GO descriptions
      go2name <- AnnotationDbi::select(GO.db::GO.db,
                      keys=keys(GO.db::GO.db, "GOID"),
                      c("GOID", "TERM"))

      # Split up the dataframe into a list, one per annotation.
      go2gene <- lapply(go_ontologies, function(ontology) {
        goAnno %>% dplyr::filter(ONTOLOGYALL==ontology) %>% dplyr::select(GOALL, !!keytype)
      })
      names(go2gene) <- go_ontologies
      # List of 3
      #  $ BP:'data.frame':	496387 obs. of  2 variables:
      #   ..$ GOALL  : Factor w/ 43558 levels "GO:0000001","GO:0000002",..: 1 1 1 1 2 2 2 2 2 2 ...
      #   ..$ ENSEMBL: chr [1:496387] "FBgn0029891" "FBgn0004406" "FBgn0033690" "FBgn0261618" ...
      #  $ CC:'data.frame':	129043 obs. of  2 variables:
      #   ..$ GOALL  : Factor w/ 43558 levels "GO:0000001","GO:0000002",..: 11 74 74 74 74 74 75 75 75 76 ...
      #   ..$ ENSEMBL: chr [1:129043] "FBgn0000579" "FBgn0004832" "FBgn0002707" "FBgn0028434" ...
      #  $ MF:'data.frame':	110434 obs. of  2 variables:
      #   ..$ GOALL  : Factor w/ 43558 levels "GO:0000001","GO:0000002",..: 6 6 7 7 10 10 10 10 10 10 ...
      #   ..$ ENSEMBL: chr [1:110434] "FBgn0037743" "FBgn0265174" "FBgn0037044" "FBgn0051005" ...

      # Subset each ontology used as a key in term2name to just the terms in
      # that ontology
      ontology_list <- list(term2gene=go2gene,
                            term2name=lapply(go2gene,
                              function(x) go2name %>% dplyr::filter(GOID %in% x$GOALL)))
      # List of 2
      #  $ term2gene:List of 3
      #   ..$ BP:'data.frame':  496387 obs. of  2 variables:
      #   .. ..$ GOALL  : Factor w/ 43558 levels "GO:0000001","GO:0000002",..: 1 1 1 1 2
      #  2 2 2 2 2 ...
      #   .. ..$ ENSEMBL: chr [1:496387] "FBgn0029891" "FBgn0004406" "FBgn0033690" "FBgn
      # 0261618" ...
      #
      # ...[snip]
      #
      #  $ term2name:List of 3
      #   ..$ BP:'data.frame':  7902 obs. of  2 variables:
      #   .. ..$ GOID: chr [1:7902] "GO:0000001" "GO:0000002" "GO:0000003" "GO:0000012"
      # ...
      #   .. ..$ TERM: chr [1:7902] "mitochondrion inheritance" "mitochondrial genome ma
      # intenance" "reproduction" "single strand break repair" ...
      #   ..$ CC:'data.frame':  1328 obs. of  2 variables:
      #   .. ..$ GOID: chr [1:1328] "GO:0000015" "GO:0000109" "GO:0000110" "GO:0000111"
      # ...

    }

    if ("KEGG" %in% ontologies){
      # download KEGG information
      kegg_species <- lcdbwf:::get_kegg_species(config)

      # NOTE: KEGG API changes breaks clusterProfiler enrichKEGG
      #       and download_KEGG functions pre v4.7.2. Using
      #       internal patched versions in its place here.
      #       Can switch back to clusterProfiler version later
      #       if needed, so leaving the alternate command here.
      #
      #kegg_list <- clusterProfiler::download_KEGG(kegg_species,
      #                            keyType='kegg')
      kegg_list <- get_KEGG_info(kegg_species)
      # List of 2
      #  $ term2gene:'data.frame':      8737 obs. of  2 variables:
      #   ..$ from: chr [1:8737] "dme00010" "dme00010" "dme00010" "dme00010" ...
      #   ..$ to  : chr [1:8737] "Dmel_CG10160" "Dmel_CG10202" "Dmel_CG10467" "Dmel_CG10
      # 924" ...
      #  $ term2name:'data.frame':      162 obs. of  2 variables:
      #   ..$ from: chr [1:162] "dme01100" "dme01200" "dme01210" "dme01212" ...
      #   ..$ to  : chr [1:162] "Metabolic pathways - Drosophila melanogaster (fruit fly
      # )" "Carbon metabolism - Drosophila melanogaster (fruit fly)" "2-Oxocarboxylic ac
      # id metabolism - Drosophila melanogaster (fruit fly)" "Fatty acid metabolism - Dr
      # osophila melanogaster (fruit fly)" ...


      term2gene <- kegg_list[['term2gene']]
      term2name <- kegg_list[['term2name']]

      # get pathway to gene ID mapping
      term2id <- NULL
      while(is.null(term2id)){
        term2id <- tryCatch(
          suppressMessages(
            AnnotationDbi::mapIds(
                orgdb, keys=term2gene[,2],
                column=keytype, keytype="ENTREZID",
                multiVals='first')
          ),
          error = function(e){ NULL }
        )
        #        45880         36649         38697         37130         32345
        #"FBgn0001258" "FBgn0033969" "FBgn0035679" "FBgn0034356" "FBgn0030525"

        # if null, convert IDs to 'ncbi-geneid' ('ENTREZID') first
        if(is.null(term2id)){
          idconv <- download_KEGG_db('ncbi-geneid', kegg_species,
                                     'conv')
          idconv[, 1] <- gsub('.+\\:', '', idconv[,1])
          idconv[, 2] <- gsub('.+\\:', '', idconv[,2])
          rownames(idconv) <- idconv[,1]

          term2gene[, 2] <- idconv[term2gene[,2], 2]
        }
      }

      term2gene[,2] <- term2id[term2gene[,2]]
      colnames(term2gene) <- c('KEGG', keytype)
      colnames(term2name) <- c('KEGG', 'Description')

      # So we've gone from kegg_list[['term2gene']]
      #       from           to
      # 1 dme00010 Dmel_CG10160
      # 2 dme00010 Dmel_CG10202
      # 3 dme00010 Dmel_CG10467

      # to term2gene
      #       KEGG     ENSEMBL
      # 1 dme00010 FBgn0001258
      # 2 dme00010 FBgn0033969
      # 3 dme00010 FBgn0035679

      # add kegg info to ontology_list
      ontology_list$term2gene[['KEGG']] <- term2gene
      ontology_list$term2name[['KEGG']] <- term2name

    }

    if ("Reactome" %in% ontologies){
      # Reactome, from reactome.db which contains all species. Pathway names look
      # like "Homo sapiens: Apoptosis", so use that prefix to filter by species.
      prefix <- paste0(config$annotation$genus_species, ': ')
      term2name <- AnnotationDbi::toTable(reactome.db::reactomePATHID2NAME)
      colnames(term2name) <- c('Reactome', 'Description')
      term2name <- term2name[startsWith(term2name$Description, prefix), ]
      term2name$Description <- sub(prefix, '', term2name$Description, fixed=TRUE)
      #           Reactome                                                     Description
      # 7316 R-DME-1971475 A tetrasaccharide linker sequence is required for GAG synthesis
      # 7317 R-DME-1369062                           ABC transporters in lipid homeostasis
      # 7318  R-DME-382556                          ABC-family proteins mediated transport
      # 7319  R-DME-418592                       ADP signalling through P2Y purinoceptor 1
      # 7320  R-DME-198323                       AKT phosphorylates targets in the cytosol
      # 7321  R-DME-198693                       AKT phosphorylates targets in the nucleus

      # reactome.db uses Entrez IDs; convert to keytype if needed
      term2gene <- AnnotationDbi::toTable(reactome.db::reactomePATHID2EXTID)
      colnames(term2gene) <- c('Reactome', 'ENTREZID')
      term2gene <- term2gene[term2gene$Reactome %in% term2name$Reactome, ]
      #            Reactome ENTREZID
      # 44145  R-DME-168249 10178796
      # 44146  R-DME-168256 10178796
      # 44147 R-DME-6798695 10178796
      # 64100  R-DME-109581   117294


      # Convert to the needed key, like Ensembl
      if (keytype != 'ENTREZID'){
        id_map <- suppressMessages(
          AnnotationDbi::select(orgdb, keys=unique(term2gene$ENTREZID),
                                keytype='ENTREZID', columns=keytype))
        term2gene <- merge(term2gene, id_map, by='ENTREZID')
      }
      term2gene <- unique(na.omit(term2gene[, c('Reactome', keytype)]))
      #        Reactome     ENSEMBL
      # 1  R-DME-168249 FBgn0261848
      # 2  R-DME-168256 FBgn0261848
      # 3 R-DME-6798695 FBgn0261848
      # 4  R-DME-109581 FBgn0278608

      ontology_list$term2gene[['Reactome']] <- term2gene
      ontology_list$term2name[['Reactome']] <- term2name

    }

    # Download MSigDB only when one of its collections is requested.
    # Keep the existing test-mode behavior of skipping MSigDB.
    if (length(msigdb_ontologies) > 0 && !isTRUE(config$toggle$test)){
      msigdb_df <- get_msigdb_df(config)
      collection_keys <- sub("_$", "", paste(msigdb_df$gs_cat, msigdb_df$gs_subcat, sep="_"))
      msigdb_df <- msigdb_df[collection_keys %in% msigdb_ontologies, , drop=FALSE]
      msigdb_term2gene_list <- get_msigdb_term2gene_list(msigdb_df)
      missing <- setdiff(msigdb_ontologies, names(msigdb_term2gene_list))
      if (length(missing) > 0){
        stop("Unknown MSigDB ontologies: ", paste(missing, collapse=", "))
      }
      msigdb_term2gene_list <- msigdb_term2gene_list[msigdb_ontologies]
      ontology_list$term2gene <- c(ontology_list$term2gene,
                                   msigdb_term2gene_list)

      # MSigDB term names are already descriptive; preserve NULL TERM2NAME.
      ontology_list$term2name <- c(ontology_list$term2name,
                                   lapply(msigdb_term2gene_list,
                                          function(x) NULL))
    }

    return(ontology_list)
}

#' Download KEGG info from API
#'
#' This function is a simplified version combining clusterProfiler
#' functions 'kegg_rest' & 'kegg_link' to reflect KEGG API
#' changes.
#'
#' @param target_db KEGG species db name, e.g. 'hsa' for human
#' @param source_db KEGG source db name, e.g. 'pathway'.
#' @param type type of information to download. Can be 'term2gene', 'term2name' or 'conv'
#'
download_KEGG_db <- function(target_db, source_db, type){
  if(type == 'term2gene') type <- 'link'
  else if(type == 'term2name') type <- 'list'
  else if(type == 'conv') type <- 'conv'
  else {
    stop('Unrecognized "type": must be "term2gene", "term2name" or "conv"')
  }

  # first get: pathway -> gene id mapping
  url <- paste("https://rest.kegg.jp", type,
                target_db, source_db, sep = "/")

  # download data to tempfile and save to data frame
  f <- tempfile()
  dl <- tryCatch(
          utils::download.file(url, quiet=TRUE,
                               method='libcurl',
                               destfile=f),
                 error = function(e) NULL
        )

  if (is.null(dl)) {
      message("Failed to download KEGG data.")
      return(NULL)
  }
  content <- readLines(f)
  content %<>% strsplit(., "\t") %>% do.call("rbind", .)
  res <- data.frame(from = content[, 1], to = content[, 2])

  # next get pathway -> pathway name mapping

  return(res)
}

#' Build annotation list from KEGG info
#'
#' This wrapper function downloads term -> gene & term -> name
#' mappings from KEGG and returns as a list of data frames.
#'
#' @param species KEGG species name, e.g. 'hsa'
#'
get_KEGG_info <- function(species){
  term2gene <- download_KEGG_db(species, 'pathway', 'term2gene')
  term2name <- download_KEGG_db('pathway', species, 'term2name')

  # clean up term2gene prefixes
  term2gene[, 'from'] <- gsub('.+\\:', '', term2gene[, 'from'])
  term2gene[, 'to'] <- gsub('.+\\:', '', term2gene[, 'to'])

  return(
    list(term2gene=term2gene,
         term2name=term2name)
  )
}


#' Convert "1/100" to 0.01.
#'
#' clusterProfiler report columns that are strings of numbers; this converts to
#' a fraction
#'
#' @param x Character vector to convert
get.frac <- function(x){
    y <- as.numeric(strsplit(x, '/')[[1]])
    return(y[[1]] / y[[2]])
}


#' Summarize and aggregate multiple GO results
#'
#' Convert a list of GO analysis results (one per ontology) to a single
#' dataframe, with additional label column filled in with `label` and with
#' a fraction column.
#'
#' @param ego List of clusterProfiler results objects
#' @param labels List of labels. For each name, a new column will be added and
#"        its contents will be the value
#'
#' @return dataframe
summarize.go <- function(ego, labels){
  lst <- list()
  for (name in names(ego)){
    d <- as.data.frame(ego[[name]])
    if (nrow(d) > 0){
      d$ontology <- name
      for (label in names(labels)){
        d[label] <- labels[[label]]
      }
      d$frac <- sapply(d$GeneRatio, get.frac)
    }
    lst[[name]] <- d
  }
  df <- do.call(rbind, lst)
  return(df)
}


#' Summarize KEGG results
#'
#' Summarize KEGG results and add `frac` and `label` columns
#'
#' @param ekg Results from clusterProfiler KEGG enrichment
#' @param label Attach this label to the "label" column
#'
#' @return Dataframe
summarize.kegg <- function(ekg, labels){
  d <- as.data.frame(ekg)
  if (nrow(d) > 0){
    d$ontology <- 'kegg'
    for (label in names(labels)){
      d[label] <- labels[[label]]
    }
    d$frac <- sapply(d$GeneRatio, get.frac)
  }
  return(d)
}

#' Split clusterProfiler output into one line per gene
#'
#' @param x Results from clusterProfiler. It is expected that the
#' clusterProfiler enrichment function was called with "readable=TRUE"
#'
#' @return data.frame with genes one per line instead of "/" separated in one
#' line. The rest of the original line is repeated for each gene.
#'
split.clusterProfiler.results <- function(x){
    df <- x@result
    # loop over all rows
    df.parse <- NULL
    for(k in 1:dim(df)[1]){
        g <- strsplit(as.character(df$geneID[k]), "/")[[1]]
        gg <- df[rep(k, length(g)),]
        gg$geneParse <- g
        if(is.null(df.parse)){
            df.parse <- gg
        } else {
            df.parse <- rbind(df.parse, gg)
        }
    }
    return(df.parse)
}


#' Writes out original and split clusterprofiler results
#'
#' @param res clusterProfiler results
#' @param cprof.folder Directory in which to save files. Will be created if needed.
#' @param Label to use for the results. Will generate a filename
#' cprof.folder/label.txt and cprof.folder/label_split.txt
#'
#' @return List of the two files that are created on disk.
write.clusterprofiler.results <- function(res, cprof.folder, label){
    dir.create(cprof.folder, showWarnings=FALSE, recursive=TRUE)
    filename.orig <- file.path(cprof.folder, paste0(label, '.tsv'))
    write.table(res, file=filename.orig, sep='\t', quote=FALSE, row.names=FALSE)
    filename.split <- file.path(cprof.folder, paste0(label, '_split.tsv'))
    res.split <- split.clusterProfiler.results(res)
    write.table(res.split, file=filename.split, sep='\t', quote=FALSE, row.names=FALSE)
    return(list(orig=filename.orig, split=filename.split))
}

#' Apply a function to a nested enrichResults list
#'
#' @param enrich_list Nested list. First level keys are results names. Second
#'   level keys are directions (up, down, changed). Third level keys are
#'   ontology labels ("ont").
#' @param func Function to apply to every identified enrichResult object
#' @param send_names If TRUE, `func` will also be provided with arguments for
#'   name, direction, and ont. This can be useful if the function needs to
#'   behave differently depending on the object.
#'
#' @return A list of the same shape (same nesting, same keys) but with the
#' "leaves" replaced with whatever `func` returns.
#' 
#' @details
#' The results from many functional enrichment runs across many contrasts can
#' be tedious to work with. This function can be used to apply a function to
#' each "leaf" enrichResults object in the list.
#'
#' The list is expected to have the structure:
#'
#'   list(
#'     contrast_name=list(
#'       direction=list(
#'         ontology_name=enrichResults)
#'       )
#'   )
#'
#' That is, `enrich_list[["ko.vs.wt"]][["up"]][["BP"]]` will get the GO
#' Biological Process enrichment results from the upregulated genes of contrast
#' "ko.vs.wt".
#'
enrich_list_lapply <- function(enrich_list, func, send_names=FALSE, ...){
  out <- list()
  for (name in names(enrich_list)){
    out[[name]] <- list()
    for (direction in names(enrich_list[[name]])){
      out[[name]][[direction]] <- list()
      for (ont in names(enrich_list[[name]][[direction]])){
        x <- enrich_list[[name]][[direction]][[ont]]
        if (send_names){
          out[[name]][[direction]][[ont]] <- func(x, name=name, direction=direction, ont=ont, ...)
        } else {
          out[[name]][[direction]][[ont]] <- func(x, ...)
        }
      }
    }
  }
  return(out)
}


#' Truncate the names of an enrichment results object
#'
#' @param obj DOSE::enrichResult object
#' @param truncate_to Max number of characters in a label
#'
#' @return enrichResult object with labels truncated
truncate <- function(obj, truncate_to){
  f <- function(x){
    if (nchar(x) > truncate_to){
      x <- paste0(substr(x, 1, truncate_to), '...')
    }
    return(x)
  }
  obj@result$Description <- sapply(obj@result$Description, f)
  obj@result$Description <- make.unique(obj@result$Description)
  return(obj)
}


#' Wrapper for enrichplot::dotplot
#'
#' @param enrich_res enrichResult object
#' @param config Config object
#' @param name, direction, ont These may be passed in when iterating over
#'   nested list of results
#' @param truncate_to Truncate labels to this long
dotplots <- function(enrich_res, config, name=NULL, direction=NULL, ont=NULL, truncate_to=50){
  if (!is.null(name)){
    title <- paste(name, direction, ont, sep=", ")
  } else {
    title <- ""
  }
  enrich_res <- truncate(enrich_res, truncate_to)
  p <- do.call(enrichplot::dotplot, c(enrich_res, config$plotting$dotplot_args)) +
    ggplot2::ggtitle(title) +
    ggplot2::theme(plot.title=ggplot2::element_text(hjust=0.5, size=15, face='bold'))
  return(p)
}

#' Wrapper for enrichplot::emapplot
#'
#' @param enrich_res enrichResult object
#' @param config Config object
#' @param name, direction, ont These may be passed in when iterating over
#'   nested list of results
#' @param truncate_to Truncate labels to this long
emapplots <- function(enrich_res, config, name=NULL, direction=NULL, ont=NULL, truncate_to=50){
  if (!is.null(name)){
    title <- paste(name, direction, ont, sep=", ")
  } else {
    title <- ""
  }
  enrich_res <- truncate(enrich_res, truncate_to)
  enrich_res <- enrichplot::pairwise_termsim(enrich_res)
  p <- do.call(enrichplot::emapplot, c(enrich_res, config$plotting$emapplot_args)) +
    ggplot2::ggtitle(title) +
    ggplot2::theme(plot.title=ggplot2::element_text(hjust=0.5, size=15, face='bold'))
  return(p)
}

#' Wrapper for enrichplot::cnetplot
#'
#' @param enrich_res enrichResult object
#' @param config Config object
#' @param name, direction, ont These may be passed in when iterating over
#'   nested list of results
#' @param truncate_to Truncate labels to this long
cnetplots <- function(enrich_res, config, name=NULL, direction=NULL, ont=NULL, truncate_to=50){
  if (!is.null(name)){
    title <- paste(name, direction, ont, sep=", ")
  } else {
    title <- ""
  }
  enrich_res <- truncate(enrich_res, truncate_to)
  p <- do.call(enrichplot::cnetplot, c(enrich_res, config$plotting$cnetplot_args)) +
    ggplot2::ggtitle(title) +
    ggplot2::theme(plot.title=ggplot2::element_text(hjust=0.5, size=15, face='bold'))
  return(p)
}

#' List keys for MSigDB that can be added to
#' config$functional_enrichment$ontologies
#"
#' @return List of keys using the same concatenation of gs_cat and gs_subcat
#'   that is used in the get_msigdb_term2gene_list function.
available_msigdb_keys <- function(){
  df <- msigdbr::msigdbr_collections() %>%
    as.data.frame %>%
    mutate(x=paste(gs_cat, gs_subcat, sep='_') %>% str_replace('_$', ''))
  return(df$x)
}
