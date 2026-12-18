#' Build tabbed output for results
#'
#' This function outputs the RMarkdown and plots for building nested tabs for
#' each set of results. Make sure this is called within a `results="asis"`
#' chunk.
#'
#' @param res_list List of results objects
#' @param dds_list List of dds objects
#' @param config Config object. Use config$plotting$diagnostics_results_names
#'   to configure which results names (default is all). Use
#'   config$toggle$results_diagnostics to enable/disable diagnostics.
#' @param text Text config object. text$results_plots is the relevant section used by this function.
#'
#' @return NULL, but creates the plots and tabs as a side effect.
build_results_tabs <- function(res_list, dds_list, config, text){

  # Default to no diagnostics
  diagnostics_names <- c()

  # If diagnostics are toggled on, then default running them on all results
  # names. Otherwise restrict to what was provided.
  if (config$toggle$results_diagnostics){
    if (
        is.null(config$plotting$diagnostics_results_names) ||
          length(config$plotting$diagnostics_results_names) == 0){
      diagnostics_names <- names(res_list)
    } else {
      diagnostics_names <- config$plotting$diagnostics_results_names
    }
  }

  # Make a list to store the plot objects for testing
  plots <- list()

  for (name in names(res_list)){
    dds_i <- dds_list[[res_list[[name]][['dds']] ]]
    res_i <- res_list[[name]][['res']]
    label <- res_list[[name]][['label']]
    # Does this contrast contain LRT?
    contains_LRT <- check_LRT(res_i)
    plots[[name]] <- list()
    genes_to_label <- lcdbwf:::genes_to_label(res_i, n=5, config)
    lcdbwf:::mdcat('## ', label, ' {.tabset}')

    # TODO:
    # https://hdgitappip01.nichd.nih.gov/bspc/core/labeled-ma-plot/-/blob/master/plotMA.label.R
    # is the latest version

    lcdbwf:::mdcat('### M-A plot')
    lcdbwf:::folded_markdown(text$results_plots$ma, "Help")
    # If any contrasts contain LRT, print the source of LFC
    # and p values above MA & Volcano plots
    if (contains_LRT) {
      mdcat("LRT log2FoldChange values have been set to 0")
    }
    p <- lcdbwf:::plotMA_label(
      res_i,
      genes_to_label=genes_to_label,
      label_column=config$annotation$label_column)
    print(p)
    plots[[name]]$ma_plot <- p

    lcdbwf:::mdcat('### Volcano plot')
    lcdbwf:::folded_markdown(text$results_plots$volcano, "Help")
    if (contains_LRT) {
      mdcat("LRT log2FoldChange values have been set to 0")
    }

    p <- lcdbwf:::plot_volcano_label(
      res_i,
      genes_to_label=genes_to_label,
      label_column=config$annotation$label_column)
    print(p)
    plots[[name]]$volcano_plot <- p

    lcdbwf:::mdcat('### P-value distribution')
    lcdbwf:::folded_markdown(text$results_plots$pval_hist, "Help")
    p <- lcdbwf:::pval_hist(res_i)
    print(p)
    plots[[name]]$pval_hist_plot <- p

    if (config$toggle$results_diagnostics){
    p <-  lcdbwf:::results_diagnostics(res=res_i, dds=res_list[[name]]$dds, name=name, config=config, text=text)
    plots[[name]]$diag_plots_list <- p
    }
  }
  return(plots)
}

#' Check for LRT in a results object's metadata
#' @param res_i DESeqResults object, or a data.frame without test provenance.
#' @return TRUE for detected LRT results, FALSE otherwise.
check_LRT <- function(res_i) {
  if (!is(res_i, "DESeqResults")) return(FALSE)
  test <- S4Vectors::metadata(res_i)$test
  if (identical(test, "LRT")) return(TRUE)
  if (identical(test, "Wald")) return(FALSE)
  descriptions <- S4Vectors::mcols(res_i)$description
  # Backwards compatibility from before metadata$test was recorded
  any(grepl("LRT|likelihood ratio", descriptions, ignore.case=TRUE))
}
