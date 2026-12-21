.. _howto-downstream-functional-enrichment:

.. _functional-enrichment:

Run functional enrichment
=========================

:file:`workflows/rnaseq/downstream/functional-enrichment.Rmd` tests the
tests each contrast for enrichment of GO, KEGG, Reactome and/or MSigDB gene
sets, using overrepresentation analysis (OR, ``clusterProfiler::enricher()``)
and gene set enrichment analysis (GSEA, ``clusterProfiler::GSEA()``).

Prerequisites
-------------

- :file:`rnaseq.Rmd` has been rendered, so :file:`combined-raw.Rds` exists
  (:ref:`howto-downstream-render`).
- ``annotation: genus_species`` and ``annotation: keytype`` are set correctly
  in :file:`config.yaml`.
- Internet access, the first time for the OrgDb and each time for KEGG (which
  is downloaded from the KEGG API).

Steps
-----

1. Choose the gene sets in ``functional_enrichment: ontologies``
   (:ref:`ref-config-downstream-functional-enrichment`). Delete the ones you
   don't want; each extra ontology adds run time for every contrast and
   direction.

   .. code-block:: yaml

       functional_enrichment:
         ontologies:
           "BP": "GO Biological Process"
           "KEGG": "KEGG Pathways"
           "H": "MSigDB hallmark gene sets"

   MSigDB collections are human; for other organisms they're mapped through
   orthologs. List the available keys with
   ``lcdbwf:::available_msigdb_keys()`` in R.

2. Configure methods under ``functional_enrichment: methods``. The supplied
   configuration enables both OR and GSEA:

   .. code-block:: yaml

       methods:
         OR:
           directions: [up, down, changed]
         GSEA:
           ranking_column: null

   Configure how you want to report terms by setting a significance threshold.
   ``pvalueCutoff`` applies to both OR and GSEA; ``qvalueCutoff`` applies only
   to OR. These are passed to clusterProfiler and affect saved results, tables
   and plots. Set both to ``1`` to retain terms regardless of significance,
   which can be helpful for seeing trends in the terms even if not significant.

   Remove/comment out a method entry to disable it.

   For OR, use ``methods: OR: directions`` to select ``up``,
   ``down``, and/or ``changed``. Gene selection uses ``main: alpha``
   and ``main: lfc_thresh``.

   GSEA has no direction setting. It ranks all finite scores and reports
   positive and negative normalized enrichment scores in one result,
   without significance or fold-change filtering. It does not use the OR
   background settings.

   Leave ``GSEA:`` empty or set ``methods: GSEA: ranking_column: null``
   to rank by ``stat`` when present, or ``wald_stat`` otherwise. To select
   a column explicitly, set ``ranking_column`` to its name. Each result
   records the selected column in ``result@params$ranking_column``.

3. Choose the background (``limit_background_genes``). The default,
   ``exclude_zero_in_all``, uses genes with at least one read in the dds
   object behind each contrast. To supply your own, set it to ``no_filter``
   and assign ``universe_list`` in the ``background_prep`` chunk: a named list
   with one vector of gene IDs per name in ``enrichment_results`` (the
   report's Wald-only subset of ``res_list``).

4. Render:

   .. code-block:: bash

       cd workflows/rnaseq/downstream
       conda activate ../../../env-r
       Rscript -e "rmarkdown::render('functional-enrichment.Rmd')"

   This writes :file:`functional-enrichment.html`, with a dotplot, enrichment
   map and gene-concept network for each method, contrast, direction and ontology, and
   adds ``enrich_list`` to :file:`combined-raw.Rds` and the enrichment results
   to :file:`combined.Rds`. Results in ``enrich_list`` are nested by method,
   contrast, direction, and ontology. Application entries in
   :file:`combined.Rds` use method-prefixed names and retain their source
   contrast in the ``res`` field.

.. _howto-enrichment-lrt:

Use the helpers with LRT results
--------------------------------

The report excludes LRT contrasts, because LRT results do not have a logical
up/down or obvious ranking metric. You can handle this manually by using
``lcdbwf:::run_enricher()`` or ``lcdbwf:::enrich_test()``:

- For OR, select only ``changed``. LRT gene selection uses adjusted p-values
  alone, ignoring the fold-change threshold. ``up`` and ``down`` are not
  supported because an omnibus LRT has no single direction.
- For GSEA, set ``methods: GSEA: ranking_column`` explicitly. Choose a
  appropriate ranking; an unsigned LRT statistic does not
  have the signed interpretation of a Wald statistic. For an unsigned
  ranking (say, pvalue), call ``enrich_test(..., kind="GSEA",
  scoreType="pos")`` to pass the appropriate scoring option to clusterProfiler.
- Supply backgrounds named to match exactly the results passed to
  ``run_enricher()``, not the full report results if you selected a subset.

For example:

.. code-block:: r

   lrt_results <- res_list[c("lrt_time", "lrt_treatment")]
   lrt_backgrounds <- universe_list[names(lrt_results)]

   lrt_enrich_list <- lcdbwf:::run_enricher(
       res_list = lrt_results,
       ontology_list = ontology_list,
       config = config,
       universe_list = lrt_backgrounds
   )

Adjust the plots
----------------

The ``plotting: dotplot_args``, ``emapplot_args`` and ``cnetplot_args``
sections are passed to the ``enrichplot`` functions, e.g. ``showCategory`` sets
how many terms are shown (:ref:`ref-config-downstream-plotting`).

Skip enrichment
---------------

To skip functional enrichment, do not render
:file:`functional-enrichment.Rmd`. The main RNA-seq report and gene-pattern
report can be rendered without it. Existing enrichment results in the
combined RDS files are not removed simply by skipping this report.

Speed it up
-----------

Enrichment runs once per method × contrast × direction × ontology, so it can be slow.
The ``ontology_prep``, ``background_prep`` and ``enrich`` chunks are cached
separately, so changing a contrast doesn't trigger a re-download of the annotations. Enable
``parallel`` (:ref:`ref-config-downstream-parallel`) and render on a compute
node (:ref:`howto-downstream-render`).

.. seealso::

  - :doc:`/how-to/downstream/gene-patterns`
  - :doc:`/reference/config/downstream`
  - :doc:`/explanation/rnaseq-downstream`
