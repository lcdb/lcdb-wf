.. _howto-downstream-functional-enrichment:

.. _functional-enrichment:

Run functional enrichment
=========================

:file:`workflows/rnaseq/downstream/functional-enrichment.Rmd` tests each
contrast for enrichment of GO, KEGG, Reactome and/or MSigDB gene sets, using
overrepresentation analysis (OR, ``clusterProfiler::enricher()``) or gene set
enrichment analysis (GSEA, ``clusterProfiler::GSEA()``).

Prerequisites
-------------

- :file:`rnaseq.Rmd` has been rendered, so :file:`combined-raw.Rds` exists
  (:ref:`howto-downstream-render`).
- ``genus_species`` and ``annotation: keytype`` are set correctly
  in :file:`config.yaml`.
- Internet access, the first time for the OrgDb and each time for KEGG (which
  is downloaded from the KEGG API).

Steps
-----

1. Choose the gene sets in ``functional_enrichment: ontologies``
   (:ref:`ref-config-downstream-functional-enrichment`). Delete the ones you
   don't want -- each extra ontology adds run time for every contrast and
   direction.

   .. code-block:: yaml

       functional_enrichment:
         ontologies:
           "BP": "GO Biological Process"
           "KEGG": "KEGG Pathways"
           "H": "MSigDB hallmark gene sets"

   MSigDB collections are for human; for other organisms they're mapped through
   orthologs so use with caution. List the available keys with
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
   to OR. Despite its name, ``pvalueCutoff`` is applied to adjusted p-values as
   well as raw ones. Set both to ``1`` to report terms regardless of
   significance, which can be helpful for seeing trends in the terms even if not
   significant.

   The cutoffs affect tables and plots for both methods, but saved results
   differ. GSEA results don't include terms that fail the cutoff. OR results keep
   all tested terms in the ``@result`` slot; use ``as.data.frame()`` on the
   result object to get only the terms that pass.

   Disable a method by removing/commenting it out.

   For OR, use ``methods: OR: directions`` to select ``up``,
   ``down``, and/or ``changed``. Gene selection uses ``main: alpha``
   and ``main: lfc_thresh`` for Wald contrasts. LRT contrasts use
   ``changed`` only, selected by adjusted p-value without a fold-change threshold.

   Unlike OR, GSEA has no direction setting. It ranks all (finite) scores and
   reports positive and negative normalized enrichment scores for Wald
   contrasts, without significance or fold-change filtering. It does not use
   the OR background settings.

   Leave ``GSEA:`` empty or set ``methods: GSEA: ranking_column: null`` to use
   the default behavior, which is to rank by ``stat`` when present (or
   ``wald_stat`` otherwise) for Wald results. LRT contrasts default to ``stat``
   only. To select a column explicitly, set ``ranking_column`` to its name.
   Leave ``score_type`` null for automatic scoring: ``std`` for Wald, which is
   signed and therefore can be used for postive/negative ranking; and ``pos``
   for LRT because it is not directional. Explicit values override these
   defaults. Whatever the choice, the respective results will record the
   selected column and scoring in ``result@params$ranking_column`` and
   ``result@params$score_type``.

3. Choose the background  with ``limit_background_genes``. The default,
   ``exclude_zero_in_all``, uses genes with at least one read in the dds
   object used for the respective contrast. To supply your own background list,
   set ``limit_background_genes`` to ``no_filter`` and assign ``universe_list``
   in the ``background_prep`` chunk. This should be a named list with one
   vector of gene IDs per name in ``enrichment_results`` (all contrasts in
   ``res_list`` by default).

4. Render:

   .. code-block:: bash

       cd workflows/rnaseq/downstream
       conda activate ../../../env-r
       Rscript -e "rmarkdown::render('functional-enrichment.Rmd')"

   This creates or updates three files:

   - :file:`functional-enrichment.html`: the report. For each combination of
     method, contrast, direction and ontology, it has a dotplot, an enrichment
     map and a gene-concept network.
   - :file:`combined-raw.Rds`: ``enrich_list`` is added, which has the full
     clusterProfiler results. This is useful for further work in R.
   - :file:`combined.Rds`: also adds ``enrich_list``, and then is converted for use in
     Carnation (:ref:`howto-downstream-carnation`).

   To get a single result from ``enrich_list`` you can index by method,
   contrast, direction and ontology (in that order). GSEA results are always
   stored under the direction ``changed``. For example:

   .. code-block:: r

       obj <- readRDS("combined-raw.Rds")
       obj$enrich_list$OR$treated_vs_control$up$BP
       obj$enrich_list$GSEA$treated_vs_control$changed$BP

   In :file:`combined.Rds`, the method and contrast are joined into one name,
   such as ``"OR: treated_vs_control"``. This is the name to look for in
   Carnation.

.. _howto-enrichment-examples:

Example configurations
----------------------

Each of these examples is a complete ``functional_enrichment`` section for
:file:`workflows/rnaseq/downstream/config.yaml`. See
:ref:`ref-config-downstream-functional-enrichment` for all the options.

Quick first look
~~~~~~~~~~~~~~~~

One small set of gene sets and one method, with up- and downregulated genes
tested together. This is the fastest to run:

.. code-block:: yaml

    functional_enrichment:
      pvalueCutoff: 1
      qvalueCutoff: 1
      ontologies:
        "H": "MSigDB hallmark gene sets"
      methods:
        OR:
          directions: [changed]
      limit_background_genes: "exclude_zero_in_all"

Only significant terms, up and down separately
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The cutoffs here filter the *terms* that are reported. The *genes* that go into
the test are controlled separately, by ``alpha`` and ``lfc_thresh`` in the
``main`` section:

.. code-block:: yaml

    functional_enrichment:
      pvalueCutoff: 0.05
      qvalueCutoff: 0.2
      ontologies:
        "BP": "GO Biological Process"
        "Reactome": "Reactome Pathways"
      methods:
        OR:
          directions: [up, down]
      limit_background_genes: "exclude_zero_in_all"

GSEA only
~~~~~~~~~

GSEA uses all genes, so it can help when few genes are individually
significant. An empty ``GSEA:`` entry like the below example enables GSEA and
uses the default ranking (the test statistic). ``qvalueCutoff`` and
``limit_background_genes`` don't affect GSEA:

.. code-block:: yaml

    functional_enrichment:
      pvalueCutoff: 0.05
      qvalueCutoff: 1
      ontologies:
        "BP": "GO Biological Process"
        "KEGG": "KEGG Pathways"
      methods:
        GSEA:
      limit_background_genes: "exclude_zero_in_all"

Custom background genes
~~~~~~~~~~~~~~~~~~~~~~~

Use this when only some genes could have been detected, for example with a
targeted panel. Set ``limit_background_genes`` to ``no_filter``:

.. code-block:: yaml

    functional_enrichment:
      pvalueCutoff: 1
      qvalueCutoff: 1
      ontologies:
        "BP": "GO Biological Process"
      methods:
        OR:
          directions: [up, down, changed]
      limit_background_genes: "no_filter"

Then, in the ``background_prep`` chunk of :file:`functional-enrichment.Rmd`,
replace ``universe_list <- NULL``. This example uses the same background for
every contrast, read from a file with one gene ID per line. But this same
mechanism can be used for custom backgrounds for each entry in ``res_list``.
The IDs must be the same type as in the results (``annotation: keytype``):

.. code-block:: r

    panel_genes <- readLines("panel-genes.txt")
    universe_list <- lapply(enrichment_results, function(x) panel_genes)

If you leave ``universe_list`` as ``NULL``, the background is all genes in each
annotation database.

.. _howto-enrichment-lrt:

Use LRT results
---------------

The report includes LRT contrasts automatically, alongside Wald contrasts.
Defaults are determined per contrast as follows:

- For OR, ``run_enricher()`` uses only ``changed``, regardless of the configured
  directions (since "up" and "down" don't make sense for LRT). LRT gene
  selection uses adjusted p-values alone, ignoring the fold-change threshold.
- For GSEA, the defaults are ``ranking_column: stat`` (the LRT statistic) and
  ``score_type: pos``. High statistics mean stronger evidence for the effect
  tested by the full-versus-reduced model.
- Explicit GSEA ranking and score-type settings take precedence. If you choose
  a custom ranking, select an appropriate score type too. Don't rank by raw
  ``pvalue``, because genes are ranked from high to low, so that would put the
  least significant first. A p-value-based alternative is a custom
  ``-log10(pvalue)`` column with appropriate handling of zero p-values.
- Custom background lists must match exactly the results passed to
  ``run_enricher()``.

To run only a selected subset manually, use the helpers below. This assumes
``res_list``, ``dds_list``, ``ontology_list`` and ``config`` are already loaded:

.. code-block:: r

   lrt_results <- res_list[c("lrt_time", "lrt_treatment")]
   lrt_backgrounds <- lcdbwf:::make_enrichment_backgrounds(lrt_results, dds_list)

   # Enable OR only for this manual run by patching a copy of the config.
   lrt_config <- config
   lrt_config$functional_enrichment$methods <- list(OR = list(directions = "changed"))

   lrt_enrich_list <- lcdbwf:::run_enricher(
       res_list = lrt_results,
       ontology_list = ontology_list,
       config = lrt_config,  # provide the patched config here
       universe_list = lrt_backgrounds
   )

The results are in ``lrt_enrich_list$OR$lrt_time$changed``, with one entry per
ontology.

To run GSEA as well, add it to ``methods`` in the patched config:

.. code-block:: r

   lrt_config$functional_enrichment$methods <- list(
       OR = list(directions = "changed"),
       GSEA = list(ranking_column = NULL, score_type = NULL)
   )

The GSEA results are then in ``lrt_enrich_list$GSEA$lrt_time$changed``.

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
node (:ref:`howto-downstream-render`) for best speed/

.. seealso::

  - :doc:`/how-to/downstream/gene-patterns`
  - :doc:`/reference/config/downstream`
  - :doc:`/explanation/rnaseq-downstream`
