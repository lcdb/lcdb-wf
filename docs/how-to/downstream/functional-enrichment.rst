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

1. Edit the ``functional_enrichment`` section in :file:`config.yaml`. Keep both
   methods in the supplied config to compare them, or start with
   a :ref:`single-method example <howto-enrichment-examples>`. Use OR to test
   a set of selected genes, or GSEA to test a ranked list even when few
   individual genes are significant.

2. Keep only the gene sets you need under ``functional_enrichment: ontologies``.
   Each extra ontology adds work for every contrast. Use MSigDB collections
   with care outside human studies: genes are mapped through orthologs.
   See :ref:`ref-config-downstream-functional-enrichment` for supported
   keys, cutoffs and ranking options.

3. For OR, check that the background represents the genes you could have
   detected. For a targeted panel, use the
   :ref:`custom background example <howto-enrichment-background>`.

4. Render the report:

   .. code-block:: bash

       cd workflows/rnaseq/downstream
       conda activate ../../../env-r
       Rscript -e "rmarkdown::render('functional-enrichment.Rmd')"

5. Open :file:`functional-enrichment.html` to inspect the dotplots,
   enrichment maps and gene-concept networks. To inspect a result in R,
   index ``enrich_list`` by method, contrast, direction and ontology.
   For example, if you ran both methods on ``treated_vs_control`` with
   GO Biological Process (``BP``), use ``changed`` for the GSEA direction:

   .. code-block:: r

       obj <- readRDS("combined-raw.Rds")
       obj$enrich_list$OR$treated_vs_control$up$BP
       obj$enrich_list$GSEA$treated_vs_control$changed$BP

   To apply the configured cutoffs to saved OR results, use
   ``as.data.frame()`` rather than reading the full ``@result`` slot.
   In :ref:`Carnation <howto-downstream-carnation>`, look for the method
   and contrast together, e.g. ``"OR: treated_vs_control"``.

.. _howto-enrichment-examples:

Example configurations
----------------------

Each of these examples is a complete ``functional_enrichment`` section for
:file:`workflows/rnaseq/downstream/config.yaml`.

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

Keep only the empty ``GSEA:`` entry to use the default ranking. The OR
background and ``qvalueCutoff`` settings have no effect here:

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

.. _howto-enrichment-background:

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

The report includes likelihood ratio test (LRT) contrasts automatically.
An LRT tests for an effect, not its direction, so look under ``changed``
rather than ``up`` or ``down``. The default GSEA ranking puts the strongest
evidence first.

If you change the ranking, check the :ref:`score type
<ref-config-downstream-functional-enrichment>` too. Don't rank by raw
``pvalue``: descending order would put the least significant genes first.
For a p-value-based ranking, use a custom ``-log10(pvalue)`` column and handle
zero p-values explicitly. LRT contrasts already default to ``score_type: pos``,
which suits this ranking; for Wald contrasts, set it explicitly.

To run only selected contrasts in R, build backgrounds for that same
subset. This assumes ``res_list``, ``dds_list``, ``ontology_list`` and
``config`` are already loaded:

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
node for best speed.

.. seealso::

  - :doc:`/how-to/downstream/gene-patterns`
  - :doc:`/explanation/rnaseq-downstream`
