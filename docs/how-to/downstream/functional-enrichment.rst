.. _howto-downstream-functional-enrichment:

.. _functional-enrichment:

Run functional enrichment
=========================

:file:`workflows/rnaseq/downstream/functional-enrichment.Rmd` tests the
significant genes of each contrast for over-representation in GO, KEGG,
Reactome and/or MSigDB gene sets, using ``clusterProfiler::enricher()``.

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

2. Choose which genes to test:

   The default method is ``kind: "OR"``. For ranked gene set enrichment, set
   ``kind: "GSEA"`` and ``directions: [changed]`` under
   ``functional_enrichment``. GSEA ranks all finite scores and reports
   positive and negative normalized enrichment scores in one result. It
   ignores ``alpha``, ``lfc_thresh``, ``qvalueCutoff`` and the background
   option in step 3.

   Leave ``ranking_column: null`` to rank by the final signed ``stat`` column
   when present, reflecting the test reported in the final results. Some
   shrinkage methods remove ``stat``, in which case GSEA falls back to
   a default of ``wald_stat``, the original statistic preserved by
   ``make_results()`` before shrinkage. To always use the original test, set
   ``ranking_column: wald_stat``; to prioritize effect size, set
   ``ranking_column: log2FoldChange`` (using shrunken effects when available).

   Each GSEA result records the resolved column in
   ``result@params$ranking_column``, including when selected automatically.

   For LRT, the statistic is unsigned and we set LRT log2 fold changes to 0 by
   convention. You could provide a custom column, or use overrepresentation
   (OR) instead of GSEA.

   For overrepresentation:

   - ``main: alpha`` and ``main: lfc_thresh`` set the adjusted p-value and
     log2 fold change cutoffs (:ref:`ref-config-downstream-main`).
   - ``functional_enrichment: directions`` selects ``up``, ``down`` and/or
     ``changed``.

   If any contrast uses an LRT, set ``directions: [changed]``. LRT gene
   selection uses only ``padj < main: alpha``, ignoring the fold-change
   threshold and the zeroed fold changes. Directional LRT requests fail
   explicitly rather than returning an empty gene set. Directions are
   currently global, so mixed Wald/LRT runs use ``changed`` for every
   contrast; Wald contrasts still apply their fold-change threshold.

3. Choose the background (``limit_background_genes``). The default,
   ``exclude_zero_in_all``, uses genes with at least one read in the dds
   object behind each contrast. To supply your own, set it to ``no_filter``
   and assign ``universe_list`` in the ``background_prep`` chunk: a named list
   with one vector of gene IDs per name in ``res_list``.

4. Render:

   .. code-block:: bash

       cd workflows/rnaseq/downstream
       conda activate ../../../env-r
       Rscript -e "rmarkdown::render('functional-enrichment.Rmd')"

   This writes :file:`functional-enrichment.html`, with a dotplot, enrichment
   map and gene-concept network for each contrast, direction and ontology, and
   adds ``enrich_list`` to :file:`combined-raw.Rds` and the enrichment results
   to :file:`combined.Rds`.

Adjust the plots
----------------

The ``plotting: dotplot_args``, ``emapplot_args`` and ``cnetplot_args``
sections are passed to the ``enrichplot`` functions, e.g. ``showCategory`` sets
how many terms are shown (:ref:`ref-config-downstream-plotting`).

Skip enrichment
---------------

Set ``toggle: functional_enrichment: FALSE`` to skip the enrichment chunks,
for example while testing the rest of the pipeline.

Speed it up
-----------

Enrichment runs once per contrast × direction × ontology, so it can be slow.
The ``ontology_prep``, ``background_prep`` and ``enrich`` chunks are cached
separately, so changing a contrast doesn't re-download the gene sets. Enable
``parallel`` (:ref:`ref-config-downstream-parallel`) and render on a compute
node (:ref:`howto-downstream-render`).

.. seealso::

  - :doc:`/how-to/downstream/gene-patterns`
  - :doc:`/reference/config/downstream`
  - :doc:`/explanation/rnaseq-downstream`
