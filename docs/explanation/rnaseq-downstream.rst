.. _exp-rnaseq-downstream:

.. _downstream-detailed:

How the downstream RNA-seq analysis is organized
================================================

After the RNA-seq Snakefile has produced counts, the analysis gets
project-specific: which samples to compare, which model to fit, whether to
drop an outlier, what to do with technical replicates. lcdb-wf handles this in
R Markdown files in :file:`workflows/rnaseq/downstream/` rather than in the
Snakefile, trying to balance two goals: as much as possible is set in
a config file, but the R code stays visible and editable.

The pieces
----------

:file:`rnaseq.Rmd` fits the models and tests the contrasts. The other
(optional) reports answer different questions about those same results:
:file:`functional-enrichment.Rmd` looks for gene sets associated with each
contrast, while :file:`gene-patterns.Rmd` groups genes by expression pattern
across samples. Both start from the :ref:`saved analysis objects
<ref-outputs-rnaseq-downstream>`, so neither has to fit the models again.

The three reports share settings and code:

:file:`config.yaml`
    :ref:`Analysis settings <ref-config-downstream>` shared across reports.

:file:`text.yaml`
    The explanatory text shown in the reports, kept out of the Rmd so the code
    stays short.

:file:`lib/lcdbwf`
    The reports load the helper package from disk with ``devtools::load_all()``.
    Edits don't require installation, but :ref:`cached chunks
    <howto-downstream-clear-cache>` won't pick them up until they run again.

Why a list of DESeq2 objects
----------------------------

Real projects rarely fit a single model. You may want the same contrast with
and without a suspicious sample, with featureCounts and with Salmon, or with
a batch term. Each variant is a separate DESeq2 object, and each needs the same
preparation (collapsing technical replicates, stripping gene versions).
Writing that out repeatedly is error-prone.

So :file:`rnaseq.Rmd` builds a *named list* of objects, ``dds_list``, from
short descriptions, using one function (``lcdbwf::make_dds()``) that applies
the config consistently. Each contrast then names the object it uses
(``dds_name='no_s4'``). Because the name travels with the results, the report,
the exported tables and Carnation can always show which samples and model
produced a given result.

Why one chunk per contrast
--------------------------

DESeq2 results can be slow to compute, so chunks are cached. If all
contrasts were in one cached chunk, editing any one of them would re-run all
of them. Putting each contrast in its own chunk keeps caching per contrast,
but then every later chunk would need to list every contrast chunk as
a dependency, and forgetting one gives incorrect output with no warning.

.. _assemble_variables:

The :ref:`chunk and variable naming rules <rules>` let ``assemble_variables``
discover the contrast chunks with ``knitr::all_labels()`` and depend on them
automatically. It collects their results into an ordered list (``res_list``)
and attaches gene annotations. The plots, tables and optional reports all
use that list, so a new contrast only needs one new chunk.

Caching and the config
----------------------

knitr includes chunk options in the cache key. Passing a plotting setting as
a chunk option lets a plot change without rerunning a contrast, for example. In
contrast, ``cache_inputs`` adds shared inputs to every later chunk: changing
the sample table, for example, can affect every model. See
:ref:`howto-downstream-clear-cache` for what knitr tracks and when to
clear the cache manually.

What :file:`rnaseq.Rmd` does, chunk by chunk
--------------------------------------------

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Chunk
     - Purpose
   * - ``global_options``
     - General knitr options.
   * - ``lcdbwf``, ``libraries``, ``config``
     - Load the helper package, libraries, :file:`config.yaml` and
       :file:`text.yaml`; set up parallelization.
   * - ``coldata_setup``
     - Read the sample table into ``colData``. Edit here to add columns or set
       factor levels.
   * - ``cache_inputs``
     - Set the count file paths and add inputs and import settings to the
       cache key of every later chunk.
   * - ``dds_initial``
     - An object with design ``~1`` and its variance-stabilized counts
       (``blind=TRUE``), used only for QC. If ``collapse_by`` is set, also
       the variance-stabilized counts before collapsing.
   * - ``sample_heatmap``, ``pca``, ``sizefactors``
     - QC: sample-distance heatmap, PCA per ``covariates_for_plots`` column
       (before and after collapsing, if ``collapse_by`` is set), size factors.
   * - ``dds_list``
     - The objects used for testing (:ref:`howto-downstream-dds-list`).
   * - ``dds_diagnostics``
     - Dispersion plots, colData and design matrix for each object.
   * - ``results_*``
     - One contrast each (:ref:`howto-downstream-contrasts`).
   * - ``assemble_variables``
     - Build ``res_list`` (above).
   * - ``summary``, ``reportresults``, ``upsetplots``
     - Summary table, per-contrast tabs (MA plot, volcano plot, p-value
       distribution), UpSet plots of the overlap between contrasts.
   * - ``write_output``, ``combined_rds``
     - Export :ref:`tables and R objects <ref-outputs-rnaseq-downstream>`.

.. _lowcounts:

Why not filter out low-count genes?
-----------------------------------

DESeq2 already deals with low counts. Independent filtering sets the adjusted
p-value to ``NA`` for genes whose counts are too low to reach significance,
and fold-change shrinkage pulls the log2 fold changes of low-count genes
towards zero, so a 4-vs-1 read difference doesn't look as impressive as
2000-vs-500. As a result, among genes passing the FDR threshold the shrunken
log2 fold change is a reasonable way to rank candidates.

Adding an arbitrary count or fold-change cutoff on top can interfere with
those models and introduces a choice that is hard to justify, so the
downstream analysis doesn't do it by default.

Glossary
--------

.. glossary::

   colData
      The sample metadata: the workflow's sample table, read in by
      :file:`rnaseq.Rmd` and possibly modified there.

   dds
      A DESeq2 ``DESeqDataSet`` object.

   dds_list
      A named list of dds objects, from the ``dds_list`` chunk.

   vsd
      Variance-stabilized counts, used for PCA, heatmaps and gene patterns.

   res_list
      A named list with one item per contrast. Each item is a list with
      ``res`` (the DESeq2 results), ``dds`` (the name of the object in
      ``dds_list``) and ``label`` (a description). Used by the ``lcdbwf``
      functions, the follow-on Rmd files and Carnation.

.. seealso::

  - :doc:`/tutorials/rnaseq-downstream`
  - :doc:`/how-to/downstream/index`
