.. _ref-config-downstream:

Downstream RNA-seq config
=========================

:file:`workflows/rnaseq/downstream/config.yaml` configures the R Markdown
files in :file:`workflows/rnaseq/downstream/` (:file:`rnaseq.Rmd`,
:file:`functional-enrichment.Rmd`, :file:`gene-patterns.Rmd`). It is loaded
with ``lcdbwf::load_config()`` and is available in the Rmd files as the nested
list ``config``, so ``main: sampletable:`` is ``config$main$sampletable``.

Relative paths are relative to :file:`workflows/rnaseq/downstream/`, the
directory the Rmd files are rendered from.

Many chunks are cached; a chunk re-runs when the config sections passed to its
``config=`` chunk option change.

The text shown in the report comes from :file:`downstream/text.yaml`, which is
not covered here.

.. _ref-config-downstream-main:

``main``
--------

.. list-table::
   :header-rows: 1
   :widths: 24 14 14 48

   * - Key
     - Type
     - Default in file
     - Description
   * - ``sampletable``
     - string
     - ``"../config/sampletable.tsv"``
     - Sample table to use as colData. Read as tab-separated, whatever the
       extension.
   * - ``strip_dotted_version``
     - logical
     - ``FALSE``
     - Remove trailing version numbers from gene IDs (``ENSG000001.1`` →
       ``ENSG000001``) so they match the OrgDb.
   * - ``collapse_by``
     - string or ``NULL``
     - ``NULL``
     - colData column used to sum counts of technical replicates; samples
       with the same value are combined. ``NULL`` means no collapsing.
   * - ``alpha``
     - number
     - ``0.1``
     - Adjusted p-value threshold used to select significant genes for
       functional enrichment. It isn't passed to ``DESeq2::results()``; pass
       ``alpha`` to ``lcdbwf::make_results()`` for that.
   * - ``lfc_thresh``
     - number
     - (not in file; ``0``)
     - Absolute log2 fold change a gene must exceed to be selected for
       functional enrichment.
   * - ``force_intersect``
     - logical
     - ``TRUE``
     - If dds objects have different gene sets (e.g. featureCounts vs
       Salmon), keep only shared genes instead of stopping with an error.
   * - ``group_permissions``
     - logical
     - ``TRUE``
     - Make the AnnotationHub cache SQLite and lock files group
       read/write (mode ``0660``).

.. _ref-config-downstream-plotting:

``plotting``
------------

.. list-table::
   :header-rows: 1
   :widths: 24 14 14 48

   * - Key
     - Type
     - Default in file
     - Description
   * - ``covariates_for_plots``
     - list of strings
     - ``[group]``
     - colData columns. Each one gets a PCA tab and an annotation column on
       the clustered sample heatmap.
   * - ``dotplot_args``
     - mapping
     - see file
     - Arguments passed to ``enrichplot::dotplot()``.
   * - ``emapplot_args``
     - mapping
     - see file
     - Arguments passed to ``enrichplot::emapplot()``.
   * - ``cnetplot_args``
     - mapping
     - see file
     - Arguments passed to ``enrichplot::cnetplot()``.
   * - ``diagnostics_results_names``
     - list of strings
     - ``[]``
     - Names in ``res_list`` to run results diagnostics on. Empty or missing
       means all of them. Only used if ``toggle: results_diagnostics`` is
       ``TRUE``.

.. _ref-config-downstream-parallel:

``parallel``
------------

.. list-table::
   :header-rows: 1
   :widths: 24 14 14 48

   * - Key
     - Type
     - Default in file
     - Description
   * - ``parallel``
     - logical
     - ``FALSE``
     - Run DESeq2 and enrichment in parallel with BiocParallel
       ``MulticoreParam``.
   * - ``cores``
     - integer or string
     - ``"SLURM_CPUS_PER_TASK"``
     - Number of cores. An integer (or a string of digits) is used directly.
       Any other string is the name of an environment variable to read; if
       it's unset, 1 core is used with a warning.

.. _ref-config-downstream-toggle:

``toggle``
----------

.. list-table::
   :header-rows: 1
   :widths: 24 14 14 48

   * - Key
     - Type
     - Default in file
     - Description
   * - ``salmon``
     - logical
     - ``FALSE``
     - Build dds objects from Salmon ``quant.sf`` files instead of
       featureCounts. To compare both, leave ``FALSE`` and pass
       ``salmon=TRUE`` to ``lcdbwf::make_dds()`` for individual objects.
   * - ``dds_diagnostics``
     - logical
     - ``TRUE``
     - Show diagnostic plots for each dds object.
   * - ``results_diagnostics``
     - logical
     - ``FALSE``
     - Show diagnostic plots for results objects; see
       ``plotting: diagnostics_results_names``.
   * - ``functional_enrichment``
     - logical
     - (not in file; runs)
     - Set to ``FALSE`` to skip the enrichment chunks in
       :file:`functional-enrichment.Rmd`. If unset, they run.
   * - ``test``
     - logical
     - (not in file; ``FALSE``)
     - Test mode. Always ``TRUE`` if the environment variable
       ``LCDB_WF_TEST`` is set (:ref:`ref-environment-variables`). In test
       mode, MSigDB ontologies are skipped.

.. _ref-config-downstream-annotation:

``annotation``
--------------

.. list-table::
   :header-rows: 1
   :widths: 24 14 14 48

   * - Key
     - Type
     - Default in file
     - Description
   * - ``genus_species``
     - string
     - ``""``
     - **Required.** Organism used to look up the OrgDb (and TxDb) in
       AnnotationHub and to filter Reactome and MSigDB, e.g. ``"Homo
       sapiens"``. Empty stops with an error. The name must match the
       AnnotationHub species exactly.
   * - ``orgdb_key_override``
     - string or ``NULL``
     - ``NULL``
     - AnnotationHub key (e.g. ``"AH12345"``) to use instead of the latest
       OrgDb for ``genus_species``.
   * - ``txdb_key_override``
     - string or ``NULL``
     - ``NULL``
     - Same, for the TxDb.
   * - ``hub_cache``
     - string
     - ``"../../../include/AnnotationHubCache"``
     - Directory for the AnnotationHub cache. Created if needed.
   * - ``localHub``
     - logical
     - ``FALSE``
     - Use only the local AnnotationHub cache, without contacting the
       server.
   * - ``force``
     - logical
     - ``FALSE``
     - Read, but currently not passed to AnnotationHub, so it has no effect.
   * - ``keytype``
     - string
     - ``"ENSEMBL"``
     - OrgDb keytype of the gene IDs in ``rownames(dds)``, e.g. ``ENSEMBL``,
       ``ENTREZID``, ``FLYBASE``. See ``AnnotationDbi::keytypes(orgdb)``.
   * - ``msigdbr_keytype``
     - string
     - ``"ensembl_gene"``
     - Currently not used.
   * - ``orgdb_columns``
     - list of strings
     - ``[SYMBOL, ALIAS, UNIPROT, ENTREZID]``
     - OrgDb columns added to each results table, looked up by gene ID
       (first value if several). See ``AnnotationDbi::columns(orgdb)``.
   * - ``fill``
     - list of strings
     - ``[SYMBOL]``
     - Of ``orgdb_columns``, those whose missing values are filled in with the
       gene ID.
   * - ``label_column``
     - string
     - ``SYMBOL``
     - Column used to label genes in plots (MA, volcano, upset, enrichment).
       Must be one of ``orgdb_columns``.

.. _ref-config-downstream-functional-enrichment:

``functional_enrichment``
-------------------------

.. list-table::
   :header-rows: 1
   :widths: 24 14 14 48

   * - Key
     - Type
     - Default in file
     - Description
   * - ``ontologies``
     - mapping
     - ``BP``, ``CC``, ``MF``, ``KEGG``, ``Reactome``
     - Keys are the ontologies to test; values are the display names. Keys
       can be ``BP``, ``CC``, ``MF`` (Gene Ontology), ``KEGG``, ``Reactome``,
       or an MSigDB collection key such as ``H`` or ``C2_CP`` (list them with
       ``lcdbwf:::available_msigdb_keys()``). An unknown MSigDB key stops with
       an error.
   * - ``kind``
     - list of strings
     - ``["OR"]``
     - Select exactly one method: ``OR`` (overrepresentation) or ``GSEA``
       (ranked gene set enrichment). Missing settings default to ``OR``.
   * - ``directions``
     - list of strings
     - ``[up, down, changed]``
     - Which sets of significant genes to test. ``up``: padj < ``alpha`` and
       log2FC > ``lfc_thresh``; ``down``: log2FC < −``lfc_thresh``;
       ``changed``: either. For GSEA, must be ``[changed]``; all finite
       ranking scores are used, without significance or fold-change filtering.
       OR with any detected LRT contrast also requires ``[changed]``; LRT
       genes are selected by adjusted p-value alone, ignoring ``lfc_thresh``.
       This global direction setting applies to Wald contrasts in mixed runs
       too, but their fold-change filtering remains unchanged.
   * - ``ranking_column``
     - string or null
     - ``null``
     - GSEA only. Automatically uses final ``stat`` when present, falling back
       to ``wald_stat`` (the original signed Wald statistic preserved before
       shrinkage by ``make_results()``). The column used for ranking is stored
       in each GSEA result's ``params$ranking_column``. Detected LRT results
       require an explicit custom column, not ``stat``, ``wald_stat`` or
       ``log2FoldChange``. Empty/all-tied rankings are rejected.
   * - ``pvalueCutoff``
     - number
     - ``1``
     - Passed to ``clusterProfiler::enricher()`` or ``clusterProfiler::GSEA()``;
       terms above it are not reported.
   * - ``qvalueCutoff``
     - number
     - ``1``
     - Same, for the q-value (``OR`` only).
   * - ``limit_background_genes``
     - string
     - ``"exclude_zero_in_all"``
     - Background (``universe``) for enrichment. ``exclude_zero_in_all``:
       genes with a non-zero raw count in at least one sample of the dds.
       ``no_filter``: all genes in the annotation; set ``universe_list`` in
       the Rmd to supply your own. Applies only to ``OR``; GSEA uses the
       ranked gene list, not a separate background.

.. seealso::

  - :doc:`/how-to/downstream/index`
  - :doc:`/explanation/rnaseq-downstream`
