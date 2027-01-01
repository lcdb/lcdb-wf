.. _howto-downstream-render:

.. _downstream:

Render the downstream analysis for a project
============================================

:file:`workflows/rnaseq/downstream/rnaseq.Rmd` reads the featureCounts (or
Salmon) output of the RNA-seq workflow and produces a differential expression
report. It's meant to be edited for each project.

Prerequisites
-------------

- The RNA-seq workflow has finished (at least
  :file:`data/rnaseq_aggregation/featurecounts.txt`).
- The :file:`env-r` environment exists (:ref:`howto-conda-envs`).
- Internet access the first time, to download the OrgDb (and TxDb, if you use
  Salmon) from AnnotationHub into :file:`include/AnnotationHubCache`.

Steps
-----

1. Edit :file:`workflows/rnaseq/downstream/config.yaml`
   (:ref:`ref-config-downstream`). At least:

   - ``genus_species``: required, e.g. ``"Homo sapiens"``. Already set if you
     deployed with ``--organism``.
   - ``annotation: keytype``: the type of gene ID in your GTF's
     ``gene_id`` (e.g., ``ENSEMBL`` for Ensembl/GENCODE).
   - ``main: strip_dotted_version: TRUE`` if gene IDs have versions
     (``ENSG00000123456.7``), which is typically the case for GENCODE
     annotations.
   - ``plotting: covariates_for_plots``: sample table columns to color the
     PCA and heatmap by.
   - ``main: collapse_by`` to :ref:`combine technical replicates
     <howto-techreps-rnaseq>`.

2. Edit :file:`rnaseq.Rmd`:

   - ``coldata_setup``: set factor levels and add derived columns. Use
     ``samplename`` for the :ref:`sample identifier <rnaseq-sampletable>`
     regardless of its original header.
   - ``dds_list``: replace the examples with :ref:`your own DESeq2 models
     <howto-downstream-dds-list>`.
   - ``results_*``: :ref:`write one chunk per contrast <howto-downstream-contrasts>`
     in place of the examples.

3. Render from the :file:`downstream` directory, since paths in the Rmd and
   config are relative to it:

   .. code-block:: bash

       cd workflows/rnaseq/downstream
       conda activate ../../../env-r
       Rscript -e "rmarkdown::render('rnaseq.Rmd')"

   Open :file:`rnaseq.html` and check the samples and contrasts before
   continuing. See :ref:`ref-outputs-rnaseq-downstream` for the exported tables
   and R objects.

4. Optionally, :ref:`run functional enrichment <howto-downstream-functional-enrichment>`
   or :ref:`find gene expression patterns <howto-downstream-gene-patterns>`.
   Run these reports in either order, but one at a time; both update the
   same RDS files.

.. _howto-downstream-clear-cache:

Re-render after changes
-----------------------

When you edit a contrast, render :file:`rnaseq.Rmd` again. The cache in
:file:`rnaseq_cache/` lets knitr reuse the other contrasts. If the
``combined_rds`` chunk runs again, it replaces both RDS files with the
main analysis alone. Re-render any optional reports you want to include.

Changing any of the following re-runs *all* cached chunks:

- the contents of the sample table
- ``colData``, as prepared in the ``coldata_setup`` chunk
- ``main``, ``annotation``, ``genus_species`` or ``toggle: salmon`` in the config
- the count files: the timestamp of :file:`featurecounts.txt` or any Salmon
  :file:`quant.sf`, or adding or removing one of these files

These are tracked by the ``cache_inputs`` chunk. If your count files are
somewhere other than the default location, edit ``featurecounts_file`` and
``salmon_pattern`` there.

Some changes are **not** detected, and you need to delete the cache yourself
after changing:

- the contents of a file given as a per-object ``filename`` in ``dds_list``
- the ``lcdbwf`` helper code
- the annotation databases, if the config did not also change

To delete the cache and re-run everything, **which is also a good idea before
producing the final report**:

.. code-block:: bash

    rm -r rnaseq_cache rnaseq_files
    Rscript -e "rmarkdown::render('rnaseq.Rmd')"

Render on a cluster
-------------------

With many contrasts or samples, render on a compute node and enable
parallelization in :file:`config.yaml` (:ref:`ref-config-downstream-parallel`):

.. code-block:: yaml

    parallel:
      parallel: TRUE
      cores: "SLURM_CPUS_PER_TASK"

For example, on Slurm:

.. code-block:: bash

    sbatch --cpus-per-task=8 --mem=32g --time=4:00:00 --wrap \
        "export OMP_NUM_THREADS=1; Rscript -e \"rmarkdown::render('rnaseq.Rmd')\""

``OMP_NUM_THREADS=1`` stops some R libraries from using every core on the
node.

Work interactively
------------------

To inspect the analysis objects in memory, start R in
:file:`workflows/rnaseq/downstream/` with :file:`env-r` active and run the
following in R:

.. code-block:: r

    rmarkdown::render('rnaseq.Rmd')

The objects remain in your R session. To work chunk by chunk instead, open
:file:`rnaseq.Rmd` in RStudio using the same R environment and working
directory, then run the chunks in order.

.. seealso::

  - :doc:`/tutorials/rnaseq-downstream`
  - :doc:`/explanation/rnaseq-downstream`
  - :doc:`/how-to/troubleshooting`
