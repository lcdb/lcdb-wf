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
   - ``main: collapse_by`` if you have technical replicates
     (see :ref:`howto-technical-replicates`).

2. Edit :file:`rnaseq.Rmd`:

   - ``coldata_setup``: add or change sample table columns, e.g. set factor
     levels. The template renames the first column to ``samplename`` and
     uses it for row names; use ``samplename`` in downstream expressions,
     regardless of the original header. A ``samplename`` column elsewhere
     in the table is an error.
   - ``dds_list``: delete the example objects and create the ones you need
     (:ref:`howto-downstream-dds-list`).
   - ``results_*`` chunks: delete the examples and write your contrasts
     (:ref:`howto-downstream-contrasts`).

3. Render from the :file:`downstream` directory, since paths in the Rmd and
   config are relative to it:

   .. code-block:: bash

       cd workflows/rnaseq/downstream
       conda activate ../../../env-r
       Rscript -e "rmarkdown::render('rnaseq.Rmd')"

   This writes :file:`rnaseq.html`, :file:`results/`, :file:`combined-raw.Rds`
   and :file:`combined.Rds` (:ref:`ref-outputs-rnaseq`).

   If you want to work interactively with the objects in memory, then with the
   environment activated, start R and run:

   .. code-block:: r

       # In R
       rmarkdown::render('rnaseq.Rmd')

   As typical for rendering Rmd files in R, all objects will be available in
   the global namespace.

4. Optionally, render the follow-on documents. Each reads
   :file:`combined-raw.Rds` and adds its results to it and to
   :file:`combined.Rds`; they can be rendered in either order:

   .. code-block:: bash

       Rscript -e "rmarkdown::render('functional-enrichment.Rmd')"
       Rscript -e "rmarkdown::render('gene-patterns.Rmd')"

   See :ref:`howto-downstream-functional-enrichment` and
   :ref:`howto-downstream-gene-patterns`.

.. _howto-downstream-clear-cache:

Re-render after changes
-----------------------

Most chunks are cached in :file:`rnaseq_cache/`. When you re-render, a chunk
re-runs only if its code changed, a config section it uses changed, or a chunk
it depends on re-ran.

Changing any of the following re-runs *all* cached chunks:

- the contents of the sample table
- ``colData``, as prepared in the ``coldata_setup`` chunk
- the ``main``, ``annotation``, or ``toggle: salmon`` sections of the config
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

To develop the analysis chunk by chunk, open :file:`rnaseq.Rmd` in RStudio
using the R from :file:`env-r` (:ref:`howto-conda-envs`), set the working
directory to :file:`workflows/rnaseq/downstream`, and run the chunks in order.

.. seealso::

  - :doc:`/tutorials/rnaseq-downstream`
  - :doc:`/reference/config/downstream`
  - :doc:`/explanation/rnaseq-downstream`
  - :doc:`/how-to/troubleshooting`
