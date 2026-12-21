.. _howto-downstream-gene-patterns:

.. _gene-patterns:

Find gene expression patterns
=============================

:file:`workflows/rnaseq/downstream/gene-patterns.Rmd` clusters
differentially expressed genes by their expression pattern across a factor
such as time point or dose, using ``DEGreport::degPatterns()``. It's most
useful for designs with an ordered factor of three or more levels.

Prerequisites
-------------

- :file:`rnaseq.Rmd` has been rendered, so :file:`combined-raw.Rds` exists
  (:ref:`howto-downstream-render`).
- The factor to plot along is a column of the sample table.

Steps
-----

1. Edit the ``dpsettings`` chunk of :file:`gene-patterns.Rmd`:

   .. list-table::
      :header-rows: 1
      :widths: 18 18 64

      * - Variable
        - Default
        - Meaning
      * - ``time``
        - ``"group"``
        - colData column for the x-axis, e.g. time point or dose. Set its
          factor levels in the order you want them plotted (in the
          ``coldata_setup`` chunk of :file:`rnaseq.Rmd`).
      * - ``col``
        - ``NULL``
        - colData column to color lines by, or ``NULL``.
      * - ``minc``
        - ``15``
        - Clusters with this many genes or fewer aren't shown.
      * - ``lim``
        - ``2000``
        - If more genes are significant, a random sample of this many is
          clustered. Clustering is slow for large numbers of genes.
      * - ``lower.lim``
        - ``10``
        - Skip clustering if fewer genes are significant.
      * - ``cutoff``
        - ``0.5``
        - Clusters more correlated than this are merged.
      * - ``seed``
        - ``1``
        - Random seed for choosing the ``lim`` genes, so re-renders cluster
          the same genes.

   Changing any of these settings re-runs the clustering on the next render.
   If you add a new setting, also add it to ``dp_settings`` at the end of the
   chunk so that changing it re-runs the clustering too.

2. Optionally, change which genes are clustered. The ``finalclusters`` chunk
   uses all significant (``changed``) genes of each contrast, plus the union
   across contrasts. Change ``'changed'`` to ``'up'`` or ``'down'`` in the
   ``lcdbwf:::get_sig()`` call to use one direction only.

3. Render:

   .. code-block:: bash

       cd workflows/rnaseq/downstream
       conda activate ../../../env-r
       Rscript -e "rmarkdown::render('gene-patterns.Rmd')"

   The clustering is cached in :file:`gene-patterns_cache/`. It re-runs when
   the settings, the code in the ``finalclusters`` chunk, or the results and
   transformed counts from :file:`combined-raw.Rds` change. Changes to helper
   code or package versions are not tracked. After those, delete the cache
   before rendering:

   .. code-block:: bash

       rm -r gene-patterns_cache gene-patterns_files

Output
------

- :file:`gene-patterns.html`: cluster plots for the union of all contrasts and
  for each contrast.
- :file:`final_clusters/`: one text file of gene IDs per cluster, a PDF per
  contrast, and the results tables (:file:`consolidated_results.xlsx` and
  one TSV per contrast) with a cluster ID column added.
- ``degpatterns_list`` added to :file:`combined-raw.Rds` and
  :file:`combined.Rds`.

.. seealso::

  - :doc:`/how-to/downstream/functional-enrichment`
  - :doc:`/reference/config/downstream`
  - :doc:`/explanation/rnaseq-downstream`
