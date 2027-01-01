.. _howto-downstream-dds-list:

.. _dds_list:

Set up the DESeq2 objects (``dds_list``)
========================================

In the ``dds_list`` chunk of :file:`rnaseq.Rmd`, replace the example entries
in ``lst`` with one entry per model. Give each a name you can use in your
:ref:`contrasts <howto-downstream-contrasts>`.

Use one design for all samples
------------------------------

For a single model comparing groups, keep just ``main``:

.. code-block:: r

    lst <- list(
      main=list(
        sampletable=colData,
        design=~group)
    )
    dds_list <- map(lst, lcdbwf:::make_dds, config=config, parallel=config$parallel$parallel)

Keys of each list entry (like ``main`` above):

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Key
     - Meaning
   * - ``sampletable``
     - Required. Sample metadata for this model, usually ``colData``.
   * - ``design``
     - Required. DESeq2 design formula.
   * - ``subset_counts``
     - ``TRUE`` if ``sampletable`` has fewer samples than the counts file.
       Required when filtering samples.
   * - ``salmon``
     - ``TRUE`` to use Salmon instead of featureCounts for this object,
       overriding ``toggle: salmon``.
   * - ``test``
     - ``"Wald"`` (default) or ``"LRT"``.
   * - ``reduced_design``
     - Reduced formula, required with ``test="LRT"``.
   * - ``filename``
     - A different featureCounts file.

Settings under :ref:`ref-config-downstream-main`, including
``collapse_by`` for :ref:`technical replicates <howto-techreps-rnaseq>` and
``strip_dotted_version``, apply to every model.

In the examples below, replace only ``lst`` and keep the ``map()`` call.

Remove an outlier sample
------------------------

Keep the full model and add a second one without ``sample4``:

.. code-block:: r

    lst <- list(
      main=list(sampletable=colData, design=~group),
      no_s4=list(
        sampletable=colData %>% filter(samplename != 'sample4'),
        design=~group,
        subset_counts=TRUE)
    )

Add a batch term
----------------

.. code-block:: r

    lst <- list(
      main=list(sampletable=colData, design=~batch + group)
    )

Make sure ``batch`` is a column in the sample table (or add it in the
``coldata_setup`` chunk).

Compare featureCounts and Salmon
--------------------------------

Leave ``toggle: salmon: FALSE`` and set ``salmon=TRUE`` on one object. Salmon
needs a TxDb, which is downloaded from AnnotationHub for
``genus_species``:

.. code-block:: r

    lst <- list(
      main=list(sampletable=colData, design=~group),
      salmon=list(sampletable=colData, design=~group, salmon=TRUE)
    )

Salmon import requires a ``samplename`` column containing the sample names used
in the workflow output paths. The ``coldata_setup`` chunk renames the first
column to ``samplename`` automatically. 

If the two have different gene sets, ``main: force_intersect: TRUE`` keeps
only the shared genes.

.. _howto-dds-lrt:

Use a likelihood ratio test
---------------------------

.. code-block:: r

    lst <- list(
      LRT=list(
        sampletable=colData,
        design=~group,
        reduced_design=~1,
        test='LRT')
    )

Next, :ref:`write the LRT contrast <howto-contrast-lrt>` without shrinkage.

Run a separate analysis on a subset
-----------------------------------

Filter the sample table and give it its own design, for example only the
treated samples, testing time:

.. code-block:: r

    lst <- list(
      treated_time=list(
        sampletable=colData %>% filter(treatment == 'drug'),
        design=~time,
        subset_counts=TRUE)
    )
