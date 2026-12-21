.. _howto-downstream-dds-list:

.. _dds_list:

Set up the DESeq2 objects (``dds_list``)
========================================

The ``dds_list`` chunk of :file:`rnaseq.Rmd` builds a named list of DESeq2
objects. Each contrast later refers to one of them by name, so you can, for
example, compare results with and without an outlier. See
:ref:`exp-rnaseq-downstream` for why it's a list.

Each entry of ``lst`` describes one object; ``lcdbwf::make_dds()`` builds them
all:

.. code-block:: r

    lst <- list(
      main=list(
        sampletable=colData,
        design=~group)
    )
    dds_list <- map(lst, lcdbwf:::make_dds, config=config, parallel=config$parallel$parallel)

Keys of each entry:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Key
     - Meaning
   * - ``sampletable``
     - Required. colData for this object (a subset of ``colData`` is fine).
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

Technical replicates are collapsed and gene versions stripped according to
``main: collapse_by`` and ``main: strip_dotted_version`` in the config. To
override them for every object, pass them to ``map()`` after ``config=config``
(e.g. ``collapse_by='biorep'``).

Use one design for all samples
------------------------------

.. code-block:: r

    lst <- list(
      main=list(sampletable=colData, design=~group)
    )

Remove an outlier sample
------------------------

Keep the full object and add a filtered one. ``subset_counts=TRUE`` is
required:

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
``annotation: genus_species``:

.. code-block:: r

    lst <- list(
      main=list(sampletable=colData, design=~group),
      salmon=list(sampletable=colData, design=~group, salmon=TRUE)
    )

Salmon import requires a ``samplename`` column containing the sample names
used in the workflow output paths. The template's ``coldata_setup`` chunk
renames the first column to ``samplename`` automatically. If you supply your
own table directly to ``make_dds()``, provide this column yourself and set
its values as the table's row names.

If the two have different gene sets, ``main: force_intersect: TRUE`` keeps
only the shared genes.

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

Write the contrast with ``type=NULL`` and without ``contrast``
(:ref:`howto-downstream-contrasts`).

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

.. seealso::

  - :doc:`/how-to/downstream/contrasts`
  - :doc:`/reference/config/downstream`
  - :doc:`/explanation/rnaseq-downstream`
