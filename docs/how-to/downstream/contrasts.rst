.. _howto-downstream-contrasts:

.. _rnaseqrmd:

Write contrasts
===============

Contrasts are written in the ``results_*`` chunks of :file:`rnaseq.Rmd`, one
contrast per chunk, with ``lcdbwf::make_results()``. This allows them to be
independently cached.

Delete the example chunks and write your own.

.. _rules:

Chunk rules
-----------

Follow these conventions so the report can :ref:`cache each contrast
separately and collect the results automatically <assemble_variables>`:

- the chunk name starts with ``results_``;
- the chunk has ``cache=TRUE`` and ``dependson='dds_list'``;
- the result is assigned to a variable named ``contr_<index>_<name>``, where
  ``<index>`` is one or more letters or digits without ``_`` (it sets the
  order of contrasts in the output) and ``<name>`` becomes the contrast's
  name.

For example:

.. code-block:: r

    # ```{r results_01, dependson='dds_list', cache=TRUE}
    contr_01_treated.vs.control <- lcdbwf:::make_results(
      dds_name='main',
      label='Treated vs control',
      contrast=c('group', 'treated', 'control'), type='ashr'
    )
    # ```

Chunk names must be unique, so number them (``results_01``,
``results_02``, ...). To reorder contrasts, change the ``<index>`` part, e.g.
rename ``contr_03_x`` to ``contr_1a_x``.

``make_results()`` arguments
----------------------------

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Argument
     - Meaning
   * - ``dds_name``
     - Name of the object in ``dds_list`` (:ref:`howto-downstream-dds-list`).
   * - ``label``
     - Human-readable description, used as the heading in the report.
   * - ``contrast``, ``name``, ``coef``
     - Which comparison; see below. Passed to ``DESeq2::results()`` and
       ``DESeq2::lfcShrink()``.
   * - ``type``
     - Shrinkage type for ``lfcShrink()``: ``"ashr"``, ``"normal"`` or
       ``"apeglm"``. ``NULL`` skips shrinkage. If omitted, use DESeq2's default.
   * - ``lfcThreshold``, ``alpha``, ...
     - Any other argument of ``results()`` or ``lfcShrink()`` is passed to
       whichever accepts it.

See ``?lcdbwf::make_results`` for the full description.

.. _contrast:

Specify the comparison
----------------------
Since ``lcdbwf::make_results()`` passes arguments to DESeq2, these examples
work for DESeq2 in general. The examples assume ``design=~group``, where
``group`` has levels ``control`` and ``treated``.

**Character vector** (``contrast``): factor name, numerator, denominator. The
control goes last. Set ``type='ashr'`` for shrinkage, or ``type=NULL`` to
skip shrinkage; DESeq2's default ``apeglm`` does not accept ``contrast``:

.. code-block:: r

    contr_01_treated.vs.control <- lcdbwf:::make_results(
      dds_name='main', label='Treated vs control',
      contrast=c('group', 'treated', 'control'), type='ashr')

**Coefficient name** (``coef``): one of ``resultsNames(dds_list$main)``,
e.g. ``"group_treated_vs_control"``. Needed for ``type="apeglm"``, which
doesn't accept ``contrast``:

.. code-block:: r

    contr_02_treated.vs.control.apeglm <- lcdbwf:::make_results(
      dds_name='main', label='Treated vs control (apeglm)',
      coef='group_treated_vs_control', type='apeglm')

**Numeric vector** (``contrast``): one weight per element of
``resultsNames()``. This is the most general form; see below.

Compare arbitrary groups in a multi-factor design
-------------------------------------------------

Combine the factors into a single ``group`` column, e.g. in
``coldata_setup``:

.. code-block:: text

    sample  genotype  condition  group
    1       A         I          IA
    2       A         I          IA
    3       B         I          IB
    4       B         I          IB
    5       A         II         IIA
    6       A         II         IIA
    7       B         II         IIB
    8       B         II         IIB

Fit a model without an intercept in ``dds_list``:

.. code-block:: r

    lst <- list(
      groups=list(sampletable=colData, design=~group + 0)
    )

Then ``resultsNames(dds_list$groups)`` is ``groupIA groupIB groupIIA
groupIIB``, and contrasts can be built as vectors of four weights:

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Comparison
     - ``contrast=``
   * - IA vs IB (genotype, within condition I)
     - ``c(1, -1, 0, 0)``
   * - A vs B (genotype, ignoring condition)
     - ``c(.5, -.5, .5, -.5)``
   * - I vs II (condition, ignoring genotype)
     - ``c(.5, .5, -.5, -.5)``
   * - Interaction, (IA − IB) − (IIA − IIB)
     - ``c(1, -1, -1, 1)``

.. code-block:: r

    contr_03_IA.vs.IB <- lcdbwf:::make_results(
      dds_name='groups', label='Genotype A vs B in condition I',
      contrast=c(1, -1, 0, 0), type='ashr')

Use ``type='ashr'`` (or ``NULL``) with numeric contrasts; ``apeglm`` only
accepts ``coef``.

.. _howto-contrast-lrt:

Use a likelihood ratio test
---------------------------

For a :ref:`model fitted with a likelihood ratio test <howto-dds-lrt>`,
omit ``contrast`` and ``coef`` and skip shrinkage:

.. code-block:: r

    contr_04_lrt <- lcdbwf:::make_results(
      dds_name='LRT', label='Any effect of group (LRT)', type=NULL)

The LRT p-values test the full against the reduced design, so a single fold
change doesn't describe them. ``make_results()`` sets ``log2FoldChange`` to 0
for LRT results to avoid misleading values. See the `DESeq2 LRT notes
<https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#i-ran-a-likelihood-ratio-test-but-results-only-gives-me-one-comparison>`_.

For the next step, see :ref:`how to interpret LRT enrichment results
<howto-enrichment-lrt>`.

.. seealso::

  - :ref:`ref-config-downstream`
  - :ref:`tut-rnaseq-downstream`
