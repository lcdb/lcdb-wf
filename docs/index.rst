lcdb-wf
=======

lcdb-wf provides `Snakemake <https://snakemake.readthedocs.io>`_ workflows
for **bulk RNA-seq** and **ChIP-seq**, including CUT&RUN, CUT&Tag and ATAC-seq.

It is designed to be highly customizable and to support complex experimental
designs. Customize reference genomes, compare peak callers or fit many models
to the same RNA-seq data. :ref:`Why use lcdb-wf? <exp-why-lcdb-wf>`

Try it out
----------

Run a small example on a single Linux machine:

- :ref:`tut-first-rnaseq-run`, then :ref:`analyze the counts in R <tut-rnaseq-downstream>`.
- :ref:`tut-first-chipseq-run`.

.. _getting-started:
.. _tut-getting-started:
.. _setup-proj:

Analyze your own data
---------------------

1. :ref:`Deploy a project <howto-deploy>` and :ref:`make a sample table <howto-make-sampletable>`.
2. :ref:`Configure references <howto-configure-references>` if you didn't select
   a template during deployment.
3. For RNA-seq, :ref:`check library strandedness <howto-determine-strandedness>`.
   For ChIP-seq, :ref:`configure peak calling <howto-configure-peak-calling>`.
4. Preview the jobs with ``snakemake -n`` in the workflow directory.
   If needed, :ref:`run on a cluster <howto-run-on-cluster>`.

Workflow shortcuts
------------------

.. list-table::
   :header-rows: 1
   :stub-columns: 1

   * - Task
     - RNA-seq
     - ChIP-seq
   * - Understand the workflow
     - :ref:`RNA-seq overview <exp-rnaseq-workflow>`
     - :ref:`ChIP-seq overview <exp-chipseq-workflow>`
   * - Look up settings
     - :ref:`ref-config-rnaseq`
     - :ref:`ref-config-chipseq`
   * - Find files
     - :ref:`ref-outputs-rnaseq`
     - :ref:`ref-outputs-chipseq`

For :ref:`downstream RNA-seq analysis <howto-downstream-index>`, start with the
R Markdown reports. To view genome browser tracks from either workflow,
:ref:`build a UCSC track hub <howto-track-hubs>`.

Browse the documentation
------------------------

:ref:`tut-index`
    Guided first runs with example data.

:ref:`howto-index`
    Step-by-step recipes.

:ref:`ref-index`
    Config keys, sample table columns, outputs and release notes.

:ref:`exp-index`
    Workflow design and the reasons behind it.

.. toctree::
   :hidden:
   :maxdepth: 2

   tutorials/index
   how-to/index
   reference/index
   explanation/index
