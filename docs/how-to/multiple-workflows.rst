.. _howto-multiple-workflows:

Use multiple workflows
======================

The workflows are RNA-seq-like, ChIP-seq-like, and variant calling.

They are currently labeled ``rnaseq``, ``chipseq``, and ``variant-calling``,
but you can rename the workflow directories to whatever you need. And you can
make copies of a workflow directory to support multiple experiments.

If multiple experiments can all use the same parameters in the Snakefile, all
the samples can be combined into the same sampletable. But if they differ --
for example, they had different library prep such that the cutadapt parameters
need to be changed -- then they need to split up into multiple workflow
directories, each with their own sample and with respective edits to the
Snakefile. See :ref:`decisions-sample-specific-params` for rationale.

When to use multiple workflows
------------------------------

**Same sampletable:** If you have multiple experiments of the same type and the same parameters can
be used for all of them, then they can go in the same sampletable.

**Separate workflows:** If samples need different parameters in any way, then make a copy of the
respective workflow directory and treat them as separate workflows.

See :ref:`decisions-sample-specific-params` for the rationale behind this design choice.

Examples of multiple workflows
------------------------------

**Different library preparations** require different parameters:

.. code-block:: text

  workflows/
    mirnaseq/
    smartseq/

Each of these would be a copy of the ``rnaseq`` workflow, but with appropriate
changes in the respective Snakefiles to handle different cutadapt parameters
and alignment settings.

**Different organisms** require different reference genomes:

.. code-block:: text

  workflows/
    chipseq-human/
    chipseq-mouse/

Each workflow directory contains its own config file pointing to the appropriate
reference genome and annotations.
