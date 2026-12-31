.. _howto-multiple-workflows:

.. _multiple-experiments:

Use multiple workflows
======================

The workflows are RNA-seq-like and ChIP-seq-like.

They are currently labeled ``rnaseq`` and ``chipseq``,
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

**Same sampletable:** If you have multiple experiments of the same type and the
same parameters can be used for all of them, then they can go in the same
sampletable. This allows you to see all samples together in MultiQC, and
somewhat simplifies the upstream workflow. However you may need to split the
downstream analysis (e.g. by copying :file:`rnaseq.Rmd`).

**Separate workflows:** If samples need different parameters in any way, then
make a copy of the respective workflow directory and treat them as separate
workflows.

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

**Different organisms** require different reference genomes and must be in
different workflows:

.. code-block:: text

  workflows/
    chipseq-human/
    chipseq-mouse/

Each workflow directory contains its own config file pointing to the appropriate
reference genome and annotations.

**Different library layouts:** a workflow must be all single-end or all
paired-end. If the same samples were sequenced both ways, use two copies (e.g.
``rnaseq-se`` and ``rnaseq-pe``). To analyze them together, read both count
tables in the downstream R analysis :file:`rnaseq.Rmd` and model layout as
a batch effect.

Make a copy of a workflow
-------------------------

Copy the workflow directory right after deploying, before running anything,
then edit each copy's :file:`config/` and Snakefile. That way, files don't
diverge yet from the deployed version capture in
:file:`lcdb-wf-deployment.json`, making it easier to track provenance later:

.. code-block:: bash

    cp -r workflows/rnaseq workflows/mouse-rnaseq
    cp -r workflows/rnaseq workflows/human-rnaseq
    rm -r workflows/rnaseq

Paths in the Snakefiles refer to :file:`../../lib`, :file:`../../include` and
so on, so copies must stay directly under :file:`workflows/` if you don't want
to edit the Snakefiles.

.. _simultaneous-workflows:

Run several workflows at the same time
--------------------------------------

Each workflow directory has its own Snakemake lock, so different workflow
directories can run at the same time. Don't point two workflows at the same
``references`` directory (:ref:`howto-share-references-directory`) unless the
references already exist -- both runs would try to build them at once and could
corrupt them.

.. seealso::

  - :doc:`/how-to/deploy`
  - :doc:`/how-to/run-on-cluster`
  - :doc:`/reference/environment-variables`
