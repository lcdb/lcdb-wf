.. _tut-getting-started:

.. _getting-started:

Getting started
===============

This page summarizes the steps for setting up a real project. If this is your
first time using lcdb-wf, work through :ref:`tut-first-rnaseq-run` or
:ref:`tut-first-chipseq-run` first.

**Prerequisites:** `conda <https://docs.conda.io/en/latest/>`_ with the `bioconda <https://bioconda.github.io>`_ channel. See the `bioconda usage docs <https://bioconda.github.io/#usage>`_ if you need help setting this up.

.. note::

    `lcdb-wf` is only supported on Linux.

.. _setup-proj:

Quick start
-----------

1. **Deploy:** Copy workflow files to your project directory
2. **Configure:** Set up sample tables and edit config files
3. **Run:** Activate environment and run Snakemake

1. Deploy
---------

See :ref:`howto-deploy` for deployment steps and :ref:`ref-deploy-cli`
for all command-line options.

2. Configure
------------
For your workflow of interest (see :ref:`exp-rnaseq-workflow` and
:ref:`exp-chipseq-workflow`), change to that directory
(e.g., :file:`workflows/rnaseq`).

- Edit :file:`config/sampletable.tsv` to reflect your samples and additional
  metadata. The required columns depend on the respective workflow type. See :ref:`sampletables`.
- Edit :file:`config/config.yaml`. This is also workflow-specific, but at least
  points to the reference files (genome fasta). See :ref:`config`.

For step-by-step help with your own data, see :ref:`howto-make-sampletable`
and :ref:`howto-configure-references`. For RNA-seq, also check the library
strandedness with :ref:`howto-determine-strandedness`.

3. Run
------

.. warning::

    Some jobs require substantial RAM (e.g., 20 GB for typical MarkDuplicates;
    64 GB for building a STAR index for a mammalian genome). For
    MarkDuplicates, the Java VM will try to allocate this much RAM before
    starting, and will immediately crash if not enough is available. The STAR
    index building will continue to consume RAM and the machine may become
    sluggish and eventually crash.

For creating and activating the project environments, see
:ref:`howto-conda-envs`.

Activate the environment and navigate to your workflow:

.. code-block:: bash

    conda activate ./env
    cd workflows/rnaseq
    snakemake --dryrun

**Local execution** (not recommended for typical projects):

.. code-block:: bash

    snakemake --use-conda -j 8

For cluster execution (recommended), see :ref:`howto-run-on-cluster`.
If a job fails, see :ref:`howto-troubleshooting` for finding logs and
resolving common errors.

4. Downstream analyses
----------------------

For RNA-seq, there is a comprehensive set of downstream analyses to run, in
:file:`workflows/rnaseq/downstream`. See :ref:`howto-downstream-render`.

5. Review output
----------------

In the workflow's directory (e.g., :file:`workflows/rnaseq`) there will be
a :file:`data` directory with the output. See the respective details for each
workflow at :ref:`ref-outputs-rnaseq` and :ref:`ref-outputs-chipseq`.
