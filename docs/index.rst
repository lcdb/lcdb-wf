lcdb-wf
=======

``lcdb-wf`` is a collection of `Snakemake <https://snakemake.readthedocs.io>`_
workflows for high-throughput sequencing analysis:

- **RNA-seq**: trimming, STAR alignment, featureCounts and Salmon
  quantification, extensive QC, and R Markdown downstream analysis
  (differential expression, enrichment, gene patterns).
- **ChIP-seq** (and CUT&RUN, CUT&Tag, ATAC-seq): trimming, Bowtie2 alignment,
  bigWigs, and multiple configurable peak-calling runs per sample.
- **References**: reference genomes and annotations are described in config and
  built by the workflows, so they are reproducible and shared across projects.

Only Linux is supported. Each workflow is *deployed* into its own analysis
directory, so the code you run is a copy that you can customize and keep with
your project.

Where to start
--------------

.. list-table::
   :widths: 25 75

   * - New to lcdb-wf
     - Do :doc:`tutorials/first-rnaseq-run` or
       :doc:`tutorials/first-chipseq-run`. Each takes you from a clone to
       results using a small example dataset.
   * - Setting up your own project
     - :doc:`how-to/deploy`, then :doc:`how-to/make-sampletable` and
       :doc:`how-to/configure-references`.
   * - Something is not working
     - :doc:`how-to/troubleshooting`.
   * - Upgrading from v1.x
     - :doc:`how-to/migrate-to-v2`.

How the documentation is organized
----------------------------------

:doc:`tutorials/index`
    Learn by doing: guided first runs.

:doc:`how-to/index`
    Step-by-step recipes for specific tasks.

:doc:`reference/index`
    Config keys, sample table columns, outputs, and release notes.

:doc:`explanation/index`
    Background, design decisions, and why things work the way they do.

.. toctree::
   :hidden:
   :maxdepth: 2

   tutorials/index
   how-to/index
   reference/index
   explanation/index
