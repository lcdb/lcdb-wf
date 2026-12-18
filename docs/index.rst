lcdb-wf
=======

``lcdb-wf`` ("LCDB workflows") is a collection of `Snakemake <https://snakemake.readthedocs.io>`_
workflows for high-throughput sequencing analysis:

- **Bulk RNA-seq**: trimming, STAR alignment, featureCounts and Salmon
  quantification, extensive QC, and R Markdown downstream analysis
  (differential expression, enrichment, gene patterns).

- **ChIP-seq** (and CUT&RUN, CUT&Tag, ATAC-seq): trimming, Bowtie2 alignment,
  bigWigs, and multiple configurable peak-calling runs per sample.

- **References**: reference genomes and annotations support arbitrary
  customization with many model organisms pre-configured.

For straightforward studies, these workflows work as-is. But they have been designed to support complex experiments requiring customization. For example:

- integrative transcriptome and chromatin binding across multiple conditions
- multi-factor RNA-seq experiments with a large number of contrasts
- optimization of peak-calling by comparing multiple runs with different
  parameters

Each workflow is *deployed* into its own analysis directory, allowing you to
customize as needed for each project.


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
