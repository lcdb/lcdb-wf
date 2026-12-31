lcdb-wf
=======

``lcdb-wf`` ("LCDB workflows") is a collection of `Snakemake <https://snakemake.readthedocs.io>`_
workflows for high-throughput sequencing analysis:

- **Bulk RNA-seq**: trimming, STAR alignment, featureCounts and Salmon
  quantification, extensive QC, and R Markdown downstream analysis
  (differential expression, enrichment, gene patterns) that supports
  arbitrarily complex experimental designs.

- **ChIP-seq** (and CUT&RUN, CUT&Tag, ATAC-seq): trimming, Bowtie2 alignment,
  bigWigs, and multiple configurable peak-calling runs per sample.

- **References**: reference genomes and annotations support arbitrary
  customization with many model organisms pre-configured.


Features
--------

For straightforward studies, these workflows work as-is and the upstream
portions are not substantially different from workflows such as `nf-core/rnaseq
<https://nf-co.re/rnaseq>`__. But lcdb-wf has been designed to support complex
experiments requiring customization. For example:

- integrative transcriptome and chromatin binding across multiple conditions
- optimization of peak-calling comparing multiple runs with different
  parameters
- handling arbitrary reference patching in a reproducible manner (useful for model organisms)
- extensive downstream RNA-seq analysis supporing tens of contrasts in multifactor designs
- UCSC Genome Browser track hubs for visualization

Each workflow is *deployed* into its own analysis directory, allowing you to
customize as needed for each project.

Documentation sections
----------------------

:doc:`tutorials/index`
    Guided first runs to get going quickly.

:doc:`how-to/index`
    Step-by-step recipes.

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
