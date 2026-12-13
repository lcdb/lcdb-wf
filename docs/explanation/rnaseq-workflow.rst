.. _exp-rnaseq-workflow:

The RNA-seq workflow
====================

**Sampletable:** :ref:`rnaseq-sampletable`

**Config:** :ref:`rnaseq-config`

**Downstream:** :file:`workflows/rnaseq/downstream`

This workflow can be used for any bulk Illumina-based RNA-seq-like assay that
quantifies transcripts of some sort and where a gene-by-sample matrix of counts
is useful.

This of course includes standard bulk RNA-seq, but also things like
RIP-seq, small RNA-seq, or even differential ChIP-seq within gene
bodies.

This workflow trims raw reads with cutadapt, aligns with STAR and quantifies
reads in genes with featureCounts. It also quantifies reads with Salmon.
Extensive QC is performed at each stage and is aggregated with MultiQC.

The biggest advantage of using this workflow is the extensive downstream
analysis (in :file:`workflows/rnaseq/downstream`), which is run after the Snakefile
completes due to the frequent need for project-specific customization.
