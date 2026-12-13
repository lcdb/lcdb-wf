.. _exp-chipseq-workflow:

The ChIP-seq workflow (and other chromatin-associated assays)
=============================================================

**Sampletable:** :ref:`chipseq-sampletable`

**Config** :ref:`chipseq-config`

This workflow can be used for various bulk Illumina-based sequencing assays related
to chromatin binding, including ChIP-seq, CUT&RUN, Cut&Tag, and ATAC-seq. You may need
to make modifications to specific tool parameters, but the framework is useful for all of them.

This workflow trims raw reads with cutadapt, aligns with bowtie2, and runs peak
calling on all samples. Extensive QC is performed at each stage which is
aggregated with MultiQC.

The biggest advantage of using this workflow is the flexibility of
peak-calling. Since peak-calling tends to need extensive tweaking depending on
the antibody or assay, it is straightforward to configure multiple peak-calling
runs (different algorithms, each with possibly different parameters) on the
same sample, and view them all together in a genome browser to decide on
a final strategy.
