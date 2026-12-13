.. _ref-outputs-chipseq:

ChIP-seq outputs
================

The primary output of the Snakefile consists of the following:

- Aligned BAM files (multimappers removed, duplicates removed):

.. code-block:: text

  data/chipseq_samples/{sample_id}/{sample_id}.cutadapt.unique.nodups.bam

- Peak calls:

.. code-block:: text

  data/chipseq_peaks/{algorithm}/{peak_run}/peaks.bed
  data/chipseq_peaks/{algorithm}/{peak_run}/peaks.bigbed

- BigWig files for merged technical replicates:

.. code-block:: text

  data/chipseq_merged/{merged_label}/{merged_label}.cutadapt.unique.nodups.bam.bigwig

- MultiQC output:

.. code-block:: text

  data/chipseq_aggregation/multiqc.html

For paired-end samples, MultiQC includes separate FastQC sections and General
Statistics columns for raw and trimmed R1 and R2 reads. Single-end samples include
only R1. The aligned FastQC section reports the Bowtie2 BAM before unique-read
filtering and duplicate removal. Paired-end insert-size metrics are collected
from the merged, deduplicated BAM for each merged label and stored alongside it
under ``data/chipseq_merged/``.
