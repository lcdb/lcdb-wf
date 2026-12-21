.. _ref-outputs-chipseq:

ChIP-seq outputs
================

Paths are relative to the workflow directory (e.g. :file:`workflows/chipseq`).
``{sample}`` is a value from the first column of the sample table and
``{merged_label}`` a value of the ``merged_label`` column
(:ref:`chipseq-sampletable`).

Default targets
---------------

``rule all`` (running ``snakemake`` with no target) requests:

- :file:`data/chipseq_aggregation/multiqc.html`
- :file:`data/chipseq_merged/{merged_label}/{merged_label}.cutadapt.unique.nodups.bam.bigwig`
  for every merged label
- :file:`data/chipseq_peaks/{algorithm}/{label}/peaks.bed` (and, through
  MultiQC, :file:`peaks.bigbed`) for every peak-calling run
  (:ref:`ref-config-chipseq`)

and everything needed to make them.

Per-sample files
----------------

.. code-block:: text

  data/chipseq_samples/{sample}/
  ├── {sample}_R1.fastq.gz                          # symlink to orig_filename
  ├── {sample}_R2.fastq.gz                          # paired-end only
  ├── {sample}_R1.cutadapt.fastq.gz                 # adapter- and quality-trimmed reads
  ├── {sample}_R2.cutadapt.fastq.gz                 # paired-end only
  ├── {sample}.cutadapt.bam                         # Bowtie2 output, sorted (temporary)
  ├── {sample}.cutadapt.unique.bam                  # MAPQ >= 20 (samtools view -q 20)
  ├── {sample}.cutadapt.unique.nodups.bam           # duplicates removed (Picard MarkDuplicates)
  ├── {sample}.cutadapt.unique.nodups.bam.bai
  ├── {sample}.cutadapt.unique.nodups.bam.metrics   # Picard MarkDuplicates metrics
  ├── {sample}.samtools_flagstat.txt                # on the nodups BAM
  ├── {sample}.samtools_idxstats.txt
  ├── {sample}.samtools_stats.txt
  ├── fastqc/
  │   ├── {sample}_R1.fastq.gz_fastqc.{html,zip}    # raw reads
  │   ├── {sample}_R1.cutadapt.fastq.gz_fastqc.{html,zip}  # trimmed reads
  │   ├── {sample}.cutadapt.bam_fastqc.{html,zip}   # aligned reads, before filtering
  │   └── ...                                       # R2 equivalents if paired-end
  └── logs/                                         # one log per rule

Files marked *temporary* are deleted by Snakemake once nothing else needs
them.

Merged files
------------

One directory per ``merged_label``:

.. code-block:: text

  data/chipseq_merged/{merged_label}/
  ├── {merged_label}.cutadapt.unique.nodups.merged.bam          # input to peak calling
  ├── {merged_label}.cutadapt.unique.nodups.merged.bam.bai
  ├── {merged_label}.cutadapt.unique.nodups.merged.bam.metrics  # empty if only one sample
  ├── {merged_label}.cutadapt.unique.nodups.bam.bigwig          # coverage
  ├── {merged_label}.cutadapt.unique.nodups.merged.bam.collectinsertsizemetrics.metrics  # paired-end only
  ├── {merged_label}.cutadapt.unique.nodups.merged.bam.collectinsertsizemetrics.pdf      # paired-end only
  └── logs/

With one sample, the merged BAM is a symlink to the sample's nodups BAM;
otherwise the samples are merged and deduplicated again. See
:ref:`chipseq-sampletable`.

Bigwigs
    ``bamCoverage`` on the merged BAM, with ``--minMappingQuality 20
    --samFlagExclude 1024 --extendReads 300 --normalizeUsing CPM``.

Peak calls
----------

One directory per peak-calling run:

.. code-block:: text

  data/chipseq_peaks/{algorithm}/{label}/
  ├── peaks.bed                                     # final peaks (see below)
  ├── peaks.bigbed                                  # bigBed of peaks.bed
  ├── peaks.bed.log
  ├── peaks.bigbed.log
  └── ...                                           # peak caller's own files (macs: {label}_peaks.narrowPeak, ...)

``{algorithm}`` is ``macs``, ``epic2`` or ``seacr``. :file:`peaks.bed` keeps
the peak caller's columns (narrowPeak, broadPeak or epic2 format; BED6 for
SEACR), clipped to the chromosome sizes and sorted. See
:ref:`ref-config-peak-callers`.

Aggregated files
----------------

.. code-block:: text

  data/chipseq_aggregation/
  ├── multiqc.html                                  # MultiQC report
  ├── multiqc_data/
  └── multiqc.html.log

MultiQC scans all of :file:`data/` and uses :file:`config/multiqc_config.yaml`.
For paired-end samples, it has separate FastQC sections and General Statistics
columns for raw and trimmed R1 and R2. The aligned FastQC section reports the
Bowtie2 BAM before MAPQ filtering and duplicate removal.

Correlation QC runs by default across unique merged labels. The
``multibigwigsummary`` rule summarizes the merged bigWigs in genomic bins,
and ``plotcorrelation`` computes Spearman correlations. Outputs in
:file:`data/chipseq_aggregation/deeptools/` are:

- :file:`multibigwigsummary_matrix.npz`: binned signal matrix.
- :file:`multibigwigsummary.tab`: binned signal values as a text table.
- :file:`plotcorrelation.tab`: correlation matrix.
- :file:`correlation_heatmap.png`: correlation heatmap.

SRA downloads
-------------

As for RNA-seq: :file:`original_data/sra_samples/{sample}/` (see
:ref:`ref-outputs-rnaseq`).

References
----------

See :ref:`ref-outputs-references`.

.. seealso::

  - :doc:`/explanation/chipseq-workflow`
  - :doc:`/tutorials/first-chipseq-run`
  - :doc:`/how-to/track-hubs`
