.. _ref-outputs-rnaseq:

RNA-seq outputs
===============

Paths are relative to the workflow directory (e.g. :file:`workflows/rnaseq`).
``{sample}`` is a value from the first column of the sample table.

Default targets
---------------

``rule all`` (running ``snakemake`` with no target) requests:

- :file:`data/rnaseq_aggregation/multiqc.html`
- :file:`{references}/annotation.mapping.tsv.gz`
- :file:`data/rnaseq_samples/{sample}/{sample}.cutadapt.bam.pos.bigwig` and
  :file:`.neg.bigwig` for every sample

and everything needed to make them.

Per-sample files
----------------

.. code-block:: text

  data/rnaseq_samples/{sample}/
  ├── {sample}_R1.fastq.gz                          # symlink to orig_filename
  ├── {sample}_R2.fastq.gz                          # paired-end only
  ├── {sample}_R1.cutadapt.fastq.gz                 # adapter- and quality-trimmed reads
  ├── {sample}_R2.cutadapt.fastq.gz                 # paired-end only
  ├── {sample}_R1.cutadapt.fastq.gz.libsize         # read count after trimming
  ├── {sample}.cutadapt.bam                         # STAR output (temporary)
  ├── {sample}.cutadapt.star.SJ.out.tab             # STAR splice junctions (temporary)
  ├── {sample}.cutadapt.markdups.bam                # coordinate-sorted, duplicates marked (not removed)
  ├── {sample}.cutadapt.markdups.bam.bai
  ├── {sample}.cutadapt.markdups.bam.metrics        # Picard MarkDuplicates
  ├── {sample}.cutadapt.markdups.bam.flagstat       # samtools flagstat
  ├── {sample}.cutadapt.markdups.bam.stats          # samtools stats
  ├── {sample}.cutadapt.markdups.namesort.bam       # name-sorted, paired-end only (temporary)
  ├── {sample}.cutadapt.bam.pos.bigwig              # plus-strand coverage
  ├── {sample}.cutadapt.bam.neg.bigwig              # minus-strand coverage
  ├── {sample}.collectrnaseqmetrics.metrics         # Picard CollectRnaSeqMetrics
  ├── {sample}_preseq_c_curve.txt                   # preseq c_curve
  ├── idxstat_{sample}.txt                          # samtools idxstats
  ├── {sample}.salmon/
  │   └── quant.sf                                  # plus Salmon's other output files
  ├── rRNA/
  │   ├── {sample}.cutadapt.rrna.bam                # R1 aligned to rRNA (temporary)
  │   └── {sample}.cutadapt.rrna.bam.libsize        # reads aligned to rRNA
  ├── rseqc/
  │   ├── {sample}_infer_experiment.txt             # RSeQC infer_experiment.py
  │   └── {sample}_read_distribution.txt            # RSeQC read_distribution.py
  ├── fastqc/
  │   ├── {sample}_R1.fastq.gz_fastqc.{html,zip}    # raw reads
  │   ├── {sample}_R1.cutadapt.fastq.gz_fastqc.{html,zip}  # trimmed reads
  │   ├── {sample}.cutadapt.bam_fastqc.{html,zip}   # aligned reads
  │   └── ...                                       # R2 equivalents if paired-end
  └── logs/                                         # one log per rule, including STAR's Log.final.out

Files marked *temporary* are deleted by Snakemake once nothing else needs
them.

Bigwigs
    ``bamCoverage`` on the markdups BAM, with ``--minMappingQuality 20
    --smoothLength 10 --normalizeUsing BPM`` and strand filtering set by
    ``stranded`` (:ref:`ref-config-stranded`).

Aggregated files
----------------

.. code-block:: text

  data/rnaseq_aggregation/
  ├── featurecounts.txt                             # featureCounts gene x sample counts
  ├── featurecounts.txt.summary                     # assignment summary (read by MultiQC)
  ├── featurecounts.txt.log
  ├── rrna_percentages_table.tsv                    # rRNA reads / trimmed reads per sample
  ├── rrna_percentages_table_mqc.yaml               # same, as a MultiQC custom table
  ├── rrna_percentages_generalstats_mqc.yaml        # same, as a General Statistics column
  ├── multiqc.html                                  # MultiQC report
  ├── multiqc_data/
  └── multiqc.log

featureCounts counts reads (paired-end: read pairs, ``-p --countReadPairs``)
on the markdups BAM, with the GTF's default ``exon`` features and
``gene_id`` grouping. Duplicates are counted.

MultiQC uses :file:`config/multiqc_config.yaml`. The General Statistics table
includes the rRNA percentage; Picard's unused rRNA metric is hidden.

SRA downloads
-------------

For SRA sample tables (:ref:`ref-sampletables-sra`):

.. code-block:: text

  original_data/sra_samples/{sample}/
  ├── {sample}_R1.fastq.gz
  ├── {sample}_R2.fastq.gz                          # paired-end only
  └── {sample}.fastq.gz.log

References
----------

See :ref:`ref-outputs-references`.

Downstream outputs
------------------

Rendering the R Markdown files in :file:`downstream/`
(:ref:`ref-config-downstream`) creates, in :file:`downstream/`:

.. code-block:: text

  downstream/
  ├── rnaseq.html                                   # main report
  ├── results/
  │   └── consolidated_results.xlsx                 # one worksheet per contrast
  ├── combined-raw.Rds                              # dds_list, res_list, ... (input to the other Rmds)
  ├── combined.Rds                                  # object for Carnation
  ├── functional-enrichment.html                    # if functional-enrichment.Rmd is rendered
  ├── gene-patterns.html                            # if gene-patterns.Rmd is rendered
  ├── final_clusters/                               # from gene-patterns.Rmd
  └── *_cache/, *_files/                            # knitr cache and figures

:file:`functional-enrichment.Rmd` and :file:`gene-patterns.Rmd` read
:file:`combined-raw.Rds` and rewrite it and :file:`combined.Rds` with their
results added. Open :file:`combined.Rds` in `Carnation
<https://github.com/NICHD-BSPC/carnation>`__.

.. seealso::

  - :doc:`/explanation/rnaseq-workflow`
  - :doc:`/tutorials/first-rnaseq-run`
  - :doc:`/how-to/downstream/render`
