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

.. _ref-outputs-rnaseq-samples:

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
    :ref:`ref-config-stranded`. To view the tracks in a genome browser,
    :ref:`build a UCSC track hub <howto-track-hubs>`.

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

.. _ref-outputs-rnaseq-sra:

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

.. _ref-outputs-rnaseq-downstream:

Downstream outputs
------------------

:ref:`Rendering the reports <howto-downstream-render>` creates these files
under :file:`workflows/rnaseq/`:

.. code-block:: text

  downstream/
  ├── rnaseq.html                                   # main report
  ├── results/
  │   ├── consolidated_results.xlsx                 # one worksheet per contrast
  │   └── {contrast}.tsv                            # one table per contrast
  ├── combined-raw.Rds                              # analysis objects for R
  ├── combined.Rds                                  # object for Carnation
  ├── functional-enrichment.html                    # optional enrichment report
  ├── gene-patterns.html                            # optional cluster plots
  ├── final_clusters/                               # gene lists, PDFs and tables with cluster IDs
  └── *_cache/, *_files/                            # knitr cache and figures

:file:`combined-raw.Rds`
    The main report saves the fitted models (``dds_list``) and contrast results
    (``res_list``). :ref:`Functional enrichment <howto-downstream-functional-enrichment>`
    adds ``enrich_list`` with the full clusterProfiler results.
    :ref:`Gene patterns <howto-downstream-gene-patterns>` adds ``degpatterns_list``.

:file:`combined.Rds`
    The same analyses prepared for :ref:`Carnation <howto-downstream-carnation>`.
    Each optional report updates both RDS files, retaining the other report's
    results if present.

:file:`final_clusters/`
    The gene patterns report writes a text file of gene IDs per cluster,
    a PDF per contrast, and copies of the Excel and TSV results with cluster
    IDs added.

.. seealso::

  - :doc:`/explanation/rnaseq-workflow`
  - :doc:`/tutorials/first-rnaseq-run`
