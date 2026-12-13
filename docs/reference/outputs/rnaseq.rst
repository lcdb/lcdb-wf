.. _ref-outputs-rnaseq:

RNA-seq outputs
===============

The primary output of the Snakefile consists of the following:

- Salmon quantification files for each sample:

.. code-block:: text

  data/rnaseq_samples/{sample_id}/{sample_id}.salmon/quant.sf

- Aligned BAM files for each sample (duplicates marked but not removed):

.. code-block:: text

   data/rnaseq_samples/{sample_id}/{sample_id}.cutadapt.markdups.bam

- Strand-specific bigWig files for each sample:

.. code-block:: text

  data/rnaseq_samples/{sample_id}/{sample_id}.cutadapt.bam.neg.bigwig
  data/rnaseq_samples/{sample_id}/{sample_id}.cutadapt.bam.pos.bigwig

- A single featureCounts table with all samples, plus the assignment summary
  consumed by MultiQC:

.. code-block:: text

  data/rnaseq_aggregation/featurecounts.txt
  data/rnaseq_aggregation/featurecounts.txt.summary

- MultiQC output, with rRNA percentage in General Statistics and a separate
  rRNA content table. Picard's unused rRNA metric is hidden from General
  Statistics.

.. code-block:: text

  data/rnaseq_aggregation/multiqc.html

The primary output of the downstream analysis (:ref:`rnaseq-downstream`) is the
final HTML report and the RDS files ready for exploration with `Carnation
<https://github.com/NICHD-BSPC/carnation>`__:

.. code-block:: text

   downstream/rnaseq.html
   downstream/combined.Rds
