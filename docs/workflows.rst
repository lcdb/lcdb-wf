.. _workflows:

Workflows
=========

The workflows are RNA-seq-like, ChIP-seq-like, and variant calling.

They are currently labeled ``rnaseq``, ``chipseq``, and ``variant-calling``,
but you can rename the workflow directories to whatever you need. And you can
make copies of a workflow directory to support multiple experiments.

If multiple experiments can all use the same parameters in the Snakefile, all
the samples can be combined into the same sampletable. But if they differ --
for example, they had different library prep such that the cutadapt parameters
need to be changed -- then they need to split up into multiple workflow
directories, each with their own sample and with respective edits to the
Snakefile. See :ref:`decisions-sample-specific-params` for rationale.

RNA-seq
-------

**Sampletable:** :ref:`rnaseq-sampletable`

**Config:** :ref:`rnaseq-config`

**Downstream:** :ref:`rnaseq-downstream`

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
analysis (see :ref:`rnaseq-downstream`), which is run after the Snakefile
completes due to the frequent need for project-specific customization.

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

ChIP-seq (and other chromatin-associated assays)
------------------------------------------------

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


Multiple workflows
------------------

When to use multiple workflows
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Same sampletable:** If you have multiple experiments of the same type and the same parameters can
be used for all of them, then they can go in the same sampletable.

**Separate workflows:** If samples need different parameters in any way, then make a copy of the
respective workflow directory and treat them as separate workflows.

See :ref:`decisions-sample-specific-params` for the rationale behind this design choice.

Examples of multiple workflows
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

**Different library preparations** require different parameters:

.. code-block:: text

  workflows/
    mirnaseq/
    smartseq/

Each of these would be a copy of the ``rnaseq`` workflow, but with appropriate
changes in the respective Snakefiles to handle different cutadapt parameters
and alignment settings.

**Different organisms** require different reference genomes:

.. code-block:: text

  workflows/
    chipseq-human/
    chipseq-mouse/

Each workflow directory contains its own config file pointing to the appropriate
reference genome and annotations.
