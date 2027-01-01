.. _exp-chipseq-workflow:

The ChIP-seq workflow
=====================

**Sample table:** :ref:`chipseq-sampletable`

**Config:** :ref:`chipseq-config`

Despite its name, this workflow isn't only for ChIP-seq. It can be used for various
bulk Illumina-based assays of chromatin, including CUT&RUN, CUT&Tag, and ATAC-seq. You may need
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

Follow the :ref:`example ChIP-seq run <tut-first-chipseq-run>` or
:ref:`look up an output file <ref-outputs-chipseq>`.

How the workflow is organized
-----------------------------

1. **References.** The genome FASTA is downloaded and post-processed
   according to the top-level ``genome`` config section, then used to build
   chromosome sizes and a Bowtie2 index. The ``references`` key specifies
   the directory for reference files and indexes.
2. **Per-sample preparation.** FASTQs are symlinked, trimmed with cutadapt,
   and checked with FastQC.
3. **Alignment and filtering.** Reads are aligned with Bowtie2, then filtered
   to uniquely-mapping reads (MAPQ of at least 20), and duplicates are
   removed with Picard.
4. **Merging by label.** :ref:`Technical replicates <howto-techreps-chipseq>`
   with the same ``merged_label`` are merged into one deduplicated BAM. Everything
   downstream of this point works on merged labels, not on individual
   sequencing runs. Samples without replicates simply have a label of their
   own.
5. **Signal tracks.** Each label gets a CPM-normalized bigWig from deepTools
   ``bamCoverage``. By default, ``multiBigwigSummary`` and ``plotCorrelation``
   produce a genome-wide Spearman correlation matrix and heatmap across
   unique merged labels.
6. **Peak calling.** Each entry in the config's ``peak_calling`` section
   defines a run: which labels are IP, which are control, and which caller
   (MACS, epic2, or SEACR) with what extra arguments. Peaks are written as
   BED and converted to bigBed for genome browsers.
7. **QC.** samtools statistics, insert-size metrics, and the other tool logs
   are aggregated by MultiQC.

Why peak-calling runs are named, independent entries
----------------------------------------------------

The right peak caller and parameters depend on the assay and target:
narrow transcription-factor peaks, broad histone domains, and CUT&RUN signal
each want different settings. You can :ref:`configure multiple runs
<howto-configure-peak-calling>`, each with its own :ref:`peak files
<ref-outputs-chipseq-peaks>`, and :ref:`compare them in a track hub
<howto-track-hubs>` alongside the bigWigs. Adding a run only adds jobs for
that run; existing results are not recomputed.

Why only unique reads?
----------------------

Multi-mapping reads make a peak's location ambiguous, so the workflow keeps
only reads with MAPQ of at least 20 and does so before merging. If your
target lives in repeats, this is the filter to change; see
:doc:`/how-to/customize-rules`.

Adapting it to other assays
---------------------------

CUT&RUN, CUT&Tag, and ATAC-seq reuse the same alignment and signal-track
machinery; mainly the peak-calling settings differ (for example SEACR for
CUT&RUN, or MACS with paired-end/BAMPE-style options). The workflow does not
change adapters, fragment-size handling, or filters for you, so review these
for your assay.
