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

See also: :doc:`/tutorials/first-rnaseq-run` (a guided first run),
:doc:`/reference/outputs/rnaseq` (every output file),
:doc:`/how-to/determine-strandedness`, and :doc:`rnaseq-downstream`.

How the workflow is organized
-----------------------------

The Snakefile works in four stages. Each stage only runs what the final
targets in ``rule all`` need, so, for example, the rRNA index is only built
because the rRNA-contamination QC uses it.

1. **References.** The genome FASTA and annotation GTF are downloaded and
   post-processed according to the top-level ``genome`` and ``annotation``
   config sections. The top-level ``organism`` key selects the rRNA sequences.
   The ``references`` key specifies the directory for reference files and
   indexes (see :doc:`decisions` for the reasoning behind this design).
   From these the workflow builds the STAR, Salmon, and rRNA Bowtie2 indexes,
   plus annotation conversions (refFlat, BED12, gene-ID-to-name mappings) and
   chromosome sizes.
2. **Per-sample preparation.** Raw FASTQs are symlinked into
   ``data/rnaseq_samples/<sample>/`` and trimmed with cutadapt.
3. **Alignment and quantification.** Trimmed reads are aligned with STAR,
   duplicates are marked with Picard (they are marked, not removed, as is
   usual for RNA-seq), and the BAM is indexed. Counts come from featureCounts
   on the genome alignment and, separately, from Salmon quantification against
   the transcriptome. Strand-specific bigWigs are made from the BAM.
4. **QC and aggregation.** FastQC, rRNA-contamination counts, Picard
   CollectRnaSeqMetrics, RSeQC, preseq, and samtools statistics are
   computed per sample. MultiQC collects all of them into one report.

Why two quantifications?
------------------------

featureCounts gives integer gene-level counts that are the standard input to
DESeq2 for differential expression. Salmon gives transcript-level estimates
with its own bias models, which are useful for isoform-level questions and
for sanity checks against the gene-level counts. Both are provided and both
are loaded by the downstream analysis.

Strandedness
------------

The ``stranded`` config field is required because it changes the parameters of
featureCounts, CollectRnaSeqMetrics, and the strand-specific bigWigs.
Getting it wrong silently halves (or worse) your counts, so the workflow asks
you to state it explicitly rather than guessing. RSeQC's ``infer_experiment``
output in the MultiQC report lets you check the setting afterwards. See
:doc:`/how-to/determine-strandedness`.

Single-end and paired-end
-------------------------

Library layout is detected from the sample table (an ``orig_filename_R2``
column means paired-end), and rules adapt their inputs accordingly. All
samples in one workflow must share the same layout; for a mix, use
separate deployments (see :doc:`/how-to/multiple-workflows`).

Why downstream analysis is separate
-----------------------------------

The Snakefile ends at counts, bigWigs, and QC. Everything after that
(model design, contrasts, which genes to highlight, enrichment categories) is
project-specific and changes as the analysis proceeds, so it lives in R
Markdown files that you edit and re-render rather than in rules. See
:doc:`rnaseq-downstream`.
