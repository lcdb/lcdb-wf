.. _ref-outputs-references:

References directory
====================

By default, reference files will be downloaded to the :file:`references`
directory within the current workflow. Aligner indexes will be built here as well.

For ChIP-seq, the references directory will look like:

.. code-block:: text

  references/
  ├── genome.fa.gz  # Downloaded FASTA
  ├── bowtie2/  # bowtie2 index
  │   └── genome.*.bt2
  └── genome.chromsizes  # chromsizes from fasta

For RNA-seq, it will look like:

.. code-block:: text

  references/
  ├── bowtie2/  # bowtie2 index for rRNA
  │   └── rrna.*.bt2
  ├── salmon/  # salmon index
  ├── star/   # STAR index
  ├── annotation.gtf.gz  # downloaded GTF
  ├── annotation.refflat # GTF converted to refflat
  ├── annotation.bed12   # GTF converted to bed12
  ├── annotation.mapping.tsv.gz  # TSV of attributes from GTF
  ├── genome.fa.gz  # downloaded FASTA
  ├── genome.fa.fai  # chrom sizes
  ├── rrna.fa.gz  # rRNA sequence for organism from SILVA
  └── transcriptome.fa.gz  # created from genome FASTA and GTF
