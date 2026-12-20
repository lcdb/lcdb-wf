.. _ref-outputs-references:

References directory
====================

Reference files are downloaded to, and indexes built in, the directory set by
the ``references`` config key (default :file:`references`, relative to the
workflow directory; :ref:`ref-config-references-key`). Each workflow builds
only what it needs.

ChIP-seq
--------

.. code-block:: text

  references/
  ├── genome.fa.gz                # from genome: url (+ postprocess)
  ├── genome.chromsizes           # chromosome sizes (Picard CreateSequenceDictionary), sorted
  ├── bowtie2/
  │   ├── genome.*.bt2            # Bowtie2 index
  │   └── genome.fa -> ../genome.fa.gz
  └── logs/

RNA-seq
-------

.. code-block:: text

  references/
  ├── genome.fa.gz                # from genome: url (+ postprocess)
  ├── genome.fa                   # uncompressed copy
  ├── genome.fa.fai               # samtools faidx
  ├── annotation.gtf.gz           # from annotation: url (+ postprocess)
  ├── annotation.gtf              # uncompressed copy
  ├── annotation.refflat          # for Picard CollectRnaSeqMetrics
  ├── annotation.bed12            # for RSeQC
  ├── annotation.mapping.tsv.gz   # GTF attributes table (see annotation: mappings)
  ├── transcriptome.fa            # gffread from genome.fa + annotation.gtf
  ├── transcriptome.fa.gz
  ├── transcriptome.log
  ├── rrna.fa.gz                  # SILVA rRNA sequences matching organism
  ├── bowtie2/
  │   ├── rrna.*.bt2              # Bowtie2 index of rrna.fa.gz
  │   └── rrna.fa.gz -> ../rrna.fa.gz
  ├── star/                       # STAR index (Genome, SA, SAindex, ..., Log.out)
  │   └── genome.fa -> ../genome.fa
  ├── salmon/                     # Salmon index of transcriptome.fa.gz
  └── logs/

The uncompressed :file:`genome.fa`, :file:`annotation.gtf` and
:file:`transcriptome.fa` are made by the generic ``unzip`` rule (or by
``gffread``) as inputs for tools that need them. The STAR index is built with
``--sjdbOverhang 100`` and the GTF.

The RNA-seq workflow can also build :file:`genome.chromsizes`, but it isn't
part of the default targets.

Logs
----

:file:`logs/` holds the download/postprocess logs
(:file:`genome.fa.gz.log`, :file:`annotation.gtf.gz.log`,
:file:`rrna.fa.log`) and index-building logs (:file:`bowtie2_genome.log`,
:file:`bowtie2_rrna.log`, :file:`star.log`, :file:`salmon.log`,
:file:`genome.chromsizes.log`, :file:`annotation.refflat.log`).

.. seealso::

  - :doc:`/how-to/configure-references`
  - :doc:`/reference/config/references`
