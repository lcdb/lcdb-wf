.. _ref-sampletables:

.. _sampletables:

Sample tables
=============

A sample table lists one sequenced library per row, with the FASTQ files to
use and any metadata. See :ref:`howto-make-sampletable` for tips on writing
one.

.. _ref-config-sampletable-key:

Location and format
-------------------

Config key ``sampletable``
    :Type: string (path)
    :Required: no
    :Default: ``config/sampletable.tsv``

    Path relative to the workflow directory. Override it in the config file
    or on the command line with ``snakemake --config
    sampletable=config/mytable.csv``.

Format
    The file extension sets the delimiter: ``.tsv`` is tab-separated,
    ``.csv`` is comma-separated. Any other extension is an error.

Header
    The first non-comment line is the header.

Comments and blank lines
    Lines starting with ``#`` and empty lines are skipped. A ``#`` later in
    a line also starts a comment, so values can't contain ``#``.

First column
    The sample name, whatever its header (``samplename``, ``sample``,
    ``sampleid``, ...). Values must be unique. Sample names appear in output
    paths (:file:`data/rnaseq_samples/{sample}/...`) and must not contain
    ``/``. The downstream RNA-seq template renames this column to
    ``samplename`` in memory and uses it for row names. If the table already
    has a ``samplename`` column, it must be first.

Layout
    All rows must be single-end or all paired-end; mixing is an error. A
    table is paired-end if it has an ``orig_filename_R2`` column. Otherwise,
    a ``layout`` or ``LibraryLayout`` column (not both) with the value ``PE``
    or ``paired`` (case-insensitive) marks a row as paired-end; any other
    value means single-end.

Extra columns
    Columns not listed below are ignored by the Snakefiles. They are still
    useful as metadata: the downstream RNA-seq analysis reads the table as
    colData (:ref:`ref-config-downstream`), and track hub subgroups use
    column names.

FASTQ symlinks
--------------

The ``orig_filename`` (and ``orig_filename_R2``) files are linked with
relative symlinks into the workflow's sample directory, so the input files
can stay where they are:

.. code-block:: text

    data/{rnaseq,chipseq}_samples/{sample}/{sample}_R1.fastq.gz -> orig_filename
    data/{rnaseq,chipseq}_samples/{sample}/{sample}_R2.fastq.gz -> orig_filename_R2

Input files must be gzipped FASTQ (whatever their extension). Relative
``orig_filename`` paths are relative to the workflow directory. For example,
from :file:`workflows/rnaseq`:

.. code-block:: text

  sample  orig_filename                   orig_filename_R2
  t1      other-data/treatment_1_1.fq.gz  other-data/treatment_1_2.fq.gz

gives

.. code-block:: text

  data/rnaseq_samples/t1/t1_R1.fastq.gz -> ../../../other-data/treatment_1_1.fq.gz
  data/rnaseq_samples/t1/t1_R2.fastq.gz -> ../../../other-data/treatment_1_2.fq.gz

.. _rnaseq-sampletable:

RNA-seq columns
---------------

.. list-table::
   :header-rows: 1
   :widths: 20 18 62

   * - Column
     - Required
     - Description
   * - (first column)
     - yes
     - Sample name. Unique.
   * - ``orig_filename``
     - yes, unless SRA
     - Path to the R1 (or single-end) gzipped FASTQ.
   * - ``orig_filename_R2``
     - paired-end only
     - Path to the R2 gzipped FASTQ. Its presence makes every row
       paired-end.
   * - ``layout`` or ``LibraryLayout``
     - SRA only
     - ``PE``/``paired`` or ``SE``/``single``. Used when there is no
       ``orig_filename_R2`` column.
   * - ``Run``
     - SRA only
     - SRA run accession. See :ref:`ref-sampletables-sra`.

Minimal single-end example:

.. code-block:: text

    sample   orig_filename
    c1       /data/c1_R1.fastq.gz
    c2       /data/c2_R1.fastq.gz
    t1       other-data/treatment_1_1.fq.gz
    t2       ../../raw-data/t2_1.fq.gz

Paired-end example:

.. code-block:: text

    sample   orig_filename                   orig_filename_R2
    c1       /data/c1_R1.fastq.gz            /data/c1_R2.fastq.gz
    c2       /data/c2_R1.fastq.gz            /data/c2_R2.fastq.gz
    t1       other-data/treatment_1_1.fq.gz  other-data/treatment_1_2.fq.gz
    t2       ../../raw-data/t2_1.fq.gz       ../../raw-data/t2_2.fq.gz

Technical replicates are listed as separate rows and combined later in R
(``collapse_by``, :ref:`ref-config-downstream-main`). See
:ref:`decisions-techreps`.

.. _chipseq-sampletable:

ChIP-seq columns
----------------

.. list-table::
   :header-rows: 1
   :widths: 20 18 62

   * - Column
     - Required
     - Description
   * - (first column)
     - yes
     - Sample name. Unique.
   * - ``orig_filename``
     - yes, unless SRA
     - Path to the R1 (or single-end) gzipped FASTQ.
   * - ``orig_filename_R2``
     - paired-end only
     - Path to the R2 gzipped FASTQ.
   * - ``layout`` or ``LibraryLayout``
     - SRA only
     - As for RNA-seq.
   * - ``Run``
     - SRA only
     - As for RNA-seq.
   * - ``merged_label``
     - no
     - Name of the merged library. Rows with the same value are technical
       replicates and are merged. Empty values are filled in with the sample
       name. If the column is missing, ``label`` is used; if that is missing
       too, the sample name is used. Peak-calling ``ip`` and ``control``
       entries refer to these values (:ref:`ref-config-chipseq`).
   * - ``label``
     - no
     - Legacy name for ``merged_label`` (before v2.0). Used only when
       ``merged_label`` is missing.

The ``antibody``, ``biological_material`` and ``replicate`` columns in the
example tables are metadata only.

Merging
~~~~~~~

For each ``merged_label``, the per-sample deduplicated BAMs are merged with
``samtools merge`` and deduplicated again with Picard ``MarkDuplicates``
(``REMOVE_DUPLICATES=true``). If there is only one sample, the merged BAM is a
symlink to it. Either way, the result is
:file:`data/chipseq_merged/{merged_label}/{merged_label}.cutadapt.unique.nodups.merged.bam`,
and bigWigs and peak calls are made from these merged BAMs. Per-sample QC is
kept for each technical replicate. See :ref:`decisions-techreps`.

Example with technical replicates ``ip1a`` and ``ip1b``:

.. code-block:: text

  samplename  merged_label  orig_filename
  ip1a        ip1           /data/run1/ip1.fq.gz
  ip1b        ip1           /data/run2/ip1.fq.gz
  ip2                       /data/run1/ip2.fq.gz
  input1                    /data/run1/input1.fq.gz

This gives the merged labels ``ip1`` (from ``ip1a`` and ``ip1b``), ``ip2`` and
``input1``. Filling in the empty values gives the same result:

.. code-block:: text

  samplename  merged_label  orig_filename
  ip1a        ip1           /data/run1/ip1.fq.gz
  ip1b        ip1           /data/run2/ip1.fq.gz
  ip2         ip2           /data/run1/ip2.fq.gz
  input1      input1        /data/run1/input1.fq.gz

.. _ref-sampletables-sra:

SRA sample tables
-----------------

If the table has a ``Run`` column with any value starting with ``SRR``, reads
are downloaded from SRA instead of read from ``orig_filename``:

- ``orig_filename`` and ``orig_filename_R2`` are ignored and replaced with
  :file:`original_data/sra_samples/{sample}/{sample}_R{1,2}.fastq.gz`.
- The ``fastq_dump`` rule downloads each ``Run`` accession with
  ``fastq-dump`` (``--split-files`` for paired-end).
- If every ``Run`` value starts with ``SRR``, a ``layout`` or
  ``LibraryLayout`` column is required (SRA's ``LibraryLayout`` column, with
  values ``SINGLE``/``PAIRED``, works as-is).

An SRA Run Selector metadata table can be used directly. Its first column is
``Run``, so the accessions become the sample names unless you add a column of
readable names in front.

.. code-block:: text

    Run,LibraryLayout
    SRR948304,PAIRED
    SRR948305,PAIRED

.. seealso::

  - :doc:`/how-to/make-sampletable`
  - :doc:`/how-to/technical-replicates`
  - :doc:`/explanation/chipseq-workflow`
