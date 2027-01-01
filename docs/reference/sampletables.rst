.. _ref-sampletables:

.. _sampletables:

Sample tables
=============

Each row describes one sequencing run of one library. Both workflows use the
same :ref:`ref-sampletables-common`. For a worked example, see
:ref:`howto-make-sampletable`.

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

.. _ref-sampletables-common:

Common columns
--------------

.. list-table::
   :header-rows: 1
   :widths: 25 20 55

   * - Column
     - Required
     - Description
   * - First column (any header)
     - yes
     - Unique sample name used in output paths. Must not contain ``/``.
   * - ``orig_filename``
     - unless using SRA
     - Path to the single-end or R1 FASTQ.
   * - ``orig_filename_R2``
     - paired-end FASTQs
     - Path to the R2 FASTQ. Its presence makes every row paired-end.
   * - ``Run``
     - SRA downloads
     - Run accession. See :ref:`ref-sampletables-sra`.
   * - ``layout`` or ``LibraryLayout``
     - SRA tables
     - If ``orig_filename_R2`` is absent, ``PE`` or ``paired`` (case-insensitive)
       indicates paired-end; otherwise the default is single-end. Supply at
       most one of these columns.

All rows must have the same layout. FASTQs must be gzipped regardless of
extension. Paths are relative to the workflow directory unless absolute.
Each FASTQ path must be unique across both filename columns.

The Snakefiles ignore extra metadata columns. Track hubs can use them as
subgroups.

.. _rnaseq-sampletable:

RNA-seq columns
---------------

RNA-seq requires no additional columns beyond the :ref:`ref-sampletables-common`.
The downstream analysis reads the table as ``colData``, renames the first
column to ``samplename`` in memory and uses it for row names. If the table
already has a ``samplename`` column, it must be first.

A library identifier can group :ref:`technical replicates <howto-techreps-rnaseq>`
for summing counts in R (see ``collapse_by`` in :ref:`ref-config-downstream-main`).

.. _chipseq-sampletable:

ChIP-seq columns
----------------

In addition to the :ref:`ref-sampletables-common`, ChIP-seq recognizes two
optional columns:

``merged_label``
    Library name. Runs with the same name are merged. Empty cells default
    to the sample name in the first column.
``label``
    Legacy fallback used only if the entire ``merged_label`` column is absent.
    If neither column exists, each sample name is its own merged label.

The ``antibody``, ``biological_material`` and ``replicate`` columns in the
example tables are metadata only. Peak-calling ``ip`` and ``control`` entries
refer to merged labels, not antibody names -- though you may find it helpful to
name samples after antibodies. See :ref:`howto-techreps-chipseq` for an example
and :ref:`ref-outputs-chipseq-merged` for the resulting files.

.. _ref-sampletables-fastq:

FASTQ symlinks
--------------

Both workflows create relative symlinks to the original FASTQs. For example,
a sample named ``t1`` with paired reads in :file:`workflows/rnaseq/other-data/`
has these links under :file:`workflows/rnaseq/`:

.. code-block:: text

    data/rnaseq_samples/t1/t1_R1.fastq.gz -> ../../../other-data/treatment_1_1.fq.gz
    data/rnaseq_samples/t1/t1_R2.fastq.gz -> ../../../other-data/treatment_1_2.fq.gz

ChIP-seq uses :file:`data/chipseq_samples/` instead. Single-end samples
have only the R1 link.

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
