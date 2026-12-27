.. _ref-config:

.. _config:


Configuration
=============

Each workflow reads two files: a **config file** (YAML) and a **sample table**
(TSV or CSV).

- Config keys: :ref:`ref-config-references`, :ref:`ref-config-rnaseq`,
  :ref:`ref-config-chipseq`
- Sample table columns: :ref:`ref-sampletables`
- Downstream RNA-seq (R Markdown) config: :ref:`ref-config-downstream`

.. _configfiles:

Config file
-----------

Default location
    :file:`config/config.yaml`, relative to the workflow directory
    (e.g. :file:`workflows/rnaseq`). Each Snakefile declares
    ``configfile: "config/config.yaml"``. This file must exist unless
    configuration files are supplied explicitly with ``--configfile``.
    Those files, together with any ``--config`` overrides, must provide
    the required settings.

Additional files
    ``snakemake --configfile FILE [FILE ...]`` merges the supplied files on
    top of the default file, if it exists. Keys in later files replace keys
    in earlier ones; nested
    dictionaries are merged key by key. Use this with
    :ref:`ref-reference-templates`; see :ref:`howto-configure-references`.

Single values
    ``snakemake --config KEY=VALUE`` overrides one top-level key, e.g.
    ``--config stranded=unstranded``.

Relative paths
    All relative paths in the config (``sampletable``, ``references``,
    ``file://`` URLs) are relative to the workflow directory, which is the
    directory Snakemake is run from.

The default :file:`workflows/rnaseq/config/config.yaml` sets only
``sampletable`` and ``stranded``, and the default
:file:`workflows/chipseq/config/config.yaml` sets only ``sampletable`` and
example peak-calling runs. The reference keys (``genome``, plus ``annotation``
and ``organism`` for RNA-seq) must come from another config file, usually
a reference template.

Top-level keys
--------------

.. list-table::
   :header-rows: 1
   :widths: 18 12 12 58

   * - Key
     - RNA-seq
     - ChIP-seq
     - Description
   * - ``sampletable``
     - optional
     - optional
     - Path to the sample table. Default ``config/sampletable.tsv``. See
       :ref:`ref-config-sampletable-key`.
   * - ``genome``
     - required
     - required
     - Genome FASTA source. See :ref:`ref-config-genome`.
   * - ``annotation``
     - required
     - ignored
     - GTF annotation source. See :ref:`ref-config-annotation`.
   * - ``references``
     - optional
     - optional
     - Directory for reference files and indexes. Default ``references``.
       See :ref:`ref-config-references-key`.
   * - ``organism``
     - required
     - ignored
     - Organism name used to select rRNA sequences. See
       :ref:`ref-config-organism`.
   * - ``stranded``
     - required
     - ignored
     - Library strandedness. See :ref:`ref-config-stranded`.
   * - ``chipseq``
     - ignored
     - optional
     - Peak-calling runs. See :ref:`ref-config-chipseq`.

Keys not listed here are ignored. Several files in :file:`test/test_configs/`
still contain v1.x keys (``patterns``, ``references_dir``, ``aligner``,
``rrna``, ``gtf``, ``salmon``, ``fastq_screen``, ``merged_bigwigs``,
``include_references``); the v2.0 workflows don't read them.

Validation
----------

Before building the DAG, the workflows check the config and sample table and
stop with an error if:

- the first column of the sample table has duplicate values;
- ``orig_filename`` and ``orig_filename_R2`` values (together) are not unique;
- ``genome`` or ``genome.url`` is missing;
- (RNA-seq) ``annotation``, ``annotation.url``, ``stranded`` or ``organism`` is
  missing;
- the sample table mixes single-end and paired-end samples;
- (ChIP-seq) two peak-calling runs share the same ``label`` *and*
  ``algorithm``.

These checks are in ``preflight()``, ``rnaseq_preflight()``,
``chipseq_preflight()`` and ``detect_layout()`` in :file:`lib/utils.py`, and
``peak_calling_dict()`` in :file:`lib/chipseq.py`.

.. toctree::
   :maxdepth: 1

   references
   rnaseq
   chipseq
   downstream
