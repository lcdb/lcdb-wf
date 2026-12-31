.. _ref-config-chipseq:

.. _chipseq-config:

ChIP-seq config
===============

Config keys read by :file:`workflows/chipseq/Snakefile`, in addition to
``sampletable`` (:ref:`ref-config-sampletable-key`) and the references keys
``genome`` and ``references`` (:ref:`ref-config-references`). The ChIP-seq
workflow ignores ``annotation``, ``organism`` and ``stranded`` which are for
RNA-seq.

See also: :ref:`howto-configure-peak-calling`,
:ref:`ref-outputs-chipseq`.

Example
-------

.. code-block:: yaml

    sampletable: "config/sampletable.tsv"
    genome:
      url: "https://s3ftp.flybase.org/genomes/Drosophila_melanogaster/dmel_r6.65_FB2025_04/fasta/dmel-all-chromosome-r6.65.fasta.gz"
    peak_calling:
      - label: gaf-wingdisc-pooled
        algorithm: macs
        ip:
          - gaf-wingdisc-1
          - gaf-wingdisc-2
        control:
          - input-wingdisc-1
          - input-wingdisc-2
        extra: '--nomodel --extsize 147'

      - label: gaf-wingdisc-1
        algorithm: epic2
        ip:
          - gaf-wingdisc-1
        control:
          - input-wingdisc-1

      - label: gaf-wingdisc-pooled-no-control
        algorithm: epic2
        ip:
          - gaf-wingdisc-1
          - gaf-wingdisc-2
        control: []

``peak_calling``
----------------

:Type: list of mappings, or ``null``
:Required: no
:Default: ``[]``

If this is missing, empty or ``null``, no peaks are called; alignment, merging,
bigWigs and QC still run.

One entry per peak-calling run. Each run creates
:file:`data/chipseq_peaks/{algorithm}/{label}/peaks.bed` and
:file:`peaks.bigbed` in the same directory. All runs are part of the default
target (``rule all``).

Keys of each run:

.. list-table::
   :header-rows: 1
   :widths: 14 16 12 58

   * - Key
     - Type
     - Required
     - Description
   * - ``label``
     - string
     - yes
     - Name of the run, used as the output directory name. Free-form. The
       pair (``label``, ``algorithm``) must be unique, so the same label can
       be used with different algorithms.
   * - ``algorithm``
     - string
     - yes
     - ``macs``, ``epic2`` or ``seacr``. See :ref:`ref-config-peak-callers`.
   * - ``ip``
     - list of strings
     - yes
     - IP (or ATAC, or CUT&RUN/CUT&Tag target) samples, given as values of
       the sample table's ``merged_label`` column
       (:ref:`chipseq-sampletable`), which if empty defaults to the sample
       names in the first column. Multiple values are passed to the peak caller
       together.
   * - ``control``
     - list of strings
     - yes
     - Input or IgG control samples, as ``merged_label`` values. The key must
       be present; use ``[]`` for no control (``epic2`` or ``seacr``).
   * - ``threshold``
     - number
     - SEACR without control only
     - Required when ``algorithm: seacr`` and ``control: []``. Must be
       strictly between 0 and 1; e.g. ``0.01`` selects the top 1% of signal
       blocks. Ignored for control-based SEACR runs and other algorithms.
   * - ``extra``
     - string
     - no
     - Extra arguments passed verbatim to the peak caller's command line.
       Default ``''``. Ignored by ``seacr``.

Each ``ip`` and ``control`` value selects the merged, deduplicated BAM
:file:`data/chipseq_merged/{merged_label}/{merged_label}.cutadapt.unique.nodups.merged.bam`.
A value that doesn't match any ``merged_label`` fails with ``No technical
replicates found for label ...``.

.. _ref-config-peak-callers:

Peak callers
------------

.. list-table::
   :header-rows: 1
   :widths: 12 30 18 40

   * - ``algorithm``
     - Command
     - ``control``
     - Notes
   * - ``macs``
     - ``macs3 callpeak -c CONTROL... -t IP... --outdir DIR --name LABEL EXTRA``
     - at least one required
     - Writes MACS3's own files (``LABEL_peaks.narrowPeak`` or, with
       ``--broad``, ``LABEL_peaks.broadPeak``, plus ``LABEL_peaks.xls``, etc.)
       into the run directory. MACS3 defaults apply (e.g. ``--gsize hs``);
       set ``--gsize`` and, for paired-end data, ``--format BAMPE`` in
       ``extra``.
   * - ``epic2``
     - ``epic2 [-c CONTROL...] EXTRA-t IP... --chromsizes CHROMSIZES``
     - optional (``[]``)
     - ``-c`` is left out when ``control`` is empty. ``extra`` is placed
       directly before ``-t`` with no separating space, so a non-empty
       ``extra`` must end with a space (e.g. ``'--bin-size 100 '``).
   * - ``seacr``
     - ``SEACR_1.3.sh IP.bedgraph CONTROL.bedgraph norm relaxed PREFIX``
       or ``SEACR_1.3.sh IP.bedgraph THRESHOLD non relaxed PREFIX``
     - optional (``[]``); first entry used if supplied
     - For CUT&RUN. Uses only the first ``ip`` and first ``control`` entry.
       Without a control, requires ``threshold`` and skips normalization.
       Bedgraphs are made with ``bamCoverage --binSize 1 --extendReads 300
       --minMappingQuality 20 --samFlagExclude 1024 --skipNonCoveredRegions``.
       ``extra`` is not used. The relaxed peaks are converted to BED6.

For every algorithm, the final :file:`peaks.bed` has intervals with
non-positive coordinates removed, is clipped to the chromosome sizes in
:file:`{references}/genome.chromsizes`, and is sorted with ``bedSort``. The
``bed_to_bigbed`` rule then makes :file:`peaks.bigbed`, choosing the bigBed
format from the number of BED columns (narrowPeak, broadPeak, epic2 with
control, or epic2 without control); scores are rescaled to 0--1000. An empty
:file:`peaks.bed` gives an empty :file:`peaks.bigbed`.
