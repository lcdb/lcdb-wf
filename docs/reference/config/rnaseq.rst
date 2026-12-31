.. _ref-config-rnaseq:

.. _rnaseq-config:

RNA-seq config
==============

Config keys read by :file:`workflows/rnaseq/Snakefile`, in addition to
``sampletable`` (:ref:`ref-config-sampletable-key`) and the references keys
``genome``, ``annotation`` and ``references`` (:ref:`ref-config-references`).

Example
-------

.. code-block:: yaml

    sampletable: "config/sampletable.tsv"
    organism: "Homo sapiens"
    stranded: "fr-firststrand"
    genome:
      url: "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh38.primary_assembly.genome.fa.gz"
    annotation:
      url: "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz"

.. _ref-config-organism:

``organism``
------------

:Type: string
:Required: yes

Selects the rRNA sequences used for rRNA screening. The
`SILVA <https://www.arb-silva.de/>`__ release 138.1 LSU and SSU NR99 FASTAs are
downloaded, and only records whose description line contains this string
(case-sensitive substring match) are kept in :file:`{references}/rrna.fa.gz`.
Use the scientific name, e.g. ``"Homo sapiens"``, ``"Drosophila
melanogaster"``. If nothing matches, the rRNA FASTA is empty and the rRNA
index and rRNA percentages won't be usable.

The reference templates (:ref:`ref-reference-templates`) set this key.

.. _ref-config-stranded:

``stranded``
------------

:Type: string
:Required: yes
:Allowed values: ``fr-firststrand``, ``fr-secondstrand``, ``unstranded``

Strandedness of the libraries. Any other value fails with a ``KeyError``. It
sets the strand arguments of these tools:

.. list-table::
   :header-rows: 1
   :widths: 22 26 26 26

   * - Tool (rule)
     - ``fr-firststrand``
     - ``fr-secondstrand``
     - ``unstranded``
   * - featureCounts (``featurecounts``)
     - ``-s2``
     - ``-s1``
     - ``-s0``
   * - Picard CollectRnaSeqMetrics (``collectrnaseqmetrics``)
     - ``STRAND=SECOND_READ_TRANSCRIPTION_STRAND``
     - ``STRAND=FIRST_READ_TRANSCRIPTION_STRAND``
     - ``STRAND=NONE``
   * - bamCoverage, ``*.pos.bigwig`` (``bigwig_pos``)
     - ``--filterRNAstrand forward``
     - ``--filterRNAstrand reverse``
     - (none)
   * - bamCoverage, ``*.neg.bigwig`` (``bigwig_neg``)
     - ``--filterRNAstrand reverse``
     - ``--filterRNAstrand forward``
     - (none)

``fr-firststrand`` is typical of dUTP-based kits; ``fr-secondstrand`` of
ligation-based kits. Salmon always uses ``--libType=A`` (automatic detection)
and isn't affected. With ``unstranded``, the ``pos`` and ``neg`` bigWigs are
the same.

Changing ``stranded`` re-runs the rules above and the rules that depend on
their output (such as MultiQC). See :ref:`howto-determine-strandedness`.

Other keys
----------

The RNA-seq workflow also reads ``annotation.mappings``
(:ref:`ref-config-mappings`). It ignores ``peak_calling``.

.. seealso::

  - :doc:`/how-to/determine-strandedness`
  - :doc:`/how-to/configure-references`
  - :doc:`/explanation/rnaseq-workflow`
