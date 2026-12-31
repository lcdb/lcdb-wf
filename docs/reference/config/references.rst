.. _ref-config-references:

.. _reference-config:

References config
=================

Config keys that define the reference genome and annotation. Both workflows
use ``genome`` and ``references``; only RNA-seq uses ``annotation``.

See also: :ref:`howto-configure-references`,
:ref:`howto-postprocess-references`, :ref:`ref-reference-templates`,
:ref:`ref-outputs-references`, and :ref:`decisions-references` for why each
workflow has its own references directory.

Example
-------

.. code-block:: yaml

    genome:
      url: "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh38.primary_assembly.genome.fa.gz"

    annotation:
      url: "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz"

    # optional
    references: "references"

.. _ref-config-genome:

``genome``
----------

:Type: mapping
:Required: yes (RNA-seq and ChIP-seq)

Source of the genome FASTA. The result will become
:file:`{references}/genome.fa.gz`, and all aligner indexes are built from it.

``genome.url``
    :Type: string, or list of strings
    :Required: yes

    Where to get the file. Supported schemes:

    - ``http://``, ``https://``, ``ftp://``: downloaded with ``wget``.
    - ``file://PATH``: copied with ``cp``. ``file:///data/genome.fa.gz``
      (three slashes) is an absolute path; ``file://data/genome.fa.gz`` (two
      slashes) is relative to the workflow directory.

    If a list is given, each URL is fetched to its own temporary file. All of
    them are passed to ``postprocess`` together. With no ``postprocess``,
    only a single URL is supported.

``genome.postprocess``
    :Type: string, mapping, list, or ``null``
    :Required: no
    :Default: ``null``

    Function(s) to run on the downloaded file(s). With ``null``, the downloaded
    file is used as-is, so it must already be gzipped; use
    ``lib.utils.gzipped`` as the postprocess function when the source is
    uncompressed. The final file must be gzipped or the rule fails. See
    :ref:`ref-postprocess-functions` for the syntax and the available
    included functions as well as how to write your own..

.. _ref-config-annotation:

``annotation``
--------------

:Type: mapping
:Required: RNA-seq only (ignored by ChIP-seq)

Source of the GTF annotation. The result will become
:file:`{references}/annotation.gtf.gz`. It is used for the STAR index, the
transcriptome FASTA (and thus the Salmon index), featureCounts, the refFlat and
BED12 conversions, and the attribute mapping table.

``annotation.url``
    Similar to ``genome.url`` but for annotation. The final file must be a gzipped GTF (not GFF;
    use ``lib.utils.gff2gtf`` to convert).

``annotation.postprocess``
    Similar to ``genome.postprocess`` but for annotation.

.. _ref-config-mappings:

``annotation.mappings``
    :Type: mapping
    :Required: no
    :Default: ``{}`` (all feature types, all attributes)

    Options for building :file:`{references}/annotation.mapping.tsv.gz`, a TSV
    with one column per GTF attribute (``gene_id``, ``gene_name``, ...) plus
    ``__featuretype__``, and one row per unique combination of attributes.
    The keys configured here are passed to ``lib.utils.mappings_tsv()``:

    .. list-table::
       :header-rows: 1
       :widths: 25 15 60

       * - Key
         - Type
         - Description
       * - ``include_featuretypes``
         - list
         - Only use these GTF feature types (column 3).
       * - ``exclude_featuretypes``
         - list
         - Skip these GTF feature types. Can't be used together with
           ``include_featuretypes``.
       * - ``include_attributes``
         - list
         - Only write these attributes as columns.
       * - ``exclude_attributes``
         - list
         - Don't write these attributes. Can't be used together with
           ``include_attributes``.

    ``__featuretype__`` is always written. Rows that are identical after
    removing attributes are collapsed. An attribute listed in
    ``include_attributes`` that isn't in the GTF gives an empty column.

    For example, to get a smaller table with one row per transcript:

    .. code-block:: yaml

        annotation:
          url: "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz"
          mappings:
            include_featuretypes: [transcript]
            include_attributes: [gene_id, gene_name, transcript_id]

.. _ref-config-references-key:

``references``
--------------

:Type: string (directory path)
:Required: no
:Default: ``references``

Directory where reference files are downloaded and indexes are built. The
directory is created if needed. File names inside it are generic
(``genome.fa.gz``, ``annotation.gtf.gz``, ``star/``, ...), so a directory
should hold only one genome/annotation combination. See
:ref:`ref-outputs-references` for the layout.
