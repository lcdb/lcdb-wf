.. _ref-reference-templates:

Reference config templates
==========================

:file:`include/reference_config_templates/` has ready-made config files that
set ``organism``, ``genome`` and ``annotation``
(:ref:`ref-config-references`). Add one to a new project with
``deploy.py --organism`` (:ref:`howto-deploy-organism`), or see
:ref:`howto-configure-references` for other ways to use them.

Paths are relative to :file:`include/reference_config_templates/`.

.. list-table::
   :header-rows: 1
   :widths: 34 20 22 24

   * - File
     - ``organism``
     - Assembly / annotation
     - Notes
   * - :file:`Homo_sapiens/GENCODE.yaml`
     - Homo sapiens
     - GRCh38 primary assembly, GENCODE v49
     - Meant to track the latest GENCODE release.
   * - :file:`Homo_sapiens/GENCODE_v19.yaml`
     - Homo sapiens
     - GRCh37.p13, GENCODE v19
     - Chromosomes filtered to the primary assembly (``chr*`` plus unplaced
       ``GL000191.1``--``GL000249.1``) with ``filter_fasta_chroms`` and
       ``filter_gtf_chroms``. :file:`GRCh37.yaml` and :file:`hg19.yaml` are
       identical copies.
   * - :file:`Mus_musculus/GENCODE_M38.yaml`
     - Mus musculus
     - GRCm39 primary assembly, GENCODE vM38
     -
   * - :file:`Mus_musculus/GENCODE_M25.yaml`
     - Mus musculus
     - GRCm38 primary assembly, GENCODE vM25
     - Last GENCODE release for GRCm38 (mm10).
   * - :file:`Rattus_norvegicus/GRCr8.yaml`
     - Rattus norvegicus
     - GRCr8, Ensembl 115
     - Soft-masked toplevel FASTA.
   * - :file:`Danio_rerio/GRCz11.yaml`
     - Danio rerio
     - GRCz11 primary assembly, Ensembl 115
     - Soft-masked.
   * - :file:`Drosophila_melanogaster/r6.65.yaml`
     - Drosophila melanogaster
     - FlyBase r6.65 (FB2025_04)
     - FlyBase chromosome names (``2L``, not ``chr2L``).
   * - :file:`Saccharomyces_cerevisiae/S288C.yaml`
     - Saccharomyces cerevisiae
     - R64-1-1, Ensembl 115
     - :file:`R64-1-1.115.yaml` is an identical copy.
   * - :file:`Schizosaccharomyces_pombe/ASM294v2.yaml`
     - Schizosaccharomyces pombe
     - ASM294v2, Ensembl Fungi 62
     - Only GFF3 is available, converted with ``lib.utils.gff2gtf``.
   * - :file:`Escherichia_coli/ASM584v2.yaml`
     - Escherichia coli
     - ASM584v2 (K-12 MG1655), NCBI RefSeq
     - :file:`K-12_substr.yaml` is an identical copy.
   * - :file:`Plodia_interpunctella/ilPloInte3.2.yaml`
     - Plodia interpunctella
     - ilPloInte3.2, NCBI RefSeq
     -
   * - :file:`test.yaml`
     - Drosophila melanogaster
     - Small dm6 subset from `lcdb-test-data
       <https://github.com/lcdb/lcdb-test-data>`__
     - Uncompressed sources, gzipped with ``lib.utils.gzipped``. Used by
       :file:`run_test.sh` in the RNA-seq and ChIP-seq workflows.

The templates don't set ``stranded``, ``sampletable`` or ``peak_calling``; those
come from the workflow's :file:`config/config.yaml` or ``--config``. The
ChIP-seq workflow ignores ``annotation`` and ``organism``, so any template
works for it.

.. seealso::

  - :doc:`/how-to/configure-references`
  - :doc:`/reference/config/references`
