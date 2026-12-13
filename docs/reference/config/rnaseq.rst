.. _ref-config-rnaseq:

.. _rnaseq-config:

RNA-seq config
==============

For RNA-seq, in addition to the genome fasta file described above, you also need:

- ``annotation``, structured similar to ``genome``, which specifies a gzipped
  GTF file. A transcriptome fasta is automatically built from the genome fasta
  and this GTF.
- ``organism`` which will be used to screen ribosomal RNA. Technically, this is
  searching for the string in the SILVA rRNA database's fasta records.
- ``stranded`` of the libraries, which is used for automatically
  configuring strand-specific tools. The options are:
  - ``fr-firststrand`` for dUTP libraries
  - ``fr-secondstrand`` for ligation libraries
  - ``unstranded`` for libraries without strand specificity.

See :ref:`howto-determine-strandedness` if you are not sure which to use.

Here is an example for human:

.. code-block:: yaml

    organism: "Homo sapiens"
    genome:
      url: "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/GRCh38.primary_assembly.genome.fa.gz"
    annotation:
      url: "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.primary_assembly.annotation.gtf.gz"
    stranded: "fr-firststrand"
