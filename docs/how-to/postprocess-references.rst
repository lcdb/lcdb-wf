.. _howto-postprocess-references:

Post-process reference files
============================

In some cases, reference files may need to be modified after download. This is
becoming increasingly rare thanks to updates from providers like Ensembl and
NCBI, but sometimes files need to be post-processed. For example:

- sometimes only a GFF is available, so it needs to be post-processed into GTF format
- removing extra chromosomes
- renaming chromosomes (e.g. to match UCSC Genome Browser nomenclature)
- adding transgenic constructs to FASTA and/or GTF
- removing problematic annotations (like trans-splicing events which some tools have issues with)

This is a bit of an advanced topic. See the help and comments in
``lib.utils.download_and_postprocess`` (in the file :file:`lib/utils.py`) for
details; the following attempts to provide enough information and direction
for you to implement your own customizations.

See :ref:`ref-postprocess-functions` for the required function signature and the config syntax.

Here is a complete (and complex) example to illustrate the mechanism. In this
example, we want to include ERCC spike-ins to the reference genome as well as
to the GTF file so we can quantify them. However, only a GFF file is available
for *S. pombe*, so we also need to post-process that into a GTF before
appending ERCC annotations. As another wrinkle, there is no ERCC spike-in GTF,
so we need to create our own from the FASTA file. Here is how this would be
configured:

.. code-block:: yaml

    genome:
      url:
        # S. pombe fasta
        - "ftp://ftp.ensemblgenomes.org/pub/fungi/release-41/fasta/schizosaccharomyces_pombe/dna/Schizosaccharomyces_pombe.ASM294v2.dna_sm.toplevel.fa.gz"
        # ERCC fasta
        - "https://tsapps.nist.gov/srmext/certificates/documents/SRM2374_Sequence_v1.FASTA"
      postprocess:
        # See lib/postprocess/ercc.py
        function: "lib.postprocess.ercc.add_fasta_to_genome"

    annotation:
      url:
        # S. pombe GFF, which needs to be converted to GTF
        - "ftp://ftp.ensemblgenomes.org/pub/fungi/release-41/gff3/schizosaccharomyces_pombe/Schizosaccharomyces_pombe.ASM294v2.41.gff3.gz"

        # ERCC GTF is not available; conversion function needed to convert
        # fasta to GTF
        - "https://tsapps.nist.gov/srmext/certificates/documents/SRM2374_Sequence_v1.FASTA"

      postprocess:
        function: "lib.postprocess.ercc.add_gtf_to_genome"
        kwargs:
          # As per the docs for add_gtf_to_genome(), this function will be
          # applied to all but the last input file. It is specified as a string
          # here, but the config-processing system will resolve this to the
          # actual function and pass that along to add_gtf_to_genome
          __preprocess__: "lib.utils.gff2gtf"

The end result is a genomic fasta with ERCC spike-ins added and a GTF version
of Ensembl's GFF file with ERCC spike-ins added as additional annotations.
The source code is the best guide to how this works; see also
:doc:`/reference/postprocess-functions`.

.. seealso::

  - :doc:`/reference/postprocess-functions`
  - :doc:`/how-to/configure-references`
  - :doc:`/reference/config/references`
