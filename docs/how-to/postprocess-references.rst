.. _howto-postprocess-references:

Post-process reference files
============================

This is an intentionally complex example to demonstrate the flexibility.
Consider adding ERCC spike-ins to an *S. pombe* reference. This is challenging
because only a GFF file is available for *S. pombe* (requiring post-processing
into GTF), and there is no ERCC spike-in GTF so we need to create our own from
the FASTA file.

To do this, edit both ``genome`` and ``annotation`` in
:file:`config/config.yaml`. Supply the ERCC FASTA last in both URL lists. The
genome step appends the spike-in sequences. The annotation step converts the
Ensembl GFF to GTF before adding annotations generated from the ERCC FASTA.

See :ref:`ref-postprocess-functions` for the function signature, config syntax
and other operations such as filtering or renaming chromosomes.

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
