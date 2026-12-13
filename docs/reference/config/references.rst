.. _ref-config-references:

.. _reference-config:

References config
=================

This section is just about the references part of the config; see
:ref:`rnaseq-config` and :ref:`chipseq-config` for any additional config for
those workflows.

Configuring references
----------------------

Both RNA-seq and ChIP-seq need a reference fasta configured, like this:

.. code-block:: yaml

  genome:
    url: <URL to gzipped FASTA file>


RNA-seq also needs a GTF annotation configured, which works similarly:

.. code-block:: yaml

  annotation:
    url: <URL to gzipped GTF>


The value of ``url`` can be a file (like
``file:///data/references/Homo_sapiens/gencode.fa.gz``) or any FTP or HTTP URL.

This is useful if you have existing reference files you want to use.

By default, reference files will be downloaded to the :file:`references`
directory within the current workflow. Aligner indexes will be built here as well.

See :ref:`ref-outputs-references` for the resulting directory layout.

See :ref:`decisions-references` for a discussion on why it's done this way. You
can control this behavior by using the optional ``references`` entry in the
config file, which will instead look for (and create if needed) the specified
directory. If you do this, keep in mind that each reference directory uses
generic labels like ``genome``, ``annotation``, etc, so using the same
directory for different organisms will cause the files to be overwritten for
the last-run organism. So if you use this approach you should consider putting
your references in directories named after organisms and the versions of
aligners used.
