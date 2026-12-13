.. _ref-config:

.. _config:


Configuration
=============

Configuration happens in two places:

**Config file:**

- :ref:`rnaseq-config`
- :ref:`chipseq-config`

**Sampletable:**

- :ref:`rnaseq-sampletable`
- :ref:`chipseq-sampletable`


.. _configfiles:

Config file
-----------

Within a workflow directory, the default config file is expected to be at :file:`config/config.yaml`.

Config files, at a minimum, specify which reference FASTA to use (:ref:`reference-config`).

For RNA-seq (:ref:`rnaseq-config`) the config file also specifies a GTF
reference and strandedness of the libraries.

For ChIP-seq (:ref:`chipseq-config`) the config file specifies peak-calling runs.

You can override the default config file location when calling snakemake like
this::

  snakemake --configfile="otherdir/myconfig.yaml" ...

Snakemake will merge the config file(s) given on the command line with the
default config file (:file:`config/config.yaml`).

.. toctree::
   :maxdepth: 1

   references
   rnaseq
   chipseq
