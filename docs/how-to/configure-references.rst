.. _howto-configure-references:

Use an included reference config template
=========================================

The repository includes pre-configured reference genome and annotation
templates in :file:`include/reference_config_templates/` for common model
organisms. These templates provide organism name, genome FASTA URL, and
annotation GTF URL (for RNA-seq). They can be used for both ChIP-seq and
RNA-seq to conveniently fill in the references part of the config.

This is the easiest way to configure references. There are two ways to use
these templates:

1. Command-line: Point to the template using ``--configfile`` when calling Snakemake::

    snakemake --configfile=../../include/reference_config_templates/Homo_sapiens/GENCODE.yaml ...

   This merges the template with your default :file:`config/config.yaml`,
   creating new or replacing existing keys.

2. Copy-paste: Copy the contents from a template file into your
   :file:`config/config.yaml` file.

Otherwise, see :ref:`reference-config` for customizing the references section.

In :file:`include/reference_config_templates` you can find configs for common
model organisms. These have both genome and annotation, so you can point
Snakemake to them on the command line. You would still need to specify
strandedness, which can be a config entry in
:file:`config/config.yaml`. Or it could be specified directly on the command
line, like this:

.. code-block:: bash

  snakemake \
    --configfile=../../include/reference_config_templates/Homo_sapiens/GENCODE.yaml \
    --config stranded=fr-firststrand

(in this case a separate :file:`config/config.yaml` would not be needed, as
long as you use the default :file:`config/sampletable.tsv` as your sampletable)
