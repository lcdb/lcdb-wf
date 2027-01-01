.. _howto-configure-references:

Use an included reference config template
=========================================

The repository includes pre-configured reference genome and annotation
templates in :file:`include/reference_config_templates/` for common model
organisms. These templates provide organism name, genome FASTA URL, and
annotation GTF URL (for RNA-seq). They can be used for both ChIP-seq and
RNA-seq to conveniently fill in the references part of the config.

This is the easiest way to configure references. There are three ways to use
these templates:

1. When deploying (recommended for new projects): use ``deploy.py --organism``
   to add the template to :file:`config/config.yaml`. See
   :ref:`howto-deploy-organism`.

2. Copy-paste (for existing projects): Copy the contents from a template file into your
   :file:`config/config.yaml` file. This is better for reproducibility, because
   the references are recorded with the rest of the project's config and every
   run uses them.

3. Command-line: Point to the template using ``--configfile`` when calling Snakemake::

    snakemake --configfile=../../include/reference_config_templates/Homo_sapiens/GENCODE.yaml ...

   This merges the template with your default :file:`config/config.yaml`,
   creating new or replacing existing keys. It is convenient for trying things
   out, but you need to give the same argument every time you run the workflow.

.. warning::

   If :file:`config/config.yaml` already has references, don't use
   ``--configfile`` to switch to different ones. Snakemake merges nested keys, so
   settings that are missing from the new template are kept from the old one. For
   example, using :file:`GENCODE.yaml` on top of :file:`GENCODE_v19.yaml` would
   still apply the v19 ``postprocess`` filters. Replace the ``organism``,
   ``genome`` and ``annotation`` sections in :file:`config/config.yaml` instead.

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

.. _howto-use-local-reference-files:

Use local reference files
-------------------------

Sometimes you need to use custom references that are not available from
a public URL, or internet access may be disabled from a compute node. In such
cases, point ``url`` at a local file with a ``file://`` URL. Use three slashes
for an absolute path:

.. code-block:: yaml

  genome:
    url: "file:///data/references/Homo_sapiens/GRCh38.primary_assembly.genome.fa.gz"
  annotation:
    url: "file:///data/references/Homo_sapiens/gencode.v49.primary_assembly.annotation.gtf.gz"

If a file is not gzipped, add ``postprocess: "lib.utils.gzipped"``. See
:ref:`ref-config-genome`.

.. _howto-share-references-directory:

Share a references directory
----------------------------

By default each workflow builds its references in its own :file:`references`
directory (see :ref:`decisions-references` for why). To reuse one across
workflows, set the ``references`` key to the same directory in each config:

.. code-block:: yaml

  references: "/data/references/Homo_sapiens/GENCODE_v49"

File names inside the directory are generic (``genome.fa.gz``,
``annotation.gtf.gz``, ``star/``), so use one directory per organism,
assembly/annotation version, and aligner versions. Pointing two different
genomes at the same directory would overwrite the files.

Be careful with this, since changing references in one workflow would appear as
changed inputs to another workflow, causing jobs to re-run.

.. seealso::

  - :doc:`/how-to/postprocess-references`
  - :doc:`/reference/config/references`
  - :doc:`/reference/reference-templates`
  - :doc:`/explanation/decisions`
