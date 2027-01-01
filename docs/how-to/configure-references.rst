.. _howto-configure-references:

Configure references
====================

Choose a :ref:`reference template <ref-reference-templates>` for your assembly
and annotation release, or :ref:`use local files <howto-use-local-reference-files>`.
For a new project, you can :ref:`select a template during deployment
<howto-deploy-organism>`.

Use a template in an existing project
-------------------------------------

Copy the contents of the template into the workflow's :file:`config/config.yaml`,
replacing any existing ``organism``, ``genome`` and ``annotation`` sections.
This records the choice for every run.

To try a template without saving it, start with a config that has no
references and run this from the workflow directory. Repeat ``--configfile``
on each run until you save the settings in the config:

.. code-block:: bash

    snakemake -n --configfile ../../include/reference_config_templates/Homo_sapiens/GENCODE.yaml

.. warning::

   If :file:`config/config.yaml` already has references, don't use
   ``--configfile`` to switch templates. Snakemake :ref:`merges nested keys
   <configfiles>`. For example, adding :file:`GENCODE.yaml` on top of
   :file:`GENCODE_v19.yaml` would keep the v19 ``postprocess`` filters.

.. _howto-use-local-reference-files:

Use local reference files
-------------------------

Use ``file://`` URLs in :file:`config/config.yaml`. This RNA-seq example
uses absolute paths (three slashes). For ChIP-seq, keep only ``genome``:

.. code-block:: yaml

  organism: "Homo sapiens"
  genome:
    url: "file:///data/references/Homo_sapiens/GRCh38.primary_assembly.genome.fa.gz"
  annotation:
    url: "file:///data/references/Homo_sapiens/gencode.v49.primary_assembly.annotation.gtf.gz"

For an uncompressed file, add ``postprocess: "lib.utils.gzipped"`` in addition
to its ``url``. For other changes, see :ref:`howto-postprocess-references`. See
:ref:`reference-config` for all supported keys.

.. _howto-share-references-directory:

Share a references directory
----------------------------

To reuse :ref:`reference files and indexes <ref-outputs-references>` across
workflows, set :ref:`ref-config-references-key` to the same absolute path
in each workflow's config:

.. code-block:: yaml

  references: "/data/references/Homo_sapiens/GENCODE_v49"

Use a separate directory for each organism, assembly, annotation release
and set of aligner versions. File names are generic, so a second genome
would overwrite the first. Changes in one workflow can trigger reruns in
another.

Build the shared files in one workflow before :ref:`running workflows
concurrently <simultaneous-workflows>`. See :ref:`decisions-references`
for why workflows use separate directories by default.
