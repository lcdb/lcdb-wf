.. _howto-migrate-to-v2:

Migrate a project from v1.x to v2.0
===================================

v2.0 changes the config format, the references layout and some sample table
columns, so a v1.x deployment can't be upgraded in place. Deploy v2.0 into a new
directory and carry your sample tables and settings across. The full list of
changes is in :doc:`../reference/v2.0`.

1. Deploy v2.0
--------------

Deploy into a new directory (:ref:`howto-deploy`) and build the environments.
v2.0 needs Snakemake 8 or later, which is in the new :file:`env.yml`; don't
reuse the v1.x environments.

2. Copy the sample tables
-------------------------

Copy each v1.x :file:`config/sampletable.tsv` into the new workflow's
:file:`config/`. Then:

- **ChIP-seq:** rename the ``label`` column to ``merged_label``. (``label``
  still works, but ``merged_label`` is the documented name.) You can leave it
  empty for samples without technical replicates. ``antibody`` and
  ``biological_material`` are no longer required.
- Relative paths in ``orig_filename`` are relative to the workflow directory,
  as before. Check that they still resolve from the new location.

.. seealso::

  See :ref:`sampletables` for more on sampletables.

3. Replace the reference configuration
--------------------------------------
Reference config has changed quite a bit. The v1.x ``organism``
/ ``references_dir`` / ``aligner: {index, tag}`` / ``include_references`` keys,
and the nested reference configs in :file:`include/reference_configs/`, are
gone. In v2.0 each workflow config has top-level ``genome`` and ``annotation``
entries.

1. Find the template for your assembly in
   :file:`include/reference_config_templates/` (:ref:`ref-reference-templates`).
2. Compare its URLs and ``postprocess`` functions with the v1.x reference config
   you were using. If you had custom postprocessing (for example adding ERCC
   spike-ins), see :ref:`howto-postprocess-references`.
3. Either pass the template at run time with ``--configfile``, or copy its
   contents into :file:`config/config.yaml`. See
   :ref:`howto-configure-references`.

Other reference-related changes:

- ``organism`` is now the species name (e.g. ``Drosophila melanogaster``),
  used to select rRNA sequences from SILVA. The templates set it.
- ``references_dir`` and the ``REFERENCES_DIR`` environment variable are
  replaced by the ``references`` key, which defaults to :file:`references/`
  in the workflow directory (:ref:`ref-config-references-key`).
- Indexes are rebuilt in the new layout (:ref:`ref-outputs-references`);
  v1.x :file:`references_data/` directories can't be reused.

4. Update the rest of the config
--------------------------------

Remove keys that no longer exist, and port the settings you need:

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - v1.x key
     - v2.0
   * - ``patterns``
     - Removed in v2.0 (see :ref:`decisions-patterns`). Output
       paths are written in the Snakefiles.
   * - ``aligner``, ``rrna``, ``gtf``, ``salmon``, ``kallisto``
     - Removed in v2.0. RNA-seq uses STAR and Salmon; ChIP-seq uses Bowtie2. rRNA is
       handled automatically from ``organism``.
   * - ``fastq_screen``
     - Removed in v2.0.
   * - ``merged_bigwigs``
     - Removed in v2.0. ChIP-seq makes bigWigs from merged technical replicates
       automatically.
   * - ``peaks_dir``
     - Removed in v2.0. Peaks are always in :file:`data/chipseq_peaks/`.
   * - ``stranded`` (RNA-seq)
     - Unchanged, and required (:ref:`ref-config-stranded`).

For ChIP-seq peak calling (:ref:`ref-config-chipseq`):

- ``peak_calling`` is now a top-level key instead of being nested under
  ``chipseq``. Remove the ``chipseq:`` line and unindent what was below it. The
  workflow stops with an error if the ``chipseq`` key is still there.
- ``algorithm: macs2`` becomes ``algorithm: macs`` (MACS3 is used).
- ``spp`` and ``sicer`` are removed; use ``macs``, ``epic2`` or ``seacr``.
- Algorithm-specific keys such as ``effective_genome_count`` are replaced by
  the tool's own command-line arguments in ``extra``, e.g.
  ``extra: '--gsize 1.2e8'`` for MACS. See :ref:`howto-configure-peak-calling`.
- ``ip`` and ``control`` refer to ``merged_label`` values.

5. Port Snakefile edits
-----------------------

Tool arguments are now edited directly in the Snakefiles. If you had changed
rules or wrapper arguments in v1.x, make the same changes in the new
Snakefiles (:ref:`howto-customize-rules`). The ``wrappers/`` directory is gone;
peak callers are scripts in :file:`scripts/chipseq/`.

Resource requests use strings such as ``mem="8g"`` rather than ``mem_mb=8192``,
and the ``autobump()`` functionality has been removed.

6. Dry-run, then run
--------------------

.. code-block:: bash

    cd workflows/rnaseq
    snakemake -n

Fix any errors from the preflight checks, then run as usual
(:ref:`howto-run-on-cluster`).

7. Downstream RNA-seq
---------------------

The downstream R Markdown is no longer rendered by Snakemake; render it
yourself (:ref:`howto-downstream-render`). In
:file:`downstream/config.yaml`, set ``annotation: genus_species``
explicitly; it no longer defaults to *Drosophila melanogaster*. If you had
edited :file:`rnaseq.Rmd` in v1.x, copy your ``dds_list`` and ``results_*``
chunks into the new :file:`rnaseq.Rmd` rather than reusing the old file.

.. seealso::

  - :doc:`/reference/v2.0`
  - :doc:`/reference/changelog`
  - :doc:`/how-to/deploy`
