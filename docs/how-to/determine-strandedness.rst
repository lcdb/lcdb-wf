.. _howto-determine-strandedness:

Determine library strandedness
==============================

If you don't know the library preparation, start with the default
``fr-firststrand``. In MultiQC, check the RSeQC *Infer experiment* results
against the `strand settings guide
<https://rnabio.org/module-09-appendix/0009/12/01/StrandSettings>`_.

If needed, change the :ref:`stranded setting <ref-config-stranded>` in
:file:`config/config.yaml` and re-run the workflow. Only the affected jobs
will run again.

See :ref:`why strandedness matters <exp-rnaseq-strandedness>`.
