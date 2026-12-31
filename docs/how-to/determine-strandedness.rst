.. _howto-determine-strandedness:

Determine library strandedness
==============================

See https://rnabio.org/module-09-appendix/0009/12/01/StrandSettings for more
info on strandedness. If you don't know ahead of time, you can use the default
``fr-firststrand`` and inspect the results for RSeQC's ``infer_experiment`` in
the MultiQC output. Correct the strandedness in the config, and re-run. Only
the jobs affected by strandedness will be re-run.

.. seealso::

  - :doc:`/reference/config/rnaseq`
  - :doc:`/explanation/rnaseq-workflow`
