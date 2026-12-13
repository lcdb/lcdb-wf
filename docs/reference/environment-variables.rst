.. _ref-environment-variables:

Environment variables
=====================

.. list-table::
   :header-rows: 1
   :widths: 30 20 50

   * - Variable
     - Read by
     - Effect
   * - ``LCDBWF_SNAKEMAKE_PROFILE``
     - :file:`include/WRAPPER_SLURM`
     - Path or name of a Snakemake profile, passed as ``--profile``. Takes
       priority over ``SNAKEMAKE_PROFILE``.
   * - ``LCDBWF_SNAKEMAKE_PROFILE_V8``
     - :file:`include/WRAPPER_SLURM`
     - Older name, kept for backward compatibility. If set, it replaces
       ``LCDBWF_SNAKEMAKE_PROFILE``.
   * - ``SNAKEMAKE_PROFILE``
     - :file:`include/WRAPPER_SLURM`
     - Used as ``--profile`` if neither ``LCDBWF_SNAKEMAKE_PROFILE*``
       variable is set. If none of the three is set, Snakemake runs all jobs
       inside the wrapper's own Slurm job.
   * - ``LCDBWF_SNAKEMAKE_HOOK``
     - :file:`include/WRAPPER_SLURM`
     - Path to an executable. If set and executable, it is run when the
       wrapper exits (on success or failure) with the workflow directory as
       its only argument. Its output is appended to the wrapper's log file.
       Use it, for example, to fix permissions or copy results.
   * - ``LCDBWF_ADDITIONAL_MAIN``
     - :file:`deploy.py`
     - A package to install into the main environment with
       ``--build-envs``, as if given to ``--additional-main``. The whole
       value is one package spec. Can't be combined with
       ``--additional-main``. See :ref:`ref-deploy-cli`.
   * - ``USER``
     - :file:`deploy.py`
     - Sets the default ``--staging`` directory,
       :file:`/tmp/{USER}-lcdb-wf-staging`.
   * - ``LCDB_WF_TEST``
     - ``lcdbwf::load_config()`` (downstream R)
     - If set (to any value), ``config$toggle$test`` is ``TRUE``
       (:ref:`ref-config-downstream-toggle`).
   * - Name given in ``parallel: cores``
     - ``lcdbwf::load_config()`` (downstream R)
     - If ``cores`` in :file:`downstream/config.yaml` is a non-numeric
       string such as ``"SLURM_CPUS_PER_TASK"``, the number of cores is read
       from that variable (1 if unset).
   * - ``http_proxy``
     - ``lcdbwf`` AnnotationHub helpers
     - Passed to ``AnnotationHub()`` as the proxy, if set.

Snakemake and the tools it runs also read their own environment variables
(for example ``TMPDIR``, used for the STAR temporary directory through
Snakemake's ``resources.tmpdir``).

.. seealso::

  - :doc:`/how-to/run-on-cluster`
  - :doc:`/reference/wrapper-slurm`
