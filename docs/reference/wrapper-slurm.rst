.. _ref-wrapper-slurm:

WRAPPER_SLURM
=============

:file:`include/WRAPPER_SLURM` is a bash script that runs Snakemake as a Slurm
batch job. Submit it from a workflow directory:

.. code-block:: bash

    cd workflows/rnaseq
    sbatch ../../include/WRAPPER_SLURM [SNAKEMAKE_ARGS...]

See :ref:`howto-run-on-cluster`.

Slurm options
-------------

Set with ``#SBATCH`` lines in the script. Override them on the ``sbatch``
command line (e.g. ``sbatch --time=24:00:00 ../../include/WRAPPER_SLURM``).

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Option
     - Value
   * - ``--job-name``
     - ``lcdb-wf``
   * - ``--partition``
     - ``norm``
   * - ``--time``
     - ``12:00:00``
   * - ``--gres``
     - ``lscratch:5`` (5 GB of node-local scratch; Biowulf-specific)

Snakemake command
-----------------

The wrapper runs:

.. code-block:: bash

    snakemake \
      --printshellcmds \
      --directory $PWD \
      --keep-going \
      --rerun-incomplete \
      --show-failed-logs \
      --jobname "s.{rulename}.{jobid}.sh" \
      --use-conda \
      --configfile config/config.yaml \
      $PROFILE_CMD \
      "$@"

``$PROFILE_CMD`` is ``--profile <profile>`` from the environment variables
below, or empty. ``"$@"`` is any extra arguments given after the script name,
such as a ``--configfile`` for a reference template, ``-n`` or a target.

Environment variables
---------------------

``LCDBWF_SNAKEMAKE_PROFILE``, ``LCDBWF_SNAKEMAKE_PROFILE_V8``,
``SNAKEMAKE_PROFILE`` and ``LCDBWF_SNAKEMAKE_HOOK``. See
:ref:`ref-environment-variables`.

Files
-----

:file:`logs/`
    Created in the workflow directory if missing. Cluster profiles may write
    individual rule jobs' scheduler stdout/stderr here; the profile or
    executor determines the actual paths and filenames. These are separate
    from tool logs under sample and reference directories.

:file:`Snakefile_YYYY-MM-DD_HHMM.log`
    Snakemake's stdout and stderr (and the ``time`` output), in the workflow
    directory, named by start time.

The wrapper job's Slurm output file (by default
:file:`slurm-{jobid}.out`) contains wrapper messages and any scheduler
errors for that job, rather than Snakemake's redirected output. Separately
submitted rule jobs have their own scheduler output files.

See :ref:`howto-find-job-logs` for locating a failed rule's logs, including
rules without an explicit tool log.
