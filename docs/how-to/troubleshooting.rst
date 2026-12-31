.. _howto-troubleshooting:

.. _troubleshooting:

Troubleshoot a failed run
=========================

Find the log for a failed job
-----------------------------

1. Find the error in Snakemake's own output:

   - **Running locally:** it's printed to the terminal.
   - **Running with** :file:`include/WRAPPER_SLURM`: it's in the
     timestamped :file:`Snakefile_YYYY-MM-DD_HHMM.log` in the workflow
     directory (:ref:`ref-wrapper-slurm`). Search it for ``Error in rule``.

   The error block names the rule, its ``log:`` file (if it has one) and, on
   a cluster, the job ID (this is listed as the ``external_jobid``:

   .. code-block:: text

       Error in rule markduplicates:
           jobid: 156
           input: data/rnaseq_samples/sample1/sample1.cutadapt.bam
           output: data/rnaseq_samples/sample1/sample1.cutadapt.markdups.bam, ...
           log: data/rnaseq_samples/sample1/logs/sample1.cutadapt.markdups.bam.log (check log file(s) for error details)
           external_jobid: 60894387

2. Read the rule's ``log:`` file. Most rules write their tool's output there,
   usually in a :file:`logs/` directory next to the output. The wrapper runs
   Snakemake with ``--show-failed-logs``, so the log contents are also
   copied into Snakemake's output.

3. If the rule has no log, or the log is empty, the output went to the
   cluster job's stdout/stderr. Where that is depends on your Snakemake
   profile; look up the ``external_jobid`` there. On Slurm, ``sacct -j
   <jobid> --format=JobID,State,ExitCode,MaxRSS,Elapsed`` shows whether the
   job was killed for running out of memory or time.

Fix common errors
-----------------

``ConfigurationError: Config is missing 'genome' key`` (or ``'annotation'``, ``'organism'``)
    The default :file:`config/config.yaml` files have no references in
    them. Add them, or pass a reference template with ``--configfile``
    (:ref:`howto-configure-references`).

A Picard job fails immediately
    Picard rules set the Java heap to slightly less than the rule's ``mem``
    (32 GB for most of them). If the machine has less memory than that, the JVM can fail
    at startup. Lower ``mem`` for the rule to match the machine
    (:ref:`howto-customize-rules`).

STAR index or STAR alignment is killed
    Building a STAR index for a mammalian genome needs about 64 GB of RAM.
    Running out of memory on a workstation can make the whole machine
    unresponsive. Run on a cluster node (:ref:`howto-run-on-cluster`) with
    enough memory.

``LockException`` / "Directory cannot be locked"
    Another Snakemake is running in this workflow directory, or a previous
    run was killed. If you're sure nothing is running, run ``snakemake
    --unlock`` and start again.

Jobs re-run that you didn't expect
    Snakemake re-runs jobs when their ``params:``, code or inputs change, so
    editing ``stranded`` or a reference URL in the config re-runs the jobs
    that use them. Use ``snakemake -n -r`` to see the reason for each job.
    See :ref:`decisions-params`.

The conda environment won't build
    See :ref:`conda-troubleshooting`.

Low counts in differential expression
    See :ref:`lowcounts` before filtering genes by count.

Restart after fixing a problem
------------------------------

Re-run the same command. Snakemake only runs jobs whose outputs are missing or
out of date. :file:`WRAPPER_SLURM` already adds ``--rerun-incomplete`` and
``--keep-going``; add them yourself when running locally:

.. code-block:: bash

    snakemake -j 8 --rerun-incomplete --keep-going

.. seealso::

  - :doc:`/how-to/conda-envs`
  - :doc:`/how-to/deploy`
  - :doc:`/how-to/run-on-cluster`
