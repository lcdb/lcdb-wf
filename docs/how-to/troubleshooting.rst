.. _howto-troubleshooting:

.. _troubleshooting:

Troubleshoot a failed run
=========================

.. _howto-find-job-logs:

Find the log for a failed job
-----------------------------

Run the commands below from the workflow directory (the directory where you
started Snakemake or submitted the wrapper). There are three places to check:
Snakemake's run log, a rule's tool log, and the cluster job's stdout/stderr.
A rule does not necessarily create a log next to its expected output.

1. Find the error in Snakemake's own output:

   - **Running locally:** it's printed to the terminal. Snakemake also
     keeps run logs in :file:`.snakemake/log/`.
   - **Running with** :file:`include/WRAPPER_SLURM`: it's in the
     timestamped :file:`Snakefile_YYYY-MM-DD_HHMM.log` in the workflow
     directory (:ref:`ref-wrapper-slurm`). Search it for ``Error in rule``.

   The error block has the rule, its ``log:`` file (if it has one) and, on
   a cluster, the scheduler job ID (listed as ``external_jobid`` when
   available):

   .. code-block:: text

       Error in rule markduplicates:
           jobid: 156
           input: data/rnaseq_samples/sample1/sample1.cutadapt.bam
           output: data/rnaseq_samples/sample1/sample1.cutadapt.markdups.bam, ...
           log: data/rnaseq_samples/sample1/logs/sample1.cutadapt.markdups.bam.log (check log file(s) for error details)
           external_jobid: 60894387

2. If the error block has a ``log:`` entry, read that exact path. Tool logs
   are usually in one of these places:

   - per-sample rules: :file:`data/rnaseq_samples/{sample}/logs/` or
     :file:`data/chipseq_samples/{sample}/logs/`
   - merged ChIP-seq libraries: :file:`data/chipseq_merged/{merged_label}/logs/`
   - peak calling: :file:`data/chipseq_peaks/{algorithm}/{label}/`, next to
     the peaks
   - featureCounts and MultiQC: :file:`data/rnaseq_aggregation/` or
     :file:`data/chipseq_aggregation/`
   - references: mostly the :file:`logs/` subdirectory of the references
     directory

   The wrapper passes ``--show-failed-logs``, so Snakemake also prints
   available rule logs in its own output. This does **not** include scheduler
   logs automatically.

3. Check the cluster job's stdout/stderr, especially if there is no
   ``log:`` entry, the tool log is empty, or it ends without an explanation.
   A scheduler can kill a job before the tool writes an error.

   To do this, start with the workflow-level :file:`logs/` directory:

   .. code-block:: bash

       # Replace 60894387 with the failed job's external_jobid.
       ls -lrt logs/*60894387*

       # Or search for a rule name
       ls -lrt logs/markduplicates*

   With the :ref:`NIH-HPC profile for Biowulf <howto-run-on-cluster>`, each
   job's log is :file:`logs/{rule}-{external_jobid}.out`. Other profiles and
   executors may use different locations and filenames, and not all include
   the job ID. If you cannot find the file, check the profile's
   stdout/stderr settings. For a Slurm job still known
   to the controller (i.e. just after the failure) this also shows its
   ``StdOut`` and ``StdErr`` paths:

   .. code-block:: bash

       scontrol show job 60894387

   Use the failed rule's **Slurm job ID**, not Snakemake's internal
   ``jobid:`` or the ID returned when submitting ``WRAPPER_SLURM``. If the
   error block does not include ``external_jobid``, search earlier in
   Snakemake's run log for the submission message for that rule/job.

   **If you ran the wrapper without a profile**, there are no separate rule
   jobs and no ``external_jobid``. All rules run inside the wrapper's job, so
   do use the ID returned when submitting ``WRAPPER_SLURM``, and check that
   job's output file (by default :file:`slurm-{jobid}.out` in the workflow
   directory).

.. _howto-common-errors:

Fix common errors
-----------------

``ConfigurationError: Config is missing 'genome' key`` (or ``'annotation'``, ``'organism'``)
    The default :file:`config/config.yaml` files have no references.
    :ref:`Configure references <howto-configure-references>` in the workflow
    config or pass a :ref:`reference template <ref-reference-templates>`
    with ``--configfile``.

A Picard job fails immediately
    Picard rules set the Java heap to slightly less than the rule's ``mem``
    (32 GB for most of them). If the machine has less memory than that, the JVM can fail
    at startup. :ref:`Lower the rule's memory request <howto-rule-resources>`
    to match the machine.

STAR index or STAR alignment is killed
    Building a STAR index for a mammalian genome needs about 64 GB of RAM.
    Running out of memory on a workstation can make the whole machine
    unresponsive. :ref:`Run on a cluster node <howto-run-on-cluster>`
    with enough memory.

``LockException`` / "Directory cannot be locked"
    Another Snakemake is running in this workflow directory, or a previous
    run was killed. If you're sure nothing is running, run ``snakemake
    --unlock`` and start again.

Jobs re-run that you didn't expect
    Snakemake re-runs jobs when their ``params:``, code or inputs change, so
    editing ``stranded`` or a reference URL in the config re-runs the jobs
    that use them. Use ``snakemake -n`` to see the reason for each job.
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
