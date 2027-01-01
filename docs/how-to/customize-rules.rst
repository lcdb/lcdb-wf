.. _howto-customize-rules:

Change tool arguments or add a rule
===================================

Tool arguments are written directly in the Snakefiles
(:file:`workflows/rnaseq/Snakefile`, :file:`workflows/chipseq/Snakefile`) of
your deployment, not in the config. Edit them there. The Snakefiles are meant
to be edited per project; see :ref:`decisions-params` for the conventions.

Change a tool's arguments
-------------------------

1. Find the rule. Rule names match the tool or step, e.g. ``rule cutadapt:``,
   ``rule star:``, ``rule featurecounts:``, ``rule bowtie2:``.

2. Edit the argument in the ``shell:`` block, or in the ``shell()`` calls of
   a ``run:`` block. Some rules, like ``cutadapt``, have separate commands for
   single-end and paired-end data; edit the one you use (or both). For
   example, to trim 5 bases from the 5' end of every single-end read, add
   ``-u 5`` to the cutadapt command:

   .. code-block:: python

       rule cutadapt:
           ...
           run:
               if is_paired:
                   ...
               else:
                   shell(
                       "cutadapt "
                       "-o {output[0]} "
                       "-j {threads} "
                       "-u 5 "  # add this
                       ...
                   )

   Keep the trailing space inside each string; remember the
   strings are concatenated.

3. Check which jobs will re-run:

   .. code-block:: bash

       snakemake -n

   Snakemake notices the changed command and re-runs that rule and
   everything downstream of it.

Arguments that apply to only some samples can't be set this way; see
:ref:`howto-multiple-workflows`.

.. _howto-rule-resources:

Change memory, time or threads
------------------------------

Each rule has ``threads:`` and ``resources:`` (``mem``, ``runtime``,
``disk``). Edit them in the Snakefile, or override them for one run without
editing:

.. code-block:: bash

    snakemake \
      --set-resources star:mem=48g star:runtime=4h \
      --set-threads star=16

Or, when using the wrapper to submit to the cluster:


.. code-block:: bash

    sbatch ../../include/WRAPPER_SLURM \
      --set-resources star:mem=48g star:runtime=4h \
      --set-threads star=16

Picard-based rules (e.g. ``markduplicates``, ``collectrnaseqmetrics``) set
their Java heap size (``-Xmx``) to ``mem`` minus 2 GB for JVM overhead (or
minus 20%, whichever is smaller). See ``utils.java_args`` in
:file:`lib/utils.py`. Changing ``mem``, in the Snakefile or with
``--set-resources``, changes the heap to match.

For peak callers, put extra arguments in the peak-calling config's ``extra``
instead (:ref:`howto-configure-peak-calling`).

Add a rule
----------

1. Write the rule in the Snakefile, following the patterns of the existing
   rules:

   - inputs and outputs under :file:`data/rnaseq_samples/{sample}/` (or
     :file:`data/chipseq_samples/{sample}/`), so ``{sample}`` is a wildcard;
   - a ``log:`` file in the same directory, and redirect the tool's output to
     it (``&> {log}``);
   - ``threads:`` and ``resources:`` sized for real data;
   - keep the command in ``shell:`` close to how you'd type it, and use
     ``params:`` only for values computed from the config or wildcards.

   .. code-block:: python

       rule samtools_coverage:
           input:
               bam="data/rnaseq_samples/{sample}/{sample}.cutadapt.markdups.bam",
           output:
               "data/rnaseq_samples/{sample}/{sample}.coverage.txt",
           log:
               "data/rnaseq_samples/{sample}/logs/{sample}.coverage.txt.log",
           resources:
               mem="2g",
               runtime="1h",
           shell:
               "samtools coverage {input.bam} > {output} 2> {log}"

2. Make the workflow request its output. Add it to ``rule all``:

   .. code-block:: python

       rule all:
           input:
               ...
               expand(
                   "data/rnaseq_samples/{sample}/{sample}.coverage.txt",
                   sample=SAMPLES,
               ),

   or, if MultiQC understands the output, add it to the ``multiqc`` rule's
   inputs instead so it appears in the report.

3. If the tool isn't installed, :ref:`add it to the main environment
   <howto-conda-add-packages>`.

4. Dry-run (``snakemake -n``) to check the new jobs.

If you're contributing the rule back to lcdb-wf, also add it to the test
configuration and run the tests (:ref:`howto-run-tests`).

.. seealso::

  - :doc:`/explanation/rnaseq-workflow`
  - :doc:`/explanation/chipseq-workflow`
  - :doc:`/how-to/deploy`
