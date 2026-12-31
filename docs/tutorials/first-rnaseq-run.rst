.. _tut-first-rnaseq-run:

Example RNA-seq run
===================

Here we'll deploy lcdb-wf into a new project directory, run the RNA-seq
workflow on a small example dataset, and look at the results. It runs on
a single Linux machine.

The example data used here are six single-end *Drosophila* RNA-seq samples,
three from wing and three from haltere tissue, subsampled to a small part of
the dm6 genome so that everything runs in minutes. They come from the
`lcdb-test-data <https://github.com/lcdb/lcdb-test-data>`_ repository, the same
data used by lcdb-wf's automated tests, and are from `GEO accession GSE205353
<https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE205353>`_.

What you need
-------------

- A Linux system with 2 or more cores, 8 GB of RAM and about 10 GB of free disk
  . On an HPC system, you can do this on an interactive node with sufficient
  resources; see :ref:`howto-run-on-cluster` for running real data on
  a cluster.
- `conda <https://docs.conda.io/en/latest/>`_ with the bioconda channel already set
  up (`instructions <https://bioconda.github.io/#usage>`_).
- ``git``, ``wget`` and Python 3.6+ with ``tarfile`` extraction filters
  (which are built in since Python 3.12; earlier versions need the security
  backport which is true for RHEL8 Linux, for example).

1. Get lcdb-wf
--------------

Make a temporary directory to work in, and clone lcdb-wf into it.


.. code-block:: bash

    mkdir ~/lcdb-tutorial
    cd ~/lcdb-tutorial
    git clone https://github.com/lcdb/lcdb-wf.git

We will be using these directory names throughout the tutorial. Unless
otherwise noted, paths below will be relative to :file:`~/lcdb-tutorial`.

This clone in :file:`lcdb-wf` is the *source*. You don't run analyses in it,
instead you *deploy* from here into a separate project directory. Which brings
us to:


2. Deploy a project
-------------------

Deploy from the source to where you want to do the analysis, say
:file:`rnaseq-project`:

.. code-block:: bash

    python lcdb-wf/deploy.py --dest rnaseq-project --flavor rnaseq

This copies the RNA-seq workflow and the files it needs into
:file:`rnaseq-project`:

.. code-block:: text

    rnaseq-project/
    ├── .lcdb-wf-deployment.json   # which lcdb-wf commit was deployed
    ├── env.yml
    ├── env-r.yml
    ├── include/
    ├── lib/
    ├── scripts/
    └── workflows/
        └── rnaseq/
            ├── Snakefile
            ├── config/
            ├── downstream/
            └── rnaseq_trackhub.py

Now move to the project directory and build the main conda environment, which
has Snakemake and all the tools the workflow uses. This may take a few minutes:

.. code-block:: bash

    cd rnaseq-project
    conda env create -p ./env --file env.yml
    conda activate ./env

Your prompt now shows the environment's path. Check that Snakemake is there:

.. code-block:: bash

    snakemake --version

It prints a version number of 8 or higher.


.. seealso::

  - For deployment options and updating a project later, see :ref:`howto-deploy`
    and :ref:`ref-deploy-cli`.
  - For environment management and installation troubleshooting, see
    :ref:`howto-conda-envs`.

3. Get the example data
-----------------------

The *source* has a script that copies the example data into a project. You
won't need this when working with real data, so it is not copied as part of the
deployment:

.. code-block:: bash
  
    # from ~/lcdb-tutorial/rnaseq-project:
    python ../lcdb-wf/ci/get-data.py --dest .

The RNA-seq FASTQs, genome and annotation are downloaded to
:file:`rnaseq-project/workflows/rnaseq/data/example_data/`. (The script also
copies ChIP-seq example data into :file:`workflows/chipseq/`; you can ignore
that.)

4. Look at the configuration
----------------------------

Change to the workflow directory for rnaseq. We will be running Snakemake from
here, but we need to configure first.

.. code-block:: bash

    cd workflows/rnaseq

The sample table lists the samples, one per row:

.. code-block:: bash

    cat config/sampletable.tsv

.. code-block:: text

    samplename	group	layout	orig_filename
    sample1	wing	SE	data/example_data/rnaseq_sample1.fq.gz
    sample2	wing	SE	data/example_data/rnaseq_sample2.fq.gz
    sample3	wing	SE	data/example_data/rnaseq_sample3.fq.gz
    sample4	haltere	SE	data/example_data/rnaseq_sample4.fq.gz
    sample5	haltere	SE	data/example_data/rnaseq_sample5.fq.gz
    sample6	haltere	SE	data/example_data/rnaseq_sample6.fq.gz

The first column is the sample name which will be used for directory and
filenames. ``orig_filename``, if a relative path, is where each FASTQ is
*relative to the Snakefile*. ``group`` is metadata that the workflow ignores
but the downstream analysis uses. Paired-end data is supported, but for
simplicity we are just using a single-end version of the test data here. See
:ref:`howto-make-sampletable` for preparing your own table and
:ref:`rnaseq-sampletable` for the supported columns and paired-end format.

The config file points to the sample table and says how the libraries were
made:

.. code-block:: bash

    cat config/config.yaml

.. code-block:: yaml

    sampletable: 'config/sampletable.tsv'
    stranded: 'fr-firststrand'     # for dUTP libraries
    ...

The example data used dTUP libraries, so we'll stick with the default.

When setting up your own runs, see :ref:`ref-config-rnaseq` for the RNA-seq
settings, including the allowed ``stranded`` values. 

The config doesn't say which genome to use. lcdb-wf keeps ready-made reference
configurations in :file:`include/reference_config_templates/`, and you add
one when you run Snakemake. For this tutorial, we will use the small test
genome whose config looks like this:

.. code-block:: bash

    cat ../../include/reference_config_templates/test.yaml

.. code-block:: yaml

    organism: 'Drosophila melanogaster'

    genome:
      url: "https://raw.githubusercontent.com/lcdb/lcdb-test-data/master/data/seq/dm6.small.fa"
      postprocess: 'lib.utils.gzipped'

    annotation:
      url: "https://raw.githubusercontent.com/lcdb/lcdb-test-data/master/data/annotation/dm6.small.gtf"
      postprocess: 'lib.utils.gzipped'

.. seealso::

  - For other genomes see :ref:`howto-configure-references` and the available
    :ref:`ref-reference-templates`
  - The reference config keys are described in :ref:`ref-config-references`.

5. Do a dry run
---------------

A dry run (``-n``) shows what Snakemake would do, without doing it. The
Snakefile will read the :file:`config/config.yaml` file by default, and we can
include our reference config on top of that:

.. code-block:: bash

    snakemake -n --configfile ../../include/reference_config_templates/test.yaml

It lists every job and ends with a summary like this:

.. code-block:: text

    Job stats:
    job                        count
    -----------------------  -------
    all                            1
    annotation                     1
    ...
    cutadapt                       6
    ...
    star                           6
    star_index                     1
    ...
    total                        143

    This was a dry-run (flag -n). The order of jobs does not reflect the order of execution.

That's 143 jobs: download and index the references, then trim, align, count
and QC each of the six samples, and combine the QC into one report.

.. seealso::

  See :ref:`exp-rnaseq-workflow` for the processing steps and why they are used.

6. Run the workflow
-------------------

The Snakefile is set up for real data. Some tools are configured to use 20 GB
of memory or more, which a small machine doesn't have. For running real data
on a cluster, see :ref:`howto-run-on-cluster`. For this tutorial, we'll use
lcdb-wf's test script, :file:`run_test.sh`, which swaps in low-memory settings
and then runs
Snakemake. For this test we will again copy over files from the *source*:

.. code-block:: bash

    # Tutorial-specific commands for setting up the minimal test:

    # Copy the test script
    cp ../../../lcdb-wf/workflows/rnaseq/run_test.sh .

    # Copy over the preprocessor that script expects
    mkdir -p ../../ci
    cp ../../../lcdb-wf/ci/preprocessor.py ../../ci/

:file:`run_test.sh` adds the ``test.yaml`` reference config for you. Run it
with 2 cores (``-j 2``):

.. code-block:: bash

    ./run_test.sh -j 2

Snakemake prints each job as it starts and finishes. For example some of the
first jobs download the genome and the SILVA rRNA database (a few hundred MB).
If you have more resources (like more than 2 CPUs) then you can set ``-j`` to
use more CPUs. With 2 CPUs though, the run takes less than 10 minutes and ends
with:

.. code-block:: text

    143 of 143 steps (100%) done

If a job fails instead, Snakemake prints the rule name and its log file; see
:ref:`howto-troubleshooting`.

.. seealso::

  For running real data on a cluster, you don't use ``run_test.sh`` -- see
  :ref:`howto-run-on-cluster` for how to run with real data with more CPU and
  RAM.

7. Look at the results
----------------------

Everything is in :file:`data/` and :file:`references/` in the workflow
directory.

**The QC report.** Open :file:`data/rnaseq_aggregation/multiqc.html` in a web
browser (copy it to your computer first if you're working on a remote
machine). The *General Statistics* table at the top has one row per sample:
read counts, percent aligned, percent duplicates, and percent rRNA. Further
down are sections for each tool.

Scroll to the *RSeQC* section and find *Infer experiment*. It shows, for each
sample, the fraction of reads on the same strand as the gene and on the
opposite strand. This is how you check that the ``stranded`` setting in the
config matches the library prep (:ref:`howto-determine-strandedness`).

**The counts.** :file:`data/rnaseq_aggregation/featurecounts.txt` is the gene
by sample count table that the downstream analysis uses:

.. code-block:: bash

    head -n 4 data/rnaseq_aggregation/featurecounts.txt | cut -f 1,7-

**Per-sample files.** Each sample has a directory with its trimmed reads,
BAM, bigWigs and QC:

.. code-block:: bash

    ls data/rnaseq_samples/sample1/

The :file:`*.pos.bigwig` and :file:`*.neg.bigwig` files are strand-specific
coverage tracks you can load into a genome browser.

**References.** :file:`references/` has the genome, annotation and the STAR,
Salmon and rRNA indexes built for this run.

.. seealso::

  - See :ref:`ref-outputs-rnaseq` for the complete output layout and
    :ref:`ref-outputs-references` for the reference files and indexes.
  - To publish coverage tracks for a genome browser, see :ref:`howto-track-hubs`.

8. Change a setting and re-run
------------------------------

Run the workflow again:

.. code-block:: bash

    ./run_test.sh -j 2

Snakemake reports that there is nothing to be done: all outputs are up to date.

Now pretend you weren't sure about the strandedness. Open
:file:`config/config.yaml` in a text editor, change ``stranded:`` to
``'unstranded'``, save, and do a dry run:

.. code-block:: bash

    ./run_test.sh -n

Only the jobs that use the strandedness setting are listed:
``featurecounts``, ``collectrnaseqmetrics``, ``bigwig_pos``, ``bigwig_neg``,
and then ``multiqc`` and ``all``. Alignment isn't repeated. Snakemake re-runs
a job when its settings change, not only when files are missing.

Change ``stranded:`` back to ``'fr-firststrand'`` before continuing.

What you've done
----------------

You deployed lcdb-wf into a project directory, built its environment, ran the
RNA-seq workflow, and found the QC report, count table and per-sample files.
You also saw that a config change re-runs only the affected jobs.

Where to go next
----------------

- Continue with :ref:`tut-rnaseq-downstream` to analyze these counts in R.
- Set up your own project:

  - :ref:`howto-deploy`
  - :ref:`howto-make-sampletable`
  - :ref:`howto-configure-references`
  - :ref:`howto-determine-strandedness`
  - :ref:`howto-run-on-cluster`

- Learn what the workflow does and why in :ref:`exp-rnaseq-workflow`.
- Look up any output file in :ref:`ref-outputs-rnaseq`.
