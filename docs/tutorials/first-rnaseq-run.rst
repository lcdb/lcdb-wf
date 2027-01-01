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

.. include:: first-run-setup.inc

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

Move into the project directory:

.. code-block:: bash

    cd rnaseq-project

.. include:: first-run-environment.inc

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
simplicity we are using single-end data here.

The config file points to the sample table and says how the libraries were
made:

.. code-block:: bash

    cat config/config.yaml

.. code-block:: yaml

    sampletable: 'config/sampletable.tsv'
    stranded: 'fr-firststrand'     # for dUTP libraries
    ...

The example data used dUTP libraries, so keep the default.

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

6. Run the workflow
-------------------

.. include:: first-run-test.inc

Snakemake prints each job as it starts and finishes. For example some of the
first jobs download the genome and the SILVA rRNA database (a few hundred MB).
If you have more resources (like more than 2 CPUs) then you can set ``-j`` to
use more CPUs. With 2 CPUs though, the run takes less than 10 minutes and ends
with:

.. code-block:: text

    143 of 143 steps (100%) done

If a job fails instead, Snakemake prints the rule name and its log file; see
:ref:`howto-troubleshooting`.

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
config matches the library prep.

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
  - :ref:`howto-determine-strandedness` (see :ref:`ref-config-rnaseq` for settings)
  - :ref:`howto-run-on-cluster` (use Snakemake directly, not ``run_test.sh``)
  - :ref:`howto-track-hubs`

- Learn what the workflow does and why in :ref:`exp-rnaseq-workflow`.
- Look up any output file in :ref:`ref-outputs-rnaseq`.
