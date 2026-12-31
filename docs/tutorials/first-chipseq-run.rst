.. _tut-first-chipseq-run:

Example ChIP-seq run
====================

In this tutorial you'll run the ChIP-seq workflow on a small example dataset,
look at the peak calls, add a peak-calling run, and build a track hub. It runs
on a single Linux machine; no cluster is needed.

The example data are single-end *Drosophila* ChIP-seq reads for the GAGA factor
(GAF) and matching input controls, from wing imaginal discs and from embryos,
subsampled to a small part of the dm6 genome. They come from the
`lcdb-test-data <https://github.com/lcdb/lcdb-test-data>`_ repository, the
same data used by lcdb-wf's automated tests.

This tutorial stands on its own. If you've already worked through
:ref:`tut-first-rnaseq-run`, the first steps will be familiar: you can skip step 1, and start step 2 from
:file:`~/lcdb-tutorial` using the clone you already have.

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
:file:`chipseq-project`:

.. code-block:: bash

    python lcdb-wf/deploy.py --dest chipseq-project --flavor chipseq

This copies the ChIP-seq workflow and the files it needs into
:file:`chipseq-project`:

.. code-block:: text

    chipseq-project/
    ├── .lcdb-wf-deployment.json   # which lcdb-wf commit was deployed
    ├── env.yml
    ├── env-r.yml
    ├── include/
    ├── lib/
    ├── scripts/
    └── workflows/
        └── chipseq/
            ├── Snakefile
            ├── chipseq_trackhub.py
            └── config/

Now move to the project directory and build the main conda environment, which
has Snakemake and all the tools the workflow uses. This may take a few minutes:

.. code-block:: bash

    cd chipseq-project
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

    # from ~/lcdb-tutorial/chipseq-project:
    python ../lcdb-wf/ci/get-data.py --dest .

The ChIP-seq FASTQs, genome and annotation are downloaded to
:file:`chipseq-project/workflows/chipseq/data/example_data/`. (The script also
copies RNA-seq example data into :file:`workflows/rnaseq/`; you can ignore
that.)

4. Look at the sample table
---------------------------

Change to the workflow directory for chipseq. We will be running Snakemake from
here, but we need to configure first.

.. code-block:: bash

    cd workflows/chipseq

The sample table lists the samples, one per row:

.. code-block:: bash

    cat config/sampletable.tsv

.. code-block:: text

    samplename        label         antibody  biological_material  replicate  orig_filename
    input-wingdisc-1                input     wingdisc-1           1          data/example_data/chipseq_input1.fq.gz
    input-wingdisc-2                input     wingdisc-2           2          data/example_data/chipseq_input2.fq.gz
    gaf-wingdisc-1                  gaf       wingdisc-1           1          data/example_data/chipseq_ip1.fq.gz
    gaf-wingdisc-2                  gaf       wingdisc-2           2          data/example_data/chipseq_ip2.fq.gz
    ip_3              gaf-embryo-1  gaf       embryo-1             1          data/example_data/chipseq_ip3.fq.gz
    ip_4              gaf-embryo-1  gaf       embryo-1             1          data/example_data/chipseq_ip4.fq.gz
    input-embryo-1                  input     embryo-1             1          data/example_data/chipseq_input3.fq.gz

(The columns are tab-separated and aligned here for reading. The file also
has comment lines starting with ``#``, which are ignored.)

There are seven sequenced samples. The ``label`` column groups technical
replicates: ``ip_3`` and ``ip_4`` are two sequencing runs of the same library,
so both are labeled ``gaf-embryo-1``, and the workflow merges them. Samples
with an empty label keep their own name. That gives six merged libraries:
``input-wingdisc-1``, ``input-wingdisc-2``, ``gaf-wingdisc-1``,
``gaf-wingdisc-2``, ``gaf-embryo-1`` and ``input-embryo-1``.

(``label`` is the older name of this column; new sample tables use
``merged_label``. Both work.)

.. seealso::

  - For how merging works, see :ref:`howto-technical-replicates`.
  - For the sample table columns and IP/control matching, see
    :ref:`chipseq-sampletable`.
  - To prepare a table for your own data, see :ref:`howto-make-sampletable`.

5. Look at the peak-calling config
----------------------------------

.. code-block:: bash

    cat config/config.yaml

Besides the sample table and genome, the config has a list of peak-calling
runs under ``peak_calling:``. Here is the first one:

.. code-block:: yaml

    - label: gaf-embryo-1
      algorithm: macs
      ip:
        - gaf-embryo-1
      control:
        - input-embryo-1
      extra: '--nomodel --extsize 147'

Each run has a ``label`` for its output directory, a peak caller
(``algorithm``), the merged libraries to use as IP and as control, and
``extra`` arguments passed to the peak caller. There are five runs: two with
MACS and three with epic2. Some pool both wing disc replicates, and one has no
control.

.. seealso::

  - For choosing IPs, controls and pooled replicates, see
    :ref:`howto-configure-peak-calling`.
  - For all ChIP-seq settings and peak caller options, see
    :ref:`ref-config-chipseq`.

6. Dry run, then run
--------------------

The config doesn't say which genome to use. lcdb-wf keeps ready-made reference
configurations in :file:`include/reference_config_templates/`, and you add one
when you run Snakemake. For this tutorial, we will use the small test genome:

.. code-block:: bash

    snakemake -n --configfile ../../include/reference_config_templates/test.yaml

The summary ends with:

.. code-block:: text

    bed_to_bigbed            5
    ...
    epic2                    3
    ...
    macs                     2
    ...
    total                  117

The Snakefile is set up for real data, and some tools are configured to use
more memory than a small machine has. For this tutorial, we'll use lcdb-wf's
test script, :file:`run_test.sh`, which swaps in low-memory settings and then
runs Snakemake. Copy it and its helper from the *source*, then run it with
2 cores (``-j 2``):

.. code-block:: bash

    cp ../../../lcdb-wf/workflows/chipseq/run_test.sh .
    mkdir -p ../../ci
    cp ../../../lcdb-wf/ci/preprocessor.py ../../ci/
    ./run_test.sh -j 2

:file:`run_test.sh` adds the ``test.yaml`` reference config for you.

After about 10 minutes it ends with:

.. code-block:: text

    117 of 117 steps (100%) done

If a job fails instead, Snakemake prints the rule name and its log file; see
:ref:`howto-troubleshooting`.

.. seealso::

  - For choosing a genome for your own data, see
    :ref:`howto-configure-references`.
  - For running real data on a cluster, you don't use ``run_test.sh`` -- see
    :ref:`howto-run-on-cluster` for how to run with more CPU and RAM.

7. Look at the results
----------------------

**QC report:** open :file:`data/chipseq_aggregation/multiqc.html` in
a browser. There's a row per sequenced sample (all seven), so you can check
``ip_3`` and ``ip_4`` separately even though they were merged.

**Merged libraries:** one directory per merged label, with the merged,
deduplicated BAM and a bigWig of its coverage:

.. code-block:: bash

    ls data/chipseq_merged/
    ls data/chipseq_merged/gaf-embryo-1/

**Peaks:** one directory per peak caller and run label:

.. code-block:: bash

    ls data/chipseq_peaks/*/

.. code-block:: text

    data/chipseq_peaks/epic2/:
    gaf-wingdisc-pooled-1  gaf-wingdisc-pooled-2  gaf-wingdisc-pooled-3

    data/chipseq_peaks/macs/:
    gaf-embryo-1  gaf-wingdisc-pooled

Each has :file:`peaks.bed` and :file:`peaks.bigbed`, plus the peak caller's
own output files. Count the peaks in one run:

.. code-block:: bash

    wc -l data/chipseq_peaks/macs/gaf-embryo-1/peaks.bed

.. seealso::

  - See :ref:`ref-outputs-chipseq` for the complete output layout.
  - See :ref:`exp-chipseq-workflow` for the processing steps behind these files.

8. Add a peak-calling run
-------------------------

Peak calling often needs trying more than one approach. Add an epic2 run on the
embryo sample, to compare with the MACS run of the same name. Open
:file:`config/config.yaml` and add this to the end of the ``peak_calling:``
list, indented like the other entries:

.. code-block:: yaml

    - label: gaf-embryo-1
      algorithm: epic2
      ip:
        - gaf-embryo-1
      control:
        - input-embryo-1
      extra: ''

Using the same label with a different algorithm is fine; the output goes in
:file:`data/chipseq_peaks/epic2/gaf-embryo-1/`. Dry-run:

.. code-block:: bash

    ./run_test.sh -n

Only the new run and what depends on it are listed: ``epic2``,
``bed_to_bigbed``, ``multiqc`` and ``all``. Alignment and merging are already
done. Run it:

.. code-block:: bash

    ./run_test.sh -j 2

and compare the two:

.. code-block:: bash

    wc -l data/chipseq_peaks/*/gaf-embryo-1/peaks.bed

.. seealso::

  For the supported peak callers and their options, see
  :ref:`ref-config-peak-callers`.

9. Build a track hub
--------------------

A track hub lets you see the signal and peaks for all samples together in the
UCSC Genome Browser. The workflow directory has a script and a config,
:file:`config/hub_config.yaml`, for this:

.. code-block:: bash

    python chipseq_trackhub.py config/config.yaml config/hub_config.yaml \
        --additional-configs ../../include/reference_config_templates/test.yaml

The script reads the same configuration as the workflow, so it needs the
reference config too.

The hub config has no upload destination set, so the script only *stages* the
hub: it writes the hub files, with symlinks to the bigWigs and bigBeds, into
:file:`staging/`:

.. code-block:: bash

    ls -R staging | head

To view it, you'd copy :file:`staging/` to a web server and give UCSC the URL
of :file:`examplechipseq.hub.txt`.

.. seealso::

  For configuring, uploading and viewing track hubs, see
  :ref:`howto-track-hubs`.

What you've done
----------------

You ran the ChIP-seq workflow, saw how technical replicates are merged before
peak calling, found the bigWigs and peak calls, added a peak-calling run
without redoing alignment, and staged a track hub.

Where to go next
----------------

- Set up your own project:

  - :ref:`howto-deploy`
  - :ref:`howto-make-sampletable`
  - :ref:`howto-configure-references`
  - :ref:`howto-configure-peak-calling` (every setting is listed in
    :ref:`ref-config-chipseq`)
  - :ref:`howto-technical-replicates`
  - :ref:`howto-run-on-cluster`

- Learn why the workflow is built this way in :ref:`exp-chipseq-workflow`.
- Look up any output file in :ref:`ref-outputs-chipseq`.
