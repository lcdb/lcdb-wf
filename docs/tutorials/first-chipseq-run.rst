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

.. include:: first-run-setup.inc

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

Move into the project directory:

.. code-block:: bash

    cd chipseq-project

.. include:: first-run-environment.inc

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

.. include:: first-run-test.inc

After about 10 minutes it ends with:

.. code-block:: text

    117 of 117 steps (100%) done

If a job fails instead, Snakemake prints the rule name and its log file; see
:ref:`howto-troubleshooting`.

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
  - :ref:`howto-run-on-cluster` (use Snakemake directly, not ``run_test.sh``)
  - :ref:`howto-track-hubs`

- Learn why the workflow is built this way in :ref:`exp-chipseq-workflow`.
- Look up any output file in :ref:`ref-outputs-chipseq`.
