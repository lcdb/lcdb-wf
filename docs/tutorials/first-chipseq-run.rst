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

If you've done :ref:`tut-first-rnaseq-run`, the first steps will be familiar.

What you need
-------------

- Linux, with 2 or more cores, 8 GB of RAM and about 10 GB of free disk
  (mostly for the conda environment).
- `conda <https://docs.conda.io/en/latest/>`_ with the bioconda channel set
  up (`instructions <https://bioconda.github.io/#usage>`_).
- ``git``, ``wget`` and Python 3.6+ with ``tarfile`` extraction filters
  (built in since Python 3.12; earlier versions need the security backport).
- Internet access.

1. Deploy a project
-------------------

.. code-block:: bash

    mkdir -p ~/lcdb-tutorial
    cd ~/lcdb-tutorial
    git clone https://github.com/lcdb/lcdb-wf.git   # skip if you already have it
    python lcdb-wf/deploy.py --dest chipseq-project --flavor chipseq

Build and activate the main environment (the slow step), then get the example
data:

.. code-block:: bash

    cd chipseq-project
    conda env create -p ./env --file env.yml
    conda activate ./env
    python ../lcdb-wf/ci/get-data.py --dest .

The ChIP-seq FASTQs are now in :file:`workflows/chipseq/data/example_data/`.

See :ref:`howto-deploy` and :ref:`ref-deploy-cli` for deployment options, and
:ref:`howto-conda-envs` for environment management and installation help.

2. Look at the sample table
---------------------------

.. code-block:: bash

    cd workflows/chipseq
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

See :ref:`howto-technical-replicates` for how merging works, and
:ref:`chipseq-sampletable` for the sample table columns and IP/control matching.
To prepare a table for your own data, follow :ref:`howto-make-sampletable`.

3. Look at the peak-calling config
----------------------------------

.. code-block:: bash

    cat config/config.yaml

Besides the sample table and genome, the config has a list of peak-calling
runs under ``chipseq: peak_calling:``. Here is the first one:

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

See :ref:`howto-configure-peak-calling` for choosing IPs, controls and pooled
replicates, and :ref:`ref-config-chipseq` for all ChIP-seq settings and peak
caller options.

4. Dry run, then run
--------------------

The ChIP-seq config already includes the genome, so no extra config file is
needed. For choosing a genome for your own data, see
:ref:`howto-configure-references`.

.. code-block:: bash

    snakemake -n

The summary ends with:

.. code-block:: text

    bed_to_bigbed            5
    ...
    epic2                    3
    ...
    macs                     2
    ...
    total                  117

As for RNA-seq, use :file:`run_test.sh` to run with low-memory settings. Copy
it and its helper from the source clone, then run:

.. code-block:: bash

    cp ../../../lcdb-wf/workflows/chipseq/run_test.sh .
    mkdir -p ../../ci
    cp ../../../lcdb-wf/ci/preprocessor.py ../../ci/
    ./run_test.sh -j 2

After about 10–20 minutes it ends with:

.. code-block:: text

    117 of 117 steps (100%) done

For full-size datasets rather than this low-memory example, see
:ref:`howto-run-on-cluster`. If a job fails, see :ref:`howto-troubleshooting`.

5. Look at the results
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

See :ref:`ref-outputs-chipseq` for the complete output layout and
:ref:`exp-chipseq-workflow` for the processing steps behind these files.

6. Add a peak-calling run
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

7. Build a track hub
--------------------

A track hub lets you see the signal and peaks for all samples together in the
UCSC Genome Browser. The workflow directory has a script and a config,
:file:`config/hub_config.yaml`, for this:

.. code-block:: bash

    python chipseq_trackhub.py config/config.yaml config/hub_config.yaml

The hub config has no upload destination set, so the script only *stages* the
hub: it writes the hub files, with symlinks to the bigWigs and bigBeds, into
:file:`staging/`:

.. code-block:: bash

    ls -R staging | head

To view it, you'd copy :file:`staging/` to a web server and give UCSC the URL
of :file:`examplechipseq.hub.txt`; see :ref:`howto-track-hubs`.

What you've done
----------------

You ran the ChIP-seq workflow, saw how technical replicates are merged before
peak calling, found the bigWigs and peak calls, added a peak-calling run
without redoing alignment, and staged a track hub.

Where to go next
----------------

- Configure peak calling for your data: :ref:`howto-configure-peak-calling`
  and :ref:`ref-config-chipseq`.
- Technical replicates: :ref:`howto-technical-replicates`.
- Set up your own project: :ref:`howto-deploy`, :ref:`howto-make-sampletable`,
  :ref:`howto-configure-references`.
- Run on a cluster: :ref:`howto-run-on-cluster`.
- Why the workflow is built this way: :ref:`exp-chipseq-workflow`.
- Every output file: :ref:`ref-outputs-chipseq`.

.. seealso::

  - :doc:`/how-to/configure-peak-calling`
  - :doc:`/how-to/track-hubs`
  - :doc:`/reference/outputs/chipseq`
  - :doc:`/explanation/chipseq-workflow`
