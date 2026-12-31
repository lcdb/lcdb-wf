.. _howto-run-tests:

.. _running-the-tests:

Run the tests
=============

These are the checks run on `CircleCI <https://circleci.com/gh/lcdb/lcdb-wf>`_
for every push, and how to run them yourself. Run them in a **full clone** of
the repository: :file:`deploy.py` doesn't copy :file:`ci/`, :file:`test/` or
the :file:`run_test.sh` scripts into deployments.

The test data come from `lcdb-test-data
<https://github.com/lcdb/lcdb-test-data>`_. A full RNA-seq plus ChIP-seq run
on them needs a few hundred MB of disk and takes roughly 15–30 minutes on
2 cores.

Set up
------

Each command block below starts from the top level of the clone. Return
there before running another block.

.. code-block:: bash

    # From the top level of the repo
    conda env create -p ./env --file env.yml
    conda env create -p ./env-r --file env-r.yml
    conda activate ./env

Unit tests
----------

Python helpers in :file:`lib/` (unit tests and doctests):

.. code-block:: bash

    # From the top level of the repo
    conda activate ./env
    pytest --doctest-modules lib

R helpers in :file:`lib/lcdbwf`:

.. code-block:: bash

    # From the top level of the repo
    conda activate ./env-r
    Rscript -e "devtools::test('lib/lcdbwf', reporter=c('summary', 'fail'), export_all=TRUE)"

Download the test data
----------------------

.. code-block:: bash

    # From the top level of the repo
    conda activate ./env
    python ci/get-data.py

This copies FASTQs, a small dm6 genome and GTF into
:file:`workflows/rnaseq/data/example_data/` and
:file:`workflows/chipseq/data/example_data/`, which is where the default
sample tables point. If you already have a clone of lcdb-test-data, use it
instead of downloading:

.. code-block:: bash

    # From the top level of the repo
    conda activate ./env
    python ci/get-data.py --source /path/to/lcdb-test-data/data

To stage the data into a deployed project instead, add ``--dest
/path/to/project``.

.. _test-settings:

Run workflows with test settings
--------------------------------

.. warning::

    Don't run the workflows on the test data with plain ``snakemake`` on
    a small machine. The Snakefiles are written with production settings
    (for example ``mem="32g"`` for Java tools), which can exhaust RAM. Use
    :file:`run_test.sh`.

Each workflow directory has a :file:`run_test.sh`. It runs
:file:`ci/preprocessor.py` on the Snakefile to write :file:`Snakefile.test`,
then runs ``snakemake -s Snakefile.test`` with any arguments you give it. The
preprocessor swaps lines marked ``# [disable for test]`` for the commented-out
lines marked ``# [enable for test]`` (lower Java memory, fewer ``fastq-dump``
reads, no bigWig normalization). It also adds
``--configfile ../../include/reference_config_templates/test.yaml`` to supply
the test genome. See
:ref:`decisions-testframework` for why the defaults are production settings.

RNA-seq (the same commands as CI):

.. code-block:: bash

    # From the top level of the repo
    conda activate ./env
    cd workflows/rnaseq
    ./run_test.sh -n --configfile ../../test/test_configs/test_rnaseq_config.yaml
    ./run_test.sh -j 2 -k -p --configfile ../../test/test_configs/test_rnaseq_config.yaml

Downstream RNA-seq, after the RNA-seq workflow has finished:

.. code-block:: bash

    # From the top level of the repo
    conda activate ./env-r
    cd workflows/rnaseq
    ./run_downstream_test.sh

This preprocesses the Rmd files into :file:`downstream-test/`, writes a test
version of :file:`downstream/config.yaml` there, renders :file:`rnaseq.Rmd`,
:file:`functional-enrichment.Rmd` and :file:`gene-patterns.Rmd` in both
orders, and checks the names of the objects saved in the ``.Rds`` files.

The test config is the default :file:`downstream/config.yaml` with the changes
in :file:`test/test_configs/downstream_overrides.yaml` applied by
:file:`ci/apply_config_overrides.R`. To change a setting only for tests, edit the
overrides file: add the path to the setting (keys joined by ``/``) under ``set``
to replace its value or under ``delete`` to remove it. A path that isn't in the
default config is an error, so if you rename or remove a setting there, update
the overrides too.

ChIP-seq:

.. code-block:: bash

    # From the top level of the repo
    conda activate ./env
    cd workflows/chipseq
    ./run_test.sh -n
    ./run_test.sh -j 2 -k -p

Variations
----------

CI also runs these RNA-seq checks:

.. code-block:: bash

    # From the top level of the repo
    conda activate ./env
    cd workflows/rnaseq

    # paired-end
    ./run_test.sh -j 2 --configfile ../../test/test_configs/test_rnaseq_config.yaml \
        --config sampletable=../../test/test_configs/test_pe_sampletable.tsv

    # SRA download (paired-end, then single-end)
    ./run_test.sh -j 2 --configfile ../../test/test_configs/test_rnaseq_config.yaml \
        --config sampletable=../../test/test_configs/test_sra_sampletable.csv
    ./run_test.sh -j 2 --configfile ../../test/test_configs/test_rnaseq_config.yaml \
        --config sampletable=../../test/test_configs/test_sra_sampletable_SE_only.tsv

and these ChIP-seq checks:

.. code-block:: bash

    # From the top level of the repo
    conda activate ./env
    cd workflows/chipseq

    # paired-end, dry run only
    ./run_test.sh -n --configfile ../../test/test_configs/test_chipseq_pe.yaml

    # a single sample through a single peak caller
    ./run_test.sh -j 2 --configfile ../../test/test_configs/test_chipseq_regression.yaml \
        --config sampletable=../../test/test_configs/chipseq_one_run.tsv \
        --until bed_to_bigbed

The full list is in :file:`.circleci/config.yml`; search for ``run_test.sh``.

Run the complex datasets before a release
-----------------------------------------

The "complex" datasets in :file:`test/test_configs/complex-dataset-*` use real
public data and exercise more corner cases. They need cluster-scale resources,
so run them through the Slurm wrapper (:ref:`howto-run-on-cluster`) rather than
locally:

.. code-block:: bash

    # From the top level of the repo
    conda activate ./env
    cd workflows/rnaseq
    sbatch ../../include/WRAPPER_SLURM \
        --configfile ../../test/test_configs/complex-dataset-rnaseq-config.yaml \
        --config sampletable=../../test/test_configs/complex-dataset-rnaseq-sampletable.tsv

    cd ../chipseq
    sbatch ../../include/WRAPPER_SLURM \
        --configfile ../../include/reference_config_templates/Homo_sapiens/GENCODE.yaml \
            ../../test/test_configs/complex-dataset-chipseq-config.yaml \
        --config sampletable=../../test/test_configs/complex-dataset-chipseq-sampletable.tsv

:file:`run_complex_test.sh` in each workflow directory holds the same
``snakemake`` arguments for running without the wrapper.

Check the docs
--------------

See :ref:`howto-build-docs`.

.. seealso::

  - :doc:`/how-to/contributing/update-environments`
  - :doc:`/how-to/conda-envs`
