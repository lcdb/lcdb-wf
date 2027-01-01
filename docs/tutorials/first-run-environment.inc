Build and activate the main conda environment. It contains Snakemake and the
tools the workflow uses. This may take a few minutes:

.. code-block:: bash

    conda env create -p ./env --file env.yml
    conda activate ./env
    snakemake --version

Snakemake should print a version number of 8 or higher. If installation
fails, see :ref:`conda-troubleshooting`.

3. Get the example data
-----------------------

From the project directory, run the download script from the *source*.
It's only needed for the example data, so it isn't deployed:

.. code-block:: bash

    python ../lcdb-wf/ci/get-data.py --dest .
