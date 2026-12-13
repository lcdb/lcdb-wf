.. _howto-conda-envs:

.. _conda-envs:

Create and manage the conda environments
========================================

lcdb-wf uses two conda environments in the deployed project directory:

- :file:`env`, built from :file:`env.yml`: Snakemake, Python and the
  command-line tools used by the Snakefiles.
- :file:`env-r`, built from :file:`env-r.yml`: R and the Bioconductor packages
  used by the downstream RNA-seq analysis (:file:`workflows/rnaseq/downstream`).

See :ref:`conda-design-decisions` for why there are two, and why they are
per-project.

Prerequisites
-------------

`conda <https://docs.conda.io/en/latest/>`_ with the `bioconda
<https://bioconda.github.io>`_ and conda-forge channels configured. See the
`bioconda usage docs <https://bioconda.github.io/#usage>`_.

Build the environments while deploying
--------------------------------------

Add ``--build-envs`` to the :file:`deploy.py` command (:ref:`howto-deploy`):

.. code-block:: bash

    python deploy.py --dest /path/to/project --flavor rnaseq --build-envs

This creates :file:`/path/to/project/env` and :file:`/path/to/project/env-r`.
Use ``--conda-frontend mamba`` if you prefer mamba.

Build the environments in an existing deployment
------------------------------------------------

From the top level of the deployed project directory:

.. code-block:: bash

    conda env create -p ./env --file env.yml
    conda env create -p ./env-r --file env-r.yml

Activate an environment
-----------------------

Activate by path, from the top level of the project:

.. code-block:: bash

    conda activate ./env      # for running Snakemake
    conda activate ./env-r    # for the downstream R Markdown files

From a workflow directory such as :file:`workflows/rnaseq`, the same
environments are at :file:`../../env` and :file:`../../env-r`.

Add packages
------------

To add packages while deploying (for example, a Snakemake executor plugin
needed by your cluster profile), use ``--additional-main`` and
``--additional-r`` (:ref:`ref-deploy-cli`):

.. code-block:: bash

    python deploy.py --dest /path/to/project --flavor rnaseq --build-envs \
        --additional-main snakemake-executor-plugin-slurm

To add packages later, install into the environment by path:

.. code-block:: bash

    conda install -p ./env snakemake-executor-plugin-slurm
    conda install -p ./env-r r-pheatmap

Use RStudio with the R environment
----------------------------------

Point RStudio at the R in :file:`env-r` so it sees the same packages:

.. code-block:: bash

    conda activate ./env-r
    export RSTUDIO_WHICH_R=$(which R)

On macOS you may also need ``launchctl setenv RSTUDIO_WHICH_R $RSTUDIO_WHICH_R``.
Then start RStudio from that shell.

.. _conda-troubleshooting:

Fix an environment that won't build
-----------------------------------

The :file:`env.yml` and :file:`env-r.yml` files pin every package to an exact
version and build string, for example::

    libpng=1.6.37=hed695b0_2
    |____| |____| |________|
     name  version build string

Occasionally a pinned build is no longer available. Work through these in
order, rebuilding after each step:

1. Edit the yml file and remove the build string from the failing package
   (``libpng=1.6.37``).
2. Remove the version as well (``libpng``).
3. If several packages fail, build from the loosely pinned requirements
   instead. These pin only where needed, so solving takes longer:

   .. code-block:: bash

       conda create -p ./env --file include/requirements.txt
       conda create -p ./env-r --file include/requirements-r.txt

   :file:`include/` is copied into every deployment.

If a package in a working environment misbehaves, check which version you have
with ``conda list -p ./env <package>`` and compare with :file:`env.yml`.

See also
--------

- :ref:`howto-update-environments`, for maintainers updating :file:`env.yml`
  and :file:`env-r.yml`.
