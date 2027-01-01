.. _howto-conda-envs:

.. _conda-envs:

Create and manage the conda environments
========================================

Use :file:`env` for Snakemake and the workflow tools, and :file:`env-r` for
the downstream RNA-seq analysis. See :ref:`conda-design-decisions` for why
each project has two environments.

.. _howto-conda-prerequisites:

Prerequisites
-------------

`conda <https://docs.conda.io/en/latest/>`_ with the `bioconda
<https://bioconda.github.io>`_ and conda-forge channels configured. See the
`bioconda usage docs <https://bioconda.github.io/#usage>`_.

.. _howto-conda-build:

Build the environments
----------------------

If you :ref:`deployed with --build-envs <howto-deploy>`, both environments
are ready. Otherwise, run these commands from the project directory for
the environments you need:

.. code-block:: bash

    conda env create -p ./env --file env.yml
    conda env create -p ./env-r --file env-r.yml

Activate an environment
-----------------------

From the project directory, run the respective command:

.. code-block:: bash

    conda activate ./env      # for running Snakemake
    conda activate ./env-r    # for the downstream R Markdown files

From a workflow directory such as :file:`workflows/rnaseq`, the same
environments are at :file:`../../env` and :file:`../../env-r`.

.. _howto-conda-add-packages:

Add packages
------------

During deployment, add packages to the :ref:`deployment command <howto-deploy>`
with ``--additional-main`` or ``--additional-r``. For example, to include the
executor plugin needed by the :ref:`NIH-HPC profile for Biowulf
<howto-run-on-cluster>`, use ``--build-envs --additional-main
snakemake-executor-plugin-cluster-generic``.

In an existing project, install packages directly by path:

.. code-block:: bash

    conda install -p ./env snakemake-executor-plugin-cluster-generic
    conda install -p ./env-r r-pheatmap

.. _conda-troubleshooting:

Fix an environment that won't build
-----------------------------------

The :file:`env.yml` and :file:`env-r.yml` files pin every package to an exact
version, for example ``libpng=1.6.37``.

Occasionally a pinned version is no longer available, or conflicts with
a newer build of another package. Work through these in order, rebuilding after
each step:

1. Edit the yml file and remove the version from the failing package
   (``libpng``).
2. If several packages fail, build from the loosely pinned requirements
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
