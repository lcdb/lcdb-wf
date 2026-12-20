.. _howto-run-on-cluster:

Run on a cluster
================

**Cluster execution** (recommended):

Use a `Snakemake profile
<https://snakemake.readthedocs.io/en/stable/executing/cli.html#profiles>`_ for
your cluster. For NIH's Biowulf, you can use the `NIH-HPC snakemake profile
<https://github.com/NIH-HPC/snakemake_profile>`__, using the ``snakemake8``
branch, like this:

.. code-block:: bash

    # One-time setup:
    git clone https://github.com/NIH-HPC/snakemake_profile ~/snakemake_profile
    (cd ~/snakemake_profile && git checkout snakemake8)

    # add this to ~/.bashrc for persistence
    export LCDBWF_SNAKEMAKE_PROFILE=~/snakemake_profile

    # Submit job to the Slurm cluster
    sbatch ../../include/WRAPPER_SLURM

For other clusters, see Snakemake's `cluster execution
<https://snakemake.readthedocs.io/en/stable/executing/cluster.html>`_ and
`cloud execution
<https://snakemake.readthedocs.io/en/stable/executing/cloud.html>`_ docs.

.. seealso::

  - :doc:`/reference/wrapper-slurm`
  - :doc:`/reference/environment-variables`
  - :doc:`/how-to/troubleshooting`
