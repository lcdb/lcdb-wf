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

The profile translates each rule's ``threads:`` and ``resources:`` (such as
``mem`` and ``runtime``) into the corresponding cluster arguments, so each job
is submitted with its own CPU, memory and time request. You can
:ref:`adjust the resources for individual rules <howto-rule-resources>`.

:file:`include/WRAPPER_SLURM` passes the profile to Snakemake. The ``#SBATCH``
lines in the wrapper apply only to the main Snakemake job, not to the jobs it
submits. If no profile is set, no jobs are submitted and all rules run within
that one job.

Submit from the workflow directory (e.g., :file:`workflows/rnaseq`). If
you've :ref:`configured references <howto-configure-references>` in
:file:`config/config.yaml`, run:

.. code-block:: bash

    sbatch ../../include/WRAPPER_SLURM

Otherwise, pass the reference template on every submission. The wrapper
forwards arguments after the script name to Snakemake:

.. code-block:: bash

    sbatch ../../include/WRAPPER_SLURM \
        --configfile ../../include/reference_config_templates/Homo_sapiens/GENCODE.yaml

For other clusters, see Snakemake's `cluster execution
<https://snakemake.readthedocs.io/en/stable/executing/cluster.html>`_ and
`cloud execution
<https://snakemake.readthedocs.io/en/stable/executing/cloud.html>`_ docs.

.. seealso::

  - :doc:`/reference/wrapper-slurm`
  - :doc:`/reference/environment-variables`
  - :doc:`/how-to/troubleshooting`
