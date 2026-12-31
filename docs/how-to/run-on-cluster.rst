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
is submitted with its own CPU, memory and time request. To change them, see
:doc:`/how-to/customize-rules`.

:file:`include/WRAPPER_SLURM` passes the profile to Snakemake. The ``#SBATCH``
lines in the wrapper apply only to the main Snakemake job, not to the jobs it
submits. If no profile is set, no jobs are submitted and all rules run within
that one job.

Then submit the job from the workflow directory (e.g.,
:file:`workflows/rnaseq`). The default config doesn't include a genome, so you
need to provide one, in one of two ways:

- **In the config file** (recommended): copy the contents of a reference config
  template into :file:`config/config.yaml`, as described in
  :ref:`howto-configure-references`. This is better for reproducibility, because
  the references are recorded with the rest of the project's config and every run
  uses them. No extra arguments are needed:

  .. code-block:: bash

      sbatch ../../include/WRAPPER_SLURM

- **On the command line**: pass a template with ``--configfile``. You need to
  give the same argument every time you run the workflow:

  .. code-block:: bash

      sbatch ../../include/WRAPPER_SLURM \
          --configfile ../../include/reference_config_templates/Homo_sapiens/GENCODE.yaml

  Any arguments after the script name are passed to Snakemake, and
  :file:`config/config.yaml` is still used.

For other clusters, see Snakemake's `cluster execution
<https://snakemake.readthedocs.io/en/stable/executing/cluster.html>`_ and
`cloud execution
<https://snakemake.readthedocs.io/en/stable/executing/cloud.html>`_ docs.

.. seealso::

  - :doc:`/how-to/configure-references`
  - :doc:`/reference/wrapper-slurm`
  - :doc:`/reference/environment-variables`
  - :doc:`/how-to/troubleshooting`
