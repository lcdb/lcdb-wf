.. _howto-deploy:

.. _deploy:

Deploy lcdb-wf
==============

`lcdb-wf` is deployed by copying relevant files (Snakefiles, configs,
infrastructure) to your project directory. This creates
a ``.lcdb-wf-deployment.json`` file tracking the commit used.

Prerequisites
-------------

``git``, ``rsync`` and ``conda`` on your ``PATH``, and a Python 3 that can
import ``distutils``: Python 3.11 or earlier, or a later Python with
``setuptools`` installed (which provides ``distutils``).

Deploy a new project
--------------------

**Option A: Download deployment script** (quickest method)

.. code-block:: bash

    wget https://raw.githubusercontent.com/lcdb/lcdb-wf/master/deploy.py
    python deploy.py \
      --dest /path/to/project \
      --staging /tmp/lcdb-wf-tmp \
      --branch master \
      --flavor rnaseq \
      --clone \
      --build-envs

**Option B: Clone repo first** (use this to run tests)

.. code-block:: bash

   git clone https://github.com/lcdb/lcdb-wf /tmp/lcdb-wf
   cd /tmp/lcdb-wf
   python deploy.py \
     --dest /path/to/project \
     --flavor rnaseq \
     --build-envs

With ``--build-envs``, the conda environments are created in :file:`env` and
:file:`env-r` in the destination directory, from the :file:`env.yml` and
:file:`env-r.yml` files (:ref:`howto-conda-envs`). See :ref:`ref-deploy-cli`
for all options.

.. _updating:

Update an existing deployment
-----------------------------

:file:`deploy.py` copies files rather than linking to the repository, so
a deployment doesn't change when lcdb-wf does. To bring in later fixes:

1. Look up the commit your project was deployed from in
   :file:`.lcdb-wf-deployment.json` (:ref:`ref-deploy-cli`).
2. Deploy the new version into a separate, empty directory.
3. Compare the two (e.g. ``diff -r`` or a visual diff tool) and copy over the
   changes you want, keeping your own edits to configs, sample tables,
   Snakefiles and Rmd files. ``git log <old-commit>..master`` in a clone of
   lcdb-wf shows what changed.

For moving a v1.x project to v2.0, see :ref:`howto-migrate-to-v2`.

.. seealso::

  - :doc:`/tutorials/first-rnaseq-run`
  - :doc:`/reference/deploy-cli`
  - :doc:`/how-to/conda-envs`
  - :doc:`/how-to/multiple-workflows`
  - :doc:`/how-to/troubleshooting`
