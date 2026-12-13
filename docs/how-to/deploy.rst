.. _howto-deploy:

.. _deploy:

Deploy lcdb-wf
==============

`lcdb-wf` is deployed by copying relevant files (Snakefiles, configs,
infrastructure) to your project directory. This creates
a ``.lcdb-wf-deployment.json`` file tracking the commit used.

**Option A: Download deployment script** (quickest method)

.. code-block:: bash

    wget https://raw.githubusercontent.com/lcdb/lcdb-wf/master/deploy.py
    python deploy.py \
      --dest analysis/project \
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
     --dest analysis/project \
     --flavor rnaseq \
     --build-envs

With ``--build-envs``, the conda environments are created in :file:`env` and
:file:`env-r` in the destination directory, from the :file:`env.yml` and
:file:`env-r.yml` files.
