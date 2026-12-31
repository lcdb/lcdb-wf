.. _howto-update-environments:

Update the pinned environments
==============================

For maintainers. :file:`env.yml` and :file:`env-r.yml` pin every package
exactly, so that new deployments get a tested set of versions and build
quickly. The "loose" files :file:`include/requirements.txt` and
:file:`include/requirements-r.txt` list the packages with versions pinned only
where needed; each pin should have a comment saying why.

.. list-table::
   :header-rows: 1
   :widths: 25 35 40

   * - Pinned
     - Loose
     - Used for
   * - :file:`env.yml`
     - :file:`include/requirements.txt`
     - Snakefiles, :file:`lib/`, :file:`scripts/`, track hubs
   * - :file:`env-r.yml`
     - :file:`include/requirements-r.txt`
     - :file:`workflows/rnaseq/downstream/`, :file:`lib/lcdbwf`

To add, remove or update a package:

1. Edit the loose requirements file. Add a pin only if it's needed, with
   a comment explaining it.

2. Build fresh environments from the loose files, in a clone of the
   repository. This solves from scratch and can take a while:

   .. code-block:: bash

       conda create -p ./env --file include/requirements.txt
       conda create -p ./env-r --file include/requirements-r.txt

3. Run the tests with those environments (:ref:`howto-run-tests`), including
   the workflow runs and :file:`run_downstream_test.sh`, not just the unit
   tests.

4. When everything passes, export the environments with no build strings and
   excluding the ``name:`` and ``path:`` lines:

   .. code-block:: bash

       conda env export -p ./env --no-builds | grep -Ev "^name:|^prefix:" > env.yml
       conda env export -p ./env-r --no-builds | grep -Ev "^name:|^prefix:" > env-r.yml

5. Commit the requirements and yml files together. CircleCI notices that the
   yml files changed, rebuilds its cached environments from them and runs the
   tests again.

See :ref:`conda-design-decisions` for why the environments are split and
pinned this way.

.. seealso::

  - :doc:`/how-to/conda-envs`
  - :doc:`/how-to/contributing/run-tests`
  - :doc:`/explanation/decisions`
