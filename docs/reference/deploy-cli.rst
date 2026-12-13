.. _ref-deploy-cli:

deploy.py
=========

:file:`deploy.py` copies the files needed to run a workflow from an lcdb-wf
repository into an analysis directory, records which commit was used, and
can build the conda environments. See :ref:`howto-deploy`.

.. code-block:: text

    python deploy.py --dest DEST [--flavor {full,rnaseq,chipseq}]
                     [--clone [--staging DIR] [--branch BRANCH]]
                     [--build-envs [--conda-frontend {conda,mamba}]
                                   [--additional-main PKG ...]
                                   [--additional-r PKG ...]]
                     [--rsync-args ARGS] [--mismatch-ok]

.. note::

   :file:`deploy.py` is still changing. This page describes the version in
   the repository at the time of writing.

Options
-------

.. list-table::
   :header-rows: 1
   :widths: 24 20 56

   * - Option
     - Default
     - Description
   * - ``--dest DIR``
     - (required)
     - Directory to deploy into.
   * - ``--flavor NAME``
     - ``full``
     - Which files to copy: ``rnaseq``, ``chipseq`` or ``full``. See
       :ref:`ref-deploy-cli-flavors`. The value isn't validated; any other
       value copies only the shared files.
   * - ``--clone``
     - off
     - Clone https://github.com/lcdb/lcdb-wf.git into the staging directory,
       check out ``--branch``, and deploy from that clone instead of from the
       repository :file:`deploy.py` is in.
   * - ``--staging DIR``
     - :file:`/tmp/{USER}-lcdb-wf-staging`
     - Where to clone with ``--clone``. Must not exist. Using it without
       ``--clone`` is an error.
   * - ``--branch NAME``
     - ``master``
     - Branch (or tag, or commit) to check out in the clone. Only used with
       ``--clone``.
   * - ``--build-envs``
     - off
     - After copying, create the conda environments :file:`DEST/env` from
       :file:`env.yml` and :file:`DEST/env-r` from :file:`env-r.yml`.
   * - ``--conda-frontend NAME``
     - ``conda``
     - Program used to create the environments: ``conda`` or ``mamba``.
   * - ``--additional-main PKG ...``
     - none
     - Extra conda packages to install into :file:`env` with
       ``--build-envs`` (e.g. a Snakemake executor plugin needed by your
       cluster profile). Also settable with ``LCDBWF_ADDITIONAL_MAIN``
       (:ref:`ref-environment-variables`); using both is an error.
   * - ``--additional-r PKG ...``
     - none
     - Extra conda packages to install into :file:`env-r` with
       ``--build-envs``.
   * - ``--rsync-args ARGS``
     - ``-rlt``
     - Options passed to ``rsync`` for copying.
   * - ``--mismatch-ok``
     - off
     - With ``--clone``, continue even if the clone's :file:`deploy.py`
       differs from the one being run. For testing.

.. _ref-deploy-cli-flavors:

Flavors
-------

Every flavor copies the shared files:

- :file:`include/`, :file:`lib/`, :file:`scripts/` (recursively, without
  ``__pycache__``)
- :file:`env.yml`, :file:`env-r.yml`, :file:`.gitignore`

Plus, by flavor:

.. list-table::
   :header-rows: 1
   :widths: 15 85

   * - Flavor
     - Additional files
   * - ``rnaseq``
     - :file:`workflows/rnaseq/Snakefile`, :file:`workflows/rnaseq/config/`,
       :file:`workflows/rnaseq/rnaseq_trackhub.py`, and the ``*.Rmd`` and
       ``*.yaml`` files in :file:`workflows/rnaseq/downstream/`
   * - ``chipseq``
     - :file:`workflows/chipseq/Snakefile`, :file:`workflows/chipseq/config/`,
       :file:`workflows/chipseq/chipseq_trackhub.py`
   * - ``full``
     - Both of the above, plus :file:`workflows/figures/` (and the
       ``colocalization`` and ``external`` workflows, if present)

Only files committed at ``HEAD`` of the source repository are copied;
untracked files and new files that haven't been committed are skipped.
Uncommitted *changes* to committed files are copied. Test infrastructure
(:file:`run_test.sh`, :file:`test/`, :file:`ci/`, :file:`docs/`) is not
copied.

To add a new deployable path, update ``PATTERN_DICT`` in
``write_include_file()``. The patterns use ``MANIFEST.in`` syntax.

Deployment record
-----------------

Each deployment writes :file:`DEST/.lcdb-wf-deployment.json` (read-only, mode
``0440``), one line of JSON:

.. code-block:: json

    {
      "git": {
        "commit": "b99ab2f",
        "message": "next phase of docs refactor",
        "remotes": ["origin\thttps://github.com/lcdb/lcdb-wf.git (fetch)", "..."],
        "branch": "master"
      },
      "timestamp": "202601011200"
    }

``commit`` and ``message`` are from ``git log --oneline -1`` in the source
repository; ``timestamp`` is the local time of deployment (``YYYYmmddHHMM``).
Because the file is read-only, deploying again into the same directory fails
when it tries to rewrite it; remove the file first.

Exit status
-----------

Non-zero if ``--staging`` is given without ``--clone``, if the staging
directory already exists, if the cloned :file:`deploy.py` differs (without
``--mismatch-ok``), if both ``--additional-main`` and
``LCDBWF_ADDITIONAL_MAIN`` are given, or if ``git``, ``rsync`` or conda fail.

.. seealso::

  - :doc:`/how-to/deploy`
  - :doc:`/how-to/conda-envs`
  - :doc:`/how-to/multiple-workflows`
