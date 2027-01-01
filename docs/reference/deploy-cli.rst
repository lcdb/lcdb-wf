.. _ref-deploy-cli:

deploy.py
=========

:file:`deploy.py` exports the files needed to run a workflow from an
lcdb-wf repository into an analysis directory, records which commit was used,
and can build the conda environments. See :ref:`howto-deploy`.

.. code-block:: text

    python deploy.py --dest DEST [--flavor {full,rnaseq,chipseq}]
                     [--repo REPO] [--branch REF]
                     [--organism ORGANISM [--reference NAME]]
                     [--build-envs [--additional-main PKG ...]
                                   [--additional-r PKG ...]]
                     [--mismatch-ok] [--verbose]

How it works
------------

1. Use a local repository directly, or make a temporary bare clone of a
   remote repository.
2. Resolve the requested revision to a commit. Check that :file:`deploy.py`
   matches the script in that commit (see ``--mismatch-ok``). With
   ``--organism``, find the matching reference config template in that commit.
3. Run ``git archive`` with the :ref:`flavor's pathspecs <ref-deploy-cli-flavors>`
   and extract the archive into ``--dest``. No Git history is copied.
4. With ``--organism``, edit the deployed configs (:ref:`ref-deploy-cli-organism`).
5. Write :file:`.lcdb-wf-deployment.json` (:ref:`ref-deploy-cli-record`).
6. With ``--build-envs``, build the conda environments.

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
     - New or empty directory for deployment.
   * - ``--flavor NAME``
     - ``full``
     - Which files to export: ``rnaseq``, ``chipseq`` or ``full``. See
       :ref:`ref-deploy-cli-flavors`.
   * - ``--repo REPO``
     - see description
     - Git repository (URL or local path) to deploy from. Defaults to the
       lcdb-wf clone that :file:`deploy.py` is in, or
       https://github.com/lcdb/lcdb-wf.git if it was run on its own.
   * - ``--branch REF``
     - see description
     - Branch, tag or commit to deploy. Branch names take precedence over
       tags. Defaults to the remote's default branch or the local
       repository's current ``HEAD``.
   * - ``--organism NAME``
     - none
     - Genus and species, e.g. ``"Homo sapiens"``, used to fill in the
       configs. See :ref:`ref-deploy-cli-organism`.
   * - ``--reference NAME``
     - none
     - Which of the organism's reference config templates to use, without
       ``.yaml`` (e.g. ``GENCODE_M38``). Required if the organism has more than
       one. Can only be used with ``--organism``.
   * - ``--build-envs``
     - off
     - After deploying, create the conda environments :file:`DEST/env` from
       :file:`env.yml` and :file:`DEST/env-r` from :file:`env-r.yml`.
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
   * - ``--mismatch-ok``
     - off
     - Continue (with a warning) even if the :file:`deploy.py` being run
       differs from the one in the deployed commit. For testing.
   * - ``--verbose``
     - off
     - Log Git commands to stderr.

.. _ref-deploy-cli-organism:

Organism
--------

``--organism`` selects a directory in
:file:`include/reference_config_templates/` (:ref:`ref-reference-templates`).
Upper/lower case is ignored, and spaces and underscores are equivalent. It makes
these changes to the deployed files:

- Adds the contents of the template to the end of
  :file:`config/config.yaml` for each deployed workflow
- For the ``rnaseq`` and ``full`` flavors, sets ``genus_species`` in
  :file:`workflows/rnaseq/downstream/config.yaml`
  (:ref:`ref-config-downstream-genus-species`)

Other organism-dependent settings are not changed; for example, GENCODE
annotations typically need ``strip_dotted_version: TRUE``
(:ref:`howto-downstream-render`).

Symlinked templates like :file:`hg19.yaml` can be used with ``--reference``, but
don't count as additional templates when deciding if ``--reference`` is
required.

Without ``--organism``, the configs are deployed unedited.

.. _ref-deploy-cli-flavors:



Flavors
-------

Each flavor selects files using Git pathspecs defined in ``PATHS`` in
:file:`deploy.py`. Every flavor includes:

- :file:`include/`, :file:`lib/`
- :file:`env.yml`, :file:`env-r.yml`, :file:`.gitignore`
- :file:`.lcdb-wf-deployment.json` (generated after export)

Plus, by flavor:

.. list-table::
   :header-rows: 1
   :widths: 15 85

   * - Flavor
     - Additional files
   * - ``rnaseq``
     - :file:`scripts/rnaseq/`,
       :file:`workflows/rnaseq/Snakefile`, :file:`workflows/rnaseq/config/`,
       :file:`workflows/rnaseq/rnaseq_trackhub.py`, and the ``*.Rmd`` and
       ``*.yaml`` files in :file:`workflows/rnaseq/downstream/`
   * - ``chipseq``
     - :file:`scripts/chipseq/`,
       :file:`workflows/chipseq/Snakefile`, :file:`workflows/chipseq/config/`,
       :file:`workflows/chipseq/chipseq_trackhub.py`
   * - ``full``
     - Both of the above, plus :file:`workflows/figures/`

Only committed files are exported. Directory pathspecs include all tracked
files underneath them except those in ``__pycache__`` directories.
New paths outside those directories must be selected explicitly in ``PATHS``.
Every inclusion pathspec must match at the chosen commit or ``git archive``
fails.

.. _ref-deploy-cli-record:

Deployment record
-----------------

Each deployment writes :file:`DEST/.lcdb-wf-deployment.json` (read-only, mode
``0440``):

.. code-block:: json

    {
      "git": {
        "commit": "1858988cf3777c66ea94f3c9a669b77e582a85a7",
        "message": "next phase of docs refactor",
        "repo": "https://github.com/lcdb/lcdb-wf.git",
        "ref": "master"
      },
      "flavor": "rnaseq",
      "organism": "Homo sapiens",
      "reference": "include/reference_config_templates/Homo_sapiens/GENCODE.yaml",
      "timestamp": "202601011200"
    }

``commit`` is the full SHA deployed and ``message`` its subject line;
``ref`` is ``--branch`` as given (``HEAD`` if not given);
``organism`` and ``reference`` are the organism and template used to fill in the
configs (``null`` without ``--organism``);
``timestamp`` is the local time of deployment (``YYYYmmddHHMM``).
Use ``commit`` to :ref:`compare your project with upstream <updating>`.

Exit status
-----------

Non-zero if ``--dest`` exists and is not an empty directory, if ``--branch``
can't be found, if the :file:`deploy.py` being run differs from the deployed
one (without ``--mismatch-ok``), if ``--organism`` or ``--reference`` doesn't
identify a single template, if both ``--additional-main`` and
``LCDBWF_ADDITIONAL_MAIN`` are given, or if Git, archive extraction or conda
fails. Invalid revisions, script mismatches, organisms and references are
checked before extracting any files.

.. seealso::

  - :doc:`/how-to/deploy`
  - :doc:`/how-to/conda-envs`
  - :doc:`/how-to/multiple-workflows`
