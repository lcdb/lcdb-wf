.. _howto-build-docs:

Build the documentation
=======================

The documentation is written in reStructuredText and built with Sphinx using
the `shibuya <https://shibuya.lepture.com/>`_ theme. Sources live in ``docs/``.

Create the docs environment
---------------------------

The docs use their own small conda environment in ``docs/env-docs/``, separate
from the main ``env`` and ``env-r`` environments. ``env-docs/`` is ignored by
git (via the ``env-*/`` pattern in ``.gitignore``) and excluded from the Sphinx
sources in ``docs/conf.py``.

Create it from ``docs/docs-requirements.txt``:

.. code-block:: bash

   cd docs
   conda create -p ./env-docs --file docs-requirements.txt -c conda-forge

To recreate it from scratch (for example, after ``docs-requirements.txt``
changes), remove it first:

.. code-block:: bash

   cd docs
   rm -rf ./env-docs
   conda create -p ./env-docs --file docs-requirements.txt -c conda-forge

Build the HTML
--------------

To build into ``docs/_build/html``:

.. code-block:: bash

   cd docs
   make html SPHINXBUILD=env-docs/bin/sphinx-build

To check the docs without touching ``docs/_build``, build into ``/tmp``:

.. code-block:: bash

   cd docs
   env-docs/bin/sphinx-build -b html -d /tmp/lcdbdocs-dt . /tmp/lcdbdocs-html

Check for warnings
------------------

Before submitting changes, run a strict build. ``-W`` turns warnings into
errors, ``--keep-going`` reports all of them instead of stopping at the first,
and ``-n`` (nitpicky) warns about every reference that can't be resolved:

.. code-block:: bash

   cd docs
   env-docs/bin/sphinx-build -W --keep-going -n -b html \
       -d /tmp/lcdbdocs-dt . /tmp/lcdbdocs-html

The build should finish with no warnings. Use ``-E`` to force a full rebuild if
you suspect stale results from a previous build.

The docs are built on CircleCI by ``ci/build-docs.sh`` (the ``build-docs``
job in ``.circleci/config.yml``), which uses a ``docs`` conda environment
created from the same ``docs/docs-requirements.txt``. Pushes to ``master``
publish the HTML to the ``gh-pages`` branch.

.. _howto-docs-style-guide:

Documentation style guide
-------------------------

The docs follow the `Diátaxis <https://diataxis.fr/>`_ framework. Each page
is one of four kinds, and lives in the matching directory. Decide which kind
a page is before you write it, and don't mix kinds on one page; link to the
other kinds instead.

.. list-table::
   :header-rows: 1
   :widths: 15 25 60

   * - Kind
     - Directory
     - What belongs there
   * - Tutorial
     - ``docs/tutorials/``
     - A guided lesson for a newcomer. Fixed commands that are guaranteed to
       work locally on ``lcdb-test-data`` (no cluster needed), with the
       expected output shown. No choices or alternatives. End with "where to
       go next" links into the how-to and explanation pages.
   * - How-to guide
     - ``docs/how-to/``
     - A recipe for a reader who already has a goal. Title it with the goal
       ("Use a local genome FASTA", "Call peaks for CUT&RUN"). Give the steps
       and only as much explanation as needed to follow them; link to
       explanation for the "why".
   * - Reference
     - ``docs/reference/``
     - Dry, complete facts, organized like the code: config keys, sampletable
       columns, output files, CLI options, environment variables. One entry
       per item with type, required/optional, default, allowed values and a
       one-line description. Reference entries link out to how-tos, not the
       other way round. Write reference pages by hand (no ``autodoc``).
   * - Explanation
     - ``docs/explanation/``
     - Background, design rationale and trade-offs ("why is it like this?").
       Discussion is welcome here; step-by-step instructions are not.

Conventions:

- **Labels.** Give every page and important section a label. Prefix new
  labels by kind: ``tut-``, ``howto-``, ``ref-``, ``exp-`` (for example,
  ``.. _howto-build-docs:``). Keep existing labels unchanged when moving
  content, so cross-references keep working.
- **Cross-references.** Use ``:ref:`label``` rather than file paths or URLs
  for links within the docs. The strict build catches broken ones.
- **Headings.** Use ``=`` for the page title, ``-`` for sections and ``~``
  for subsections. Underlines must be at least as long as the heading text.
- **Code.** Use ``.. code-block:: <language>`` for commands and file
  contents, and double backticks for inline paths, keys and commands.
