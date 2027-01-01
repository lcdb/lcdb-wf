.. _howto-deploy:

.. _deploy:

Deploy lcdb-wf
==============

:file:`deploy.py` puts just the files needed for your workflow into
a destination directory. The result is a plain project directory, without
:file:`.git`, CI files or documentation. It includes a  deployment record,
:file:`.lcdb-wf-deployment.json`, which identifies the commit so you can
:ref:`compare versions <updating>` later.

Prerequisites
-------------

You need Git and Python 3.6+ with ``tarfile`` extraction filters. Python 3.12+
includes them; earlier versions need the security backport. No additional Python
packages are required. With ``--build-envs``, you also need conda.

Deploy a new project
--------------------

**Option A: Download deployment script** (quickest method)

For the rnaseq flavor:

.. code-block:: bash

    DEST=/path/to/project  # adjust as needed

    wget https://raw.githubusercontent.com/lcdb/lcdb-wf/master/deploy.py

    python deploy.py \
      --dest $DEST \
      --branch master \
      --flavor rnaseq \
      --build-envs

The script makes a temporary bare clone of the GitHub repository and removes it
after export, so only the needed files go into your project.

To also fill in the configs for your organism, see
:ref:`howto-deploy-organism`.


**Option B: Clone repo first** (use this to run tests)

This is the version used in the tutorials, because for those we did need some
test scripts from the repo that don't normally get deployed. It clones the full
repo instead of just downloading the latest :file:`deploy.py`:

.. code-block:: bash

   git clone https://github.com/lcdb/lcdb-wf /tmp/lcdb-wf

   python /tmp/lcdb-wf/deploy.py \
     --dest /path/to/project \
     --flavor rnaseq \
     --build-envs

With this method, the script exports directly from the local clone's committed
``HEAD``, without switching branches or making another clone. Uncommitted edits
are not deployed, so if you are making adjustments before deploying, make sure
they are committed to your local checkout first.

With ``--build-envs``, the conda environments are created in :file:`env` and
:file:`env-r` in the destination directory, from the :file:`env.yml` and
:file:`env-r.yml` files (:ref:`howto-conda-envs`). See :ref:`ref-deploy-cli`
for all options.

.. _howto-deploy-organism:

Fill in the organism
~~~~~~~~~~~~~~~~~~~~

With either option, add ``--organism`` to fill in the references in each
workflow's :file:`config/config.yaml` and ``genus_species`` in the RNA-seq
:file:`downstream/config.yaml`:

.. code-block:: bash

    python deploy.py \
      --dest /path/to/project \
      --flavor rnaseq \
      --organism "Mus musculus" \
      --reference GENCODE_M38

``--reference`` is only needed for organisms with more than one template
(currently human and mouse). If you leave it out, the error message lists
the choices. See :ref:`ref-reference-templates` for what's available. For any
other organism, deploy without ``--organism`` and see
:ref:`reference-config`.

Full history
~~~~~~~~~~~~

If you want to work with the full lcdb-wf history, use a regular
``git clone`` instead of deploying.

.. _updating:

Compare your project with upstream
----------------------------------

You can review upstream fixes to decide if you want to port any recent updates
to your own code. This works even if the project has uncommitted edits, or isn't
a Git repository. Start in the project directory and run the examples in the
same shell.

See what changed upstream
~~~~~~~~~~~~~~~~~~~~~~~~~

Read the original commit from the deployment record and clone lcdb-wf into a
temporary directory. Note: if you deployed from a fork or a *local* clone, use
a repository that contains your original commit instead of the GitHub URL.

.. code-block:: bash

    PROJECT=$PWD

    # Extract the commit deploy.py originally used
    COMMIT=$(python3 -c 'import json; print(json.load(open(".lcdb-wf-deployment.json"))["git"]["commit"])')

    # clone to a temp dir and check out that commit
    REVIEW=$(mktemp -d)
    git clone https://github.com/lcdb/lcdb-wf.git "$REVIEW/latest"
    cd "$REVIEW/latest"
    git switch --detach origin/master

    # Commits since then
    git log --oneline "$COMMIT"..HEAD

    # Changes since then
    git diff --stat "$COMMIT" HEAD

Here ``HEAD`` is the version you're considering, so by default the latest
commit on GitHub in the master branch. Substitute a release tag for
``origin/master`` to review a specific release. The full summary includes files
not in your deployment. To narrow it down to the RNA-seq Snakefile:

.. code-block:: bash

    FILE=workflows/rnaseq/Snakefile
    git diff "$COMMIT" HEAD -- "$FILE"

For a graphical or terminal diff viewer configured in Git, use
``git difftool "$COMMIT" HEAD -- "$FILE"`` instead.

Compare original, local and upstream files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use a second working directory in the temporary clone to see the file as it was
when you deployed. Pick a file present in all three versions. This uses
:command:`vimdiff` to show the differences so you can merge in just what you want
to your own files.

.. code-block:: bash

    git worktree add --detach "$REVIEW/original" "$COMMIT"
    LOCAL="$PROJECT/$FILE"
    vim -d "$REVIEW/original/$FILE" "$LOCAL" "$REVIEW/latest/$FILE"

Vim opens the three versions side by side:

- **left**: the original, as it was when you deployed
- **middle**: your copy, with any edits you've made (including the config
  changes from ``--organism``, if you used it)
- **right**: the new upstream version

Differences between left and middle are your edits. Differences between left and
right are upstream changes, which are the ones to consider porting.

To merge, edit only the middle file; the other two are temporary copies.

If you renamed or copied the workflow directory
(:ref:`howto-multiple-workflows`, say to support multiple side-by-side RNA-seq
experiments), your file is at a different path than the upstream one. Set
``LOCAL`` to your file's path and rerun the ``vim`` command above. For example,
if you copied :file:`workflows/rnaseq` to :file:`workflows/mouse-rnaseq`:

.. code-block:: bash

    LOCAL="$PROJECT/workflows/mouse-rnaseq/Snakefile"

For a text diff of just your edits, compare the original with your local
file directly. ``--no-index`` works across directories and returns exit
status 1 when the files differ.

.. code-block:: bash

    git diff --no-index -- "$REVIEW/original/$FILE" "$LOCAL"

When finished, return to the project. The temporary directory printed below
contains both checkouts and can be discarded:

.. code-block:: bash

    cd "$PROJECT"
    echo "$REVIEW"

For moving a v1.x project to v2.0, see :ref:`howto-migrate-to-v2`.

.. seealso::

  - :doc:`/tutorials/first-rnaseq-run`
  - :doc:`/reference/deploy-cli`
  - :doc:`/how-to/conda-envs`
  - :doc:`/how-to/multiple-workflows`
  - :doc:`/how-to/troubleshooting`
