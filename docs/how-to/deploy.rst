.. _howto-deploy:

.. _deploy:

Deploy lcdb-wf
==============

:file:`deploy.py` uses ``git archive`` to export the files for your workflow
from a single commit. The result is a plain project directory, without
:file:`.git`, CI files or documentation. The deployment record
:file:`.lcdb-wf-deployment.json` identifies the commit so you can
:ref:`compare versions <updating>` later.

Prerequisites
-------------

You need Git and Python 3.6+ with ``tarfile`` extraction filters. Python 3.12+
includes them; earlier versions need the security backport. No additional Python
packages are required. With ``--build-envs``, you also need conda.

Deploy a new project
--------------------

**Option A: Download deployment script** (quickest method)

.. code-block:: bash

    wget https://raw.githubusercontent.com/lcdb/lcdb-wf/master/deploy.py
    python deploy.py \
      --dest /path/to/project \
      --branch master \
      --flavor rnaseq \
      --build-envs

The script makes a temporary bare clone of the GitHub repository and
removes it after export. Only the selected files go into your project.

**Option B: Clone repo first** (use this to run tests)

.. code-block:: bash

   git clone https://github.com/lcdb/lcdb-wf /tmp/lcdb-wf
   python /tmp/lcdb-wf/deploy.py \
     --dest /path/to/project \
     --flavor rnaseq \
     --build-envs

The script exports directly from the local clone's committed ``HEAD``,
without switching branches or making another clone. Uncommitted edits
are not deployed.

With ``--build-envs``, the conda environments are created in :file:`env` and
:file:`env-r` in the destination directory, from the :file:`env.yml` and
:file:`env-r.yml` files (:ref:`howto-conda-envs`). See :ref:`ref-deploy-cli`
for all options.

If you want to work with the full lcdb-wf history, use a regular
``git clone`` instead of deploying.

.. _updating:

Compare your project with upstream
----------------------------------

You can review upstream fixes without changing any project files or Git
history. This works even if the project has uncommitted edits or isn't a Git
repository. Start in the project directory and run the examples in the same
shell.

See what changed upstream
~~~~~~~~~~~~~~~~~~~~~~~~~

Read the original commit from the deployment record and clone lcdb-wf into a
temporary directory. If you deployed from a fork or a local clone, use a
repository that contains your original commit instead of the GitHub URL.

.. code-block:: bash

    PROJECT=$PWD
    COMMIT=$(python3 -c 'import json; print(json.load(open(".lcdb-wf-deployment.json"))["git"]["commit"])')
    REVIEW=$(mktemp -d)
    git clone https://github.com/lcdb/lcdb-wf.git "$REVIEW/latest"
    cd "$REVIEW/latest"
    git switch --detach origin/master

    git log --oneline "$COMMIT"..HEAD
    git diff --stat "$COMMIT" HEAD

Here ``HEAD`` is the version you're considering. Substitute a release tag
for ``origin/master`` to review a specific release. The full summary includes
files not in your deployment. To narrow it down to the RNA-seq Snakefile:

.. code-block:: bash

    FILE=workflows/rnaseq/Snakefile
    git diff "$COMMIT" HEAD -- "$FILE"

For a graphical or terminal diff viewer configured in Git, use
``git difftool "$COMMIT" HEAD -- "$FILE"`` instead.

Compare original, local and upstream files
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use a second working directory in the temporary clone to see the file as it
was when you deployed. Pick a file present in all three versions.

.. code-block:: bash

    git worktree add --detach "$REVIEW/original" "$COMMIT"
    LOCAL="$PROJECT/$FILE"
    vim -R -d "$REVIEW/original/$FILE" "$LOCAL" "$REVIEW/latest/$FILE"

From left to right: **original**, **your experiment**, **new upstream**.
Vim opens in read-only mode. Compare each side with the original to see
which edits are yours and which came from upstream. For a copied workflow
(:ref:`howto-multiple-workflows`), change only the middle path, e.g.
``LOCAL="$PROJECT/workflows/mouse-rnaseq/Snakefile"``, then rerun Vim.

For a text diff of just your edits, compare the original with your local
file directly. ``--no-index`` works across directories and returns exit
status 1 when the files differ.

.. code-block:: bash

    git diff --no-index -- "$REVIEW/original/$FILE" "$LOCAL"

Apply only the changes you want in your project editor. When finished,
return to the project. The temporary directory printed below contains
both checkouts and can be discarded:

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
