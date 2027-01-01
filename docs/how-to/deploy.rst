.. _howto-deploy:

.. _deploy:

Deploy lcdb-wf
==============

Use :file:`deploy.py` to create a project you can edit independently of
lcdb-wf. The project has no Git history, but its :ref:`deployment record
<ref-deploy-cli-record>` lets you :ref:`compare it with upstream <updating>`.

Prerequisites
-------------

You need Git and Python 3.6+ with ``tarfile`` extraction filters. Python 3.12+
includes them; earlier versions need the security backport. No additional Python
packages are required. To build the environments during deployment, first
:ref:`configure conda <howto-conda-prerequisites>`.

.. _howto-deploy-organism:

Deploy a new project
--------------------

Choose a new or empty destination directory. This example deploys RNA-seq
for mouse, selects the GENCODE M38 :ref:`reference template
<ref-reference-templates>` and builds both conda environments:

.. code-block:: bash

    wget https://raw.githubusercontent.com/lcdb/lcdb-wf/master/deploy.py
    python deploy.py \
      --dest /path/to/project \
      --flavor rnaseq \
      --organism "Mus musculus" \
      --reference GENCODE_M38 \
      --build-envs

Adapt the command before running it:

- For ChIP-seq, use ``--flavor chipseq``. For both workflows, use ``--flavor full``.
- For another organism, change ``--organism`` and use the template filename
  without ``.yaml`` for ``--reference``. Omit ``--reference`` if there's only
  one choice. If no template fits, omit both options and
  :ref:`configure references manually <howto-configure-references>`.
- To :ref:`build the environments later <howto-conda-build>`, omit ``--build-envs``.

If you need the tutorial test scripts or Git history, run
``git clone https://github.com/lcdb/lcdb-wf`` instead of ``wget`` and use
``python lcdb-wf/deploy.py`` in the command above. The scripts and history
stay in the clone. Commit local edits first: only committed files are
deployed. See :ref:`ref-deploy-cli` for all options.

Check the project
-----------------

Replace the example :ref:`sample table <howto-make-sampletable>` and check
:ref:`library strandedness <howto-determine-strandedness>` for RNA-seq or
:ref:`peak calling <howto-configure-peak-calling>` for ChIP-seq. Once the
environments and references are configured, check the planned jobs from
the workflow directory:

.. code-block:: bash

    cd /path/to/project
    conda activate ./env
    cd workflows/rnaseq  # or workflows/chipseq
    snakemake -n

If the dry run fails, :ref:`check for common errors <howto-common-errors>`.
If the job list looks right, run locally with ``snakemake -j 2`` (adjust the
core count as needed) or :ref:`submit to a cluster <howto-run-on-cluster>`.

.. warning::

   Some jobs need a lot of memory, and ``-j`` doesn't limit it. For RNA-seq,
   building the STAR index and aligning to a mammalian genome request 64 GB
   each. Use a cluster unless your machine has enough.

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
