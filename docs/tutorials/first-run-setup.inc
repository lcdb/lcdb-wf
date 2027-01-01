What you need
-------------

- A Linux system with at least 2 cores, 8 GB of RAM and about 10 GB of free
  disk space. On an HPC system, use an interactive node with these resources.
- `conda <https://docs.conda.io/en/latest/>`_ with the bioconda channel already set
  up (`instructions <https://bioconda.github.io/#usage>`_).
- ``git``, ``wget`` and Python 3.6+ with ``tarfile`` extraction filters
  (built into Python 3.12 and later; earlier versions need the security
  backport).

1. Get lcdb-wf
--------------

Make a temporary directory and clone lcdb-wf into it:

.. code-block:: bash

    mkdir ~/lcdb-tutorial
    cd ~/lcdb-tutorial
    git clone https://github.com/lcdb/lcdb-wf.git

The clone in :file:`~/lcdb-tutorial/lcdb-wf` is the *source*. Instead of
running analyses there, you'll deploy a separate project from it. Unless
otherwise noted, paths below are relative to :file:`~/lcdb-tutorial`.
