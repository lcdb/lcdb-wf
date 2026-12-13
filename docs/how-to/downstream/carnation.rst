.. _howto-downstream-carnation:

Explore results in Carnation
============================

`Carnation <https://github.com/NICHD-BSPC/carnation>`_ is a Shiny app for
interactively exploring differential expression, functional enrichment and gene
pattern results. It reads the :file:`combined.Rds` written by the downstream
R Markdown files.

Carnation isn't part of :file:`env-r`. Install it in the R installation where
you'll run the app (from Bioconductor, with R 4.6 or later at the time of
writing):

.. code-block:: r

    if (!requireNamespace('BiocManager', quietly=TRUE)) install.packages('BiocManager')
    BiocManager::install('carnation')

See the Carnation documentation for other installation options.

Steps
-----

1. Render :file:`rnaseq.Rmd`, and optionally
   :file:`functional-enrichment.Rmd` and :file:`gene-patterns.Rmd`
   (:ref:`howto-downstream-render`). Each one updates
   :file:`workflows/rnaseq/downstream/combined.Rds`.

2. Put the object in a directory per project, with a descriptive name. For
   example:

   .. code-block:: bash

       mkdir -p ~/carnation/data/my-project
       cp workflows/rnaseq/downstream/combined.Rds ~/carnation/data/my-project/main.rds

   Several objects (e.g. different analyses of the same project) can go in the
   same project directory.

3. Start Carnation in R:

   .. code-block:: r

       library(carnation)
       run_carnation()

   On a remote machine, use a fixed port and forward it over SSH:

   .. code-block:: r

       run_carnation(options=list(port=12345, launch.browser=FALSE))

   then open http://127.0.0.1:12345 locally.

4. The first time, Carnation asks where your data are; enter the top-level
   directory (:file:`~/carnation/data`). Choose the project and dataset and
   click *Go*.

.. seealso::

  - :doc:`/how-to/downstream/render`
  - :doc:`/how-to/downstream/dds-list`
  - :doc:`/explanation/rnaseq-downstream`
