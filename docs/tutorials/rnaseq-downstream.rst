.. _tut-rnaseq-downstream:

Example downstream RNA-seq analysis
===================================

In this tutorial you'll take the counts from :ref:`tut-first-rnaseq-run`,
render the downstream R Markdown report, add a contrast of your own, and run
functional enrichment.

What you need
-------------

- The finished project from :ref:`tut-first-rnaseq-run`, here we assume it is
  in :file:`~/lcdb-tutorial/rnaseq-project`.
- About 5 GB more disk for the R environment.
- Internet access: the analysis downloads *Drosophila* annotation from
  Bioconductor's AnnotationHub the first time.

1. Build the R environment
--------------------------

The downstream analysis uses a separate conda environment with R and
Bioconductor. From the top of the project:

.. code-block:: bash

    cd ~/lcdb-tutorial/rnaseq-project
    conda env create -p ./env-r --file env-r.yml
    conda activate ./env-r

.. seealso::

  See :ref:`howto-conda-envs` for managing the R environment or using it with
  RStudio, and :ref:`conda-troubleshooting` if installation fails.

2. Configure the analysis
-------------------------

Move to the downstream directory:

.. code-block:: bash

    cd workflows/rnaseq/downstream
    ls

.. code-block:: text

    config.yaml  functional-enrichment.Rmd  gene-patterns.Rmd  help_docs.Rmd  rnaseq.Rmd  text.yaml

:file:`rnaseq.Rmd` is the main analysis. :file:`config.yaml` holds its
settings. Open :file:`config.yaml` in a text editor and make two changes:

1. Tell it which organism the genes are from. Check the top-level
   ``genus_species`` setting near the top of the file (no indentation)
   and change it from ``""`` to:

.. code-block:: yaml

    genus_species: "Drosophila melanogaster"

2. Then, to keep this tutorial quick, test only GO Biological Process in the
   functional enrichment. In the ``functional_enrichment: ontologies:``
   section, put a ``#`` in front of the ``CC``, ``MF``, ``KEGG`` and
   ``Reactome`` lines so only ``BP`` is left:

.. code-block:: yaml

    ontologies:
      # Standard Gene Ontology
      "BP": "GO Biological Process"
      # "CC": "GO Cellular Component"
      # "MF": "GO Molecular Function"
      ...
      # "KEGG": "KEGG Pathways"
      ...
      # "Reactome": "Reactome Pathways"

Save the file.

.. seealso::

  - See :ref:`ref-config-downstream-annotation` for annotation settings and
    :ref:`ref-config-downstream-functional-enrichment` for enrichment options.
  - For adapting the analysis to your own project, follow
    :ref:`howto-downstream-render`.

3. Look at the analysis code
----------------------------

Open :file:`rnaseq.Rmd` in a text editor and find the chunk named
``dds_list``. It builds a list of DESeq2 objects, each from
a sample table and a design:

.. code-block:: r

    lst <- list(
                main=list(
                    sampletable=colData,
                    design=~group),
                no_rep4=list(
                    sampletable=colData %>% filter(samplename != 'sample4'),
                    design=~group,
                    subset_counts=TRUE
                ),
                ...

``main`` uses all six samples; ``no_rep4`` leaves out ``sample4``. There are
also a ``salmon`` object, using Salmon instead of featureCounts, and an
``LRT`` object. See :ref:`howto-downstream-dds-list` for defining designs,
subsetting samples and choosing count sources.

Below that are chunks named ``results_01``, ``results_02`` and
``results_03``. Each makes one contrast from one of those objects:

.. code-block:: r

    contr_01_main <- lcdbwf:::make_results(
      dds_name="no_rep4",
      contrast=c("group", "haltere", "wing"),
      type="ashr",
      label="Haltere vs wing, No rep 4"
    )

These examples were written for this example dataset, so you can render them
as they are. When running your own data, these sections will likely need extensive editing.

.. seealso::

  - See :ref:`howto-downstream-contrasts` for the contrast arguments
  - See :ref:`exp-rnaseq-downstream` for how the analysis pieces fit together.

4. Render the report
--------------------

Render from the :file:`downstream` directory; this assumes the R environment
(:file:`env-r`) is still activated from above.

.. code-block:: bash

    Rscript -e "rmarkdown::render('rnaseq.Rmd')"

R prints each chunk as it runs. The first time takes a few minutes. It ends
with:

.. code-block:: text

    Output created: rnaseq.html

and the directory now also has:

.. code-block:: text

    combined-raw.Rds  combined.Rds  results/  rnaseq.html  rnaseq_cache/  rnaseq_files/

5. Read the report
------------------

Open :file:`rnaseq.html` in a web browser. It has:

- **Experiment overview:** the sample table.
- **Sample similarity and QC:** a clustered heatmap of sample distances and
  a PCA plot colored by ``group``, to check whether samples cluster as
  expected before testing.
- **Differential expression:** a summary table with one row per contrast, and
  below it one tab per contrast ("Haltere vs wing, No rep 4", "Using Salmon",
  "Using LRT"), each with an M-A plot, volcano plot and p-value distribution.
- **Exported results:** links to :file:`results/consolidated_results.xlsx`
  (one worksheet per contrast) and to a TSV per contrast.

.. seealso::

  See :ref:`exp-rnaseq-downstream` for more detail on the report's analysis
  stages and exported objects.

6. Add a contrast
-----------------

Add the same comparison using all six samples. In :file:`rnaseq.Rmd`, after
the ``results_03`` chunk and before the ``assemble_variables`` chunk, add
a new chunk:

.. code-block:: text

    ```{r results_04, dependson='dds_list', cache=TRUE}
    contr_04_all.samples <- lcdbwf:::make_results(
      dds_name="main",
      contrast=c("group", "haltere", "wing"),
      type="ashr",
      label="Haltere vs wing, all samples"
    )
    ```

The chunk name starts with ``results_`` and the variable name starts with
``contr_04_``; that's how the report finds it. Render again:

.. code-block:: bash

    Rscript -e "rmarkdown::render('rnaseq.Rmd')"

This is quicker to render, because the chunks that didn't change are read from
:file:`rnaseq_cache/`. The report now has a fourth tab, "Haltere vs wing, all
samples", and the summary table a fourth row. Compare it with the "No rep 4"
contrast to see what leaving out one sample does.

.. seealso::

  - See :ref:`rules` for the chunk naming and caching requirements
  - See :ref:`howto-downstream-clear-cache` if you need to force recomputation.

7. Run functional enrichment
----------------------------

:file:`functional-enrichment.Rmd` reads :file:`combined-raw.Rds` and tests the
up- and down-regulated genes of each contrast for enriched GO terms using the
configured ontologies:

.. code-block:: bash

    Rscript -e "rmarkdown::render('functional-enrichment.Rmd')"

Open :file:`functional-enrichment.html`. Under *Plots* there is a tab per
contrast, then per direction (up, down, changed), then per ontology, with a dot
plot, enrichment map and gene-concept network. The example genome is a small
part of the fly genome, so some combinations show "No enrichment results";
that's expected here. 


The enrichment results are also added to :file:`combined.Rds`, which you can
explore interactively in Carnation (:ref:`howto-downstream-carnation`).

.. seealso::

  - See :ref:`howto-downstream-functional-enrichment` for supported ontologies,
    gene selection and troubleshooting empty results.
  - See :ref:`howto-downstream-carnation` for how to visualize the results
    interactively in `Carnation <https://nichd-bspc.github.io/carnation/>`__.

What you've done
----------------

You built the R environment, configured and rendered the differential
expression report, added a contrast and saw that only it was recomputed, and
ran functional enrichment on the results.

Where to go next
----------------

- Run the analysis on your own data:

  - :ref:`howto-downstream-render`
  - :ref:`howto-downstream-dds-list`
  - :ref:`howto-downstream-contrasts`
  - :ref:`howto-downstream-gene-patterns` (useful for time courses)

- Look up any config option in :ref:`ref-config-downstream`.
- Learn how the pieces fit together in :ref:`exp-rnaseq-downstream`.
