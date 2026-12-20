.. _howto-make-sampletable:

Make a sample table
===================

See :ref:`sampletables` for the required columns and file format.

.. note::

    Running data from SRA? You can use the SRA metadata sample table (see
    `example <https://www.ncbi.nlm.nih.gov/Traces/study/?acc=SRP423046>`__)
    as-is, though you may want to add a new column at the beginning with more
    readable sample names. If there are technical replicates, you may need to
    edit the SRA table -- see :ref:`chipseq-sampletable`.

This sampletable will be read into the downstream differential expression
analysis, so it's a good idea to add lots of metadata here. Here is a final
paired-end sample table we could use:

.. code-block:: text

    sample   group     replicate  orig_filename                   orig_filename_R2
    c1       control   1          /data/c1_R1.fastq.gz            /data/c1_R2.fastq.gz
    c2       control   2          /data/c2_R1.fastq.gz            /data/c2_R2.fastq.gz
    t1       treatment 1          other-data/treatment_1_1.fq.gz  other-data/treatment_1_2.fq.gz
    t2       treatment 2          ../../raw-data/t2_1.fq.gz       ../../raw-data/t2_2.fq.gz

Here are some additional tips:

- If you have technical replicates, list them as separate lines. This lets us inspect
  the QC of the technical replicates independently. The downstream analysis in
  R has a function for summing counts of technical replicates, so the merging
  can be handled later.
- It's helpful to add as many metadata columns as you can, so that the
  sampletable becomes a single source of truth.
- Creating sampletables is by far the most error-prone step -- it's very easy
  to miss changing an R1 to an R2, for example. Double- and triple-check!
- You can split up experiments across multiple sampletables if needed
- Descriptive sample names help with interpreting QC and downstream analysis

.. note::

  In general, you may find it useful to add an antibody column and a chromatin
  prep column to the sampletable so you know which inputs/controls go with
  which IPs.

.. seealso::

  - :doc:`/reference/sampletables`
  - :doc:`/how-to/technical-replicates`
  - :doc:`/tutorials/first-rnaseq-run`
