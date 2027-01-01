.. _howto-make-sampletable:

Make a sample table
===================

Start with one row per sequencing run. For paired-end reads, put both
FASTQs on the same row. Add metadata columns for downstream analysis,
such as ``group`` and ``replicate`` in this example:

.. code-block:: text

    sample   group     replicate  orig_filename                   orig_filename_R2
    c1       control   1          /data/c1_R1.fastq.gz            /data/c1_R2.fastq.gz
    c2       control   2          /data/c2_R1.fastq.gz            /data/c2_R2.fastq.gz
    t1       treatment 1          other-data/treatment_1_1.fq.gz  other-data/treatment_1_2.fq.gz
    t2       treatment 2          ../../raw-data/t2_1.fq.gz       ../../raw-data/t2_2.fq.gz

For single-end reads, omit the ``orig_filename_R2`` column entirely.
Save the table as a tab-separated :file:`config/sampletable.tsv` in the
workflow directory. See :ref:`ref-sampletables` for other supported formats.

If you're downloading reads from SRA, start with the
:ref:`Run Selector metadata table <ref-sampletables-sra>` instead
(`example <https://www.ncbi.nlm.nih.gov/Traces/study/?acc=SRP423046>`__).

Before running the workflow:

- Choose descriptive sample names so you can identify samples in QC reports.
- Check each pair of paths. It's easy to leave an R1 filename in the R2 column.
- For :ref:`technical replicates <howto-technical-replicates>`, identify which
  runs belong to the same library so you can inspect QC separately.
- For ChIP-seq, record the antibody and chromatin preparation to help match
  inputs and controls to IPs.
- If samples need different workflow settings, :ref:`split them into separate
  workflows <howto-multiple-workflows>`.
