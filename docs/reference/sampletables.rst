.. _ref-sampletables:

.. _sampletables:

Sample tables
=============

Sample tables map sample names to files on disk and provide additional
metadata.

Sample tables are TSV or CSV (with a respective .tsv or .csv
extension) and have a header. Empty lines and lines that start with a comment
(``#``) are skipped.

**The first column is interpreted as sample name.** FASTQ files specified in the
sampletable will be automatically symlinked to locations named after the sample
name as expected by lcdb-wf (i.e., you don't need to move files anywhere to meet
these expectations).

By default, the Snakefiles look for a file called
:file:`config/sampletable.tsv`. But you can edit the config file or provide
a commandline config option if you want to use something different:

.. code-block:: yaml

    # in the config yaml
    sampletable: "config/mytable.csv"

    # ...remainder of config

or don't edit the config and instead modify the command-line call:

.. code-block:: bash

  snakemake --config sampletable="config/mytable.csv" ...

.. _rnaseq-sampletable:

RNA-seq sample table
--------------------

Here is an example minimal sample table for single-end RNA-seq data. The column
``orig_filename`` is required. Paths are **relative to the Snakefile**.

.. code-block:: text

    # Example RNA-seq sample table
    sample   orig_filename
    c1       /data/c1_R1.fastq.gz
    c2       /data/c2_R1.fastq.gz
    t1       other-data/treatment_1_1.fq.gz
    t2       ../../raw-data/t2_1.fq.gz

For paired-end data, we need to specify the second end of the pair in the
``orig_filename_R2`` column:

.. code-block:: text

    sample   orig_filename                   orig_filename_R2
    c1       /data/c1_R1.fastq.gz            /data/c1_R2.fastq.gz
    c2       /data/c2_R1.fastq.gz            /data/c2_R2.fastq.gz
    t1       other-data/treatment_1_1.fq.gz  other-data/treatment_1_2.fq.gz
    t2       ../../raw-data/t2_1.fq.gz       ../../raw-data/t2_2.fq.gz


The paired-end example above would result in the following symlinks being
created:

.. code-block:: text

  data/rnaseq_samples/c1/c1_R1.fastq.gz --> /data/c1_R1.fastq.gz
  data/rnaseq_samples/c1/c1_R2.fastq.gz --> /data/c1_R2.fastq.gz
  data/rnaseq_samples/c2/c2_R1.fastq.gz --> /data/c2_R1.fastq.gz
  data/rnaseq_samples/c2/c2_R2.fastq.gz --> /data/c2_R2.fastq.gz
  data/rnaseq_samples/t1/t1_R1.fastq.gz --> ../../../other-data/treatment_1_1.fq.gz
  data/rnaseq_samples/t1/t1_R2.fastq.gz --> ../../../other-data/treatment_1_2.fq.gz
  data/rnaseq_samples/t2/t2_R1.fastq.gz --> ../../../../../raw-data/t2_1.fq.gz
  data/rnaseq_samples/t2/t2_R2.fastq.gz --> ../../../../../raw-data/t2_2.fq.gz

.. _chipseq-sampletable:

ChIP-seq sample table
---------------------

A ChIP-seq sampletable needs sample names and original filenames that are
symlinked to expected locations. just like the RNA-seq sampletable described
above.

However, if a sample has technical replicates, they have to be specified in the
sampletable for ChIP-seq. This is in contrast to RNA-seq, where we can simply
sum counts of tech reps in R. See :ref:`decisions-techreps` for details.

Use the ``merged_label`` column to control this. Rows with the same
``merged_label`` value will be merged together. Take the following example:

.. code-block:: text

  samplename  merged_label  orig_filename
  ip1a        ip1           /data/run1/ip1.fq.gz
  ip1b        ip1           /data/run2/ip1.fq.gz
  ip2                       /data/run1/ip2.fq.gz
  input1                    /data/run1/input1.fq.gz

In this case, we will get individual QC metrics for technical replicates
``ip1a`` and ``ip1b``. Then they will be merged into a single ``ip1`` (the
merged label) BAM file that is ready for peak-calling. The other samples
(``ip2``, ``input1``) do not have technical replicates.

The merging process uses ``samtools merge`` on the tech reps followed by
Picard ``MarkDuplicates``, saving the result in
:file:`data/chipseq_merged/{merged_label}/{merged_label}.cutadapt.unique.nodups.merged.bam`.
If no merging needs to be done (like for ``ip2`` and ``input1`` here), then we
will get a symlink to the respective BAM file. In this way,
:file:`data/chipseq_merged` always has the complete set of BAMs ready for
peak-calling.

The workflow will automatically fill in missing values in ``merged_label`` with
values from the first column. Or, to be explicit, we could write it all out
like this:

.. code-block:: text

  samplename  merged_label  orig_filename
  ip1a        ip1           /data/run1/ip1.fq.gz
  ip1b        ip1           /data/run2/ip1.fq.gz
  ip2         ip2           /data/run1/ip2.fq.gz
  input1      input1        /data/run1/input1.fq.gz


.. note::

  In prior versions of lcdb-wf, the ``merged_label`` column was called just
  ``label``. This is still supported for backward compatibility; if no
  ``merged_label`` column exists then the workflow will make a new
  ``merged_label`` column out of an existing ``label`` column.

See :ref:`howto-make-sampletable` for tips on building a sample table.
