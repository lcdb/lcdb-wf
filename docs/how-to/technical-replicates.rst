.. _howto-technical-replicates:

Handle technical replicates
===========================

A technical replicate is the same library sequenced more than once (for
example, a re-run to get more reads). List each sequencing run as its own row
in the sample table, so QC is reported for each one. How they are combined
depends on the workflow. See :ref:`decisions-techreps` for why.

RNA-seq: counts are summed in R
-------------------------------

The workflow processes each technical replicate as a separate sample. Combine
them in the downstream analysis.

1. Give each row its own sample name, and add a column that is the same for
   rows from the same library, for example ``biorep``. Here, since ``c1-run1``
   and ``c1-run2`` are technical replicates, they share ``biorep`` values:

   .. code-block:: text

       samplename  group    biorep  orig_filename
       c1-run1     control  c1      /data/run1/c1_R1.fastq.gz
       c1-run2     control  c1      /data/run2/c1_R1.fastq.gz
       c2          control  c2      /data/run1/c2_R1.fastq.gz
       t1          treated  t1      /data/run1/t1_R1.fastq.gz
       t2          treated  t2      /data/run1/t2_R1.fastq.gz

2. Run the RNA-seq workflow as usual.

3. In :file:`workflows/rnaseq/downstream/config.yaml`, set ``collapse_by`` to
   that column (:ref:`ref-config-downstream-main`):

   .. code-block:: yaml

       main:
         collapse_by: biorep

   ``lcdbwf::make_dds()`` then sums the counts of samples with the same
   ``biorep`` value, for every dds object. The collapsed samples are named
   by the ``biorep`` values.

4. Render :file:`rnaseq.Rmd` and check the PCA section. When ``collapse_by`` is
   set, it has extra tabs labeled "uncollapsed" that show each sequencing run
   separately, including one colored by ``biorep``. Runs of the same library
   should be very close together. If they aren't, investigate before relying on
   the summed counts.

Use ``main: collapse_by`` to combine technical replicates consistently across
all dds objects derived from the same experimental design, including objects
built from subsets of the sample table. Give samples without technical
replicates unique values in the grouping column.

ChIP-seq: BAMs are merged by``merged_label``
--------------------------------------------

Give technical replicates the same value in the ``merged_label`` column
(:ref:`chipseq-sampletable`). Leave it empty for samples that have no
technical replicates. For example, here the first two samples should be
considered technical replicates:

.. code-block:: text

    samplename  merged_label  antibody  orig_filename
    ip1-run1    ip1           gaf       /data/run1/ip1.fq.gz
    ip1-run2    ip1           gaf       /data/run2/ip1.fq.gz
    ip2                       gaf       /data/run1/ip2.fq.gz
    input1                    input     /data/run1/input1.fq.gz

The workflow merges ``ip1-run1`` and ``ip1-run2`` BAMs into one named ``ip1``,
removes duplicates again, and makes the bigWig from the merged BAM. In the
peak-calling config, refer to the merged labels (``ip1``, ``ip2``, ``input1``),
not the sample names, like this:

.. code-block:: yaml

    peak_calling:
      - label: ip1-macs
        algorithm: macs
        ip:
          - ip1
        control:
          - input1

This way, QC for ``ip1-run1`` and ``ip1-run2`` stays separate in
:file:`data/chipseq_samples/`; the merged files are in
:file:`data/chipseq_merged/` (:ref:`ref-outputs-chipseq`).

.. seealso::

  - :doc:`/reference/sampletables`
  - :doc:`/how-to/configure-peak-calling`
  - :doc:`/how-to/make-sampletable`
