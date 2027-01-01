.. _howto-technical-replicates:

Handle technical replicates
===========================

A technical replicate is the same library sequenced more than once (for
example, a re-run to get more reads). List each sequencing run as its own row
in the sample table, so QC is reported for each one. How they are combined
depends on the workflow. See :ref:`decisions-techreps` for why.

.. _howto-techreps-rnaseq:

RNA-seq: sum counts in R
------------------------

1. Give each run a unique sample name and add a column identifying the
   library. Here, ``c1-run1`` and ``c1-run2`` share the same ``biorep``
   value because they come from the same library:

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

Give samples without technical replicates unique values in the grouping
column, including when you build dds objects from subsets of the table.

.. _howto-techreps-chipseq:

ChIP-seq: merge BAMs by ``merged_label``
----------------------------------------

Give runs of the same library the same :ref:`merged_label <chipseq-sampletable>`.
Leave it empty for libraries sequenced only once. Here, ``ip1`` was sequenced
twice, but ``ip2`` and both controls were sequenced only once:

.. code-block:: text

    samplename  merged_label  antibody  orig_filename
    ip1-run1    ip1           gaf       /data/run1/ip1.fq.gz
    ip1-run2    ip1           gaf       /data/run2/ip1.fq.gz
    ip2                       gaf       /data/run1/ip2.fq.gz
    input1                    input     /data/run1/input1.fq.gz
    input2                    input     /data/run1/input2.fq.gz

Check that QC for ``ip1-run1`` and ``ip1-run2`` stays separate in
:file:`data/chipseq_samples/`. Look for the merged ``ip1`` BAM and bigWig in
:file:`data/chipseq_merged/` (:ref:`ref-outputs-chipseq-merged`).

When you :ref:`configure peak calling <howto-configure-peak-calling>`, use
``ip1`` rather than either run's name. For the other rows, use the sample
names ``ip2``, ``input1`` and ``input2``.
