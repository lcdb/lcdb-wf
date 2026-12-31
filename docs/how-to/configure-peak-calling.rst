.. _howto-configure-peak-calling:

Configure peak-calling runs
===========================

This page shows how to define peak-calling runs for ChIP-seq, CUT&RUN,
CUT&Tag, or ATAC-seq. For every key, see :ref:`chipseq-config`. For why runs
are set up this way, see :doc:`/explanation/chipseq-workflow`.

Define a run
------------

Each item in ``peak_calling:`` is one peak-calling run. The ``ip`` and
``control`` lists contain values from the **merged_label** column of the sample
table. If the merged label is empty, the sample name will be copied over to be
the merged label. This is mostly only important for when you have technical
replicates -- samples that share a merged label are technical replicates and
are merged first (see :doc:`technical-replicates`).

For example, with this sample table:

.. code-block:: text

  samplename  merged_label  antibody  orig_filename
  ip1-run1    ip1           gaf       /data/run1/ip1.fq.gz
  ip1-run2    ip1           gaf       /data/run2/ip1.fq.gz
  ip2                       gaf       /data/run1/ip2.fq.gz
  input1                    input     /data/run1/input1.fq.gz
  input2                    input     /data/run1/input2.fq.gz

the labels available for ``ip`` and ``control`` are ``ip1`` (``ip1-run1`` and
``ip1-run2`` merged), ``ip2``, ``input1``, and ``input2``. These two runs call
peaks on ``ip1`` using ``input1`` as the control:

.. code-block:: yaml

  peak_calling:
    - label: ip1-macs
      algorithm: macs
      ip:
        - ip1
      control:
        - input1
      extra: '--nomodel --extsize 147 -g dm'

    - label: ip1-epic2
      algorithm: epic2
      ip:
        - ip1
      control:
        - input1
      extra: ''

Output goes to ``data/chipseq_peaks/<algorithm>/<label>/peaks.bed`` (plus a
``peaks.bigbed``). Because the algorithm is part of the path, the same
``label`` can be reused across algorithms to make comparison easy.

Pool replicates
---------------

List more than one label under ``ip`` (and ``control``) to give them to the
caller together:

.. code-block:: yaml

      - label: ip-pooled
        algorithm: macs
        ip: [ip1, ip2]
        control: [input1, input2]
        extra: '--nomodel --extsize 147 -g dm'

Run the same sample with several callers or settings
----------------------------------------------------

Add another item with a different ``label`` and/or ``algorithm``. Only the
new run's jobs are added to the DAG. Compare them in a genome browser using
:doc:`track-hubs`.

Pass options to the peak caller
-------------------------------

The ``extra`` string is passed to the caller's command line. Some common uses:

- **MACS** (``macs3 callpeak``): set the effective genome size with
  ``-g``, since no default is supplied by the workflow (MACS's own default
  is human). Use ``--broad`` for broad marks such as H3K27me3, and
  ``--nomodel --extsize N`` when there are too few reads to build a model.
  For paired-end data, ``-f BAMPE`` uses the real fragment sizes.
- **epic2**: for broad domains. The workflow appends your ``extra`` string
  directly before ``-t``, so **end a non-empty** ``extra`` **with a space**.
  Use ``extra: ''`` for none.
- **SEACR**: typically used for CUT&RUN/CUT&Tag, where it is run on
  bedGraphs built from the first IP and, when supplied, first control BAM.
  With a control, the workflow uses ``norm relaxed``. For a control-free
  run, set ``control: []`` and supply a numeric ``threshold`` strictly
  between 0 and 1; the workflow uses ``non relaxed``. For example, ``0.01``
  selects the top 1% of signal blocks. There is no default threshold.
  SEACR ignores ``extra``.

Example control-free SEACR entry under ``peak_calling``:

.. code-block:: yaml

    - label: ip1-seacr
      algorithm: seacr
      ip: [ip1]
      control: []
      threshold: 0.01

Check the tool's own documentation for the full option list.

.. seealso::

  :doc:`/tutorials/first-chipseq-run`, :doc:`make-sampletable`,
  :doc:`customize-rules` (for changing alignment filters), and
  :doc:`/reference/outputs/chipseq`.
