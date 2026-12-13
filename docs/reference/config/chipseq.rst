.. _ref-config-chipseq:

.. _chipseq-config:

ChIP-seq config
===============

For ChIP-seq, in addition to the genome fasta file described above, you also
need a peak-calling section if you want to to run peak-calling.

The idea is that the ``peak_calling:`` entry in the config is a list. Each item
in the list is a dictionary with the following keys:

- ``label`` for the peak-calling run. This is intentionally free-form since you
  may want to run the same samples through multiple algorithms or different
  parameters. Output will be in :file:`data/peak_calling/<algorithm>/<label>`.
- ``algorithm``, currently supported options are ``macs``, ``epic2``
- ``ip`` a list of IP samples (or merged tech reps) or their equivalent. For
  ATAC-seq, this is the ATAC samples. For CUT&RUN and Cut&Tag, these are the
  samples with the antibody of interest.
- ``control`` a list of control samples (or merged tech reps). For ATAC-seq,
  leave this empty or exclude entirely. For CUT&RUN and Cut&Tag, this can be
  excluded or IgG samples can be used.
- ``extra`` is a string that is passed verbatim to the peak-caller's
  command-line call. Use this to modify parameters for each peak-calling run.

.. note::

   The values for ``ip`` and ``control`` must match the sampletable's ``label``
   column, see :ref:`chipseq-sampletable` for details. That is, these are the
   names of the merged technical replicates.


Here is an example:

.. code-block:: yaml

    chipseq:
      peak_calling:
        - label: gaf-wingdisc-pooled
          algorithm: macs
          ip:
            - gaf-wingdisc-1
            - gaf-wingdisc-2
          control:
            - input-wingdisc-1
            - input-wingdisc-2
          extra: '--nomodel --extsize 147'

        - label: gaf-wingdisc-pooled-1
          algorithm: epic2
          ip:
            - gaf-wingdisc-1
          control:
            - input-wingdisc-1

        - label: gaf-wingdisc-pooled-no-control
          algorithm: epic2
          ip:
            - gaf-wingdisc-1
            - gaf-wingdisc-2
          control: []
          extra: ''
