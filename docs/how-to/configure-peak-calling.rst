.. _howto-configure-peak-calling:

Configure peak-calling runs
===========================

**Use** ``merged_label`` **values when configuring peak-calling.** See
:ref:`chipseq-config` for more on the peak-calling section.

With the sampletable in :ref:`chipseq-sampletable`, a peak-calling config section might then look like this:

.. code-block:: yaml

  chipseq:
    peak_calling:
      - label: ip1-macs
        algorithm: macs
        ip:
          - ip1  # Note the use of merged_label here
        control:
          - input1
      - label: ip2-macs
        algorithm: macs
        ip:
          - ip2
        control:
          - input1
