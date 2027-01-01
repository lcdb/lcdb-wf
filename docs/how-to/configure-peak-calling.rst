.. _howto-configure-peak-calling:

Configure peak-calling runs
===========================

Add runs to ``peak_calling`` in :file:`config/config.yaml`. These examples
use two IP libraries (``ip1`` and ``ip2``) and their matched controls
(``input1`` and ``input2``).

Call peaks on one sample
------------------------

Pair ``ip1`` with its control, ``input1``. If the library was sequenced
more than once, use its :ref:`merged label <howto-techreps-chipseq>`
rather than listing the individual runs:

.. code-block:: yaml

    peak_calling:
      - label: ip1
        algorithm: macs
        ip: [ip1]
        control: [input1]
        extra: '--nomodel --extsize 147 -g dm'

This example uses the *Drosophila* genome size (``-g dm``) and a fixed fragment
length, useful when there are too few reads to build a model. Adjust ``-g`` for your
organism. For paired-end data, use ``-f BAMPE`` instead of
``--nomodel --extsize 147`` to use the observed fragment sizes.

Pool biological replicates
--------------------------

To call peaks jointly on ``ip1`` and ``ip2``, list both libraries and their
matched controls:

.. code-block:: yaml

      - label: ip-pooled
        algorithm: macs
        ip: [ip1, ip2]
        control: [input1, input2]
        extra: '--nomodel --extsize 147 -g dm'

Compare callers or settings
---------------------------

For broad domains, try epic2 on the same sample. Keep the label so you can
compare the two runs in a :ref:`track hub <howto-track-hubs>`:

.. code-block:: yaml

      - label: ip1
        algorithm: epic2
        ip: [ip1]
        control: [input1]
        extra: ''

If you add epic2 options, **end the string with a space** so the next
argument stays separate. To try another MACS setting instead, copy the MACS
entry, change the label to ``ip1-broad`` and append ``--broad`` to ``extra``.

Run SEACR without a control
---------------------------

For a CUT&RUN or CUT&Tag sample without a control, use a numeric threshold
to select the top 1% of signal blocks:

.. code-block:: yaml

      - label: ip1
        algorithm: seacr
        ip: [ip1]
        control: []
        threshold: 0.01

Don't pool samples by listing multiple labels for SEACR: it uses only the
first IP and first control. See the :ref:`peak-calling settings
<ref-config-peak-calling>` and :ref:`output files for each run
<ref-outputs-chipseq-peaks>`.
