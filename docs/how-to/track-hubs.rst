.. _howto-track-hubs:

Make a UCSC track hub
=====================

Each workflow has a script that builds a `UCSC track hub
<https://genome.ucsc.edu/goldenPath/help/hgTrackHubHelp.html>`_ from the
workflow's bigWigs (and, for ChIP-seq, peak calls):
:file:`workflows/rnaseq/rnaseq_trackhub.py` and
:file:`workflows/chipseq/chipseq_trackhub.py`. They are configured by
:file:`config/hub_config.yaml` in the same workflow directory.

Prerequisites
-------------

- The workflow has finished, so the bigWigs (and ChIP-seq bigBeds) exist.
- A web server that UCSC can reach over HTTP(S), and SSH/rsync access to it
  if you want the script to upload the hub. UCSC can't read files on your
  local disk.
- The main environment is active (``conda activate ../../env``); it includes
  the ``trackhub`` package.

Steps
-----

1. Edit :file:`config/hub_config.yaml`:

   - ``hub``: ``name`` (no spaces), ``short_label``, ``long_label``,
     ``email`` and the UCSC assembly name as ``genome`` (e.g. ``hg38``,
     ``mm39``, ``dm6``). The assembly must match the reference the reads
     were aligned to.
   - ``subgroups: columns``: sample table columns to use as composite track
     dimensions (e.g. ``group`` for RNA-seq, ``antibody`` for ChIP-seq).
     ``sort_order`` gives the default sort.
   - ``colors``: a list of ``"#hexcolor": [regex, ...]`` entries; the first
     regex that matches a sample name decides its color.
   - ``supplemental``: optional extra tracks from elsewhere, each passed to
     ``trackhub.Track()``. Delete the example entry if you don't need it.
   - ``upload``: where to put the hub; see the next step.

2. Choose whether to upload:

   - To **stage only**, leave ``upload: remote_dir:`` empty. The script
     writes the hub files and symlinks to the data into :file:`staging/` in
     the workflow directory; copy that directory to your web server yourself
     (follow the symlinks, e.g. ``rsync -L``).
   - To **upload**, set ``upload: host`` (and ``user`` if it's not your
     username) and ``remote_dir`` to the full path on the server. The script
     stages, then rsyncs with ``rsync_options``.

   .. code-block:: yaml

       upload:
         host: myserver.example.org
         user:
         rsync_options: '-vprLt --progress'
         staging: staging
         remote_dir: /var/www/html/hubs/my-rnaseq

3. From the workflow directory, run the script with the main config and the
   hub config:

   .. code-block:: bash

       cd workflows/rnaseq
       python rnaseq_trackhub.py config/config.yaml config/hub_config.yaml

   If you ran the workflow with extra ``--configfile`` files (for example
   a reference template), give them here too so the script sees the same
   sample table and settings:

   .. code-block:: bash

       python rnaseq_trackhub.py config/config.yaml config/hub_config.yaml \
           --additional-configs ../../include/reference_config_templates/Homo_sapiens/GENCODE.yaml

   For ChIP-seq, use :file:`chipseq_trackhub.py` from
   :file:`workflows/chipseq` in the same way.

4. In the UCSC Genome Browser, go to *My Data → Track Hubs → My Hubs* and
   paste the URL of :file:`{name}.hub.txt` on your server.

What goes in the hub
--------------------

RNA-seq
    One composite track with the positive- and negative-strand bigWig for
    each sample (:file:`data/rnaseq_samples/{sample}/{sample}.cutadapt.bam.{pos,neg}.bigwig`).
    The negative strand is drawn below zero.

ChIP-seq
    One composite track with a bigWig for each merged label
    (:file:`data/chipseq_merged/...bigwig`) and a bigBed for each
    peak-calling run (:file:`data/chipseq_peaks/{algorithm}/{label}/peaks.bigbed`).
    Runs with no peaks are skipped.

.. seealso::

  - :doc:`/how-to/configure-peak-calling`
  - :doc:`/reference/outputs/chipseq`
  - :doc:`/explanation/chipseq-workflow`
