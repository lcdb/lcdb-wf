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

- The workflow has produced the :ref:`RNA-seq tracks <ref-outputs-rnaseq-samples>`
  or the :ref:`ChIP-seq bigWigs <ref-outputs-chipseq-merged>` and
  :ref:`peak calls <ref-outputs-chipseq-peaks>` you want to display.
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
     were aligned to. For a reference that isn't a standard UCSC assembly, see
     :ref:`howto-assembly-hubs`.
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

.. _howto-assembly-hubs:

Custom references
-----------------

If your reference isn't one of the assemblies in the UCSC Genome Browser, use
the first of these that fits:

1. **A UCSC assembly plus a few extra sequences** (such as spike-ins or
   a transgene). Use the UCSC assembly name as ``genome``. The extra sequences
   can't be displayed, but the rest of the genome can. If you need to see them,
   make an assembly hub.

2. **An assembly with an NCBI accession.** Look for it in `GenArk
   <https://hgdownload.soe.ucsc.edu/hubs/>`_, UCSC's collection of ready-made
   assembly hubs. If it's there, use the full accession as ``genome``, e.g.
   ``genome: GCF_001984765.1``. If it isn't, you can `ask UCSC to add it
   <https://genome.ucsc.edu/assemblySearch.html>`_. Check that the chromosome
   names in your FASTA are ones that the GenArk assembly recognizes.

3. **Anything else.** Make an `assembly hub
   <https://genome.ucsc.edu/goldenPath/help/assemblyHubHelp.html>`_, which is
   a track hub that also supplies the genome sequence.

Make an assembly hub
~~~~~~~~~~~~~~~~~~~~

The track hub scripts make an assembly hub if you give them the genome sequence
as a 2bit file. Run these steps from the workflow directory.

1. Convert the genome to 2bit format. ``faToTwoBit`` isn't in the main
   environment, so install it separately:

   .. code-block:: bash

       conda create -n fatotwobit -c conda-forge -c bioconda ucsc-fatotwobit
       conda activate fatotwobit
       gunzip -c references/genome.fa.gz > genome.tmp.fa
       faToTwoBit genome.tmp.fa references/genome.2bit
       rm genome.tmp.fa

   Use the workflow's own :file:`references/genome.fa.gz` so that the chromosome
   names match the bigWigs.

2. In :file:`config/hub_config.yaml`, set ``genome`` to a name of your choice
   that isn't a UCSC assembly name, and add an ``assembly`` block under ``hub``:

   .. code-block:: yaml

       hub:
         # name, labels and email as usual
         genome: myGenome1
         assembly:
           twobit_file: references/genome.2bit
           organism: My organism
           scientificName: Genus species
           description: My custom assembly
           defaultPos: chr1:1-100000

   ``defaultPos`` is the region shown when the hub is opened. It must use
   a chromosome name from your FASTA. Everything except ``twobit_file`` is
   written to :file:`{name}.genomes.txt` by ``trackhub.Assembly()``.

3. Reactivate the main environment, then run the script and load the hub as
   described above. The 2bit file is staged and uploaded with the tracks, and the
   new assembly is available in the browser along with them.

An assembly hub has no gene annotations unless you add them. For RNA-seq, you
can make a bigBed from the workflow's BED12 file (with the main environment
active):

.. code-block:: bash

    cut -f1,2 references/genome.fa.fai > genome.chromsizes
    LC_ALL=C sort -k1,1 -k2,2n references/annotation.bed12 > genes.bed
    bedToBigBed -type=bed12 genes.bed genome.chromsizes genes.bigbed

and add it to ``supplemental`` in :file:`config/hub_config.yaml` before running
the track hub script:

.. code-block:: yaml

    supplemental:
      - name: "genes"
        short_label: "Genes"
        long_label: "Gene annotations"
        tracktype: "bigBed 12"
        source: "genes.bigbed"
        visibility: "pack"

.. seealso::

  - :ref:`howto-configure-peak-calling`
  - :ref:`exp-chipseq-workflow`
