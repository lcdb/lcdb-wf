.. _ref-postprocess-functions:

Post-processing functions
=========================

The ``postprocess`` key of ``genome`` or ``annotation``
(:ref:`ref-config-references`) names one or more Python functions that turn
the downloaded file(s) into the final gzipped reference file. The code is
``download_and_postprocess()`` in :file:`lib/utils.py`.

See :ref:`howto-postprocess-references` for a worked example.

Config syntax
-------------

``postprocess`` can be any of these:

.. list-table::
   :header-rows: 1
   :widths: 22 78

   * - Form
     - Meaning
   * - ``null`` or missing
     - No function. The single downloaded file is renamed to the output
       file, so it must already be gzipped.
   * - string
     - Dotted name of a function, e.g. ``"lib.utils.gzipped"``. Called as
       ``func(infiles, outfile)``.
   * - mapping
     - ``function`` (required): dotted name. ``args`` (optional): a string or
       list of extra positional arguments. ``kwargs`` (optional): a mapping
       of keyword arguments. Called as ``func(infiles, outfile, *args,
       **kwargs)``.
   * - list
     - A list of strings and/or mappings, run in order. The first function
       gets all downloaded files; each later function gets a one-item list
       with the previous function's output. The last one writes the final
       file.

.. code-block:: yaml

    genome:
      url: <URL>
      postprocess: "lib.postprocess.name_of_function"

.. code-block:: yaml

    genome:
      url: <URL>
      postprocess:
        function: "lib.postprocess.name_of_function"
        args: "positional-arg"
        kwargs:
          include_patterns:
            - "chr.*"

.. code-block:: yaml

    annotation:
      url: <URL>
      postprocess:
        - "lib.utils.gff2gtf"
        - function: "lib.postprocess.filter_gtf_chroms"
          kwargs:
            exclude_patterns: ["MT"]

Function names
    Resolved with ``__import__``. The repository root is on ``sys.path``, so
    anything under :file:`lib/` can be named (``lib.utils.X``,
    ``lib.postprocess.X``, ``lib.postprocess.module.X``). Your own module
    can go in :file:`lib/postprocess/`.

Function-valued keyword arguments
    A keyword argument whose name starts and ends with ``__`` (e.g.
    ``__preprocess__``) is a dotted function name. It is resolved, and the
    function object is passed in.

Function contract
-----------------

.. code-block:: python

    def func(infiles, outfile, *args, **kwargs):
        ...

``infiles``
    List of input file paths: the downloaded temporary files, in the same
    order as ``url``, or the previous function's output when chained. The
    files may or may not be compressed, depending on the source.

``outfile``
    Path to write. It must be gzipped (checked by magic number after the
    last function); otherwise the rule fails with ``... does not appear to be
    gzipped``.

Return value
    Ignored.

Cleanup
    Downloaded temporary files and intermediate outputs of chained functions
    are deleted afterwards, even if a function fails.

Logs
    The download step logs to :file:`{references}/logs/genome.fa.gz.log` or
    :file:`annotation.gtf.gz.log`. Output printed by the function goes to
    Snakemake's output, not to the log.

Available functions
-------------------

General purpose
~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Function
     - Description
   * - ``lib.utils.gzipped``
     - Concatenate uncompressed inputs and gzip them. Use for an uncompressed
       FASTA or GTF.
   * - ``lib.utils.gff2gtf``
     - Convert GFF3 to GTF with ``gffread -T``. Handles gzipped or
       uncompressed input. When the input is gzipped, it must be the
       first function in the chain, or the ``__preprocess__`` of an ERCC
       function, because the decompression step expects the downloaded
       file's name.
   * - ``lib.utils.twobit_to_fasta``
     - Convert ``.2bit`` files to gzipped FASTA with ``twoBitToFa``,
       concatenated in ``url`` order.
   * - ``lib.postprocess.filter_fasta_chroms``
     - Keyword arguments ``include_patterns`` or ``exclude_patterns``
       (exactly one; list of regular expressions). Keep or drop FASTA
       records whose name (text up to the first space) matches any pattern
       (``re.search``, so unanchored). Output is bgzipped.
   * - ``lib.postprocess.filter_gtf_chroms``
     - Same keyword arguments; filters GTF lines on the chromosome (column
       1).
   * - ``lib.postprocess.extract_from_zip``
     - Argument ``path_in_zip``: the path of one file in the single
       downloaded zip, which is extracted and gzipped. Use ``unzip -l`` to
       find the path.
   * - ``lib.postprocess.match_gtf_9th``
     - Arguments ``strmatch`` (list of strings) and ``optstrand`` (default
       ``"None"``). Drop GTF lines whose attributes (column 9) match any
       string *and* whose strand is ``optstrand``. **Currently broken**
       (``NameError: openfile``).
   * - ``lib.postprocess.convert_fasta_chroms``
     - Argument ``conv_table``: a two-column TSV (old name, new name; a path
       or URL). Rename FASTA records; an unlisted name is an error.
       **Currently broken** (``NameError: openfile``).
   * - ``lib.postprocess.convert_gtf_chroms``
     - Same, for GTF column 1. **Currently broken** (``NameError:
       openfile``).

ERCC spike-ins (``lib/postprocess/ercc.py``)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Function
     - Description
   * - ``lib.postprocess.ercc.add_fasta_to_genome``
     - The **last** URL must be the uncompressed ERCC FASTA; the others are
       gzipped genome FASTAs. Concatenates them, gzipping the ERCC part.
       With ``reference_gzipped: false``, all inputs are uncompressed and
       gzipped together. Also accepts ``__preprocess__``, which is ignored.
   * - ``lib.postprocess.ercc.add_gtf_to_genome``
     - The **last** URL must be the ERCC FASTA, from which a GTF is made
       (one ``exon`` per sequence, with ``gene_id`` and ``transcript_id`` set
       to the sequence name). The other inputs must be gzipped GTFs, or are
       first converted with the ``__preprocess__`` function (e.g.
       ``lib.utils.gff2gtf``).
   * - ``lib.postprocess.ercc.fasta_postprocess``
     - Gzip an uncompressed ERCC FASTA.
   * - ``lib.postprocess.ercc.gtf_postprocess``
     - Make a gzipped GTF from an ERCC FASTA (as above).
   * - ``lib.postprocess.erccFisher.fasta_postprocess``
     - Extract the FASTA from the Thermo Fisher ``ERCC92.zip``.
   * - ``lib.postprocess.erccFisher.gtf_postprocess``
     - Extract the GTF from ``ERCC92.zip``.

Organism-specific
~~~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Function
     - Description
   * - ``lib.postprocess.dm6.fasta_postprocess``
     - FlyBase FASTA: convert chromosome names to UCSC. Needs
       ``chrom_convert``, which isn't in :file:`env.yml`.
   * - ``lib.postprocess.dm6.gtf_postprocess``
     - FlyBase GTF: fill empty frame fields with ``.``, drop the
       trans-spliced *mod(mdg4)* (``FBgn0002781``) features that are not on
       the minus strand, convert chromosome names to UCSC. Needs
       ``chrom_convert``.
   * - ``lib.postprocess.dm6.fb_annotation_postprocess``
     - Clean up a FlyBase annotation-ID table (remove comment lines).
   * - ``lib.postprocess.dm6.fb_synonym_postprocess``
     - Keep only ``FBgn`` rows of a FlyBase synonym table.
   * - ``lib.postprocess.phix.fasta_postprocess``
     - Extract the PhiX genome FASTA from an Illumina iGenomes tarball.
   * - ``lib.postprocess.sacCer3.fasta_postprocess``
     - Concatenate the per-chromosome FASTAs from the UCSC sacCer3 tarball.

Internal
~~~~~~~~

These are used by the workflows or by other functions and are not meant for
``postprocess``:

- ``lib.utils.filter_rrna_fastas``: used by the RNA-seq ``rrna_fasta`` rule
  with ``organism`` as the pattern (:ref:`ref-config-organism`).
- ``lib.postprocess.ensure_single_unzipped``: writes an *uncompressed* file.
- ``lib.postprocess.default``: a plain rename.
- ``lib.postprocess.test.test_postprocess``: test helper. Currently broken
  (imports the removed ``lib.common``).

.. seealso::

  - :doc:`/how-to/postprocess-references`
  - :doc:`/reference/config/references`
