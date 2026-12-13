.. _ref-postprocess-functions:

Post-processing functions
=========================

See :ref:`howto-postprocess-references` for when and why to use these.

To handle these situations, a reference file config can take an optional
``postprocess:`` key. This is a string containing a dotted name referring to
a Python function importable by :file:`lib.utils`. For
:file:`lib/postprocess/__init__.py` has many such functions, but you can write
your own.

A function used for post-processing must have the signature:

.. code-block:: python

    def name_of_function(tmpfiles, outfile, **kwargs):
        pass

It should expect ``tmpfiles`` to be a list of files that were just downloaded,
and ``outfile`` is the final gzipped file to create.

If the function does not need any kwargs, configure it like this:

.. code-block:: yaml

  genome:
    url: <URL>
    postprocess: "lib.postprocess.name_of_function"

If it needs kwargs, configure it like this:

.. code-block:: yaml

  genome:
    url: <URL>
    postprocess:
      function: "lib.postprocess.name_of_function"
      kwargs:
        kwarg1:
          - list
          - of
          - items
        verbose: true

Note these examples use the genome fasta, but the functionality works for
annotations as well.

If a post-processing function has a keyword argument with starts and ends with
a double underscore (``__``), the config system will assume this is a string
that should be interpreted as a dotted function name and the actual function
will be resolved and passed to the post-processing function.
