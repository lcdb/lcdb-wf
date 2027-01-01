The workflow's normal memory settings are intended for real data. For this
example, copy the low-memory test runner and its helper from the *source*.
The runner adds the ``test.yaml`` reference config for you. Run it with
2 cores (``-j 2``):

.. code-block:: bash

    workflow=$(basename "$PWD")
    cp "../../../lcdb-wf/workflows/$workflow/run_test.sh" .
    mkdir -p ../../ci
    cp ../../../lcdb-wf/ci/preprocessor.py ../../ci/
    ./run_test.sh -j 2
