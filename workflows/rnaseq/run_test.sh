set -e
python -m doctest ../../ci/preprocessor.py
python ../../ci/preprocessor.py Snakefile > Snakefile.test && snakemake -s Snakefile.test --show-failed-logs --configfile ../../include/reference_config_templates/test.yaml "$@" 
