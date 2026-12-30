#!/bin/bash
snakemake \
    --configfile \
      ../../include/reference_config_templates/Homo_sapiens/GENCODE.yaml \
      ../../test/test_configs/complex-dataset-rnaseq-config.yaml \
    --config sampletable=../../test/test_configs/complex-dataset-rnaseq-sampletable.tsv \
    "$@"
