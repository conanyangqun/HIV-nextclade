#!/bin/bash

snakemake --cores 3 \
    -p \
    --configfile "workflow.config.yaml"
