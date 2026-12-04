#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Input PLINK binary dataset.
BASE="93SeaBarley_MasterCore"

OUTDIR="ROH"
mkdir -p "$OUTDIR"

# Detect runs of homozygosity (ROHs) across all samples.
# Minimum ROH length: 500 kb; minimum SNP count: 50.
# Maximum inverse SNP density: 50 kb per SNP.
# Maximum inter-SNP gap: 1,000 kb.
# Each 50-SNP scanning window allows at most one
# heterozygous genotype and five missing genotypes.
# Minimum scanning-window hit rate: 0.05.

plink --bfile "$BASE" \
    --allow-extra-chr \
    --chr-set 7 \
    --homozyg \
    --homozyg-kb 500 \
    --homozyg-snp 50 \
    --homozyg-density 50 \
    --homozyg-gap 1000 \
    --homozyg-window-missing 5 \
    --homozyg-window-het 1 \
    --homozyg-window-snp 50 \
    --homozyg-window-threshold 0.05 \
    --out "$OUTDIR/93SeaBarley_ROH"
