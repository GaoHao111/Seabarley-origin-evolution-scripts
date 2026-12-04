#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Input PLINK binary dataset.
BASE="93SeaBarley_MasterCore"

OUTDIR="Het"
mkdir -p "$OUTDIR"

# Calculate individual-level heterozygosity statistics
# using the core SNP dataset without LD pruning.

plink --bfile "$BASE" \
    --het \
    --allow-extra-chr \
    --threads 4 \
    --out "$OUTDIR/93SeaBarley_HeterozygosityResults_NoLD"
