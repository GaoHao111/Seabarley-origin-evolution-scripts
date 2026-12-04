#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Input SMC++ files for the three diploid lineages.
POPS=(M2.1 M2.2 G2)
DIR="smc++"

# 1. Infer historical effective population sizes.
# Five accessions per lineage; mutation rate: 6.5e-9.

for pop in "${POPS[@]}"; do
    smc++ estimate \
        --spline cubic \
        --knots 15 \
        --timepoints 1000 1000000 \
        --cores 20 \
        --regularization-penalty 10 \
        --polarization-error 0.7 \
        --ftol 1e-5 \
        --em-iterations 30 \
        -o "$DIR/${pop}Final6.5mu0.5g" \
        6.5e-09 \
        "$DIR/${pop}Final/"*.smc.gz
done

# 2. Plot demographic trajectories of the three diploid lineages.
# Generation time: 0.5 years.

OUTDIR="PlotAll6.5mu0.5g"
mkdir -p "$OUTDIR"

smc++ plot \
    "$OUTDIR/SeaBarley.EffPopSizeExceptG4.pdf" \
    "$DIR/M2.1Final6.5mu0.5g/model.final.json" \
    "$DIR/M2.2Final6.5mu0.5g/model.final.json" \
    "$DIR/G2Final6.5mu0.5g/model.final.json" \
    -g 0.5 \
    --ylim 0 100000000 \
    -c
