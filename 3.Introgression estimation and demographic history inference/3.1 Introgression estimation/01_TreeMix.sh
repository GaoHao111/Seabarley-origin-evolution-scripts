#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Input population allele-count file.
INPUT="treemix.frq.gz"

OUTDIR="TreemixResults_k500"
mkdir -p "$OUTDIR"

# Fit models with 0-3 migration edges and five
# bootstrap replicates per model, rooted with wild barley.

for m in {0..3}; do
    for i in {1..5}; do
        treemix -i "$INPUT" \
            -m "$m" \
            -root WildBarley \
            -k 500 \
            -se \
            -bootstrap \
            -global \
            -noss \
            -o "$OUTDIR/Out.Mig${m}.Rep${i}"
    done
done
