#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Chromosome-specific MSMC2 input files.
shopt -s nullglob
INPUT=(generate_multihetsep/Seabarley_chr*.multihetsep.txt)

if (( ${#INPUT[@]} == 0 )); then
    echo "No multihetsep input files found." >&2
    exit 1
fi

OUTDIR="msmc2_results"
mkdir -p "$OUTDIR"

# 1. Estimate within-population coalescence rates.
# M2.1: haplotypes 0-1; M2.2: 2-5; G2: 6-9.

msmc2 -o "$OUTDIR/within_pop1_M2subgr1" \
    -I 0,1 \
    -t 32 --skipAmbiguous "${INPUT[@]}"

msmc2 -o "$OUTDIR/within_pop2_M2subgr2" \
    -I 2,3,4,5 \
    -t 32 --skipAmbiguous "${INPUT[@]}"

msmc2 -o "$OUTDIR/within_pop3_G2" \
    -I 6,7,8,9 \
    -t 32 --skipAmbiguous "${INPUT[@]}"


# 2. Estimate cross-population coalescence rates.

# M2.1 vs M2.2
msmc2 -o "$OUTDIR/across_pop1_pop2" \
    -I 0-2,0-3,0-4,0-5,1-2,1-3,1-4,1-5 \
    -t 32 --skipAmbiguous "${INPUT[@]}"

# M2.1 vs G2
msmc2 -o "$OUTDIR/across_pop1_pop3" \
    -I 0-6,0-7,0-8,0-9,1-6,1-7,1-8,1-9 \
    -t 32 --skipAmbiguous "${INPUT[@]}"

# M2.2 vs G2
msmc2 -o "$OUTDIR/across_pop2_pop3" \
    -I 2-6,2-7,2-8,2-9,3-6,3-7,3-8,3-9,4-6,4-7,4-8,4-9,5-6,5-7,5-8,5-9 \
    -t 32 --skipAmbiguous "${INPUT[@]}"


# 3. Combine cross- and within-population coalescence rates.
# Argument order: across, within population 1, within population 2.

python3 combineCrossCoal.py \
    "$OUTDIR/across_pop1_pop2.final.txt" \
    "$OUTDIR/within_pop1_M2subgr1.final.txt" \
    "$OUTDIR/within_pop2_M2subgr2.final.txt" \
    > "$OUTDIR/combined_pop1_pop2.final.txt"

python3 combineCrossCoal.py \
    "$OUTDIR/across_pop1_pop3.final.txt" \
    "$OUTDIR/within_pop1_M2subgr1.final.txt" \
    "$OUTDIR/within_pop3_G2.final.txt" \
    > "$OUTDIR/combined_pop1_pop3.final.txt"

python3 combineCrossCoal.py \
    "$OUTDIR/across_pop2_pop3.final.txt" \
    "$OUTDIR/within_pop2_M2subgr2.final.txt" \
    "$OUTDIR/within_pop3_G2.final.txt" \
    > "$OUTDIR/combined_pop2_pop3.final.txt"
