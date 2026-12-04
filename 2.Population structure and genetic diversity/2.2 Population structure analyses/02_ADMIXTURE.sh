#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

BASE="93SeaBarley_ForPopStruct"
INPUT="${BASE}_int"
THREADS=40

# 1. Recode chromosome names to integers for ADMIXTURE.
# chr1H-chr7H: 1-7; Contig*: 8; other names: 99.

awk 'BEGIN {OFS="\t"}
{
    if ($1 ~ /^chr[1-7]H$/) $1 = substr($1, 4, 1)
    else if ($1 ~ /^Contig/) $1 = 8
    else $1 = 99
    print $1, $2, $3, $4, $5, $6
}' "${BASE}.bim" > "${BASE}_recoded.bim"

# Rebuild the PLINK dataset using the recoded BIM file.
plink --bed "${BASE}.bed" \
    --bim "${BASE}_recoded.bim" \
    --fam "${BASE}.fam" \
    --allow-extra-chr \
    --make-bed \
    --out "$INPUT" \
    --threads "$THREADS"

# 2. Reuse recorded seeds, or generate and save seeds for new runs.
# Seed file columns: K, replicate, seed (no header).

SEED_FILE="admixture_seeds.tsv"

if [[ ! -e "$SEED_FILE" ]]; then
    for K in {2..8}; do
        for REP in {1..3}; do
            printf '%s\t%s\t%s\n' "$K" "$REP" "$RANDOM"
        done
    done > "$SEED_FILE"
fi

# Run ADMIXTURE for K = 2-8, with three replicates per K.
for K in {2..8}; do
    for REP in {1..3}; do
        SEED=$(awk -v k="$K" -v r="$REP" \
            '$1 == k && $2 == r {print $3}' "$SEED_FILE")

        if [[ ! "$SEED" =~ ^[0-9]+$ ]]; then
            echo "Missing, invalid or duplicate seed for K=$K, replicate=$REP" >&2
            exit 1
        fi

        admixture -s "$SEED" --cv "${INPUT}.bed" "$K" \
            -j"$THREADS" > "log_K${K}_rep${REP}.out" 2>&1

        mv "${INPUT}.${K}.P" "${INPUT}_K${K}_rep${REP}.P"
        mv "${INPUT}.${K}.Q" "${INPUT}_K${K}_rep${REP}.Q"
    done
done

# 3. Collect and sort cross-validation errors.
grep -h 'CV error' log_K{2..8}_rep{1..3}.out \
    | sort -nk4 -t ' ' > optimized_CV_errors.txt
