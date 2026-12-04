#!/usr/bin/env bash

set -e
export LC_ALL=C

# Input PLINK binary dataset.
BASE="93SeaBarley_MasterCore"

OUTDIR="Fst"
mkdir -p "$OUTDIR"

# Convert PLINK binary files to a compressed VCF,
# retaining individual IDs as VCF sample names.
plink --bfile "$BASE" \
    --recode vcf-iid bgz \
    --allow-extra-chr \
    --threads 4 \
    --out "$OUTDIR/$BASE"

# Index the converted VCF.
VCF="$OUTDIR/${BASE}.vcf.gz"
bcftools index --threads 4 -c "$VCF"

# Calculate pairwise Weir and Cockerham's FST in
# 100-kb sliding windows with a 20-kb step size.
# All ten population pairs are listed below.
while read -r pop1 pop2; do
    vcftools --gzvcf "$VCF" \
        --weir-fst-pop "${pop1}.txt" \
        --weir-fst-pop "${pop2}.txt" \
        --fst-window-size 100000 \
        --fst-window-step 20000 \
        --out "$OUTDIR/Fst_${pop1}_vs_${pop2}"
done << EOF
M2subgr1 M2subgr2
M2subgr1 G2
M2subgr1 G4subA
M2subgr1 G4subB
M2subgr2 G2
M2subgr2 G4subA
M2subgr2 G4subB
G2 G4subA
G2 G4subB
G4subA G4subB
EOF
