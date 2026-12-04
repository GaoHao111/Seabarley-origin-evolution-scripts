#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Input SNP dataset and population groups.
VCF="SNP.bg.gz"
POPS=(G4subA G4subB G2 M2subgr1 M2subgr2)

OUTDIR="LDdecay"
mkdir -p "$OUTDIR"

# 1. Calculate LD decay separately for each population.
# OutType 2 reports LD statistics for both r2 and D-prime.
for pop in "${POPS[@]}"; do
    PopLDdecay -InVCF "$VCF" \
        -SubPop "$OUTDIR/${pop}.list" \
        -OutType 2 \
        -OutStat "$OUTDIR/${pop}_LDdecay"
done

# 2. Generate the input list for multi-population plotting.
for pop in "${POPS[@]}"; do
    printf "%s\t%s\n" \
        "$OUTDIR/${pop}_LDdecay.stat.gz" "$pop"
done > "$OUTDIR/Pop.list"

# 3. Plot LD decay curves and retain the generated R script.
perl "$(command -v Plot_MultiPop.pl)" \
    -inList "$OUTDIR/Pop.list" \
    -output "$OUTDIR/93SeaBarleyLDdecayPopFig" \
    -keepR
