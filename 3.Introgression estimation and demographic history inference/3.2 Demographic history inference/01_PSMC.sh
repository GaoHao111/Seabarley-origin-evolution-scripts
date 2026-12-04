#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Input PSMCFA sequences and population assignments.
POP_FILE="sample_groups.txt"
POPS=(M2.1 M2.2 G2)

mkdir -p PSMC_results splitpsmc combine PSMC_plots

# 1. Infer demographic history for each diploid accession.
while read -r SAMPLE GROUP; do

    psmc -p "4+25*2+4+6" -t25 -N30 -r5 \
        -o "PSMC_results/${SAMPLE}.psmc" \
        "psmcfa/${SAMPLE}.psmcfa"

    # Split sequences for bootstrap resampling.
    splitfa "psmcfa/${SAMPLE}.psmcfa" \
        > "PSMC_results/${SAMPLE}.split.psmcfa"

    # 2. Perform five bootstrap replicates per accession.
    for i in {1..5}; do
        psmc -b -p "4+25*2+4+6" -t25 -N30 -r5 \
            -o "splitpsmc/${SAMPLE}_round${i}.psmc" \
            "PSMC_results/${SAMPLE}.split.psmcfa"
    done

    # 3. Combine the five bootstrap replicates.
    cat "splitpsmc/${SAMPLE}"_round{1..5}.psmc \
        > "combine/${SAMPLE}combined.psmc"

    # Plot individual demographic trajectories.
    psmc_plot.pl -u 6.5e-09 -g 0.5 \
        -p -T "SeaBarley PSMC" \
        "PSMC_plots/${SAMPLE}" \
        "combine/${SAMPLE}combined.psmc"

done < "$POP_FILE"

# 4. Combine and plot results for each population.
for GROUP in "${POPS[@]}"; do

    COMBINED="combine/${GROUP}combine.psmc"
    : > "$COMBINED"

    while read -r SAMPLE; do
        cat "combine/${SAMPLE}combined.psmc" >> "$COMBINED"
    done < <(awk -v g="$GROUP" '$2 == g {print $1}' "$POP_FILE")

    psmc_plot.pl -u 6.5e-09 -g 0.5 \
        -p -T "SeaBarley PSMC" \
        "PSMC_plots/SeaBarley_${GROUP}Plot" \
        "$COMBINED"

done

# 5. Combine results from the three diploid populations.
cat combine/M2.1combine.psmc \
    combine/M2.2combine.psmc \
    combine/G2combine.psmc \
    > combine/combineExceptG4.psmc

psmc_plot.pl -u 6.5e-09 -g 0.5 \
    -p -T "SeaBarley PSMC" \
    PSMC_plots/SeaBarley_FinalPlot6.5mu0.5g \
    combine/combineExceptG4.psmc
