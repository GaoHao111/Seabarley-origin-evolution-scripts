#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Software: BEDTools, bedGraphToBigWig and deepTools v3.5.5.
# Run from 1.3 Genome structure and evolution/.
# Use the original processed BED files and chromosome sizes.
# This reproduces the original profiles, including --skipZeros.

# Calculate TE coverage, generate a matrix and plot the mean profile.
te_profile() (
    cd "$1"
    local te_bed="$2" prefix="$3" matrix="$4"
    local color="$5" ylabel="$6" title="$7"

    # Calculate coverage depth (overlapping TE intervals are not merged).
    bedtools genomecov -bga -i "$te_bed" -g chrom.sizes \
        | sort -k1,1 -k2,2n > "${prefix}_coverage.bedgraph"

    bedGraphToBigWig "${prefix}_coverage.bedgraph" chrom.sizes \
        "${prefix}_density.bw"

    # Scale gene bodies to 5 kb and include 5-kb flanking regions.
    computeMatrix scale-regions \
        -S "${prefix}_density.bw" \
        -R genes_body.bed \
        --regionBodyLength 5000 \
        --beforeRegionStartLength 5000 \
        --afterRegionStartLength 5000 \
        --binSize 50 \
        --skipZeros \
        --missingDataAsZero \
        --numberOfProcessors 8 \
        -o "$matrix" \
        --outFileSortedRegions genes_sorted.bed

    plotProfile \
        -m "$matrix" \
        -out "${prefix}_density_profile.pdf" \
        --plotHeight 10 \
        --plotWidth 15 \
        --colors "$color" \
        --yAxisLabel "$ylabel" \
        --perGroup \
        --startLabel TSS \
        --endLabel TES \
        --plotTitle "$title" \
        --legendLocation upper-right \
        --refPointLabel "Gene Body"
)

# 1. DNA transposon profiles for the three genomes.
te_profile TE_distribution/M2/DNA DNA_TEs_fixed.bed DNA_TE \
    DNA_TE_matrix_scale.gz '#4DBBD5' 'DNA TE Density' \
    'DNA Transposon Distribution around Genes'

te_profile TE_distribution/G2/DNA DNA_TEs_fixed.bed DNA_TE \
    DNA_TE_matrix_scale.gz '#4DBBD5' 'DNA TE Density' \
    'DNA Transposon Distribution around Genes'

te_profile TE_distribution/G4/DNA DNA_transposons_fixed.bed DNA_transposons \
    DNA_transposons_matrix_scale.gz '#4DBBD5' 'DNA Transposon Density' \
    'DNA Transposon Distribution around Genes'

# 2. LTR retrotransposon profiles for the three genomes.
te_profile TE_distribution/M2/LTR LTRs_fixed.bed LTR \
    matrix_scale.gz '#E64B35' 'LTR Density' \
    'LTR Retrotransposon Distribution around Genes'

te_profile TE_distribution/G2/LTR LTRs_fixed.bed LTR \
    matrix_scale.gz '#E64B35' 'LTR Density' \
    'LTR Retrotransposon Distribution around Genes'

te_profile TE_distribution/G4/LTR LTRs_sorted.bed LTR \
    matrix_scale.gz '#E64B35' 'LTR Density' \
    'LTR Retrotransposon Distribution around Genes'
