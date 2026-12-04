#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Input SNP dataset and population assignments.
VCF="75SBand1WBQc.vcf.gz"
SETS="SETS.txt"

# 1. Calculate Patterson's D and f4-ratio statistics.
Dsuite Dtrios -o 57Samples "$VCF" "$SETS"

# 2. Generate heatmaps of D and f4-ratio statistics.
ruby plot_d.rb \
    57Samples_BBAA.txt plot_order.txt 0.7 \
    57Samples_BBAA_D.svg

ruby plot_f4ratio.rb \
    57Samples_BBAA.txt plot_order.txt 0.2 \
    57Samples_BBAA_f4ratio.svg

# 3. Calculate introgression statistics in sliding windows.
# Window size: 500 usable SNPs; step size: 100 SNPs.
Dsuite Dinvestigate -w 500,100 \
    "$VCF" "$SETS" test_trios.txt

# 4. Calculate tree-based D and f4-ratio statistics.
Dsuite Dtrios -o 57SamplesWithTree \
    -t SeabarleyTreefile.nwk \
    "$VCF" "$SETS"

# 5. Calculate f-branch statistics using the tree excluding G4.
Dsuite Fbranch \
    SeabarleyTreefile_TrimG4.nwk \
    57SamplesWithTree_tree.txt \
    > 57Samples_Fbranch.txt

# 6. Visualize f-branch statistics.
dtools.py 57Samples_Fbranch.txt \
    SeabarleyTreefile_TrimG4.nwk \
    --outgroup WildBarley \
    --use_distances \
    --dpi 1200 \
    --tree-label-size 30
