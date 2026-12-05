#!/usr/bin/env bash
set -euo pipefail

# Spatial genetic structure analysis using EEMS.
# Install bed2diffs_v1 and runeems_snps and add them to PATH.
# EEMS: https://github.com/dipetkov/eems
# Build dependencies: Eigen v3.4.0, Boost v1.57.0, libplinkio v0.9.8.
cd EEMS

PREFIX=75SeaBarley_Geno0.05QualityControl_ChrRenamed

# 1. Generate pairwise genetic dissimilarities if not already provided.
# The original PLINK .bed, .bim and .fam files are required for this step.
if [[ ! -s "${PREFIX}.diffs" ]]; then
    bed2diffs_v1 --bfile "$PREFIX" --nthreads 8
fi

# 2. Use the original coordinates and habitat boundary.
# Coordinate rows must follow the sample order in the dissimilarity matrix.
for ext in diffs coord outer; do
    test -s "${PREFIX}.${ext}"
done

# 3. Estimate effective migration and diversity surfaces.
mkdir -p Results
runeems_snps --params SeabarleyRun.ini
