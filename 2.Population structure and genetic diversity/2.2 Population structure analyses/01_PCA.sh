#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Input PLINK dataset for population structure analysis.
BASE="93SeaBarley_ForPopStruct"

# Calculate the first 20 principal components (PLINK default).
plink --bfile "$BASE" \
    --allow-extra-chr \
    --pca \
    --threads 16 \
    --out 93SeaBarley_PCA_Final
