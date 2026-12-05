#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# CAFE v5.1.0. Use the original filtered family counts and dated tree.
# Tree branch lengths are in millions of years.
cd GeneFamily

# 1. Fit the final model with five gamma rate categories.
cafe5 -i gene_families_filter.txt -t modified_tree.txt -p -k 5 -o k5p

# 2. Retain significant gene families (default P-value cutoff: 0.05).
cd k5p
awk -F '\t' 'NR>1 && $3=="y" {print $1}' \
    Gamma_family_results.txt > p0.05.significant

# Match complete orthogroup IDs and retain the header.
awk -F '\t' '
    FILENAME==ARGV[1] {ids[$1]=1; next}
    FNR==1 || ($1 in ids)
' p0.05.significant Gamma_change.tab > Gamma_p0.05change.tab

# 3. Select families expanded in either of the original target branches.
# Columns 3 and 5 must match the target branches in the original result.
awk -F '\t' 'NR>1 && ($3>0 || $5>0) {print $1}' \
    Gamma_p0.05change.tab | sort -u > selected_OGs.txt
