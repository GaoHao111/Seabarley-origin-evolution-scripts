#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Gotree v0.5.1 and PhyParts v0.0.1.
# Run from 1.4 Nuclear phylogenomics and molecular evolution/.
# Set these variables to the installed third-party tools before running.
: "${PHYPARTS_JAR:?Set PHYPARTS_JAR to the PhyParts JAR path}"
: "${PHYPARTS_PIECHARTS:?Set PHYPARTS_PIECHARTS to the phypartspiecharts.py path}"
PHYPARTS_JAR=$(realpath "$PHYPARTS_JAR")
PHYPARTS_PIECHARTS=$(realpath "$PHYPARTS_PIECHARTS")

# The default reproduces the recorded analysis. Use --root-gene-trees
# to explicitly root gene trees and save the verification run separately.
OUT=TopologicalStructure
case "${1:-}" in
    '') ;;
    --root-gene-trees) OUT=TopologicalStructure_rooted ;;
    *) echo 'Usage: bash 03_Phylogenetic_discordance.sh [--root-gene-trees]' >&2; exit 1 ;;
esac
mkdir -p "$OUT"
cd "$OUT"

# 1. Root the ASTRAL species tree with Acomosus.
printf 'Acomosus\n' > outgroup.txt
gotree reroot outgroup -i ../ASTRAL/species_tree.tre \
    -o Astralspecies_Rooted.tre --tip-file outgroup.txt
gotree stats -i Astralspecies_Rooted.tre

# 2. Retain UFBoot values from IQ-TREE SH-aLRT/UFBoot node labels.
# Preserve the original one-tree-per-line format.
sed -E 's/\)([0-9.]+)\/([0-9.]+):/)\2:/g' \
    ../ASTRAL/all_genetrees_species_only.tre > all_trees_ufboot.tre

N=$(awk 'NF {n++} END {print n+0}' all_trees_ufboot.tre)
if [[ "$N" != 491 ]]; then
    echo "Expected 491 gene trees; found $N." >&2
    exit 1
fi

# 3. Collapse branches with UFBoot support below 50 (0-100 scale).
# The recorded analysis did not explicitly reroot the gene trees here.
GENETREES=all_trees_ufboot.tre
if [[ "${1:-}" == --root-gene-trees ]]; then
    gotree reroot outgroup -i "$GENETREES" \
        -o all_trees_rooted.tre --tip-file outgroup.txt
    GENETREES=all_trees_rooted.tre
fi
mkdir -p phyparts_input

gotree collapse support -i "$GENETREES" -s 50 \
    -o phyparts_input/filtered_trees.tre

# 4. Split gene trees into individual files for PhyParts.
mkdir -p gene_trees_split
# Remove only previously generated tree files to avoid stale input.
rm -f gene_trees_split/tree_*.tre
split -l 1 --numeric-suffixes=1 --suffix-length=4 --additional-suffix=.tre \
    phyparts_input/filtered_trees.tre gene_trees_split/tree_

N_SPLIT=$(find gene_trees_split -maxdepth 1 -type f -name 'tree_*.tre' | wc -l)
if [[ "$N_SPLIT" -ne "$N" ]]; then
    echo "Gene tree count changed: $N to $N_SPLIT." >&2
    exit 1
fi

# 5. Quantify concordance and conflict among gene trees.
java -jar "$PHYPARTS_JAR" -a 1 -v \
    -d gene_trees_split/ -m Astralspecies_Rooted.tre -o phyparts_out

# 6. Plot node-level concordance and conflict proportions.
QT_QPA_PLATFORM=offscreen python "$PHYPARTS_PIECHARTS" \
    Astralspecies_Rooted.tre phyparts_out "$N" \
    --to_csv --no_ladderize --svg_name pies.svg
