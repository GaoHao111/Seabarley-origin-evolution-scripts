#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# Run from 1.4 Nuclear phylogenomics and molecular evolution/.
# Use the original concatenated alignment and taxon-labelled gene trees.

# 1. Concatenation-based maximum-likelihood phylogeny.
cd PhylogeneticTree
modeltest-ng -i all11Genomes.fa -d aa -o all11GenomesBestModel -p 16

iqtree -s all11Genomes.fa -m JTT+I+G4+F \
    -bb 1000 -alrt 1000 -nt 16

# 2. Coalescent-based species tree inference (ASTRAL-IV v1.23.4.6).
cd ../ASTRAL
astral4 -t 16 -R -i all_genetrees_species_only.tre \
    -o species_tree.tre 2> aster.log
