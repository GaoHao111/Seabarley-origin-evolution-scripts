#!/usr/bin/env bash
set -euo pipefail

# Software: CPStools v3.0, MAFFT v7.525, trimAl v1.5.1, IQ-TREE v3.1.2.
# Use the complete original set of annotated GenBank files.
cd ChloroplastGenome

# 1. Extract and merge shared protein-coding DNA sequences.
cpstools phy -d 03_annotated_gb -m cds
cd 03_annotated_gb/cds

# 2. Align and trim the concatenated CDS sequences.
mafft --auto merge_cds.fasta > aligned_cds.fasta
trimal -in aligned_cds.fasta -out trimmed_cds.fasta -automated1

# 3. Infer the maximum-likelihood plastome phylogeny.
# Use the IQ-TREE v3.1.2 executable (iqtree in the original environment).
iqtree -s trimmed_cds.fasta -m MFP -bb 1000 -alrt 1000 -nt 20

# Visualize the resulting trimmed_cds.fasta.treefile in iTOL v7.
# Apply the original outgroup rooting and taxon labels in iTOL.
