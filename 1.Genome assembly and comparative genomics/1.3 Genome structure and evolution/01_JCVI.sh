#!/usr/bin/env bash

set -euo pipefail

# Software: JCVI v1.5.7.
# Place the original BED, CDS, seqids and layout files in compara/.
cd compara

# 1. Identify syntenic blocks for all five genome comparisons.
python -m jcvi.compara.catalog ortholog --cscore=.99 --no_strip_names --cpus=4 Hno58 Hma1
python -m jcvi.compara.catalog ortholog --cscore=.99 --no_strip_names --cpus=4 Hno58 Hgu34
python -m jcvi.compara.catalog ortholog --cscore=.99 --no_strip_names --cpus=4 Hma1 Hgu34
python -m jcvi.compara.catalog ortholog --cscore=.99 --no_strip_names --cpus=4 Hno58_Xam Hma1
python -m jcvi.compara.catalog ortholog --cscore=.99 --no_strip_names --cpus=4 Hno58_Xag Hgu34

# 2. Retain blocks spanning at least 30 gene ranks in both genomes.
# Generate simplified anchor files for macrosynteny visualization.
python -m jcvi.compara.synteny screen --minspan=30 --simple Hno58.Hma1.anchors Hno58.Hma1.anchors.new
python -m jcvi.compara.synteny screen --minspan=30 --simple Hno58.Hgu34.anchors Hno58.Hgu34.anchors.new
python -m jcvi.compara.synteny screen --minspan=30 --simple Hma1.Hgu34.anchors Hma1.Hgu34.anchors.new
python -m jcvi.compara.synteny screen --minspan=30 --simple Hno58_Xam.Hma1.anchors Hno58_Xam.Hma1.anchors.new
python -m jcvi.compara.synteny screen --minspan=30 --simple Hno58_Xag.Hgu34.anchors Hno58_Xag.Hgu34.anchors.new

# 3. Visualize macrosynteny before and after separating G4 subgenomes.
python -m jcvi.graphics.karyotype seqids layout -o G4_whole_genome_synteny.pdf
python -m jcvi.graphics.karyotype seqids4 layout4 -o G4_subgenome_synteny.pdf
