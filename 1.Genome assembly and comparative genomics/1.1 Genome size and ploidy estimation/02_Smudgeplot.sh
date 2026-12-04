#!/usr/bin/env bash

set -euo pipefail

# Software: KmerGenie v1.7051, FastK v1.1.0 and Smudgeplot v0.4.0.
# Run from the directory containing the G4_SB58 sequencing reads.

# 1. Explore k-mer sizes using KmerGenie.
printf '%s\n' G4_SB58_*.fq.gz > list.txt

kmergenie list.txt -o G4_SB58_KmergenieReport \
    -k 121 -l 15 -s 2 -t 24

# 2. Generate the 31-mer table for the main analysis.
mkdir -p FastK

FastK -v -t16 -k31 -M16 -T16 \
    G4_SB58_L1_[12].fq.gz G4_SB58_L2_[12].fq.gz \
    -N./FastK/G4_SB58_FastK

# 3. Identify heterozygous k-mer pairs and generate the smudgeplot.
cd FastK

smudgeplot.py hetmers -L 12 -t 24 \
    -o ./kmerpairs --verbose G4_SB58_FastK

smudgeplot.py all -o ./trial_run ./kmerpairs_text.smu

cd ..

# 4. Generate the 21-mer table for the additional validation analysis.
mkdir -p FastK_21

FastK -v -t16 -k21 -M16 -T16 \
    G4_SB58_L1_[12].fq.gz G4_SB58_L2_[12].fq.gz \
    -N./FastK_21/G4_SB58_FastK_21

# Main input for downstream R plotting:
# FastK/trial_run_masked_errors_smu.txt
