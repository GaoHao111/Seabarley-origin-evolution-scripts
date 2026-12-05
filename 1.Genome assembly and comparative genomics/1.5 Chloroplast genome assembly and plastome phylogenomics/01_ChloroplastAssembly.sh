#!/usr/bin/env bash
set -euo pipefail

# Software: GetOrganelle v1.7.7.1; Bandage v0.8.1 (manual inspection).
# Run from the 1.5 directory. Place the original reads in ChloroplastGenome/reads/.
cd ChloroplastGenome

# Initialize the plant organelle databases before assembly.
get_organelle_config.py --add embplant_pt,embplant_mt

# Merge sequencing lanes for the three accessions with separate lane files.
cat reads/G4_SB58_L1_R1.fq.gz reads/G4_SB58_L2_R1.fq.gz > G4_SB58_R1.fq.gz
cat reads/G4_SB58_L1_R2.fq.gz reads/G4_SB58_L2_R2.fq.gz > G4_SB58_R2.fq.gz
cat reads/M2_SB2_L1_1.fq.gz reads/M2_SB2_L2_1.fq.gz > M2_SB2_R1.fq.gz
cat reads/M2_SB2_L1_2.fq.gz reads/M2_SB2_L2_2.fq.gz > M2_SB2_R2.fq.gz
cat reads/M2_SB14_L1_1.fq.gz reads/M2_SB14_L2_1.fq.gz > M2_SB14_R1.fq.gz
cat reads/M2_SB14_L1_2.fq.gz reads/M2_SB14_L2_2.fq.gz > M2_SB14_R2.fq.gz

# Assemble plastomes using the cultivated barley plastome as the seed.
assemble_plastome() {
    get_organelle_from_reads.py \
        -1 "$1" -2 "$2" -o "$3" \
        -s Hvul_NC_008590.1.fna -F embplant_pt \
        -R 15 -k 21,45,65,85,105 -t 16
}

assemble_plastome G4_SB58_R1.fq.gz G4_SB58_R2.fq.gz G4_SB58_cp_assembly
assemble_plastome reads/G2_SB34_R1_merged.fq.gz reads/G2_SB34_R2_merged.fq.gz G2_SB34_cp_assembly
assemble_plastome M2_SB2_R1.fq.gz M2_SB2_R2.fq.gz M2_SB2_cp_assembly
assemble_plastome M2_SB14_R1.fq.gz M2_SB14_R2.fq.gz M2_SB14_cp_assembly

# Inspect and manually curate the assembly graphs in Bandage v0.8.1.
# Save the original curated FASTA files in 00_raw_fasta/ as:
# N4_SB58.fasta, G2_SB34.fasta, M2_SB2.fasta and M2_SB14.fasta.
# N4_SB58 is the original FASTA name for G4_SB58.
