#!/usr/bin/env bash
set -euo pipefail

# G2_SB34: PacBio HiFi contig assembly.
# Environment: DiploidGenomeAssembly (bam2fastx and hifiasm).
cd G2_SB34

# Convert HiFi BAM to FASTQ.
conda run --no-capture-output -n DiploidGenomeAssembly \
    bam2fastq -o G2_SB34.hifi_reads G2_SB34-1.hifi_reads.bam

# Assemble primary contigs without duplication purging.
conda run --no-capture-output -n DiploidGenomeAssembly \
    hifiasm --primary -l 0 -o G2_SB34 -t 32 G2_SB34.hifi_reads.fastq.gz

# Extract primary contig sequences from GFA.
awk -F '\t' '$1=="S" {print ">"$2; print $3}' \
    G2_SB34.p_ctg.gfa > G2_SB34.p_ctg.fa
