#!/usr/bin/env bash
set -euo pipefail

# Software: BLAST+, SeqKit and CPStools v3.0.
# Use the original manually curated plastomes from Bandage.
cd ChloroplastGenome

RAW_DIR=00_raw_fasta
CORRECTED_DIR=01_corrected_fasta
REF_FASTA="$RAW_DIR/Hvul_NC_008590.1.fasta"
DB_PREFIX=ref_db
SAMPLES=(N4_SB58 G2_SB34 M2_SB2 M2_SB14)

mkdir -p "$CORRECTED_DIR"
makeblastdb -in "$REF_FASTA" -dbtype nucl -out "$DB_PREFIX"

# 1. Correct whole-plastome orientation using the original HSP scores.
# Sum subject-coordinate spans separately for forward and reverse hits.
for sample in "${SAMPLES[@]}"; do
    query="$RAW_DIR/$sample.fasta"
    output="$CORRECTED_DIR/$sample.fasta"
    test -s "$query"

    scores=$(blastn -query "$query" -db "$DB_PREFIX" \
        -outfmt '6 sstart send' -max_target_seqs 1 | \
        awk '{if ($1>$2) rev+=$1-$2; else fwd+=$2-$1}
             END {print fwd+0, rev+0}')
    read -r FWD REV <<< "$scores"
    printf '%s\tFWD=%s\tREV=%s\n' "$sample" "$FWD" "$REV"

    if (( REV > FWD )); then
        seqkit seq -r -p "$query" > "$output"
    else
        cp "$query" "$output"
    fi
done

# 2. Identify the LSC, SSC and inverted repeat boundaries.
printf 'ID\tLSC_start\tLSC_end\tIRb_start\tIRb_end\tSSC_start\tSSC_end\tIRa_start\tIRa_end\n' > info.txt
for sample in "${SAMPLES[@]}"; do
    cpstools IR -i "$CORRECTED_DIR/$sample.fasta" >> info.txt
done

# 3. Reproduce the original LSC and SSC adjustment commands.
cpstools Seq -d "$CORRECTED_DIR" -f info.txt -m LSC
# The original run reused info.txt here. Verify that the coordinates
# remain appropriate after LSC rotation before interpreting the result.
cpstools Seq -d LSC_adj -f info.txt -m SSC

# Record the final boundaries without appending to a previous run.
: > infoMod.txt
for sample in "${SAMPLES[@]}"; do
    cpstools IR -i "SSC_adj/$sample.fasta" >> infoMod.txt
done

# 4. Annotate the standardized plastomes using CPGAVAS2 and curate manually.
# Save the original final GenBank files in 03_annotated_gb/ together with
# the other plastomes included in the phylogenetic analysis.
