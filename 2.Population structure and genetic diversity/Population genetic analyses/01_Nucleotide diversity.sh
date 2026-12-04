
#!/usr/bin/env bash

set -e
export LC_ALL=C

# Input SNP dataset and population sample lists.
VCF="93SeaBarley_MasterCore.vcf.gz"
POPS=(M2subgr1 M2subgr2 G2 G4subA G4subB)

OUTDIR="NucDiv"
mkdir -p "$OUTDIR"

# Calculate nucleotide diversity in 100-kb windows
# with a 20-kb step size for each population.
for pop in "${POPS[@]}"; do
    vcftools --gzvcf "$VCF" \
        --keep "${pop}.txt" \
        --window-pi 100000 \
        --window-pi-step 20000 \
        --out "$OUTDIR/Pi_${pop}"
done

# Merge population-specific results into a single CSV file.
FINAL_CSV="$OUTDIR/combined_pi_clean.csv"
LOG_FILE="$OUTDIR/processing.log"

echo "Population,CHROM,BIN_START,BIN_END,N_VARIANTS,PI" > "$FINAL_CSV"
: > "$LOG_FILE"

# Retain windows containing at least one variant
# and finite pi values between 0 and 0.1 (inclusive).
for pop in "${POPS[@]}"; do
    raw_file="$OUTDIR/Pi_${pop}.windowed.pi"

    # VCFtools v0.1.17 reports pi in the sixth column.
    if [[ $(head -n 1 "$raw_file") != $'CHROM\tBIN_START\tBIN_END\tN_VARIANTS\tN_MONOMORPHIC\tPI' ]]; then
        echo "Unexpected column format: $raw_file" >&2
        exit 1
    fi

    awk -v group="$pop" -v log="$LOG_FILE" '
        BEGIN {FS="\t"; OFS=","}

        NR > 1 {
            total++

            if ($6 != "" && tolower($6) !~ /nan|inf|^na$/ &&
                $6 >= 0 && $6 <= 0.1 && $4 >= 1) {
                print group, $1, $2, $3, $4, $6
            } else {
                filtered++
            }
        }

        END {
            printf "%s: Filtered %d of %d windows\n",
                group, filtered, total >> log
        }
    ' "$raw_file" >> "$FINAL_CSV"
done
