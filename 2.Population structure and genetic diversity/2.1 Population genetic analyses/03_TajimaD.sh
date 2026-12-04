#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Input SNP dataset and population assignments.
VCF="93SeaBarley_NoMAF_Geno15.vcf.gz"
POP_FILE="SeaBarley_pops.txt"
POPS=(G2 G4SubA G4SubB M2subgr1 M2subgr2)

WINDOW=${1:-100000}
OUTDIR="TajimaD_NoMAF_${WINDOW}_AllowMissing"

mkdir "$OUTDIR"

# Extract sample IDs from the VCF.
bcftools query -l "$VCF" | sort -u > "$OUTDIR/vcf.samples"

# 1. Generate population-specific sample lists.
# Check that all selected samples are present in the VCF.
for pop in "${POPS[@]}"; do
    sample_file="$OUTDIR/${pop}.samples"

    awk -v p="$pop" '$2 == p {print $1}' "$POP_FILE" \
        | sort -u > "$sample_file"

    if [[ ! -s "$sample_file" ]]; then
        echo "No samples found for $pop" >&2
        exit 1
    fi

    if [[ -n $(comm -23 "$sample_file" "$OUTDIR/vcf.samples") ]]; then
        echo "Sample IDs not found in the VCF: $pop" >&2
        exit 1
    fi
done

# 2. Calculate Tajima's D in non-overlapping 100-kb windows.
# No additional MAF or missingness filtering is applied.
for pop in "${POPS[@]}"; do
    vcftools --gzvcf "$VCF" \
        --keep "$OUTDIR/${pop}.samples" \
        --TajimaD "$WINDOW" \
        --out "$OUTDIR/Tajima_${pop}"
done

# 3. Summarize Tajima's D across valid windows.
# Exclude non-numeric values and calculate sample SD.
SUMMARY="$OUTDIR/TajimaD_summary.tsv"

printf "Population\tValid_windows\tMean\tSD\tMin\tMax\n" \
    > "$SUMMARY"

for pop in "${POPS[@]}"; do
    FILE="$OUTDIR/Tajima_${pop}.Tajima.D"

    awk -v pop="$pop" '
        NR > 1 && $4 ~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/ {
            x = $4
            n++
            sum += x
            sq += x * x

            if (n == 1 || x < min) min = x
            if (n == 1 || x > max) max = x
        }
        END {
            if (n > 0) {
                mean = sum / n
                sd = n > 1 ? sqrt((sq - sum * sum / n) / (n - 1)) : 0

                printf "%s\t%d\t%.6f\t%.6f\t%.6f\t%.6f\n",
                    pop, n, mean, sd, min, max
            }
        }
    ' "$FILE" >> "$SUMMARY"
done
