#!/usr/bin/env bash
set -euo pipefail

# G2_SB34: QUAST v5.3.0, BUSCO v5.8.2, Meryl v1.3,
# LTR_FINDER_parallel v1.3, LTR_HARVEST_parallel v1.2,
# LTR_retriever v2.9.0, GenomeTools v1.6.5 and plotHicGenome v0.1.1.
# Use the original embryophyta_odb12 dataset (2025-04-11).
# Run primary before scaffolding; final and hic after manual curation.
cd G2_SB34
ROOT=$PWD
REF=reference/Hma.chr.fa
GFF=reference/Hma.20200115.HC.gff
LINEAGE=BuscoDatabase/embryophyta_odb12
GENOME=3dDna/H.gussoneanum34_Final.fasta

case "${1:-}" in
primary)
    # Assess the initial primary contig assembly.
    conda run --no-capture-output -n Quast quast.py G2_SB34.p_ctg.fa \
        -r "$REF" -g "$GFF" -o G2_SB34_QuastReport -t 32 --large --eukaryote
    conda run --no-capture-output -n busco busco -i G2_SB34.p_ctg.fa \
        -c 32 -o G2_SB34BuscoResults -m genome -l "$LINEAGE" \
        --augustus --augustus_species wheat --offline -f
    ;;
final)
    # 1. Assembly statistics and gene-space completeness.
    conda run --no-capture-output -n Quast quast.py "$GENOME" \
        -r "$REF" -g "$GFF" -o G2_SB34QuastReportsFinal -t 32 --large
    conda run --no-capture-output -n busco busco -i "$GENOME" \
        -c 32 -o G2_SB34BuscoResultsFinal -m genome -l "$LINEAGE" \
        --augustus --augustus_species wheat --offline -f
    conda run --no-capture-output -n busco busco -i "$GENOME" \
        -c 40 -o G2_SB34BuscoResultsFinalNoAug -m genome -l "$LINEAGE" --offline -f

    # 2. Merqury: read-based k-mer completeness and consensus QV.
    # The original best_k estimate for 4,326,672,953 bp was 20.9875; use k=21.
    # MERQURY must be set in the merqury environment; Meryl v1.3 must be on its PATH.
    mkdir -p Merqury
    for mate in 1 2; do
        cat "G2_SB34_iLLUMINA/G2_SB34_L1_R${mate}.fq.gz" \
            "G2_SB34_iLLUMINA/G2_SB34_L2_R${mate}.fq.gz" \
            > "G2_SB34_iLLUMINA/G2_SB34_R${mate}_merged.fq.gz"
        conda run --no-capture-output -n merqury meryl k=21 count \
            output "Merqury/G2_SB34_R${mate}.meryl" \
            "G2_SB34_iLLUMINA/G2_SB34_R${mate}_merged.fq.gz"
    done
    conda run --no-capture-output -n merqury meryl union-sum \
        output Merqury/G2_SB34.meryl Merqury/G2_SB34_R1.meryl Merqury/G2_SB34_R2.meryl
    conda run --no-capture-output -n merqury bash -c \
        '"${MERQURY:?Set MERQURY to its installation directory}/merqury.sh" "$@"' \
        _ Merqury/G2_SB34.meryl "$GENOME" G2_SB34MerquryResultsFinal

    # 3. LTR Assembly Index (LAI).
    mkdir -p LAI
    (
        cd LAI
        ln -sfn ../"$GENOME" H.gussoneanum34_Final.fasta
        G=H.gussoneanum34_Final.fasta
        conda run --no-capture-output -n LAI LTR_FINDER_parallel \
            -seq "$G" -threads 32 -harvest_out -size 5000000 -time 3600 -try1 1
        conda run --no-capture-output -n LAI LTR_HARVEST_parallel \
            -seq "$G" -threads 32 -size 5000000 -time 3600 -try1 1
        cat "$G.harvest.combine.scn" "$G.finder.combine.scn" > H.gussoneanum34_Final.rawLTR.scn
        conda run --no-capture-output -n LAI LTR_retriever \
            -genome "$G" -inharvest H.gussoneanum34_Final.rawLTR.scn -threads 32
        conda run --no-capture-output -n LAI LAI -t 32 -genome "$G" \
            -intact "$G.pass.list" -all "$G.out"
    )
    ;;
hic)
    # 4. Hi-C contact map for the seven curated chromosomes.
    # juicerbox2matrix must be on PATH; plotHicGenome uses the original Python 2.7 environment.
    REVIEW="$ROOT/3dDna/H.gusso34.rawchrom.reviewModified.assembly"
    MND="$ROOT/juicer/work/aligned/merged_nodups.txt"
    MATRIX="$ROOT/juicerbox2matrix/H.gussoneanum34_Modified"
    mkdir -p juicerbox2matrix plotHicGenome
    juicerbox2matrix -a "$REVIEW" -c 7 -i "$MND" -o "$MATRIX"
    ln -sfn "$MATRIX/axesTicks.csv" plotHicGenome/axesTicks.csv
    conda run --no-capture-output -n plotHicGenome plotHicGenome juicer \
        "$MND" "$REVIEW" -H "$MATRIX/Hicmatrix.txt" \
        -W whole -n 7 -s False -l t -F 4 -r 500000 -X 2 -w 0.5 -d 3 \
        -S dashed -i 300 -z 6,6 -C black -L 0.8 -A 0.8 -B '1%' -D 0.2 \
        -o H.gussoneanum34JuicerboxModified.pdf -R "$ROOT/plotHicGenome"
    ;;
*)
    echo "Usage: bash 03_Assembly_quality_evaluation.sh {primary|final|hic}" >&2
    exit 1
    ;;
esac
