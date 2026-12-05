#!/usr/bin/env bash
set -euo pipefail

# G2_SB34: Hi-C scaffolding and manual assembly curation.
# Run from the parent directory: bash 02_Chromosome_scaffolding.sh scaffold
# After Juicebox review: bash 02_Chromosome_scaffolding.sh finalize
# Install Juicer CPU with Juicer Tools 2.20.00 (scripts/common/juicer_tools.jar).
# Set JUICER_HOME, THREED_DNA_HOME and JUICEBOX_CONVERTER to installed paths.

case "${1:-}" in
scaffold)
    JUICER_HOME=$(realpath "${JUICER_HOME:?Set the Juicer repository path}")
    THREED_DNA_HOME=$(realpath "${THREED_DNA_HOME:?Set the 3D-DNA repository path}")
    cd G2_SB34
    ROOT=$PWD
    J="$ROOT/juicer"
    mkdir -p "$J"/{references,restriction_sites,work/fastq} 3dDna
    ln -sfn "$JUICER_HOME/CPU" "$J/scripts"
    test -f "$J/scripts/common/juicer_tools.jar"

    # Prepare contig reference and DpnII restriction sites.
    cp G2_SB34.p_ctg.fa "$J/references/H.gusso34.fa"
    conda run --no-capture-output -n juicer bwa index "$J/references/H.gusso34.fa"
    (
        cd "$J/restriction_sites"
        conda run --no-capture-output -n juicer python \
            "$JUICER_HOME/misc/generate_site_positions.py" DpnII gusso34 \
            "$J/references/H.gusso34.fa"
        awk 'BEGIN{OFS="\t"}{print $1,$NF}' gusso34_DpnII.txt > gusso34.chrom.sizes
    )

    # Link all six pairs of Hi-C sequencing lanes.
    for lane in {1..6}; do
        for mate in 1 2; do
            fq="$ROOT/G2_SB34_HiC/G2_SB34-1_L${lane}_${mate}.fq.gz"
            test -s "$fq"
            ln -sfn "$fq" "$J/work/fastq/gusso34L${lane}_R${mate}.fastq.gz"
        done
    done

    # Map Hi-C reads and produce merged_nodups.txt for 3D-DNA.
    conda run --no-capture-output -n juicer bash "$J/scripts/juicer.sh" \
        -z "$J/references/H.gusso34.fa" \
        -p "$J/restriction_sites/gusso34.chrom.sizes" \
        -y "$J/restriction_sites/gusso34_DpnII.txt" \
        -s DpnII -d "$J/work" -D "$J" -t 40 --assembly > juicer.log 2>&1

    # Scaffold contigs with two rounds of misjoin correction.
    (
        cd 3dDna
        # Original Java heap settings; use a node with sufficient RAM and shared memory.
        export JAVA_TOOL_OPTIONS="-Xmx400g -Xms400g -XX:ParallelGCThreads=16"
        export _JAVA_OPTIONS="-Xmx400g -Xms400g"
        export TMPDIR=/dev/shm
        conda run --no-capture-output -n juicer bash "$THREED_DNA_HOME/run-asm-pipeline.sh" \
            -r 2 "$J/references/H.gusso34.fa" \
            "$J/work/aligned/merged_nodups.txt" > 3d.log 2>&1
    )
    # In Juicebox v1.11.08, inspect H.gusso34.rawchrom.hic and .rawchrom.assembly.
    # Save the original curated layout as 3dDna/H.gusso34.rawchrom.reviewModified.assembly.
    ;;
finalize)
    JUICEBOX_CONVERTER=$(realpath "${JUICEBOX_CONVERTER:?Set the juicebox_assembly_converter.py path}")
    cd G2_SB34/3dDna

    # Reconstruct scaffolds from the manually reviewed layout.
    conda run --no-capture-output -n matlock python "$JUICEBOX_CONVERTER" \
        -a H.gusso34.rawchrom.reviewModified.assembly \
        -f ../juicer/references/H.gusso34.fa -p H.gussoneanum34_Modified

    conda run --no-capture-output -n seqkit seqkit fx2tab -n -l \
        H.gussoneanum34_Modified.fasta > H.gussoneanum34_Modified_chromsizes.tsv

    # Use the original two-column name mapping (original_name, new_name; header present).
    # Rename FASTA IDs only; do not reorder or reverse-complement sequences.
    awk -F '\t' '
        NR==FNR {if(FNR>1) names[$1]=$2; next}
        /^>/ {
            id=substr($0,2); sub(/[[:space:]].*$/, "", id)
            if (!(id in names) || names[id]=="") {
                print "Missing scaffold mapping: " id > "/dev/stderr"; exit 1
            }
            if (seen[names[id]]++) {
                print "Duplicate new scaffold ID: " names[id] > "/dev/stderr"; exit 1
            }
            print ">" names[id]; next
        }
        {print}
    ' chromosome_name_mapping_Modified.tsv H.gussoneanum34_Modified.fasta \
        > H.gussoneanum34_Final.fasta.tmp
    mv H.gussoneanum34_Final.fasta.tmp H.gussoneanum34_Final.fasta

    conda run --no-capture-output -n seqkit seqkit fx2tab -n -l \
        H.gussoneanum34_Final.fasta > H.gussoneanum34_Final_chromsizes.tsv
    ;;
*)
    echo "Usage: bash 02_Chromosome_scaffolding.sh {scaffold|finalize}" >&2
    exit 1
    ;;
esac
