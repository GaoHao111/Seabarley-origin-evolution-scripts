#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Software: DIAMOND v2.1.13 and MCScanX v1.0.0.
cd WGD

# 1. All-versus-all protein similarity search.
diamond makedb --in all4.pro.fa -d all4pepdb
diamond blastp --query all4.pro.fa --db all4pepdb \
    --out all4genomes_10seqs.blast --evalue 1e-5 \
    --threads 20 --outfmt 6 --max-target-seqs 10 --sensitive

# 2. Identify collinear gene pairs and preserve all three outputs.
cp all4genomes.gff all4genomes_10seqs.gff
MCScanX ./all4genomes_10seqs
mv all4genomes_10seqs.collinearity all4genomes_10seqs_b0.collinearity
MCScanX ./all4genomes_10seqs -b 1
mv all4genomes_10seqs.collinearity all4genomes_10seqs_b1.collinearity
MCScanX ./all4genomes_10seqs -b 2
mv all4genomes_10seqs.collinearity all4genomes_10seqs_b2.collinearity

# 3. Extract within-genome and between-subgenome collinear gene pairs.
awk '$3 ~ /^HORVU\.MOREX/ && $4 ~ /^HORVU\.MOREX/ {print $3 "\t" $4}' all4genomes_10seqs_b1.collinearity > Hvul_Homolog_Self.txt
awk '$3 ~ /^HORGU/ && $4 ~ /^HORGU/ {print $3 "\t" $4}' all4genomes_10seqs_b1.collinearity > Hgusso_Homolog_Self.txt
awk '$3 ~ /^HORMA/ && $4 ~ /^HORMA/ {print $3 "\t" $4}' all4genomes_10seqs_b1.collinearity > Hmarinum_Homolog_Self.txt
awk '$3 ~ /^evm\.model\.chr[1-7]Xa_m/ && $4 ~ /^evm\.model\.chr[1-7]Xa_m/ {print $3 "\t" $4}' all4genomes_10seqs_b1.collinearity > HnothoXam_Homolog_Self.txt
awk '$3 ~ /^evm\.model\.chr[1-7]Xa_g/ && $4 ~ /^evm\.model\.chr[1-7]Xa_g/ {print $3 "\t" $4}' all4genomes_10seqs_b1.collinearity > HnothoXag_Homolog_Self.txt
awk '($3 ~ /^evm\.model\.chr[1-7]Xa_m/ && $4 ~ /^evm\.model\.chr[1-7]Xa_g/) || ($3 ~ /^evm\.model\.chr[1-7]Xa_g/ && $4 ~ /^evm\.model\.chr[1-7]Xa_m/) {print $3 "\t" $4}' all4genomes_10seqs_b1.collinearity > HnothoXamvsXag_homolog.txt

# 4. Extract between-genome collinear gene pairs.
awk '($3 ~ /^HORMA/ && $4 ~ /^HORVU\.MOREX/) || ($4 ~ /^HORMA/ && $3 ~ /^HORVU\.MOREX/) {print $3 "\t" $4}' all4genomes_10seqs_b2.collinearity > HmarvsHvul_homolog.txt
awk '($3 ~ /^HORGU/ && $4 ~ /^HORVU\.MOREX/) || ($4 ~ /^HORGU/ && $3 ~ /^HORVU\.MOREX/) {print $3 "\t" $4}' all4genomes_10seqs_b2.collinearity > HgussovsHvul_homolog.txt
awk '($3 ~ /chr[1-7]Xa_m/ && $4 ~ /^HORMA/) || ($4 ~ /chr[1-7]Xa_m/ && $3 ~ /^HORMA/) {print $3 "\t" $4}' all4genomes_10seqs_b2.collinearity > HnotXamvsHmar_homolog.txt
awk '($3 ~ /chr[1-7]Xa_g/ && $4 ~ /^HORGU/) || ($4 ~ /chr[1-7]Xa_g/ && $3 ~ /^HORGU/) {print $3 "\t" $4}' all4genomes_10seqs_b2.collinearity > HnotXagvsHgusso_homolog.txt
awk '($3 ~ /^HORMA/ && $4 ~ /^HORGU/) || ($4 ~ /^HORMA/ && $3 ~ /^HORGU/) {print $3 "\t" $4}' all4genomes_10seqs_b2.collinearity > HmarvsHgusso_homolog.txt

wc -l *_Homolog_Self.txt *_homolog.txt

# 5. Prepare merged protein and CDS FASTA files for TBtools.
# Use the original chromosome-filtered proteins and processed CDS files.
cd cds_pep_merge
cat Hnot_filtered.pro.fa Hmar_filtered.pro.fa > SubAmerged_pro.fa
cat Hnot_filtered.pro.fa Hgus_filtered.pro.fa > SubBmerged_pro.fa
cat Hgus_filtered.pro.fa Hmar_filtered.pro.fa > Hmar_Hgusso_merged_pro.fa
cat Hvul_filtered.pro.fa Hmar_filtered.pro.fa > Hmar_Hvul_merged_pro.fa
cat Hvul_filtered.pro.fa Hgus_filtered.pro.fa > Hgusso_Hvul_merged_pro.fa

cat Hno58.cds.fa SeaBarley_HC_cds.fa > SubAmerged_cds.fa
cat Hno58.cds.fa Hgusso34.cds.fa > SubBmerged_cds.fa
cat SeaBarley_HC_cds.fa Hgusso34.cds.fa > Hmar_Hgusso_merged_cds.fa
cat SeaBarley_HC_cds.fa Hvul.cds.fa > Hmar_Hvul_merged_cds.fa
cat Hgusso34.cds.fa Hvul.cds.fa > Hgusso_Hvul_merged_cds.fa

# 6. Estimate Ks in TBtools using the gene-pair lists and matching sequences.
# The original TBtools module, version and settings must be documented separately.
