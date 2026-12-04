#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Software: wgd v1.1.2 and its required external tools.
# Use the original CDS FASTA files for each genome or subgenome.
cd WGD/paranome

# 1. Delineate paralogous gene families using DIAMOND and MCL.
wgd dmd -e 1e-5 --nostrictcds --ignorestop -o Hm_dmd Hmarinum1.cds.fa
wgd dmd -e 1e-5 --nostrictcds --ignorestop -o HnsubXam_dmd Hnotho58_Xam.cds.fa
wgd dmd -e 1e-5 --nostrictcds --ignorestop -o HnsubXag_dmd Hnotho58_Xag.cds.fa
wgd dmd -e 1e-5 --nostrictcds --ignorestop -o Hg_dmd Hgusso34.cds.fa
wgd dmd -e 1e-5 --nostrictcds --ignorestop -o Hv_dmd Hvul.cds.fa

# 2. Estimate whole-paranome Ks distributions.
# Run sequentially to avoid requesting 200 threads simultaneously.
wgd ksd --n_threads 40 -mp 500 -o Hm_ksd Hm_dmd/Hmarinum1.cds.fa.mcl Hmarinum1.cds.fa
wgd ksd --n_threads 40 -mp 500 -o Hg_ksd Hg_dmd/Hgusso34.cds.fa.mcl Hgusso34.cds.fa
wgd ksd --n_threads 40 -mp 500 -o HnsubXam_ksd HnsubXam_dmd/Hnotho58_Xam.cds.fa.mcl Hnotho58_Xam.cds.fa
wgd ksd --n_threads 40 -mp 500 -o HnsubXag_ksd HnsubXag_dmd/Hnotho58_Xag.cds.fa.mcl Hnotho58_Xag.cds.fa
wgd ksd --n_threads 40 -mp 500 -o Hv_ksd Hv_dmd/Hvul.cds.fa.mcl Hvul.cds.fa
