#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Input SNP dataset and sample group information.
VCF="93SBand1WB.RawSnp.vcf.gz"

OUTDIR="PhyloTree_Byvcf2dis"
mkdir -p "$OUTDIR"

# Calculate pairwise p-distances and construct a neighbor-joining tree
# using the default VCF2Dis tree method.

VCF2Dis -InPut "$VCF" \
    -OutPut "$OUTDIR/93SBand1WB_p_dis.mat" \
    -InSampleGroup pop.info
