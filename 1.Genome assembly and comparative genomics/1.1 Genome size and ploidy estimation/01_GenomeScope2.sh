#!/usr/bin/env bash

set -euo pipefail

# Count 31-mers from G4_SB58 sequencing reads using KMC v3.2.4.
mkdir -p tmp

printf '%s\n' G4_SB58_*.fq.gz > FILES

kmc -k31 -t16 -m24 -ci1 -cs10000 @FILES k31db tmp

# Generate the k-mer frequency histogram.
kmc_tools transform k31db histogram k31db.histo -cx10000

# Upload k31db.histo to GenomeScope 2.0:
# http://genomescope.org/genomescope2.0/
# k-mer length: 31; ploidy: 4; maximum k-mer coverage: 10000.
