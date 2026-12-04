#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Align and visualize ADMIXTURE Q matrices using the original metadata.
# Population labels must follow the sample order in the ADMIXTURE FAM file.

pong -m pong_filemap.txt \
    -i pong_ind2pop.txt \
    -n pong_poporder.txt \
    -l pong_colour.txt \
    -o pong_93SBAdmixtureResults
