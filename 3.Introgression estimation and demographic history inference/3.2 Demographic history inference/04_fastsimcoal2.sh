#!/usr/bin/env bash

set -euo pipefail
export LC_ALL=C

# Infer demographic parameters from the folded SFS.
# The observed SFS, template and parameter estimation files
# must be located in the current working directory.

fsc28 -t SeaBarley.tpl \
    -e SeaBarley.est \
    -n 100000 \
    -m \
    -M \
    -L 40 \
    -q \
    -c 20 \
    -B 20
