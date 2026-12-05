#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C

# PAML v4.10.9. Use the original calibrated tree and control files.
# All paths in the control files must resolve from each run directory.

# 1. Prepare the approximate likelihood (usedata = 3).
(cd MCMCtree && mcmctree mcmctree.ctl)

# The original amino-acid model and any required rate matrix must be retained.
# Do not proceed unless the likelihood approximation file was generated.
test -s MCMCtree/out.BV

# 2. Run the two dating analyses (usedata = 2 in both control files).
for run in MCMCtree2 MCMCtree3; do
    cp MCMCtree/out.BV "$run/in.BV"
    cp MCMCtree/all11Genomes_paml.phy MCMCtree/Biaoding.trees "$run/"
    (cd "$run" && mcmctree mcmctree.ctl)
done
