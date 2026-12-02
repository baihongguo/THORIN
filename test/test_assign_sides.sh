#!/usr/bin/env bash
# Simulation test for assign_sides.R: simulate 3,000 targets with known sides, then score them.
# With realistic sharing, the two-group AUC should be close to 0.98 and three-or-more-group splits right about 95% of the time.
# Usage: bash test/test_assign_sides.sh [out_dir]      (needs R with data.table)
set -euo pipefail
cd "$(dirname "$0")/.."
O=${1:-test_assign_sides_out}
Rscript test/simulate_sides.R "$O"
Rscript pipeline/step1_surrogate_parents/src/assign_sides.R --groups "$O/groups.txt" --ibd "$O/chr*.groups.ibd" \
  --map "$O/%s.gmap.gz" --pairs "$O/pairs.tsv" --chrx "$O/chrX.groups.ibd" --sex "$O/sex.tsv" --mtdna "$O/mtdna.tsv" \
  --truth "$O/truth.tsv" --out "$O/out" | grep -v '^read '
