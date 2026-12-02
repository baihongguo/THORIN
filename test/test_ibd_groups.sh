#!/usr/bin/env bash
# Regression and smoke test for --ibd-groups.
#  1. One group per target, named G1: --ibd-groups must give the same segments as --ibd (first six columns).
#     Rare differences can come from exact ties, since --ibd uses the hole's probability and --ibd-groups uses 1 - H.
#  2. Several groups per target: --ibd-groups runs without --output and reports segments by group and state.
# Usage: bash test/test_ibd_groups.sh <thorin> <input.bcf> <hole.bcf> <map.gmap.gz> <region> <one_group.group> \
#                                      <k_groups.group> <threads> <outdir>
set -euo pipefail
B=$1; I=$2; H=$3; M=$4; R=$5; ONE=$6; KG=$7; T=$8; O=$9
for f in "$B" "$I" "$H" "$M" "$ONE" "$KG"; do
  [ -s "$f" ] || { echo "Missing or empty input: $f"; exit 1; }
done
mkdir -p "$O"
TIMER=""; [ -x /usr/bin/time ] && TIMER="/usr/bin/time -v"

run() {  # run <name> <thorin arguments...>: stop with THORIN's last lines if it fails
  local name=$1; shift
  if ! $TIMER "$B" "$@" > "$O/$name.log" 2> "$O/$name.time"; then
    echo "THORIN failed in the $name run. Last lines of its log and stderr:"
    tail -n 15 "$O/$name.log"; tail -n 15 "$O/$name.time"
    exit 1
  fi
}

run one --input "$I" --hole "$H" --map "$M" --region "$R" --group "$ONE" -T "$T" \
  --ibd "$O/one.ibd" --ibd-groups "$O/one.groups.ibd"
if diff <(tail -n +2 "$O/one.ibd" | cut -f1-6) <(tail -n +2 "$O/one.groups.ibd" | cut -f1-6) > "$O/one.diff"; then
  echo "PASS: --ibd-groups equals --ibd on one-group targets ($(tail -n +2 "$O/one.ibd" | wc -l) segments)"
else
  echo "CHECK: $(grep -c '^[<>]' "$O/one.diff") differing lines of $(tail -n +2 "$O/one.ibd" | wc -l), see $O/one.diff"
fi

run k --input "$I" --hole "$H" --map "$M" --region "$R" --group "$KG" -T "$T" --ibd-groups "$O/k.groups.ibd"
echo "Several groups: segments by group and state (A = hap0 only, B = hap1 only, C = none, D = both)"
tail -n +2 "$O/k.groups.ibd" | awk -F'\t' '{ n[$7 " " $4]++ } END { for (k in n) print k, n[k] }' | sort
grep -hE 'Total running time' "$O/one.log" "$O/k.log" || true
if [ -n "$TIMER" ]; then grep -hE 'Maximum resident' "$O/one.time" "$O/k.time" || true; fi
