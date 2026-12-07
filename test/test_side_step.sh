#!/usr/bin/env bash
# End-to-end test of pipeline/step1_surrogate_parents/step3_assign_sides.sh, with a stub THORIN that returns the
# simulated per-group segments of test/simulate_sides.R. It checks that the step
#  - gives the same merged groups as a direct assign_sides.R run (truth read by column name, side in the 4th column);
#  - writes them under the usual names, three columns per line, and the benchmark files with one known side per group;
#  - keeps the clustering files in data/before_sides/, also when the step is run again, and refreshes them after a
#    new clustering;
#  - calls THORIN on chr1-22 and on chrX with the chrX input and region, also when the targets are split in batches;
#  - leaves the files alone with USE_MERGED=0 or when no target has two groups, and stops on a THORIN without --ibd-groups.
# Usage: bash test/test_side_step.sh [out_dir]      (needs Rscript with data.table on the PATH)
set -euo pipefail
cd "$(dirname "$0")/.."
REPO=$PWD
O=${1:-test_side_step_out}
mkdir -p "$O"; O=$(cd "$O" && pwd)
if command -v cygpath > /dev/null; then O=$(cygpath -m "$O"); fi   # Git Bash: R needs a Windows path for its globs
SIM=$O/sim
FAILS=0
ok() { echo "ok    $1"; }
fail() { echo "FAIL  $1"; FAILS=$((FAILS + 1)); }
check() { if eval "$2"; then ok "$1"; else fail "$1"; fi; }

[ -s "$SIM/groups.txt" ] || Rscript test/simulate_sides.R "$SIM" > /dev/null
Rscript pipeline/step1_surrogate_parents/src/assign_sides.R --groups "$SIM/groups.txt" --ibd "$SIM/chr[0-9]*.groups.ibd" \
  --map "$SIM/%s.gmap.gz" --pairs "$SIM/pairs.tsv" --chrx "$SIM/chrX.groups.ibd" --sex "$SIM/sex.tsv" \
  --truth "$SIM/truth.tsv" --out "$O/direct" > /dev/null

W=$O/run
S=$W/pipeline/step1_surrogate_parents
D=$S/data
rm -rf "$W"; mkdir -p "$W/bin" "$D/benchmark"
cp -r pipeline/step1_surrogate_parents/src "$S/"
make_step() {   # extra sed expressions for the copy of the step
  sed -e "s|^BCF=.*|BCF=$SIM/%s.bcf|" -e "s|^XBCF=.*|XBCF=$SIM/chrX.diploid.bcf|" -e "s|^HOLE=.*|HOLE=$SIM/%s.hole.bcf|" \
      -e "s|^MAP=.*|MAP=$SIM/%s.gmap.gz|" -e "s|^SEX=.*|SEX=$SIM/sex.tsv|" "$@" \
      pipeline/step1_surrogate_parents/step3_assign_sides.sh > "$S/step3_assign_sides.sh"
}
cat > "$W/bin/thorin_v1.3" <<'EOF'
#!/usr/bin/env bash
# stub: the simulated per-group segments of the targets in --group
if [ "${1:-}" = --help ]; then echo "  --ibd-groups arg   per-group IBD segments"; exit 0; fi
while [ $# -gt 0 ]; do
  case "$1" in --input) I=$2 ;; --hole) H=$2 ;; --map) M=$2 ;; --region) R=$2 ;; --group) G=$2 ;; --ibd-groups) O=$2 ;; esac
  shift
done
echo "$I|$H|$M|$R|$(wc -l < "$G" | tr -d ' ')" >> "$STUB_LOG"
awk -F'\t' 'NR == FNR { t[$1]; next } FNR == 1 { for (i = 1; i <= NF; i++) if ($i == "target") tc = i; print; next } ($tc in t)' \
  "$G" "$SIM/${R%%:*}.groups.ibd" > "$O"
EOF
chmod +x "$W/bin/thorin_v1.3"
run() { ( cd "$S" && SIM="$SIM" STUB_LOG="$O/stub.log" bash step3_assign_sides.sh ) > "$O/$1.log" 2>&1; }
originals() {   # the files of step1_cluster_relatives.sh, here made up, with a label
  printf '%s\tG1=a\t\n' "$1" > "$D/Relatives.group"
  printf '%s\tG1=a\t\n' "$1" > "$D/Relatives.male_targets.group"
  printf '%s\tG1=a\t\n' "$1" > "$D/benchmark/Relatives.benchmark.group"
  printf 'target\trelative\tgroup\tside\ttarget_sex\trelative_sex\tdegree\n%s\ta\tG1\tmaternal\tMale\tFemale\t2nd\n' "$1" \
    > "$D/benchmark/Relatives.benchmark.side"
}
same_as_originals() {   # directory of the group files, directory of the benchmark files, label
  [ "$(cat "$1/Relatives.group" 2> /dev/null)" = "$(printf '%s\tG1=a\t' "$3")" ] &&
  [ "$(cat "$1/Relatives.male_targets.group" 2> /dev/null)" = "$(printf '%s\tG1=a\t' "$3")" ] &&
  [ "$(cat "$2/Relatives.benchmark.group" 2> /dev/null)" = "$(printf '%s\tG1=a\t' "$3")" ] &&
  [ "$(tail -n 1 "$2/Relatives.benchmark.side" 2> /dev/null | cut -f 1)" = "$3" ]
}

# inputs as grouping.R writes them; the truth has the side in the 4th column
cp "$SIM/groups.txt" "$D/Relatives.allgroups.group"
cp "$SIM/pairs.tsv" "$D/Relatives.pairs.tsv"
awk -F'\t' -v OFS='\t' '
  FILENAME == ARGV[1] { for (i = 2; i <= NF; i++) { g = $i; sub(/=.*/, "", g); m = $i; sub(/^[^=]*=/, "", m)
                          n = split(m, r, ";"); for (j = 1; j <= n; j++) grp[$1 SUBSEP r[j]] = g }; next }
  FILENAME == ARGV[2] { deg[$1 SUBSEP $2] = $3; next }
  FNR == 1 { print "target", "relative", "group", "side", "target_sex", "relative_sex", "degree"; next }
  { print $1, $2, grp[$1 SUBSEP $2], $3, "NA", "NA", deg[$1 SUBSEP $2] }' \
  "$SIM/groups.txt" "$SIM/pairs.tsv" "$SIM/truth.tsv" > "$D/benchmark/Relatives.allgroups.benchmark.side"
originals first

# 1. a first run
make_step
rm -f "$O/stub.log"
if run run1; then ok "run 1 finished"; else fail "run 1 finished (see $O/run1.log)"; tail -n 20 "$O/run1.log"; exit 1; fi
check "merged groups equal a direct assign_sides.R run" 'cmp -s "$D/sides/sides.merged.group" "$O/direct.merged.group"'
check "benchmark report equals the direct run" 'cmp -s "$D/sides/sides.benchmark.txt" "$O/direct.benchmark.txt"'
# (tr -d "\r": R writes CRLF line ends on Windows)
check "Relatives.group is the merged groups in three columns" \
  '[ "$(tr -d "\r" < "$D/sides/sides.merged.group" | awk -F"\t" -v OFS="\t" "{ print \$1, \$2, \$3 }" | md5sum)" = "$(tr -d "\r" < "$D/Relatives.group" | md5sum)" ] &&
   [ "$(tr -d "\r" < "$D/Relatives.group" | awk -F"\t" "NF != 3" | wc -l)" -eq 0 ]'
check "Relatives.male_targets.group holds the male targets" \
  '[ "$(tr -d "\r" < "$SIM/sex.tsv" | awk -F"\t" "NR == FNR { if (\$2 == \"Male\") m[\$1]; next } (\$1 in m)" - "$D/Relatives.group" | tr -d "\r" | md5sum)" = "$(tr -d "\r" < "$D/Relatives.male_targets.group" | md5sum)" ] &&
   [ "$(wc -l < "$D/Relatives.male_targets.group")" -gt 100 ]'
check "benchmark: each merged group on one side, two groups on opposite sides" \
  'awk -F"\t" "NR > 1 { k = \$1 SUBSEP \$3; if (k in s && s[k] != \$4) bad = 1; s[k] = \$4; g[\$1, \$3] = \$4; t[\$1] }
     END { for (x in t) if (((x, \"G1\") in g) && ((x, \"G2\") in g) && g[x, \"G1\"] == g[x, \"G2\"]) bad = 1; exit bad }" \
     "$D/benchmark/Relatives.benchmark.side" &&
   [ "$(tail -n +2 "$D/benchmark/Relatives.benchmark.side" | cut -f 1 | sort -u | wc -l)" -gt 100 ] &&
   [ "$(tail -n +2 "$D/benchmark/Relatives.benchmark.side" | cut -f 1 | sort -u | md5sum)" = "$(cut -f 1 "$D/benchmark/Relatives.benchmark.group" | sort -u | md5sum)" ]'
check "clustering files kept in data/before_sides/" 'same_as_originals "$D/before_sides" "$D/before_sides" first'
check "THORIN on chr1-22 with BCF, HOLE and MAP" \
  '[ "$(grep -c "^$SIM/chr[0-9]*\.bcf|$SIM/chr[0-9]*\.hole\.bcf|$SIM/chr[0-9]*\.gmap\.gz|chr[0-9]*|" "$O/stub.log")" -eq 22 ]'
check "THORIN on chrX with XBCF and the region outside the PARs" \
  'grep -q "^$SIM/chrX.diploid.bcf|$SIM/chrX.hole.bcf|$SIM/chrX.gmap.gz|chrX:2781480-155701382|" "$O/stub.log"'
check "runs without mtDNA calls" 'grep -q "No mtDNA calls" "$O/run1.log"'
cp "$D/Relatives.group" "$O/merged_run1.group"

# 2. the same step again: the kept files must stay the clustering ones
run run2 || fail "run 2 finished"
check "run again: data/before_sides/ unchanged" 'same_as_originals "$D/before_sides" "$D/before_sides" first'
check "run again: same Relatives.group" 'cmp -s "$D/Relatives.group" "$O/merged_run1.group"'

# 3. after a new clustering the kept files are replaced
originals second
run run3 || fail "run 3 finished"
check "after a new clustering: data/before_sides/ holds the new files" 'same_as_originals "$D/before_sides" "$D/before_sides" second'

# 4. targets in three batches
make_step -e 's|^BATCHES=.*|BATCHES=3|'
rm -f "$O/stub.log"
run run4 || fail "run 4 finished"
check "three batches: same merged groups" 'cmp -s "$D/sides/sides.merged.group" "$O/direct.merged.group"'
check "three batches: three THORIN calls per chromosome" '[ "$(wc -l < "$O/stub.log")" -eq 69 ]'

# 5. USE_MERGED=0
originals third
make_step -e 's|^USE_MERGED=.*|USE_MERGED=0|'
run run5 || fail "run 5 finished"
check "USE_MERGED=0 leaves the clustering files" 'same_as_originals "$D" "$D/benchmark" third'

# 6. a THORIN without --ibd-groups
make_step -e "s|^THORIN=.*|THORIN=$W/bin/thorin_old|"
printf '#!/usr/bin/env bash\necho "  --ibd arg   IBD segments"\n' > "$W/bin/thorin_old"; chmod +x "$W/bin/thorin_old"
if run run6; then fail "stops on a THORIN without --ibd-groups"; else check "stops on a THORIN without --ibd-groups" 'grep -q "has no --ibd-groups" "$O/run6.log"'; fi

# 7. no target with two or more groups
make_step
cut -f 1,2 "$SIM/groups.txt" > "$D/Relatives.allgroups.group"
originals fourth
run run7 || fail "run 7 finished"
check "one group per target: nothing merged, files left alone" 'grep -q "nothing to merge" "$O/run7.log" && same_as_originals "$D" "$D/benchmark" fourth'
cp "$SIM/groups.txt" "$D/Relatives.allgroups.group"

if [ "$FAILS" -eq 0 ]; then echo "TEST PASSED"; else echo "TEST FAILED: $FAILS check(s)"; exit 1; fi
