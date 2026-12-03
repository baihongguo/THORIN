#!/usr/bin/env bash
# Put each relative group on a parental side before phasing, and merge the groups by side, so that the scaffold
# (step2_interchromosomal_phasing) gets at most one group per parent, each holding all the relatives on that side.
# Run after step1_cluster_relatives.sh with keep_all_groups=TRUE in grouping_rel. Set the paths below for your data.
#
# Inputs
#   ALLGROUPS  one line per target: target <tab> G1=id;id <tab> G2=id ..., closest group first (every target, one group or more)
#   BCF        phased genotypes per chromosome (%s = chromosome), HOLE the unrelated panel, MAP the genetic maps
#   PAIRS      target <tab> relative <tab> degree (2nd/3rd/4th), with a header (from the KING output)
#   SEX        id first, then sex (Male/Female, XY/XX or 1/2) in a column named sex (e.g. ID FID MID sex), or in the
#              second column if the first line names no sex column
#   MTCALLS    non-reference mtDNA calls: sample, pos, ref, alt, filter, gt, ft (see src/mtdna_pairs.R)
#   TRUTH      target <tab> relative <tab> side (maternal/paternal or mother/father) for children with genotyped parents,
#              with a header
# Memory: THORIN keeps the copying probabilities of all targets, about 32 bytes per target and site with two or three
# groups per target. Set BATCHES to split the targets when that exceeds the machine's memory.
set -euo pipefail
THORIN=../../bin/thorin_v1.3
ALLGROUPS=data/Relatives.allgroups.group
BCF=data/phased/%s.bcf
HOLE=data/phased/%s.unrelated.bcf
MAP=../../maps/%s.b38.gmap.gz
PAIRS=data/relatives.degree.tsv
SEX=data/sex.tsv
MTCALLS=data/mtDNA.calls.tsv.gz
TRUTH=data/benchmark/relatives.side.tsv
OUT=data/sides
THREADS=8
BATCHES=1
XREGION=chrX:2781480-155701382   # chrX outside the pseudo-autosomal regions (GRCh38)
mkdir -p "$OUT"

# THORIN --ibd-groups writes each group's haplotype-specific segments; without --output the copying probabilities are not
# written. With BATCHES > 1 the targets are split and the outputs joined.
ibd_groups() {   # chromosome, region, group file, output
  split -n l/$BATCHES -d -a 3 "$3" "$4.part."
  for p in "$4".part.[0-9][0-9][0-9]; do
    "$THORIN" --input "$(printf "$BCF" $1)" --hole "$(printf "$HOLE" $1)" --map "$(printf "$MAP" $1)" --region "$2" \
      --group "$p" -T $THREADS --ibd-groups "$p.ibd" > "$p.log"
  done
  { head -n 1 "$4.part.000.ibd"; for p in "$4".part.[0-9][0-9][0-9].ibd; do tail -n +2 "$p"; done; } > "$4"
  rm -f "$4".part.*
}

# 1. Autosomes, for the targets with two or more groups.
awk -F'\t' '{ n = 0; for (i = 2; i <= NF; i++) if ($i != "") n++ } n >= 2' "$ALLGROUPS" > "$OUT/min2.group"
for c in $(seq 1 22); do ibd_groups chr$c chr$c "$OUT/min2.group" "$OUT/chr$c.groups.ibd"; done

# 2. chrX for every male target: a man's X is stored as two identical haplotypes, so a group that shares it is in state D.
awk -F'[\t ,]+' 'NR == FNR { if (FNR == 1) { sc = 0; for (i = 1; i <= NF; i++) if (tolower($i) == "sex") sc = i; if (sc) next; sc = 2 }
  if ($sc == "Male" || $sc == "M" || $sc == "XY" || $sc == "1") m[$1] = 1; next } ($1 in m)' "$SEX" "$ALLGROUPS" > "$OUT/men.group"
[ -s "$OUT/men.group" ] || { echo "no male targets: check the sex column of $SEX" >&2; exit 1; }
ibd_groups chrX "$XREGION" "$OUT/men.group" "$OUT/chrX.men.groups.ibd"

# 3. mtDNA variant sharing for every target-relative pair (homoplasmic calls).
Rscript src/mtdna_pairs.R --calls "$MTCALLS" --pairs "$PAIRS" --out "$OUT/mtdna_pairs.tsv"

# 4. Side assignment, calibrated on the benchmark children; writes $OUT/sides.merged.group for the scaffold step.
Rscript src/assign_sides.R --groups "$ALLGROUPS" --ibd "$OUT/chr[0-9]*.groups.ibd" --map "$MAP" --pairs "$PAIRS" \
  --chrx "$OUT/chrX.men.groups.ibd" --sex "$SEX" --mtdna "$OUT/mtdna_pairs.tsv" --truth "$TRUTH" \
  --model-out "$OUT/sides.model.rds" --out "$OUT/sides"
