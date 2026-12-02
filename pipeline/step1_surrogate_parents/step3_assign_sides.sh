#!/usr/bin/env bash
# Put each relative group on a parental side before phasing, and merge the groups by side, so that the scaffold
# (step2_interchromosomal_phasing) gets at most one group per parent, each holding all the relatives on that side.
# Run after step1_cluster_relatives.sh with keep_all_groups=TRUE in grouping_rel. Set the paths below for your data.
#
# Inputs
#   ALLGROUPS  one line per target: target <tab> G1=id;id <tab> G2=id ..., closest group first
#   BCF        phased genotypes per chromosome (%s = chromosome), HOLE the unrelated panel, MAP the genetic maps
#   PAIRS      target <tab> relative <tab> degree (2nd/3rd/4th), with a header (from the KING output)
#   SEX        id <tab> sex (Male/Female or 1/2), with a header
#   MTDNA      target, relative and mtdna (variant sharing) columns, e.g. step3 .../step2_mtDNA/data/mtDNA_MVS.txt
#   TRUTH      target <tab> relative <tab> side (maternal/paternal) for children with genotyped parents, with a header
set -euo pipefail
THORIN=../../bin/thorin_v1.3
ALLGROUPS=data/Relatives.allgroups.group
BCF=data/phased/%s.bcf
HOLE=data/phased/%s.unrelated.bcf
MAP=../../maps/%s.b38.gmap.gz
PAIRS=data/relatives.degree.tsv
SEX=data/sex.tsv
MTDNA=data/mtDNA_MVS.txt
TRUTH=data/benchmark/relatives.side.tsv
OUT=data/sides
THREADS=8
mkdir -p "$OUT"

# 1. One THORIN run per autosome with all groups of every target that has two or more. --ibd-groups writes each
#    group's haplotype-specific segments; without --output the copying-probability file is not written.
awk -F'\t' '{ n = 0; for (i = 2; i <= NF; i++) if ($i != "") n++ } n >= 2' "$ALLGROUPS" > "$OUT/min2.group"
for c in $(seq 1 22); do
  chr=chr$c
  "$THORIN" --input "$(printf "$BCF" $chr)" --hole "$(printf "$HOLE" $chr)" --map "$(printf "$MAP" $chr)" --region $chr \
    --group "$OUT/min2.group" -T $THREADS --ibd-groups "$OUT/$chr.groups.ibd" > "$OUT/$chr.log"
done

# 2. chrX for male targets: a man's X is stored as two identical haplotypes, so a group that shares it is in state D.
awk -F'\t' 'NR > 1 && ($2 == "Male" || $2 == "1") { print $1 }' "$SEX" > "$OUT/men.txt"
awk -F'\t' 'NR == FNR { m[$1] = 1; next } ($1 in m)' "$OUT/men.txt" "$ALLGROUPS" > "$OUT/men.group"
"$THORIN" --input "$(printf "$BCF" chrX)" --hole "$(printf "$HOLE" chrX)" --map "$(printf "$MAP" chrX)" --region chrX \
  --group "$OUT/men.group" -T $THREADS --ibd-groups "$OUT/chrX.men.groups.ibd" > "$OUT/chrX.log"

# 3. Side assignment, calibrated on the benchmark children; writes $OUT/sides.merged.group for the scaffold step.
Rscript src/assign_sides.R --groups "$ALLGROUPS" --ibd "$OUT/chr[0-9]*.groups.ibd" --map "$MAP" --pairs "$PAIRS" \
  --chrx "$OUT/chrX.men.groups.ibd" --sex "$SEX" --mtdna "$MTDNA" --truth "$TRUTH" --model-out "$OUT/sides.model.rds" \
  --out "$OUT/sides"
