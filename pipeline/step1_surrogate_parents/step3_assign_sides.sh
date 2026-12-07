#!/usr/bin/env bash
# Put each relative group on a parental side before phasing, and merge the groups by side, so that the scaffold
# (step2_interchromosomal_phasing) gets at most one group per parent, each holding all the relatives on that side.
#
# Order: step0_compute_relatedness.sh, step1_cluster_relatives.sh (grouping.R with keep_all_groups=TRUE, the default),
# step2_get_100_unrelated.sh, this step, then step2_interchromosomal_phasing.
#
# The last part writes the merged groups under the file names that the later steps read (data/Relatives.group,
# data/Relatives.male_targets.group, data/benchmark/Relatives.benchmark.group and .side), so those steps run unchanged
# and G1/G2 mean the same groups in the scaffold and in the parental side inference. The files written by
# step1_cluster_relatives.sh are kept in data/before_sides/. Set USE_MERGED=0 to leave them in place.
#
# The paths below are those of the 1,000 Genomes example; set them for your data.
# Inputs
#   ALLGROUPS  one line per target: target <tab> G1=id;id <tab> G2=id ..., closest group first, every target with one
#              group or more (grouping.R: Relatives.allgroups.group)
#   BCF        phased genotypes per chromosome (%s = chromosome), HOLE the unrelated panel, MAP the genetic maps;
#              XBCF the chrX genotypes with men coded as diploid (step0_download_genotype/step1_qc_chrX.sh)
#   PAIRS      target <tab> relative <tab> degree (2nd/3rd/4th), with a header (grouping.R: Relatives.pairs.tsv)
#   SEX        id first, then sex (Male/Female, XY/XX or 1/2) in a column named sex (e.g. ID FID MID sex), or in the
#              second column if the first line names no sex column
#   MTCALLS    optional non-reference mtDNA calls: sample, pos, ref, alt, filter, gt, ft (see src/mtdna_pairs.R);
#              without this file the side assignment uses the IBD overlap and chrX only
#   TRUTH      side of each relative of children with genotyped parents, with a header naming target, relative and side
#              (grouping.R: benchmark/Relatives.allgroups.benchmark.side)
# Memory: THORIN keeps the copying probabilities of all targets, about 32 bytes per target and site with two or three
# groups per target. Set BATCHES to split the targets when that exceeds the machine's memory.
set -euo pipefail
THORIN=../../bin/thorin_v1.3   # the fork's build (make, or build_conda.sh); thorin_v1.3_static has no --ibd-groups
ALLGROUPS=data/Relatives.allgroups.group
BCF=../step0_download_genotype/data/genotype/vcf/KGP.%s.gsa.vcf.gz
XBCF=../step0_download_genotype/data/genotype/vcf/KGP.chrX.gsa.diploidized.bcf
HOLE=data/relatedness/unrelated/KGP.%s.gsa.unrelated.bcf
MAP=../../maps/%s.b38.gmap.gz
PAIRS=data/Relatives.pairs.tsv
SEX=../step0_download_genotype/data/1kGP.3202_samples.pedigree_info.txt
MTCALLS=data/mtDNA.calls.tsv.gz
TRUTH=data/benchmark/Relatives.allgroups.benchmark.side
OUT=data/sides
THREADS=8
BATCHES=1
XREGION=chrX:2781480-155701382   # chrX outside the pseudo-autosomal regions (GRCh38)
USE_MERGED=1
mkdir -p "$OUT"
case "$("$THORIN" --help 2>&1 || true)" in
  *--ibd-groups*) ;;
  *) echo "$THORIN has no --ibd-groups option: build this fork (make, or build_conda.sh)" >&2; exit 1 ;;
esac

# THORIN --ibd-groups writes each group's haplotype-specific segments; without --output the copying probabilities are not
# written. With BATCHES > 1 the targets are split and the outputs joined.
ibd_groups() {   # input genotypes, chromosome, region, group file, output
  split -n l/$BATCHES -d -a 3 "$4" "$5.part."
  for p in "$5".part.[0-9][0-9][0-9]; do
    [ -s "$p" ] || continue
    "$THORIN" --input "$1" --hole "$(printf "$HOLE" $2)" --map "$(printf "$MAP" $2)" --region "$3" \
      --group "$p" -T $THREADS --ibd-groups "$p.ibd" > "$p.log"
  done
  { head -n 1 "$(ls "$5".part.[0-9][0-9][0-9].ibd | head -n 1)"
    for p in "$5".part.[0-9][0-9][0-9].ibd; do tail -n +2 "$p"; done; } > "$5"
  rm -f "$5".part.*
}

# 1. Autosomes, for the targets with two or more groups.
awk -F'\t' '{ n = 0; for (i = 2; i <= NF; i++) if ($i != "") n++ } n >= 2' "$ALLGROUPS" > "$OUT/min2.group"
if [ ! -s "$OUT/min2.group" ]; then
  echo "No target has two or more relative groups: nothing to merge, so the files of step1_cluster_relatives.sh stay as they are."
  exit 0
fi
for c in $(seq 1 22); do ibd_groups "$(printf "$BCF" chr$c)" chr$c chr$c "$OUT/min2.group" "$OUT/chr$c.groups.ibd"; done

# 2. chrX for every male target: a man's X is stored as two identical haplotypes, so a group that shares it is in state D.
awk -F'[\t ,]+' 'NR == FNR { if (FNR == 1) { sc = 0; for (i = 1; i <= NF; i++) if (tolower($i) == "sex") sc = i; if (sc) next; sc = 2 }
  if ($sc == "Male" || $sc == "M" || $sc == "XY" || $sc == "1") m[$1] = 1; next } ($1 in m)' "$SEX" "$ALLGROUPS" > "$OUT/men.group"
[ -s "$OUT/men.group" ] || { echo "no male targets: check the sex column of $SEX" >&2; exit 1; }
ibd_groups "$XBCF" chrX "$XREGION" "$OUT/men.group" "$OUT/chrX.men.groups.ibd"

# 3. mtDNA variant sharing for every target-relative pair (homoplasmic calls), if there are calls.
MT=()
if [ -s "$MTCALLS" ]; then
  Rscript src/mtdna_pairs.R --calls "$MTCALLS" --pairs "$PAIRS" --out "$OUT/mtdna_pairs.tsv"
  MT=(--mtdna "$OUT/mtdna_pairs.tsv")
else
  echo "No mtDNA calls ($MTCALLS): the side assignment uses the IBD overlap and chrX only."
fi

# 4. Side assignment, calibrated on the benchmark children; writes $OUT/sides.merged.group and the report
#    $OUT/sides.benchmark.txt.
Rscript src/assign_sides.R --groups "$ALLGROUPS" --ibd "$OUT/chr[0-9]*.groups.ibd" --map "$MAP" --pairs "$PAIRS" \
  --chrx "$OUT/chrX.men.groups.ibd" --sex "$SEX" ${MT[@]+"${MT[@]}"} --truth "$TRUTH" \
  --model-out "$OUT/sides.model.rds" --out "$OUT/sides"

# 5. Hand the merged groups to the later steps under the usual file names. The files of step1_cluster_relatives.sh are
#    copied to data/before_sides/ first, unless the files in place are the merged ones written by an earlier run.
if [ "$USE_MERGED" = 1 ]; then
  STD=(data/Relatives.group data/Relatives.male_targets.group data/benchmark/Relatives.benchmark.group
       data/benchmark/Relatives.benchmark.side)
  if ! { [ -s "$OUT/written.md5" ] && md5sum -c --status "$OUT/written.md5" 2> /dev/null; }; then
    mkdir -p data/before_sides
    for f in "${STD[@]}"; do if [ -e "$f" ]; then cp -p "$f" data/before_sides/; fi; done
  fi
  Rscript src/use_merged_groups.R --merged "$OUT/sides.merged.group" --men "$OUT/men.group" --truth "$TRUTH" --dir data
  md5sum "${STD[@]}" > "$OUT/written.md5"
fi
