#!/usr/bin/env Rscript
# Write the merged groups of the side step (assign_sides.R) under the file names that the later steps read, so that G1
# and G2 mean the same groups in the scaffold (step2_interchromosomal_phasing) and in the parental side inference
# (step3_parental_side_determination):
#   <dir>/Relatives.group                       every target: target <tab> G1=id;id <tab> G2=id (empty when one group),
#                                               the three columns that grouping.R writes
#   <dir>/Relatives.male_targets.group          the same lines for the male targets
#   <dir>/benchmark/Relatives.benchmark.group   benchmark children whose kept groups each sit on one known side, on
#   <dir>/benchmark/Relatives.benchmark.side    opposite sides when both are kept, as grouping.R requires; the side file
#                                               lists their relatives with the merged group labels
# step3_assign_sides.sh first keeps the files written by step1_cluster_relatives.sh in <dir>/before_sides/.
#
# Usage: Rscript use_merged_groups.R --merged sides.merged.group --men men.group --dir data
#          [--truth benchmark/Relatives.allgroups.benchmark.side]
#  --merged  assign_sides.R output: target <tab> G1=... [<tab> G2=...]
#  --men     file whose first tab-separated column lists the male targets (e.g. the step's men.group)
#  --truth   side of every relative of the benchmark children, with a header naming target, relative, side, target_sex,
#            relative_sex and degree (grouping.R writes it); without it the benchmark files are left as they are
suppressPackageStartupMessages(library(data.table))
opt <- list()
a <- commandArgs(trailingOnly = TRUE)
if (length(a) %% 2) stop('arguments come in --name value pairs')
for (i in seq_len(length(a) / 2)) opt[[sub('^--', '', a[2 * i - 1])]] <- a[2 * i]
for (v in c('merged', 'men', 'dir')) if (is.null(opt[[v]])) stop('missing --', v)

tok <- lapply(strsplit(readLines(opt$merged), '\t', fixed = TRUE), function(x) x[nzchar(x)])
tok <- tok[lengths(tok) >= 2]
if (!length(tok)) stop('no groups in ', opt$merged)
if (any(lengths(tok) > 3)) stop('a target has more than two groups in ', opt$merged)
target <- vapply(tok, `[`, '', 1)
if (anyDuplicated(target)) stop('a target appears twice in ', opt$merged)
g1 <- vapply(tok, `[`, '', 2)
g2 <- vapply(tok, function(x) if (length(x) == 3) x[3] else '', '')
if (!all(startsWith(g1, 'G1=')) || !all(g2 == '' | startsWith(g2, 'G2='))) stop('groups must be named G1 and G2 in ', opt$merged)
lines <- paste(target, g1, g2, sep = '\t')
writeLines(lines, file.path(opt$dir, 'Relatives.group'))
men <- unique(vapply(strsplit(readLines(opt$men), '\t', fixed = TRUE), `[`, '', 1))
male <- target %in% men
writeLines(lines[male], file.path(opt$dir, 'Relatives.male_targets.group'))
cat(sprintf('Relatives.group: %d targets, %d with two groups; Relatives.male_targets.group: %d targets\n',
            length(target), sum(g2 != ''), sum(male)))

if (!is.null(opt$truth)) {
  tr <- fread(opt$truth, colClasses = 'character')
  need <- c('target', 'relative', 'side', 'target_sex', 'relative_sex', 'degree')
  if (!all(need %in% names(tr))) stop('--truth needs columns ', paste(need, collapse = ', '))
  mem <- rbindlist(lapply(tok, function(x) data.table(target = x[1], group = sub('=.*$', '', x[-1]),
                                                      members = sub('^[^=]*=', '', x[-1]))))
  mem <- mem[, .(relative = strsplit(members, ';', fixed = TRUE)[[1]]), by = .(target, group)]
  # relatives of a group that the side step dropped have no merged group and leave the benchmark
  b <- merge(tr[side %in% c('maternal', 'paternal'), ..need], mem, by = c('target', 'relative'))
  gs <- b[, .(n_side = uniqueN(side), side = side[1]), by = .(target, group)]
  keep <- gs[, .(ok = all(n_side == 1) && (.N == 1 || uniqueN(side) == 2)), by = target][ok == TRUE, target]
  b <- b[target %in% keep, .(target, relative, group, side, target_sex, relative_sex, degree)]
  setorder(b, target, group, relative)
  dir.create(file.path(opt$dir, 'benchmark'), showWarnings = FALSE)
  write.table(b, file.path(opt$dir, 'benchmark', 'Relatives.benchmark.side'), quote = FALSE, col.names = TRUE,
              row.names = FALSE, sep = '\t')
  writeLines(lines[target %in% keep], file.path(opt$dir, 'benchmark', 'Relatives.benchmark.group'))
  cat(sprintf('Benchmark: %d children with sides known for their merged groups, of %d in --truth\n',
              length(keep), uniqueN(tr$target)))
}
