#!/usr/bin/env Rscript
# mtDNA variant sharing (MVS) for every target-relative pair, for the side step (assign_sides.R --mtdna).
#
# MVS = variants both people carry with the same dosage / variants either carries, as in
# step3_parental_side_determination/step2_mtDNA/src/mtdna_mvs.R, but for all pairs in one pass over the calls
# (the original re-reads the VCF for every pair). By default only homoplasmic calls (GT 1/1) are used: heteroplasmies
# (GT 0/1) can differ between relatives on the mother's side. A person without a passing call is missing.
#
# Inputs
#  --calls  non-reference calls, one per line, tab-separated, no header (plain or .gz), for example from
#           bcftools query -i 'GT="alt"' -f '[%SAMPLE\t%POS\t%REF\t%ALT\t%FILTER\t%GT\t%FT\n]' chrM.vcf.gz | gzip
#  --cols   names of the columns of --calls, comma-separated (default sample,pos,ref,alt,filter,gt,ft); other names are ignored
#  --pairs  target and relative in the first two columns, tab-separated with a header
#  --out    output: target, relative, n (variants either person carries), mtdna (MVS), tab-separated
# Options
#  --ft     genotype FT values that pass, comma-separated (default GT_PASS,PASS,.); the site FILTER must be PASS
#  --set    hom (GT 1/1 only, the default) or all (GT 0/1 counted as dosage 1 and 1/1 as 2)
suppressPackageStartupMessages(library(data.table))
opt <- list(cols = 'sample,pos,ref,alt,filter,gt,ft', ft = 'GT_PASS,PASS,.', set = 'hom')
a <- commandArgs(trailingOnly = TRUE)
if (length(a) %% 2) stop('arguments come in --name value pairs')
for (i in seq_len(length(a) / 2)) opt[[sub('^--', '', a[2 * i - 1])]] <- a[2 * i]
miss <- setdiff(c('calls', 'pairs', 'out'), names(opt))
if (length(miss)) stop('missing arguments: ', paste(miss, collapse = ', '))
if (!(opt$set %in% c('hom', 'all'))) stop('--set is hom or all')
cols <- strsplit(opt$cols, ',', fixed = TRUE)[[1]]
need <- c('sample', 'pos', 'ref', 'alt', 'filter', 'gt', 'ft')
if (!all(need %in% cols)) stop('--cols must name ', paste(need, collapse = ', '))

pr <- fread(opt$pairs, colClasses = 'character', select = 1:2)
setnames(pr, c('target', 'relative'))
pr <- unique(pr)
pr[, pid := .I]
ids <- unique(c(pr$target, pr$relative))

sel <- sort(match(need, cols))
mt <- if (grepl('\\.gz$', opt$calls)) {
  fread(cmd = paste('gzip -dc', shQuote(opt$calls)), header = FALSE, sep = '\t', colClasses = 'character', select = sel)
} else fread(opt$calls, header = FALSE, sep = '\t', colClasses = 'character', select = sel)
setnames(mt, cols[sel])
mask <- function(n) ifelse(n > 0 & n < 20, '<20', format(n, big.mark = ',', scientific = FALSE))   # small-count rule
cat(sprintf('calls: %s rows; most common FILTER and FT values:\n', mask(nrow(mt))))
print(head(mt[, .N, by = .(filter, ft)][order(-N)][, N := mask(N)], 6))
mt <- mt[filter == 'PASS' & ft %in% strsplit(opt$ft, ',', fixed = TRUE)[[1]] & sample %in% ids]
mt <- if (opt$set == 'hom') mt[gt == '1/1'] else mt[gt %in% c('0/1', '1/1')]
if (!nrow(mt)) stop('no passing calls for these people: check the FILTER and FT values above')
mt[, vid := .GRP, by = .(pos, ref, alt)]
cl <- unique(mt[, .(sample, vid, geno = ifelse(gt == '1/1', 2L, 1L))], by = c('sample', 'vid'))
rm(mt); invisible(gc())
nc <- cl[, .N, by = sample]
cat(sprintf('%s calls (%s) at %s variants; %s people, median %.0f calls each\n', format(nrow(cl), big.mark = ','), opt$set,
            format(uniqueN(cl$vid), big.mark = ','), format(nrow(nc), big.mark = ','), median(nc$N)))

# per pair: same = variants both carry with the same dosage; n = variants either carries
tv <- merge(pr[, .(pid, sample = target, rel = relative)], cl, by = 'sample', allow.cartesian = TRUE)
sh <- merge(tv[, .(pid, sample = rel, vid, g_t = geno)], cl, by = c('sample', 'vid'))[, .(both = .N, same = sum(geno == g_t)), by = pid]
r <- pr[, .(pid, target, relative, n_t = nc$N[match(target, nc$sample)], n_r = nc$N[match(relative, nc$sample)], both = 0L, same = 0L)]
r[sh, on = 'pid', `:=`(both = i.both, same = i.same)]
r[, n := n_t + n_r - both]
r[, mtdna := same / n]
fwrite(r[, .(target, relative, n, mtdna)], opt$out, sep = '\t', na = 'NA', quote = FALSE)
cat(sprintf('%s pairs, %s scored, %s with identical calls\n', format(nrow(r), big.mark = ','),
            format(sum(!is.na(r$mtdna)), big.mark = ','), format(sum(r$mtdna == 1, na.rm = TRUE), big.mark = ',')))
