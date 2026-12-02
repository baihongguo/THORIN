# Simulated inputs for pipeline/step1_surrogate_parents/src/assign_sides.R, with known sides.
# Usage: Rscript test/simulate_sides.R <out_dir>; then see test/test_assign_sides.sh
# Same-side groups share the parent's haplotype in different grandparental blocks, so they do not overlap;
# opposite-side groups overlap by chance. Phasing switch errors flip which haplotype is labelled hap0.
# A small rate of short chance segments on the wrong haplotype mimics the same-side overlaps seen in real data.
suppressPackageStartupMessages(library(data.table))
set.seed(11)
out <- commandArgs(trailingOnly = TRUE)[1]
dir.create(out, showWarnings = FALSE)
NT <- 3000; CHRLEN <- 150; NCHR <- 22
deg_share <- c(`2` = 1, `3` = 0.5, `4` = 0.25)   # IBD1 share of a relative, doubled for groups of several members

# genetic maps: 1 cM per Mb
for (c in 1:NCHR) {
  pos <- seq(1e5, CHRLEN * 1e6, by = 1e5)
  fwrite(data.table(pos = pos, chr = c, cM = pos / 1e6), sprintf('%s/chr%d.gmap.gz', out, c), sep = '\t')
}

targets <- sprintf('T%05d', 1:NT)
kk <- sample(1:4, NT, replace = TRUE, prob = c(0.40, 0.40, 0.15, 0.05))
G <- rbindlist(lapply(seq_len(NT), function(i) {
  k <- kk[i]
  side <- if (k == 1) sample(c('maternal', 'paternal'), 1) else if (k == 2) {
    if (runif(1) < 0.23) rep(sample(c('maternal', 'paternal'), 1), 2) else sample(c('maternal', 'paternal'))
  } else {
    if (runif(1) < 0.17) rep(sample(c('maternal', 'paternal'), 1), k) else {
      s <- sample(c('maternal', 'paternal'), k, replace = TRUE)
      if (length(unique(s)) == 1) s[k] <- setdiff(c('maternal', 'paternal'), s[1])
      s
    }
  }
  deg <- sort(sample(2:4, k, replace = TRUE, prob = c(0.2, 0.4, 0.4)))
  data.table(target = targets[i], group = paste0('G', 1:k), side = side, deg = deg,
             nmem = sample(1:3, k, replace = TRUE))
}))
G[, members := mapply(function(t, g, n) paste(sprintf('%s_%s_r%d', t, g, 1:n), collapse = ';'), target, group, nmem)]
G[, grandparent := (seq_len(.N) - 1L) %% 2L, by = .(target, side)]   # groups on one side alternate between its two grandparents

# group file (closest first), pairs with degrees, sex, truth for 40% of targets
writeLines(G[, paste0(target[1], '\t', paste0(group, '=', members, collapse = '\t')), by = target]$V1, file.path(out, 'groups.txt'))
M <- G[, .(relative = strsplit(members, ';')[[1]]), by = .(target, group, side, deg)]
fwrite(M[, .(target, relative, degree = c('', '2nd', '3rd', '4th')[deg])], file.path(out, 'pairs.tsv'), sep = '\t')
sex <- data.table(id = targets, sex = sample(c('Male', 'Female'), NT, replace = TRUE))
fwrite(sex, file.path(out, 'sex.tsv'), sep = '\t')
bench <- sample(targets, 0.4 * NT)
fwrite(M[target %in% bench, .(target, relative, side)], file.path(out, 'truth.tsv'), sep = '\t')

# autosomal IBD
segs <- list()
for (c in 1:NCHR) {
  rows <- list()
  for (t in unique(G$target)) {
    g <- G[target == t]
    # grandparental blocks of each parent's haplotype (switch every ~35 cM), and phase switch points (~40 cM apart)
    gp_breaks <- list(maternal = sort(runif(rpois(1, CHRLEN / 35), 0, CHRLEN)), paternal = sort(runif(rpois(1, CHRLEN / 35), 0, CHRLEN)))
    sw <- sort(runif(rpois(1, CHRLEN / 40), 0, CHRLEN))
    mat_hap_at <- function(x) (findInterval(x, sw) %% 2)          # maternal haplotype is hap0 before the first switch
    for (j in seq_len(nrow(g))) {
      n <- rpois(1, deg_share[[as.character(g$deg[j])]] * CHRLEN / 15)
      if (!n) next
      st <- runif(n, 0, CHRLEN - 3); ln <- pmin(rexp(n, 1 / 15) + 3, CHRLEN - st)
      blk <- findInterval(st + ln / 2, gp_breaks[[g$side[j]]]) %% 2
      keep <- blk == g$grandparent[j]                          # this group's grandparent passed on this stretch
      st <- st[keep]; ln <- ln[keep]
      if (!length(st)) next
      hap <- mat_hap_at(st + ln / 2); if (g$side[j] == 'paternal') hap <- 1 - hap
      rows[[length(rows) + 1]] <- data.table(CHR = paste0('chr', c), start = round(st * 1e6), end = round((st + ln) * 1e6),
                                             Prob = c('A', 'B')[hap + 1], length_CM = ln, target = t, group = g$group[j])
      if (runif(1) < 0.01) {   # rare short chance segment on the other haplotype
        s2 <- runif(1, 0, CHRLEN - 6)
        rows[[length(rows) + 1]] <- data.table(CHR = paste0('chr', c), start = round(s2 * 1e6), end = round((s2 + 4) * 1e6),
                                               Prob = c('B', 'A')[hap[1] + 1], length_CM = 4, target = t, group = g$group[j])
      }
    }
  }
  fwrite(rbindlist(rows), sprintf('%s/chr%d.groups.ibd', out, c), sep = '\t')
}

# chrX for men: maternal groups often share a long segment (D); paternal groups only short chance ones
pl <- c(`2` = 0.8, `3` = 0.5, `4` = 0.3)
X <- G[target %in% sex[sex == 'Male', id]]
X[, long := side == 'maternal' & runif(.N) < pl[as.character(deg)]]
X[, len := ifelse(long, runif(.N, 4, 60), ifelse(runif(.N) < 0.3, runif(.N, 0.5, 3), 0))]
fwrite(X[len > 0, .(CHR = 'chrX', start = 10e6, end = 10e6 + round(len * 1e6), Prob = 'D', length_CM = len, target, group)],
       file.path(out, 'chrX.groups.ibd'), sep = '\t')

# mtDNA variant sharing: identical for many maternal relatives and close to 1 for the rest (a new mutation, or a lost
# heteroplasmy); paternal relatives share what their haplogroups share, rarely all of it
pm <- c(`2` = 0.86, `3` = 0.55, `4` = 0.22)
M[, mtdna := ifelse(side == 'maternal', ifelse(runif(.N) < pm[as.character(deg)], 1, runif(.N, 0.85, 0.99)),
                    ifelse(runif(.N) < 0.01, 1, ifelse(runif(.N) < 0.15, runif(.N, 0.6, 0.98), runif(.N, 0, 0.6))))]
fwrite(M[, .(target, relative, mtdna)], file.path(out, 'mtdna.tsv'), sep = '\t')
cat('simulated', NT, 'targets\n')

