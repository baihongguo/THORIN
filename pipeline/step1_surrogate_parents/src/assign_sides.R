#!/usr/bin/env Rscript
# Assign each relative group of a target to a parental side before phasing, and merge the groups by side.
#
# THORIN's scaffold assumes one relative group per parent. Groups of relatives that are not related to each other
# can sit on the same side (for example the mother's maternal and paternal relatives), and with three or more groups
# the original grouping keeps only the closest relative. This step places every group on a side first, so that the
# scaffold gets at most two groups, one per parent, each holding all the relatives on that side.
#
# Evidence, all available before phasing:
#  overlap  Two groups on opposite sides share segments with different haplotypes of the target, so where both share
#           they overlap by chance. Two unrelated groups on the same side share only the haplotype from that parent,
#           which at each position comes from one grandparent, so they hardly overlap. The observed overlap on
#           different haplotypes is compared with its expectation for opposite sides, within strata of that expectation.
#           Phasing switch errors do not create such overlap: a switch swaps both haplotypes at once.
#  chrX     In men, a group that shares a long X segment (state D in a per-group chrX run) is on the mother's side.
#  mtDNA    The group's best mtDNA variant-sharing score with the target (homoplasmic calls, from mtdna_pairs.R), in bins.
#           An identical or nearly identical mtDNA points to the mother's side.
#  chrX and mtDNA are scored as P(observation | maternal, closest degree of the group) against P(observation | paternal),
#  pooled over degrees, as the group's relatives on the father's side share neither.
#
# Model: every assignment of the k groups to the two sides (2^k) is scored with a prior on all groups sharing one side,
# each group's chrX and mtDNA log-likelihood ratio (maternal against paternal) and each pair's overlap log-likelihood
# ratio (opposite against same side). The split with the highest posterior is used if its posterior reaches --min-post;
# otherwise the group whose placement is least certain is dropped and the rest are scored again. A two-group target
# with an uncertain split keeps only the closest group (--uncertain2 drop, the default) or both, as THORIN would
# (--uncertain2 keep). Keeping both puts them on opposite haplotypes: if they are on one side, the scaffold is wrong
# wherever the second group shares, whereas dropping it gives a smaller scaffold that is still right.
#
# Calibration: the log-likelihood ratios and the prior come from benchmark targets whose relatives' sides are known
# from genotyped parents (--truth). Each benchmark target is scored with tables that leave it out, and the report gives
# the accuracy of those scores. Tables can be saved (--model-out) and reused on another run without --truth (--model-in).
#
# Inputs
#  --groups   all groups per target, one line per target: target <tab> G1=id;id <tab> G2=id ..., closest group first
#             (grouping_rel with keep_all_groups=TRUE)
#  --ibd      THORIN --ibd-groups output for the autosomes: comma-separated files or quoted glob patterns
#  --map      genetic map path with %s for the CHR value of the IBD files, e.g. maps/%s.b38.gmap.gz (pos, chr, cM)
#  --pairs    target, relative, degree (2nd, 3rd or 4th), tab-separated with a header
#  --chrx     optional: THORIN --ibd-groups output on chrX for male targets; needs --sex: id first, then sex (Male/Female,
#             XY/XX or 1/2) in a column named sex (e.g. ID FID MID sex), or in the second column if none is named sex
#  --mtdna    optional: target, relative and mtdna (variant sharing, 1 = identical) columns, e.g. from mtdna_pairs.R;
#             --mt-col names another score column, --mt-bins sets the bins (upper edges, default 0.5,0.9,1: the last bin is 1)
#  --truth    optional: target, relative, side (maternal/paternal or mother/father; other values are ignored), with a header;
#             columns named target, relative and side are used wherever they are (as in
#             benchmark/Relatives.allgroups.benchmark.side from grouping.R), otherwise the first three columns
#  --out      output prefix
# Outputs
#  <out>.merged.group   at most two groups per target for THORIN --scaffold; G1 is the side holding the closest group
#  <out>.sides.tsv      per target: decision, posterior, groups on each side, chrX and mtDNA evidence that G1 is maternal
#  <out>.groups.tsv, <out>.pairs.tsv   per group and per pair of groups; <out>.benchmark.txt   accuracy on benchmark targets
suppressPackageStartupMessages(library(data.table))

# ---------------------------------------------------------------- options
opt <- list(min_seg = 3, min_post = 0.9, x_long = 3.4, mt_bins = '0.5,0.9,1', mt_col = 'mtdna', kmax = 12, uncertain2 = 'drop',
            par1_end = 2781479, par2_start = 155701383)
a <- commandArgs(trailingOnly = TRUE)
if (length(a) %% 2) stop('arguments come in --name value pairs')
for (i in seq_len(length(a) / 2)) opt[[gsub('-', '_', sub('^--', '', a[2 * i - 1]))]] <- a[2 * i]
for (v in c('min_seg', 'min_post', 'x_long', 'kmax', 'par1_end', 'par2_start')) opt[[v]] <- as.numeric(opt[[v]])
mt_breaks <- as.numeric(strsplit(opt$mt_bins, ',', fixed = TRUE)[[1]])
mt_labels <- c(sprintf('[%g,%g)', c(0, mt_breaks[-length(mt_breaks)]), mt_breaks), sprintf('>=%g', mt_breaks[length(mt_breaks)]))
miss <- setdiff(c('groups', 'ibd', 'map', 'pairs', 'out'), names(opt))
if (length(miss)) stop('missing arguments: ', paste(miss, collapse = ', '))
if (!is.null(opt$chrx) && is.null(opt$sex)) stop('--chrx needs --sex')
report <- character()
say <- function(...) { line <- sprintf(...); report <<- c(report, line); cat(line, '\n', sep = '') }
mask <- function(n) ifelse(n > 0 & n < 20, '<20', format(n, big.mark = ',', scientific = FALSE, trim = TRUE))   # small-count rule
pct <- function(x) if (length(x) < 20) 'not shown (n<20)' else sprintf('%.1f%%', 100 * mean(x))
jeff <- function(k, n, nb = 2) (k + 0.5) / (n + 0.5 * nb)
zero_na <- function(D, cols) for (v in cols) { set(D, j = v, value = as.numeric(D[[v]])); set(D, which(is.na(D[[v]])), v, 0) }
auc <- function(s, y) { r <- rank(s); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }

# ---------------------------------------------------------------- groups, degrees, truth
tok <- strsplit(readLines(opt$groups), '\t', fixed = TRUE)
G <- rbindlist(lapply(tok, function(x) {
  x <- x[nzchar(x)]
  if (length(x) < 2) return(NULL)
  data.table(target = x[1], group = sub('=.*$', '', x[-1]), members = sub('^[^=]*=', '', x[-1]))
}))
G[, gi := seq_len(.N), by = target]
G[, k := .N, by = target]
M <- G[, .(relative = strsplit(members, ';', fixed = TRUE)[[1]]), by = .(target, group)]
pr <- fread(opt$pairs, colClasses = 'character')
setnames(pr, 1:3, c('target', 'relative', 'degree'))
pr[, deg := as.integer(sub('[^0-9].*$', '', degree))]
M <- merge(M, unique(pr[, .(target, relative, deg)], by = c('target', 'relative')), by = c('target', 'relative'), all.x = TRUE)
G <- merge(G, M[, .(deg = if (all(is.na(deg))) 4L else min(deg, na.rm = TRUE)), by = .(target, group)],
           by = c('target', 'group'))
if (!is.null(opt$truth)) {
  tr <- fread(opt$truth, colClasses = 'character')
  if (all(c('target', 'relative', 'side') %in% names(tr))) tr <- tr[, .(target, relative, side)] else
    setnames(tr, 1:3, c('target', 'relative', 'side'))
  tr[, side := unname(c(maternal = 'maternal', mother = 'maternal', paternal = 'paternal', father = 'paternal')[tolower(side)])]
  gs <- merge(M[, .(target, group, relative)], tr[!is.na(side)], by = c('target', 'relative'))
  G <- merge(G, gs[, .(side = if (uniqueN(side) == 1) side[1] else NA_character_), by = .(target, group)],
             by = c('target', 'group'), all.x = TRUE)
} else G[, side := NA_character_]
G[, train := all(!is.na(side)), by = target]   # a target trains the tables only if every group has a clear side
setorder(G, target, gi)
say('Targets: %s; groups: %s; benchmark targets with every group on a known side: %s',
    mask(uniqueN(G$target)), mask(nrow(G)), mask(uniqueN(G[train == TRUE, target])))

# ---------------------------------------------------------------- overlap evidence
files <- unique(unlist(lapply(strsplit(opt$ibd, ',', fixed = TRUE)[[1]], Sys.glob)))
if (!length(files)) stop('no IBD files match --ibd')
shared <- list(); overl <- list(); L <- 0
for (f in files) {
  s <- fread(f, colClasses = list(character = c('CHR', 'target', 'group')))
  if (!nrow(s) || !(sub('^chr', '', s$CHR[1]) %in% as.character(1:22))) next   # autosomes only
  con <- gzfile(sprintf(opt$map, s$CHR[1]))   # plain or gzipped; base R, so R.utils is not needed
  mp <- fread(text = readLines(con), select = c(1, 3)); close(con)
  setnames(mp, c('pos', 'cM'))
  L <- L + diff(range(mp$cM))
  cm_at <- approxfun(mp$pos, mp$cM, rule = 2, ties = mean)
  s <- s[Prob %in% c('A', 'B') & length_CM >= opt$min_seg, .(target, group, hap = as.integer(Prob == 'B'), start, end, length_CM)]
  shared[[f]] <- s[, .(cm = sum(length_CM)), by = .(target, group)]
  x <- s[, .(target, group, hap, start, end)]
  setkey(x, target, start, end)
  o <- foverlaps(x, x, by.x = c('target', 'start', 'end'), by.y = c('target', 'start', 'end'), type = 'any', nomatch = NULL)
  o <- o[group < i.group]
  o[, `:=`(s0 = pmax(start, i.start), e0 = pmin(end, i.end))]
  o <- o[e0 > s0]
  o[, len := cm_at(e0) - cm_at(s0)]
  overl[[f]] <- o[, .(diff = sum(len[hap != i.hap]), same = sum(len[hap == i.hap])), by = .(target, g = group, h = i.group)]
  cat('read', f, '\n')
}
S <- rbindlist(shared)
S <- if (nrow(S)) S[, .(cm = sum(cm)), by = .(target, group)] else data.table(target = character(), group = character(), cm = numeric())
O <- rbindlist(overl)
O <- if (nrow(O)) O[, .(diff = sum(diff), same = sum(same)), by = .(target, g, h)] else
  data.table(target = character(), g = character(), h = character(), diff = numeric(), same = numeric())
G <- merge(G, S, by = c('target', 'group'), all.x = TRUE)
G[is.na(cm), cm := 0]
setorder(G, target, gi)
say('Autosome IBD files: %d; map length %.0f cM; segments of at least %g cM on one haplotype', length(shared), L, opt$min_seg)

P <- G[k >= 2, {
  cb <- combn(group, 2)
  data.table(g = pmin(cb[1, ], cb[2, ]), h = pmax(cb[1, ], cb[2, ]))
}, by = target]
P <- merge(P, G[, .(target, g = group, cm_g = cm, side_g = side, train)], by = c('target', 'g'))
P <- merge(P, G[, .(target, h = group, cm_h = cm, side_h = side)], by = c('target', 'h'))
P <- merge(P, O, by = c('target', 'g', 'h'), all.x = TRUE)
P[is.na(diff), `:=`(diff = 0, same = 0)]
P[, E := cm_g * cm_h / L]
P[, stratum := ifelse(E <= 0, 0L, findInterval(E, c(10, 40, 120)) + 1L)]
P[, bin := findInterval(ifelse(E > 0, diff / E, 0), c(0.05, 0.3, 0.7)) + 1L]
P[, truth_same := side_g == side_h]
NB <- 4L

# ---------------------------------------------------------------- calibration tables (leave one target out)
if (!is.null(opt$model_in)) {
  model <- readRDS(opt$model_in)
  P[, train := FALSE]; G[, train := FALSE]
} else {
  model <- list()
  model$cells <- P[train == TRUE & stratum > 0, .(k_same = sum(truth_same), k_opp = sum(!truth_same)), by = .(stratum, bin)]
  tk <- G[train == TRUE & k >= 2, .(k = k[1], allsame = uniqueN(side) == 1), by = target]
  model$prior <- c(k2 = jeff(sum(tk[k == 2, allsame]), nrow(tk[k == 2])), k3 = jeff(sum(tk[k >= 3, allsame]), nrow(tk[k >= 3])))
}
cells <- CJ(stratum = 1:4, bin = 1:NB)
cells <- merge(cells, model$cells, by = c('stratum', 'bin'), all.x = TRUE)
zero_na(cells, c('k_same', 'k_opp'))
cells[, `:=`(n_same = sum(k_same), n_opp = sum(k_opp)), by = stratum]
P <- merge(P, cells, by = c('stratum', 'bin'), all.x = TRUE)
own <- P[train == TRUE & stratum > 0, .(o_same = sum(truth_same), o_opp = sum(!truth_same)), by = .(target, stratum, bin)]
ownN <- own[, .(oN_same = sum(o_same), oN_opp = sum(o_opp)), by = .(target, stratum)]
P <- merge(P, own, by = c('target', 'stratum', 'bin'), all.x = TRUE)
P <- merge(P, ownN, by = c('target', 'stratum'), all.x = TRUE)
zero_na(P, c('k_same', 'k_opp', 'n_same', 'n_opp', 'o_same', 'o_opp', 'oN_same', 'oN_opp'))
P[, llr_opp := log(jeff(k_opp - o_opp, n_opp - oN_opp, NB)) - log(jeff(k_same - o_same, n_same - oN_same, NB))]
P[stratum == 0, llr_opp := 0]

side_llr <- function(D, name, K) {   # D: target, group, deg, bin (1..K), side, train. Log-likelihood ratio maternal against
  # paternal: P(bin | maternal, closest degree) against P(bin | paternal), pooled over degrees; Jeffreys prior; each benchmark
  # target is scored with counts that leave it out
  if (is.null(model[[name]]))
    model[[name]] <<- list(K = K, mat = D[train == TRUE & side == 'maternal', .(km = .N), by = .(deg, bin)],
                           pat = D[train == TRUE & side == 'paternal', .(kp = .N), by = bin])
  m <- model[[name]]
  om <- D[train == TRUE & side == 'maternal']; op <- D[train == TRUE & side == 'paternal']
  D <- merge(D, m$mat, by = c('deg', 'bin'), all.x = TRUE)
  D <- merge(D, m$mat[, .(nm = sum(km)), by = deg], by = 'deg', all.x = TRUE)
  D <- merge(D, m$pat, by = 'bin', all.x = TRUE)
  D[, np := sum(m$pat$kp)]
  D <- merge(D, om[, .(okm = .N), by = .(target, deg, bin)], by = c('target', 'deg', 'bin'), all.x = TRUE)
  D <- merge(D, om[, .(onm = .N), by = .(target, deg)], by = c('target', 'deg'), all.x = TRUE)
  D <- merge(D, op[, .(okp = .N), by = .(target, bin)], by = c('target', 'bin'), all.x = TRUE)
  D <- merge(D, op[, .(onp = .N), by = target], by = 'target', all.x = TRUE)
  zero_na(D, c('km', 'nm', 'kp', 'np', 'okm', 'onm', 'okp', 'onp'))
  D[, llr := log(jeff(km - okm, nm - onm, K)) - log(jeff(kp - okp, np - onp, K))]
  D[, .(target, group, llr)]
}
show_fit <- function(name, title, labels) {   # the fitted P(bin | side) behind side_llr
  m <- model[[name]]; K <- m$K
  row <- function(lab, b, k) {
    x <- tabulate(rep(b, k), K)
    p <- if (sum(x) >= 20) paste(sprintf('%7.3f', jeff(x, sum(x), K)), collapse = ' ') else '  (n<20)'
    say('    %-26s %10s  %s', lab, mask(sum(x)), p)
  }
  say('  %s: P(observation | side); columns: %s', title, paste(labels, collapse = ' | '))
  for (d in sort(unique(m$mat$deg))) row(sprintf('maternal, degree %d', d), m$mat[deg == d, bin], m$mat[deg == d, km])
  row('paternal, all degrees', m$pat$bin, m$pat$kp)
}
G[, `:=`(llr_x = 0, llr_mt = 0, has_x = FALSE, has_mt = FALSE)]
if (!is.null(opt$chrx)) {
  sx <- fread(opt$sex, colClasses = 'character')
  sc <- match('sex', tolower(names(sx)))
  if (is.na(sc)) sc <- 2L
  men <- sx[[1]][sx[[sc]] %in% c('Male', 'male', 'M', 'XY', '1')]
  if (!length(men)) stop('--sex: no men in column ', names(sx)[sc], ' (men are Male, M, XY or 1)')
  xa <- fread(opt$chrx, colClasses = list(character = c('CHR', 'target', 'group')))
  xl <- xa[Prob == 'D' & start > opt$par1_end & end < opt$par2_start, .(xmax = max(length_CM)), by = .(target, group)]
  X <- G[target %in% men & target %in% xa$target, .(target, group, deg, side, train)]
  if (!nrow(X)) stop('--chrx: no male target has chrX segments; was the chrX run given the male targets?')
  say('chrX: %s men in --sex; %s male targets with chrX segments', mask(length(men)), mask(uniqueN(X$target)))
  X <- merge(X, xl, by = c('target', 'group'), all.x = TRUE)
  X[, bin := 1L + as.integer(!is.na(xmax) & xmax >= opt$x_long)]
  G <- merge(G, side_llr(X, 'chrx', 2L)[, .(target, group, lx = llr)], by = c('target', 'group'), all.x = TRUE)
  G[!is.na(lx), `:=`(llr_x = lx, has_x = TRUE)][, lx := NULL]
}
if (!is.null(opt$mtdna)) {
  mt <- fread(opt$mtdna, colClasses = list(character = c('target', 'relative')))
  if (!(opt$mt_col %in% names(mt))) stop('--mtdna has no column ', opt$mt_col)
  mg <- merge(M[, .(target, group, relative, deg)], mt[, .(target, relative, mvs = as.numeric(get(opt$mt_col)))],
              by = c('target', 'relative'))
  # best score in the group, and the closest degree among the relatives with a score
  mg <- mg[!is.na(mvs), .(mvs = max(mvs), deg = if (all(is.na(deg))) 4L else min(deg, na.rm = TRUE)), by = .(target, group)]
  mg[, bin := findInterval(mvs, mt_breaks) + 1L]
  Dm <- merge(G[, .(target, group, side, train)], mg[, .(target, group, deg, bin)], by = c('target', 'group'))
  G <- merge(G, side_llr(Dm, 'mtdna', length(mt_breaks) + 1L)[, .(target, group, lm = llr)], by = c('target', 'group'), all.x = TRUE)
  G[!is.na(lm), `:=`(llr_mt = lm, has_mt = TRUE)][, lm := NULL]
}
G[, llr_side := llr_x + llr_mt]
if (!is.null(model$chrx) || !is.null(model$mtdna)) {
  say('Side evidence per group, from benchmark groups with a known side%s:', if (is.null(opt$model_in)) '' else ' (model read from file)')
  if (!is.null(model$chrx)) show_fit('chrx', 'chrX (men)', c('no long D segment', sprintf('D segment >= %g cM', opt$x_long)))
  if (!is.null(model$mtdna)) show_fit('mtdna', 'mtDNA, best score in the group', mt_labels)
  gb <- G[train == TRUE]
  if (nrow(gb) && uniqueN(gb$side) == 2) {
    a1 <- function(D, s) if (nrow(D) >= 20 && uniqueN(D$side) == 2) sprintf('%.3f (%s groups)', auc(D[[s]], D$side == 'maternal'), mask(nrow(D))) else 'n/a'
    say('  AUC maternal against paternal, each target left out: chrX %s; mtDNA %s; together, all groups %s',
        a1(gb[has_x == TRUE], 'llr_x'), a1(gb[has_mt == TRUE], 'llr_mt'), a1(gb, 'llr_side'))
  }
}
setorder(G, target, gi)
if (!is.null(opt$model_out)) saveRDS(model, opt$model_out)

# ---------------------------------------------------------------- the model over all splits
K <- min(opt$kmax, max(G$k))
bits <- lapply(seq_len(K), function(k) as.matrix(expand.grid(rep(list(0:1), k))))   # 1 = mother's side
canon <- lapply(seq_len(K), function(k) {   # each assignment's split, coded with the closest group on side 1
  B <- bits[[k]]; B[B[, 1] == 0, ] <- 1 - B[B[, 1] == 0, ]
  drop(B %*% 2^(0:(k - 1)))
})
score <- function(ls, lo, pis) {   # posterior over the 2^k assignments
  k <- length(ls); B <- bits[[k]]
  lp <- drop(B %*% ls)
  for (u in 1:(k - 1)) for (w in (u + 1):k) if (lo[u, w] != 0) lp <- lp + (B[, u] != B[, w]) * lo[u, w]
  allsame <- rowSums(B) %in% c(0, k)
  lp <- lp + log(ifelse(allsame, pis / 2, (1 - pis) / (2^k - 2)))
  p <- exp(lp - max(lp)); p / sum(p)
}
split_post <- function(p, k) tapply(p, canon[[k]], sum)
blocks <- function(code, k) ifelse((code %/% 2^(0:(k - 1))) %% 2 == 1, 1L, 2L)   # side 1 or 2 of each group

Pl <- split(P, by = 'target', keep.by = FALSE)
Gl <- split(G[k >= 2], by = 'target', keep.by = FALSE)
res <- vector('list', length(Gl)); bench <- vector('list', length(Gl))
for (t in seq_along(Gl)) {
  tg <- names(Gl)[t]; g <- Gl[[t]]; pp <- Pl[[tg]]
  k0 <- nrow(g); idx <- seq_len(min(k0, K))
  lo <- matrix(0, k0, k0, dimnames = list(g$group, g$group))
  lo[cbind(pp$g, pp$h)] <- pp$llr_opp
  lo[cbind(pp$h, pp$g)] <- pp$llr_opp
  pis <- if (k0 == 2) model$prior[['k2']] else model$prior[['k3']]
  p0 <- score(g$llr_side[idx], lo[idx, idx, drop = FALSE], pis)
  marg <- drop(p0 %*% bits[[length(idx)]])
  decision <- NA_character_; post <- NA_real_; code <- NA
  repeat {
    k <- length(idx)
    if (k == 1) { code <- 1; post <- 1; decision <- 'one_group_left'; break }
    p <- score(g$llr_side[idx], lo[idx, idx, drop = FALSE], pis)
    sp <- split_post(p, k); best <- as.numeric(names(sp)[which.max(sp)])
    if (max(sp) >= opt$min_post) {
      code <- best; post <- max(sp)
      decision <- if (all(blocks(code, k) == 1)) 'one_side' else 'two_sides'
      break
    }
    if (k == 2) {
      if (opt$uncertain2 == 'keep') { code <- 1; post <- sp[['1']]; decision <- 'uncertain_kept'; break }
      idx <- idx[1]; next
    }
    together <- sapply(2:k, function(u) sum(p[bits[[k]][, u] == bits[[k]][, 1]]))
    idx <- idx[-(1 + which.min(abs(together - 0.5)))]
  }
  side_of <- rep(NA_integer_, k0); side_of[idx] <- blocks(code, length(idx))
  llr_A <- sum(g$llr_side[side_of %in% 1]) - sum(g$llr_side[side_of %in% 2])
  res[[t]] <- data.table(target = tg, group = g$group, side_block = side_of, p_maternal = c(marg, rep(NA, k0 - length(marg))),
                         decision = decision, post = post, llr_A = llr_A)
  if (g$train[1]) {
    ts <- g$side; tcode <- sum((ts[idx] == ts[idx[1]]) * 2^(seq_along(idx) - 1))
    full_k <- min(k0, K); tfull <- sum((ts[1:full_k] == ts[1]) * 2^(0:(full_k - 1)))
    sp0 <- split_post(p0, full_k)
    bench[[t]] <- data.table(target = tg, k = k0, truth_allsame = uniqueN(ts) == 1,
                             p_allsame = if (k0 == 2) sp0[[as.character(2^full_k - 1)]] else NA_real_,
                             p_overlap = if (k0 == 2) split_post(score(c(0, 0), lo, pis), 2)[['3']] else NA_real_,
                             p_side = if (k0 == 2) split_post(score(g$llr_side, matrix(0, 2, 2), pis), 2)[['3']] else NA_real_,
                             map_right = as.numeric(names(sp0)[which.max(sp0)]) == tfull,
                             kept = length(idx), kept_right = code == tcode, decision = decision)
  }
}
R <- rbindlist(res)
single <- G[k == 1, .(target, group, side_block = 1L, p_maternal = plogis(llr_side), decision = 'single', post = 1, llr_A = llr_side)]
R <- rbind(single, R)
G <- merge(G, R[, .(target, group, side_block, p_maternal)], by = c('target', 'group'), all.x = TRUE)

# ---------------------------------------------------------------- outputs
mem <- G[!is.na(side_block), .(members = paste(members, collapse = ';')), by = .(target, side_block)]
setorder(mem, target, side_block)
mg_lines <- mem[, paste0(target[1], '\t', paste0('G', side_block, '=', members, collapse = '\t')), by = target]$V1
writeLines(mg_lines, paste0(opt$out, '.merged.group'))
sides <- R[, .(k = .N, decision = decision[1], post = post[1],
               side1 = paste(group[side_block %in% 1], collapse = ','), side2 = paste(group[side_block %in% 2], collapse = ','),
               dropped = paste(group[is.na(side_block)], collapse = ','), llr_G1_maternal = llr_A[1]), by = target]
sides[, p_G1_maternal := plogis(llr_G1_maternal)]
fwrite(sides, paste0(opt$out, '.sides.tsv'), sep = '\t')
fwrite(G[, .(target, group, gi, k, deg, cm, has_x, llr_x, has_mt, llr_mt, llr_side, side_block, p_maternal, truth = side)],
       paste0(opt$out, '.groups.tsv'), sep = '\t')
fwrite(P[, .(target, g, h, cm_g, cm_h, E, diff, same, stratum, bin, llr_opp, truth_same)], paste0(opt$out, '.pairs.tsv'), sep = '\t')

say('Decisions: %s', paste(sprintf('%s %s', names(table(sides$decision)), mask(as.integer(table(sides$decision)))), collapse = '; '))
say('Targets whose scaffold changes: %s (groups merged, or groups dropped)',
    mask(sides[decision %in% c('one_side', 'one_group_left') | (decision == 'two_sides' & k > 2) | nzchar(dropped), .N]))

# ---------------------------------------------------------------- accuracy on benchmark targets (left out)
Bn <- rbindlist(bench)
if (nrow(Bn)) {
  b2 <- Bn[k == 2]
  if (nrow(b2) && length(unique(b2$truth_allsame)) == 2) {
    say('Two groups: %s benchmark targets, %s with both groups on one side', mask(nrow(b2)), mask(sum(b2$truth_allsame)))
    say('  AUC for one side against opposite sides: overlap %.3f; chrX and mtDNA %.3f; both %.3f',
        auc(b2$p_overlap, b2$truth_allsame), auc(b2$p_side, b2$truth_allsame), auc(b2$p_allsame, b2$truth_allsame))
    hi <- b2[p_allsame >= 0.95]; lo <- b2[p_allsame <= 0.05]
    say('  Scored 0.95 or more: %s, of which %s one side; 0.05 or less: %s, of which %s one side',
        mask(nrow(hi)), pct(hi$truth_allsame), mask(nrow(lo)), pct(lo$truth_allsame))
    # one_group_left keeps only the closest group, which is right by construction; what matters is how many of those
    # pairs were on one side, so that keeping both as opposite sides would have been wrong
    dec <- b2[, .(n = .N, right = sum(kept_right), same = sum(truth_allsame)), keyby = decision]
    say('  Decisions: %s', paste(dec[, ifelse(decision == 'one_group_left',
                                              sprintf('%s %s (both groups on one side %s)', decision, mask(n), mask(same)),
                                              sprintf('%s %s (right %s)', decision, mask(n), mask(right)))], collapse = '; '))
  }
  b3 <- Bn[k >= 3]
  if (nrow(b3)) {
    say('Three or more groups: %s benchmark targets, %s with all groups on one side', mask(nrow(b3)), mask(sum(b3$truth_allsame)))
    say('  Best split right with all groups: %s', pct(b3$map_right))
    m <- b3[kept >= 2]   # a target left with one group is right by construction, so it is counted apart
    say('  After dropping uncertain groups: split right for %s of the %s that keep two or more; %s left with one group; groups kept %.2f of %.2f on average',
        pct(m$kept_right), mask(nrow(m)), mask(sum(b3$kept == 1)), mean(b3$kept), mean(b3$k))
  }
}
writeLines(report, paste0(opt$out, '.benchmark.txt'))
