########################################################################
#### cns_partner_load_partner_load.R -- how widespread is partner-specific    ####
#### DCV loading of synapses across the CNS?                          ####
########################################################################
# Inputs  data/derived/cns_partner_load/cns_partner_load_{partner,class,status}_{fafb,banc}.csv.gz (R/process/cns_partner_load_measure.R, O2),
#         data/derived/presynapse/presyn_pools_cohort.csv (cohort; dcv_rich_type TRUE), the earlier per-type
#         targeting table data/derived/presynapse/fafb_783_partner_targeting_by_celltype.csv (comparison only).
# Run     Rscript R/analysis/cns_partner_load_partner_load.R            (a few minutes)
# Outputs data/derived/cns_partner_load/cns_partner_load_{neuron_dispersion,type_targeting,class_by_neuron,class_summary,class_by_type,
#         polyady,cross_dataset,parity,old_vs_new}.csv and cns_partner_load_stats.txt (every number the report quotes).
#
# No positional null and no neuropil control (a network-level question): nothing positional is permuted or matched.
# Measurement: band-1 (<= 200 nm, active zone) mean count of own NP-DCVs per T-bar site, by partner CELL TYPE
#   (R/process/cns_partner_load_measure.R header). Band 2 (0.2-1 um, perisynaptic) analysed separately, never pooled.
# A CONNECTION = presynaptic neuron x compartment (axon / dendrite) x identified partner cell type, >= 10 T-bar sites.
#
# (1) NEURON LEVEL -- is the spread of a neuron's partner means larger than its own site-to-site variation predicts?
#     One-way ANOVA of site values on partner type within the neuron x compartment (>= 3 connections):
#     F = between-partner mean square / within-partner mean square, i.e. against the null in which partner labels are
#     exchangeable among the neuron's own sites (no position enters). Also tau, the between-partner SD of TRUE means by
#     moments, as CV = tau / mean, and the Poisson dispersion of partner sums (sum (S - n mu)^2 / (n mu) / (k - 1)) for
#     reference -- it exceeds 1 even with no partner effect because site counts are themselves over-dispersed.
# (2) TYPE LEVEL -- do copies of a presynaptic CELL TYPE load the same partners high and low?
#     y = log2((S + 0.5) / (n mu + 0.5)) per connection, mu = the neuron x compartment's band-1 mean over sites with >= 1
#     identified partner. Level = compartment:partner type, so axon and dendrite targets never share a level and the
#     axon/dendrite difference is centred out. Levels reached by >= 2 copies; >= 3 levels.
#     Kruskal-Wallis of y on level (as S11f; a pass means different copies agree), BH over types; one-way random-effects
#     ANOVA gives tau (log2 SD of true partner effects across copies), ICC, and a de-noised fold 2^(2 * 1.2816 * tau)
#     (the p10-p90 width of the true partner distribution), beside the raw p10-p90 fold of level means (S11's).
#     LEFT-RIGHT: Spearman of left vs right profiles (mean y per level over each side's copies), levels on both sides
#     (>= 5). CEILING: the same rho expected if every copy had the type's pooled profile, given each connection's site
#     count and its neuron's site variance (Gamma site sums, mean n mu m, variance n phi mu m, phi = the neuron x
#     compartment's variance-to-mean of site values); 200 draws. It is an UPPER bound (the pooled profile keeps some
#     noise); an EMPIRICAL-BAYES ceiling shrinks each level toward the type mean by its reliability
#     tau2 / (tau2 + MSW / copies) first, i.e. the agreement expected if the copy-reproducible part were the whole truth.
#     NULL: the same draws with a flat profile (m = 1) -> one-sided P of the observed rho as a z against the null draws'
#     mean and SD (it carries the pseudo-count bias of y, which a flat profile shares). Simulated for the
#     arms b1, b2, b1_single; the other arms use the analytic one-sided Spearman P and carry no ceiling.
# (3) CLASS LEVEL -- per neuron x compartment, sites contacting only class A vs only class B (same type vs other; sensory
#     vs non-sensory; DCV-rich vs DCV-poor partner type), >= 10 sites each.
# (4) POLYADY -- band-1 by partners per site (1, 2, 3+), partner polyady vs partner load, and (1)-(2) on single-partner
#     sites only (which also removes sites shared between partner types).
# (5) BANC -- the same code; cross-dataset joins on fafb_cell_type (BANC neurons pooled by it, as presyn_pools does).
suppressPackageStartupMessages({ library(data.table) })
IN <- Sys.getenv("F3R_CNS_IN", "data/derived/cns_partner_load"); OUT <- Sys.getenv("F3R_CNS_OUT", "data/derived/cns_partner_load")
DSETS <- strsplit(Sys.getenv("F3R_CNS_DATASETS", "fafb,banc"), ",")[[1]]
COHORT <- Sys.getenv("F3R_COHORT", "data/derived/presynapse/presyn_pools_cohort.csv")
MIN_SITES <- 10L; MIN_CONN_NEURON <- 3L; MIN_COPIES <- 2L; MIN_LEVELS <- 3L; MIN_SHARED_LR <- 5L; MIN_CLASS_SITES <- 10L
NSIM <- 200L; SIM_ARMS <- c("b1", "b2", "b1_single"); PC <- 0.5; Z90 <- stats::qnorm(0.9)
set.seed(20261108)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
STATS <- file.path(OUT, "cns_partner_load_stats.txt")
cat(sprintf("cns_partner_load_partner_load.R  %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S")), file = STATS)
say <- function(...) { s <- sprintf(...); cat(s, "\n", sep = "", file = STATS, append = TRUE); message(s) }
bh <- function(p) stats::p.adjust(p, "BH")
pool <- function(x) sub("_[a-z]$", "", x)
fmtp <- function(p) formatC(p, format = "g", digits = 2)

co <- data.table::fread(COHORT, colClasses = c(id = "character"))[dcv_rich_type == TRUE]
co[, fafb_type := pool(fafb_cell_type)]
mode1 <- function(v) { v <- v[!is.na(v) & nzchar(v)]; if (!length(v)) NA_character_ else names(sort(table(v), decreasing = TRUE))[1] }
type_sc <- co[, .(super_class = mode1(super_class), n_cohort = .N), by = .(dataset, cell_type)]

ARMS <- list(b1 = c("s_b1", "ss_b1", "all"), b1_single = c("s_b1", "ss_b1", "1"), b2 = c("s_b2", "ss_b2", "all"),
             b1_thin = c("s_b1t", "ss_b1t", "all"), occ = c("s_occ", "s_occ", "all"),
             b100 = c("s_b100", NA, "all"), b300 = c("s_b300", NA, "all"), b1_multi = c("s_b1", "ss_b1", "multi"))
arm_rows <- function(d, pb) if (pb == "all") d else if (pb == "multi") d[pbin != "1"] else d[pbin == pb]

# connections (identified partners) and the neuron x compartment reference over sites with >= 1 identified partner
conn_of <- function(P, arm) {
  a <- ARMS[[arm]]; d <- arm_rows(P, a[3])
  d <- d[, .(n = sum(n_sites), S = sum(get(a[1])), SS = if (is.na(a[2])) NA_real_ else sum(get(a[2])),
             npart = sum(s_npart)), by = .(pre, comp, key)]
  ref <- d[key == "__IDENT__", .(pre, comp, n_ref = n, mu = S / n, phi = (SS - S^2 / n) / pmax(n - 1, 1) / pmax(S / n, 1e-9))]
  d <- d[!grepl("^__", key)]
  d <- ref[d, on = .(pre, comp)]
  d
}

# ------------------------------------------------------------------------------------------------- (1) neuron level
neuron_disp <- function(cn) {
  x <- cn[n >= MIN_SITES]
  x[, k := .N, by = .(pre, comp)]
  x <- x[k >= MIN_CONN_NEURON]
  x[, {
    N <- sum(n); m <- S / n; g <- sum(S) / N
    ssb <- sum(n * (m - g)^2); ssw <- sum(SS - S^2 / n)
    msb <- ssb / (k[1] - 1); msw <- ssw / (N - k[1])
    f_stat <- if (msw > 0) msb / msw else NA_real_
    n0 <- (N - sum(n^2) / N) / (k[1] - 1); tau2 <- max(0, (msb - msw) / n0)
    q <- if (g > 0) stats::quantile(m / g, c(0.1, 0.9), names = FALSE) else c(NA_real_, NA_real_)
    .(k = k[1], n_sites = N, mean = g, F = f_stat, p = if (is.finite(f_stat)) stats::pf(f_stat, k[1] - 1, N - k[1], lower.tail = FALSE) else NA_real_,
      cv_true = if (g > 0) sqrt(tau2) / g else NA_real_, disp_poisson = if (g > 0) sum((S - n * g)^2 / (n * g)) / (k[1] - 1) else NA_real_,
      site_vmr = if (g > 0) msw / g else NA_real_, fold_p10_p90 = if (isTRUE(q[1] > 0)) q[2] / q[1] else NA_real_)
  }, by = .(pre, comp)]
}

# --------------------------------------------------------------------------------------------------- (2) type level
type_target <- function(cn, typemap, sides, arm) {
  x <- cn[n >= MIN_SITES & is.finite(mu)]
  x[, ptype := typemap[pre]][, side := sides[pre]]
  x <- x[!is.na(ptype)]
  x[, y := log2((S + PC) / (n * mu + PC))][, level := paste(comp, key, sep = ":")]
  x[, ncopy := data.table::uniqueN(pre), by = .(ptype, level)]
  x <- x[ncopy >= MIN_COPIES]
  res <- x[, {
    lv <- unique(level); nn <- data.table::uniqueN(pre)
    if (length(lv) < MIN_LEVELS || nn < MIN_COPIES) NULL else {
      kw <- tryCatch(stats::kruskal.test(y, factor(level)), error = function(e) NULL)
      # random-effects ANOVA on y
      lm_ <- .SD[, .(c = .N, my = mean(y), ssw = sum((y - mean(y))^2)), by = level]
      N <- sum(lm_$c); K <- nrow(lm_); g <- sum(lm_$c * lm_$my) / N
      msb <- sum(lm_$c * (lm_$my - g)^2) / (K - 1); msw <- sum(lm_$ssw) / (N - K)
      n0 <- (N - sum(lm_$c^2) / N) / (K - 1); tau2 <- max(0, (msb - msw) / n0)
      qq <- stats::quantile(lm_$my, c(0.1, 0.9), names = FALSE)
      top <- lm_$level[which.max(lm_$my)]; bot <- lm_$level[which.min(lm_$my)]
      # left-right
      sd_ <- .SD[side %in% c("left", "right"), .(my = mean(y)), by = .(level, side)]
      w <- data.table::dcast(sd_, level ~ side, value.var = "my")
      lr_ok <- all(c("left", "right") %in% names(w)) && sum(stats::complete.cases(w)) >= MIN_SHARED_LR
      rho <- p_lr <- ceil_med <- ceil_lo <- ceil_hi <- p_null <- ceil_eb <- null_mean <- null_sd <- NA_real_; nsh <- 0L
      if (lr_ok) {
        w <- w[stats::complete.cases(w)]; nsh <- nrow(w)
        rho <- suppressWarnings(stats::cor(w$left, w$right, method = "spearman"))
        p_lr <- suppressWarnings(stats::cor.test(w$left, w$right, method = "spearman", alternative = "greater", exact = FALSE)$p.value)
        # simulation: connections on the shared levels, from left/right copies
        cc <- .SD[side %in% c("left", "right") & level %in% w$level]
        truth <- 2^lm_$my[match(cc$level, lm_$level)]
        phi <- pmax(cc$phi, 1e-3); phi[!is.finite(phi)] <- 1
        sim_rho <- function(m) {
          E <- cc$n * cc$mu * m
          vapply(seq_len(NSIM), function(i) {
            Ss <- stats::rgamma(length(E), shape = pmax(E / phi, 1e-6), scale = phi)
            ys <- log2((Ss + PC) / (cc$n * cc$mu + PC))
            a <- tapply(ys[cc$side == "left"], cc$level[cc$side == "left"], mean)
            b <- tapply(ys[cc$side == "right"], cc$level[cc$side == "right"], mean)
            l <- intersect(names(a), names(b))
            suppressWarnings(stats::cor(a[l], b[l], method = "spearman"))
          }, 0)
        }
        # empirical-Bayes truth: each level mean shrunk toward the type mean by its reliability tau2 / (tau2 + msw / c)
        rl <- if (tau2 > 0) tau2 / (tau2 + msw / lm_$c) else rep(0, nrow(lm_))
        truth_eb <- 2^((g + rl * (lm_$my - g))[match(cc$level, lm_$level)])
        if (!arm %in% SIM_ARMS) { cs <- ns <- es <- NA_real_ } else { cs <- sim_rho(truth); ns <- sim_rho(rep(1, length(truth))); es <- sim_rho(truth_eb) }
        ceil_eb <- stats::median(es, na.rm = TRUE)
        ceil_med <- stats::median(cs, na.rm = TRUE); ceil_lo <- stats::quantile(cs, 0.05, na.rm = TRUE, names = FALSE)
        ceil_hi <- stats::quantile(cs, 0.95, na.rm = TRUE, names = FALSE)
        if (arm %in% SIM_ARMS) {
          null_mean <- mean(ns, na.rm = TRUE); null_sd <- stats::sd(ns, na.rm = TRUE)
          # z against the type's own simulated null (resolution beyond 1 / NSIM, which a rank P cannot give BH)
          p_null <- if (isTRUE(null_sd > 0)) stats::pnorm((rho - null_mean) / null_sd, lower.tail = FALSE) else NA_real_
        } else p_null <- p_lr
      }
      .(arm = arm, n_copies = nn, n_left = data.table::uniqueN(pre[side == "left"]),
        n_right = data.table::uniqueN(pre[side == "right"]), n_levels = K, n_conn = N, n_sites = sum(n),
        kw_H = if (is.null(kw)) NA_real_ else unname(kw$statistic), kw_p = if (is.null(kw)) NA_real_ else kw$p.value,
        F_p = if (msw > 0) stats::pf(msb / msw, K - 1, N - K, lower.tail = FALSE) else NA_real_,
        tau_log2 = sqrt(tau2), icc = if ((tau2 + msw) > 0) tau2 / (tau2 + msw) else NA_real_,
        fold_raw_p10_p90 = 2^(qq[2] - qq[1]), fold_true_p10_p90 = 2^(2 * Z90 * sqrt(tau2)),
        top_level = top, bottom_level = bot, n_shared_lr = nsh, rho_lr = rho, p_lr_spearman = p_lr,
        ceiling_rho = ceil_med, ceiling_lo = ceil_lo, ceiling_hi = ceil_hi, ceiling_eb_rho = ceil_eb, null_mean_rho = null_mean, null_sd_rho = null_sd, p_lr_null = p_null)
    }
  }, by = ptype]
  if (nrow(res)) { res[, kw_q := bh(kw_p)]; res[, lr_q := bh(p_lr_null)] }
  res
}

# --------------------------------------------------------------------------------------------------- (3) class level
class_contrast <- function(Cl, arm_pb = "all") {
  d <- arm_rows(Cl, arm_pb)[, .(n = sum(n_sites), S = sum(s_b1), S2 = sum(s_b2)), by = .(pre, comp, family, value)]
  A <- c(same_type = "same_only", sensory = "sensory_only", dcv_rich = "rich_only")
  B <- c(same_type = "other_only", sensory = "nonsensory_only", dcv_rich = "poor_only")
  rbindlist(lapply(names(A), function(f) {
    a <- d[family == f & value == A[f]]; b <- d[family == f & value == B[f]]
    m <- merge(a[, .(pre, comp, nA = n, SA = S, S2A = S2)], b[, .(pre, comp, nB = n, SB = S, S2B = S2)], by = c("pre", "comp"))
    m <- m[nA >= MIN_CLASS_SITES & nB >= MIN_CLASS_SITES]
    m[, `:=`(family = f, y_b1 = log2(((SA + PC) / nA) / ((SB + PC) / nB)), y_b2 = log2(((S2A + PC) / nA) / ((S2B + PC) / nB)))]
    m
  }))
}
boot_fold <- function(m, col_a = "SA", col_b = "SB", R = 1000L) {
  f <- function(i) (sum(m[[col_a]][i]) / sum(m$nA[i])) / (sum(m[[col_b]][i]) / sum(m$nB[i]))
  est <- f(seq_len(nrow(m)))
  bs <- vapply(seq_len(R), function(r) f(sample.int(nrow(m), replace = TRUE)), 0)
  c(est = est, lo = stats::quantile(bs, 0.025, names = FALSE), hi = stats::quantile(bs, 0.975, names = FALSE))
}

# ===================================================================================================== run per dataset
ND <- list(); TT <- list(); CB <- list(); CS <- list(); CT <- list(); PO <- list(); PAR <- list(); CONN <- list()
for (ds in DSETS) {
  rd <- function(nm) data.table::fread(file.path(IN, sprintf("cns_partner_load_%s_%s.csv.gz", nm, ds)), colClasses = c(pre = "character"),
                                       na.strings = c("", "NA"))
  P <- rd("partner"); Cl <- rd("class"); St <- rd("status")
  P[, pbin := as.character(pbin)]; Cl[, pbin := as.character(pbin)]
  cods <- co[dataset == ds]
  typemap <- setNames(cods$cell_type, cods$id); sides <- setNames(cods$side, cods$id)
  say("\n==================== %s ====================", toupper(ds))
  ok <- St[status == "ok"]
  say("cohort neurons (DCV-rich cell types, >= 100 NP-DCVs): %d in %d cell types; measured (>= 20 presynapse rows, >= 1 NP-DCV): %d; status: %s",
      nrow(cods), data.table::uniqueN(cods$cell_type), nrow(ok), paste(names(table(St$status)), table(St$status), collapse = "; "))
  # parity rows
  allr <- P[key == "__ALL__", .(n = sum(n_sites), rows = sum(n_rows), b1 = sum(s_b1), b2 = sum(s_b2), occ = sum(s_occ), np = sum(s_npart)), by = .(pre)]
  pb1 <- P[key == "__ALL__", .(n = sum(n_sites)), by = .(pre, pbin)][, share := n / sum(n), by = pre]
  PAR[[ds]] <- data.table(dataset = ds, neurons_measured = nrow(ok), types_measured = data.table::uniqueN(typemap[ok$pre]),
    median_rows_per_neuron = stats::median(ok$n_rows), median_sites_axon_dend = stats::median(allr$n),
    rows_per_site = sum(allr$rows) / sum(allr$n), mean_partners_per_site = sum(allr$np) / sum(allr$n),
    share_single_partner_sites = sum(pb1[pbin == "1"]$n) / sum(pb1$n),
    share_rows_identified = stats::weighted.mean(ok$share_rows_ident, ok$n_rows),
    band1_per_site = sum(allr$b1) / sum(allr$n), band1_occupancy = sum(allr$occ) / sum(allr$n),
    band2_per_site = sum(allr$b2) / sum(allr$n), share_sites_band_truncated = stats::weighted.mean(ok$share_trunc, ok$n_sites))
  say("parity: %s", paste(names(PAR[[ds]]), unlist(lapply(PAR[[ds]], function(v) if (is.numeric(v)) signif(v, 4) else v)), sep = " = ", collapse = "; "))
  # (0) how uneven is loading across a neuron's own sites, against Poisson placement at the neuron's own mean?
  #     Per neuron x compartment (>= 20 sites): variance-to-mean ratio of site band-1 values (Poisson = 1) and the observed
  #     share of loaded sites against 1 - exp(-mean). Site values are means over a site's rows, which can only LOWER the
  #     ratio slightly (rows of one site share their DCVs). No position enters.
  v0 <- P[key == "__ALL__", .(n = sum(n_sites), S = sum(s_b1), SS = sum(ss_b1), O = sum(s_occ), S2 = sum(s_b2), SS2 = sum(ss_b2)), by = .(pre, comp)][n >= 20]
  v0[, `:=`(mean = S / n, vmr = ((SS - S^2 / n) / (n - 1)) / (S / n), occ = O / n, occ_pois = 1 - exp(-S / n),
            vmr2 = ((SS2 - S2^2 / n) / (n - 1)) / (S2 / n))]
  v0 <- v0[is.finite(vmr)]
  v0[, `:=`(dataset = ds, cell_type = typemap[pre])]
  PO[[paste(ds, "vmr")]] <- v0
  for (cp in c("axon", "dendrite")) {
    z <- v0[comp == cp]
    say("(0) %s %s: %d neuron x comps (>= 20 sites). Band-1 per site median %.3f; site variance/mean median %.2f [IQR %.2f-%.2f], > 1.5 in %.1f%%, > 2 in %.1f%%; loaded share median %.3f vs Poisson-predicted %.3f (Spearman across neurons %.3f; median obs - pred %.3f). Band-2 variance/mean median %.1f",
        ds, cp, nrow(z), stats::median(z$mean), stats::median(z$vmr), stats::quantile(z$vmr, 0.25), stats::quantile(z$vmr, 0.75),
        100 * mean(z$vmr > 1.5), 100 * mean(z$vmr > 2), stats::median(z$occ), stats::median(z$occ_pois),
        suppressWarnings(stats::cor(z$occ, z$occ_pois, method = "spearman")), stats::median(z$occ - z$occ_pois), stats::median(z$vmr2, na.rm = TRUE))
  }

  # (1) neuron level, arms with site variances
  for (arm in c("b1", "b1_single", "b1_multi", "b2", "b1_thin", "occ")) {
    cn <- conn_of(P, arm)
    if (arm == "b1") CONN[[ds]] <- cn
    nd <- neuron_disp(cn); if (!nrow(nd)) next
    nd[, q := bh(p)]; nd[, `:=`(dataset = ds, arm = arm)]
    ND[[paste(ds, arm)]] <- nd
    for (cp in c("axon", "dendrite")) {
      z <- nd[comp == cp & is.finite(nd$F)]
      say("(1) %s %s %s: %d neuron x compartments (>= %d partner types with >= %d sites); median F %.2f; F > 1 in %.1f%%; BH q < 0.05 in %.1f%%; median true CV of partner means %.3f; median fold p10-p90 %.2f; median Poisson dispersion %.2f; median site variance/mean %.2f",
          ds, arm, cp, nrow(z), MIN_CONN_NEURON, MIN_SITES, stats::median(z$F), 100 * mean(z$F > 1), 100 * mean(z$q < 0.05),
          stats::median(z$cv_true, na.rm = TRUE), stats::median(z$fold_p10_p90, na.rm = TRUE),
          stats::median(z$disp_poisson, na.rm = TRUE), stats::median(z$site_vmr, na.rm = TRUE))
    }
  }
  # (2) type level, native cell types; BANC also by fafb_cell_type for the cross-dataset join
  tmaps <- list(native = typemap)
  if (ds == "banc") tmaps$fafb_type <- setNames(ifelse(is.na(cods$fafb_type) | cods$fafb_type == "", NA, cods$fafb_type), cods$id)
  for (tk in names(tmaps)) for (arm in c("b1", "b1_single", "b1_multi", "b2", "b1_thin", "occ", "b100", "b300")) {
    if (tk == "fafb_type" && !arm %in% c("b1", "b2")) next
    cn <- if (arm == "b1") CONN[[ds]] else conn_of(P, arm)
    tt <- type_target(cn, tmaps[[tk]], sides, arm)
    if (!nrow(tt)) next
    tt[, `:=`(dataset = ds, type_key = tk)]
    tt <- type_sc[dataset == ds][tt, on = .(cell_type = ptype)]
    TT[[paste(ds, tk, arm)]] <- tt
    if (tk == "native") {
      lr <- tt[is.finite(rho_lr)]
      rep_ <- tt[kw_q < 0.05 & (is.na(rho_lr) | (lr_q < 0.05))]
      say("(2) %s %s: %d testable cell types (>= %d copies, >= %d levels each reached by >= 2 copies); KW BH q < 0.05: %d (%.1f%%); of those with >= 5 copies: %d. Median de-noised fold p10-p90 %.2f (all), %.2f (q < 0.05); median raw fold %.2f; median ICC %.3f",
          ds, arm, nrow(tt), MIN_COPIES, MIN_LEVELS, sum(tt$kw_q < 0.05, na.rm = TRUE), 100 * mean(tt$kw_q < 0.05, na.rm = TRUE),
          sum(tt$kw_q < 0.05 & tt$n_copies >= 5, na.rm = TRUE), stats::median(tt$fold_true_p10_p90),
          stats::median(tt[kw_q < 0.05]$fold_true_p10_p90), stats::median(tt$fold_raw_p10_p90), stats::median(tt$icc, na.rm = TRUE))
      if (nrow(lr)) say("(2) %s %s left-right: %d types with >= %d shared levels; median rho %.3f (ceiling median %.3f; empirical-Bayes ceiling median %.3f); sum rho / sum ceiling %.2f; rho > 0 in %.1f%%; null-sim P < 0.05 in %d (%.1f%%), BH q < 0.05 in %d; KW q < 0.05 AND L-R q < 0.05: %d",
          ds, arm, nrow(lr), MIN_SHARED_LR, stats::median(lr$rho_lr), stats::median(lr$ceiling_rho, na.rm = TRUE), stats::median(lr$ceiling_eb_rho, na.rm = TRUE),
          sum(lr$rho_lr) / sum(lr$ceiling_rho, na.rm = TRUE), 100 * mean(lr$rho_lr > 0), sum(lr$p_lr_null < 0.05),
          100 * mean(lr$p_lr_null < 0.05), sum(lr$lr_q < 0.05), sum(lr$kw_q < 0.05 & lr$lr_q < 0.05, na.rm = TRUE))
      if (nrow(lr) && arm %in% SIM_ARMS) {
        dlt <- lr$rho_lr - lr$null_mean_rho
        say("(2) %s %s CNS-wide left-right: mean observed rho %.3f vs mean null centre %.3f (mean excess %.3f); excess > 0 in %.1f%% of %d types; Wilcoxon signed-rank P %s; mean upper ceiling %.3f, mean empirical-Bayes ceiling %.3f",
            ds, arm, mean(lr$rho_lr), mean(lr$null_mean_rho, na.rm = TRUE), mean(dlt, na.rm = TRUE), 100 * mean(dlt > 0, na.rm = TRUE), sum(is.finite(dlt)),
            fmtp(suppressWarnings(stats::wilcox.test(dlt, mu = 0)$p.value)), mean(lr$ceiling_rho, na.rm = TRUE), mean(lr$ceiling_eb_rho, na.rm = TRUE))
      }
    }
  }
  # by super class, primary arm
  tt <- TT[[paste(ds, "native b1")]]
  if (!is.null(tt)) {
  bysc <- tt[, .(types = .N, kw_sig = sum(kw_q < 0.05), lr_testable = sum(is.finite(rho_lr)),
                 lr_sig = sum(lr_q < 0.05, na.rm = TRUE), both = sum(kw_q < 0.05 & lr_q < 0.05, na.rm = TRUE),
                 median_rho_lr = stats::median(rho_lr, na.rm = TRUE), median_ceiling = stats::median(ceiling_rho, na.rm = TRUE),
                 median_fold_true = stats::median(fold_true_p10_p90)), by = super_class][order(-types)]
  for (i in seq_len(nrow(bysc))) say("(2) %s by super class: %s", ds, paste(names(bysc), unlist(lapply(bysc[i], function(v) if (is.numeric(v)) signif(v, 3) else v)), sep = "=", collapse = " "))
  top <- tt[kw_q < 0.05][order(kw_p)][1:min(.N, 25)]
  say("(2) %s top types by KW: %s", ds, paste(sprintf("%s (n=%d, q=%s, fold %.2f, L-R rho %s/ceil %s, top %s)", top$cell_type, top$n_copies, fmtp(top$kw_q), top$fold_true_p10_p90,
      ifelse(is.finite(top$rho_lr), sprintf("%.2f", top$rho_lr), "NA"), ifelse(is.finite(top$ceiling_rho), sprintf("%.2f", top$ceiling_rho), "NA"), top$top_level), collapse = "; "))
  }

  # (3) class level
  for (pb in c("all", "1", "multi")) {
    m <- class_contrast(Cl, pb); if (!nrow(m)) next
    m[, `:=`(dataset = ds, pbin = pb, cell_type = typemap[pre], side = sides[pre])]
    CB[[paste(ds, pb)]] <- m
    for (f in unique(m$family)) {
      z <- m[family == f]
      bf <- boot_fold(z); bf2 <- boot_fold(z, "S2A", "S2B")
      wt <- suppressWarnings(stats::wilcox.test(z$y_b1, mu = 0)$p.value)
      # per type
      zt <- z[, .(n = .N, med = stats::median(y_b1), p = if (.N >= 3) suppressWarnings(stats::wilcox.test(y_b1, mu = 0)$p.value) else NA_real_,
                  med_l = stats::median(y_b1[side == "left"]), med_r = stats::median(y_b1[side == "right"])), by = cell_type]
      zt[, q := bh(p)]
      lrok <- zt[is.finite(med_l) & is.finite(med_r)]
      lr <- if (nrow(lrok) >= 5) stats::cor.test(lrok$med_l, lrok$med_r, method = "spearman", exact = FALSE) else NULL
      CS[[paste(ds, pb, f)]] <- data.table(dataset = ds, pbin = pb, family = f, n_neuron_comps = nrow(z), n_neurons = data.table::uniqueN(z$pre),
        n_types = nrow(zt), pooled_fold_b1 = bf["est"], lo = bf["lo"], hi = bf["hi"], pooled_fold_b2 = bf2["est"], b2_lo = bf2["lo"], b2_hi = bf2["hi"],
        median_log2_b1 = stats::median(z$y_b1), share_neurons_A_higher = mean(z$y_b1 > 0), wilcox_p = wt,
        types_testable = sum(is.finite(zt$p)), types_q05 = sum(zt$q < 0.05, na.rm = TRUE),
        types_q05_A_higher = sum(zt$q < 0.05 & zt$med > 0, na.rm = TRUE), types_A_higher = mean(zt$med > 0),
        lr_types = nrow(lrok), lr_rho = if (is.null(lr)) NA_real_ else unname(lr$estimate), lr_p = if (is.null(lr)) NA_real_ else lr$p.value)
      zt[, `:=`(dataset = ds, pbin = pb, family = f)]; CT[[paste(ds, pb, f)]] <- zt
      x <- CS[[paste(ds, pb, f)]]
      say("(3) %s %s sites=%s: %d neuron x comps (%d neurons, %d types). Pooled band-1 fold A/B %.2f [%.2f-%.2f]; band-2 %.2f [%.2f-%.2f]; median neuron log2 %.3f, A higher in %.1f%%, Wilcoxon P %s; types (>= 3 neurons) %d, BH q < 0.05 %d (%d with A higher); types with A higher %.1f%%; L-R type rho %s over %d types (P %s)",
          ds, f, pb, x$n_neuron_comps, x$n_neurons, x$n_types, x$pooled_fold_b1, x$lo, x$hi, x$pooled_fold_b2, x$b2_lo, x$b2_hi, x$median_log2_b1,
          100 * x$share_neurons_A_higher, fmtp(x$wilcox_p), x$types_testable, x$types_q05, x$types_q05_A_higher, 100 * x$types_A_higher,
          ifelse(is.finite(x$lr_rho), sprintf("%.3f", x$lr_rho), "NA"), x$lr_types, fmtp(x$lr_p))
    }
  }

  # (4) polyady
  pa <- P[key == "__ALL__", .(n = sum(n_sites), b1 = sum(s_b1), b2 = sum(s_b2), occ = sum(s_occ)), by = .(pbin)]
  pa[, `:=`(b1_per_site = b1 / n, b2_per_site = b2 / n, occupancy = occ / n, share_sites = n / sum(n), dataset = ds)]
  PO[[ds]] <- pa
  say("(4) %s band-1 per site by partners per site: %s", ds, paste(sprintf("%s: %.3f (occ %.3f, band 2 %.2f, %.1f%% of sites)", pa$pbin, pa$b1_per_site, pa$occupancy, pa$b2_per_site, 100 * pa$share_sites), collapse = "; "))
  pn <- P[key == "__ALL__", .(n = sum(n_sites), b1 = sum(s_b1)), by = .(pre, comp, pbin)]
  pw <- data.table::dcast(pn[n >= MIN_SITES], pre + comp ~ pbin, value.var = c("n", "b1"))
  if (all(c("b1_1", "b1_2", "b1_3+") %in% names(pw))) {
    r2 <- with(pw, log2(((b1_2 + PC) / n_2) / ((b1_1 + PC) / n_1))); r3 <- with(pw, log2(((`b1_3+` + PC) / `n_3+`) / ((b1_1 + PC) / n_1)))
    say("(4) %s per neuron x comp (>= %d sites per stratum): median log2(2 vs 1 partner) %.3f (n %d, %.1f%% > 0); log2(3+ vs 1) %.3f (n %d, %.1f%% > 0)",
        ds, MIN_SITES, stats::median(r2, na.rm = TRUE), sum(is.finite(r2)), 100 * mean(r2 > 0, na.rm = TRUE),
        stats::median(r3, na.rm = TRUE), sum(is.finite(r3)), 100 * mean(r3 > 0, na.rm = TRUE))
  }
  cn <- CONN[[ds]][n >= MIN_SITES & is.finite(mu)]
  cn[, `:=`(y = log2((S + PC) / (n * mu + PC)), poly = npart / n)]
  cn[, k := .N, by = .(pre, comp)]
  cp <- cn[k >= MIN_CONN_NEURON][, .(rho = suppressWarnings(stats::cor(y, poly, method = "spearman")),
                                    poly_fold = stats::quantile(poly, 0.9, names = FALSE) / stats::quantile(poly, 0.1, names = FALSE)), by = .(pre, comp)]
  say("(4) %s partner polyady: per neuron x comp p10-p90 ratio of partner mean polyady, median %.2f; within-neuron Spearman(partner load y, partner polyady) median %.3f (%d neuron x comps, %.1f%% > 0)",
      ds, stats::median(cp$poly_fold, na.rm = TRUE), stats::median(cp$rho, na.rm = TRUE), sum(is.finite(cp$rho)), 100 * mean(cp$rho > 0, na.rm = TRUE))
}

# ===================================================================================================== cross-dataset
if (all(c("fafb", "banc") %in% DSETS)) {
  say("\n==================== FAFB vs BANC ====================")
  for (arm in c("b1", "b2")) {
    f <- TT[[paste("fafb native", arm)]]; b <- TT[[paste("banc fafb_type", arm)]]
    if (is.null(f) || is.null(b)) next
    j <- merge(f[, .(cell_type, f_n = n_copies, f_kw_q = kw_q, f_fold = fold_true_p10_p90, f_tau = tau_log2, f_rho_lr = rho_lr, f_ceil = ceiling_rho, f_lr_q = lr_q, super_class)],
               b[, .(cell_type, b_n = n_copies, b_kw_q = kw_q, b_fold = fold_true_p10_p90, b_tau = tau_log2, b_rho_lr = rho_lr, b_ceil = ceiling_rho, b_lr_q = lr_q)], by = "cell_type")
    # profile agreement per shared type: level means
    lv <- function(ds, tk) {
      cn <- if (arm == "b1") CONN[[ds]] else conn_of(data.table::fread(file.path(IN, sprintf("cns_partner_load_partner_%s.csv.gz", ds)), colClasses = c(pre = "character"), na.strings = c("", "NA"))[, pbin := as.character(pbin)], arm)
      cods <- co[dataset == ds]
      tm <- if (tk == "native") setNames(cods$cell_type, cods$id) else setNames(cods$fafb_type, cods$id)
      x <- cn[n >= MIN_SITES & is.finite(mu)][, ptype := tm[pre]][!is.na(ptype)]
      x[, y := log2((S + PC) / (n * mu + PC))][, level := paste(comp, key, sep = ":")]
      x[, .(my = mean(y), nc = data.table::uniqueN(pre)), by = .(ptype, level)]
    }
    lf <- lv("fafb", "native"); lb <- lv("banc", "fafb_type")
    pr <- merge(lf, lb, by = c("ptype", "level"), suffixes = c("_f", "_b"))[, .(n_shared = .N,
               rho_fb = if (.N >= MIN_SHARED_LR) suppressWarnings(stats::cor(my_f, my_b, method = "spearman")) else NA_real_,
               p_fb = if (.N >= MIN_SHARED_LR) suppressWarnings(stats::cor.test(my_f, my_b, method = "spearman", alternative = "greater", exact = FALSE)$p.value) else NA_real_), by = ptype]
    j <- merge(j, pr, by.x = "cell_type", by.y = "ptype", all.x = TRUE)
    j[, `:=`(arm = arm, q_fb = NA_real_)]; j[is.finite(p_fb), q_fb := bh(p_fb)]
    CONN[[paste("cross", arm)]] <- j
    rr <- suppressWarnings(stats::cor.test(j$f_fold, j$b_fold, method = "spearman", exact = FALSE))
    zz <- j[is.finite(rho_fb)]
    say("(5) %s: %d cell types testable in both (BANC neurons pooled by fafb_cell_type). Spearman of de-noised partner fold FAFB vs BANC %.3f (P %s). KW q < 0.05 in both: %d; FAFB only %d; BANC only %d. Partner-profile FAFB-BANC rho over shared levels (>= %d): %d types, median %.3f, > 0 in %.1f%%, BH q < 0.05 in %d",
        arm, nrow(j), rr$estimate, fmtp(rr$p.value), sum(j$f_kw_q < 0.05 & j$b_kw_q < 0.05), sum(j$f_kw_q < 0.05 & j$b_kw_q >= 0.05), sum(j$f_kw_q >= 0.05 & j$b_kw_q < 0.05),
        MIN_SHARED_LR, nrow(zz), stats::median(zz$rho_fb), 100 * mean(zz$rho_fb > 0), sum(zz$q_fb < 0.05))
    if (arm == "b1") {
      fr <- j[f_kw_q < 0.05 & (is.na(f_lr_q) | f_lr_q < 0.05)][order(f_kw_q)]
      say("(5) FAFB-reproducible types (KW q < 0.05 and, where testable, L-R q < 0.05) also testable in BANC: %d; BANC KW q < 0.05: %d; FAFB-BANC profile rho > 0: %d of %d with a rho; q < 0.05: %d. List: %s",
          nrow(fr), sum(fr$b_kw_q < 0.05), sum(fr$rho_fb > 0, na.rm = TRUE), sum(is.finite(fr$rho_fb)), sum(fr$q_fb < 0.05, na.rm = TRUE),
          paste(sprintf("%s (FAFB q %s, BANC q %s, rho_fb %s, n %d)", fr$cell_type, fmtp(fr$f_kw_q), fmtp(fr$b_kw_q),
                        ifelse(is.finite(fr$rho_fb), sprintf("%.2f", fr$rho_fb), "NA"), fr$n_shared), collapse = "; "))
    }
  }
  # class-level, type medians FAFB vs BANC (BANC types by fafb_cell_type)
  for (f in c("same_type", "sensory", "dcv_rich")) {
    a <- CT[[paste("fafb all", f)]]; bb <- CB[["banc all"]]
    if (is.null(a) || is.null(bb)) next
    bb <- bb[family == f][, ft := co[dataset == "banc"]$fafb_type[match(pre, co[dataset == "banc"]$id)]][, .(med_b = stats::median(y_b1), n_b = .N), by = ft]
    j <- merge(a[, .(cell_type, med_f = med, n_f = n)], bb, by.x = "cell_type", by.y = "ft")
    j <- j[n_f >= 2 & n_b >= 2]
    if (nrow(j) >= 5) { r <- stats::cor.test(j$med_f, j$med_b, method = "spearman", exact = FALSE)
      say("(5) class %s: type median log2 A/B, FAFB vs BANC Spearman %.3f (P %s, %d types with >= 2 neurons in each); sign agreement %.1f%%",
          f, r$estimate, fmtp(r$p.value), nrow(j), 100 * mean(sign(j$med_f) == sign(j$med_b))) }
  }
}

# ======================================================================== per-type targeting table vs partner load
old <- data.table::fread("data/derived/presynapse/fafb_783_partner_targeting_by_celltype.csv")
old43 <- old[targeting_q_bh < 0.05 & n_neurons >= 5]
nw <- TT[["fafb native b1"]]
if (!is.null(nw)) {
  ov <- merge(old[, .(cell_type, old_n = n_neurons, old_q = targeting_q_bh, old_fold = fold_p10_p90, old_rho = rho_xhemi, old43 = targeting_q_bh < 0.05 & n_neurons >= 5)],
              nw[, .(cell_type, new_n = n_copies, new_q = kw_q, new_fold_true = fold_true_p10_p90, new_fold_raw = fold_raw_p10_p90, new_rho_lr = rho_lr, new_ceiling = ceiling_rho, new_lr_q = lr_q)],
              by = "cell_type", all = TRUE)
  ov[, in_old_table := !is.na(old_q)][, in_new_table := !is.na(new_q)]
  CONN[["old_vs_new"]] <- ov
  o <- ov[old43 %in% TRUE]
  say("\n(old S12) old table: %d testable types, %d at q < 0.05, %d of them with >= 5 neurons (the Doc's 43). Of the 43: testable now %d; KW q < 0.05 now %d; with L-R rho now %d, L-R q < 0.05 now %d. Old median xhemi rho of the 43: %.3f.",
      nrow(old), sum(old$targeting_q_bh < 0.05), nrow(old43), sum(o$in_new_table), sum(o$new_q < 0.05, na.rm = TRUE), sum(is.finite(o$new_rho_lr)),
      sum(o$new_lr_q < 0.05, na.rm = TRUE), stats::median(o$old_rho, na.rm = TRUE))
  say("(old S12) the 43, now: %s", paste(sprintf("%s (old q %s; new q %s, L-R %s)", o$cell_type, fmtp(o$old_q), fmtp(o$new_q),
                                                  ifelse(is.finite(o$new_rho_lr), sprintf("%.2f/q %s", o$new_rho_lr, fmtp(o$new_lr_q)), "NA")), collapse = "; "))
}

# ===================================================================================================== write
w <- function(x, nm) if (length(x)) data.table::fwrite(data.table::rbindlist(x, fill = TRUE), file.path(OUT, sprintf("cns_partner_load_%s.csv", nm)))
w(ND, "neuron_dispersion"); w(TT, "type_targeting"); w(CB, "class_by_neuron"); w(CS, "class_summary"); w(CT, "class_by_type")
w(PO, "polyady"); w(PAR, "parity")
if (!is.null(CONN[["cross b1"]])) w(list(CONN[["cross b1"]], CONN[["cross b2"]]), "cross_dataset")
if (!is.null(CONN[["old_vs_new"]])) w(list(CONN[["old_vs_new"]]), "old_vs_new")
say("\nwritten to %s", OUT)
