########################################################################
#### Presynaptic ENHANCEMENT RATIO of NP-DCVs, calibre-matched        ####
#### (after Robinson et al. 2016)                                     ####
########################################################################
#
# Robinson, Stanisavljevic, Silverman & Scalettar 2016 (Biophys J 111:852) measured, in cultured rat hippocampal axons,
# ER = DCV occupancy in boutons / occupancy in the nearby extrasynaptic shaft = 2.55 (fraction occupied) to 3.26 (mean
# intensity), and no enrichment at spines. This is the connectome-scale counterpart, per neuron and compartment.
#
# THREE POSITIONAL BANDS, each NP-DCV by its own distance d to the nearest own presynaptic point:
#   band 1 ACTIVE ZONE d <= 0.2 um (sensitivity 0.1, 0.3 um; cf. Hammarlund et al. 2008, docked DCVs excluded within
#          ~150 nm of the dense projection);  band 2 PERISYNAPTIC 0.2-1 um;  band 3 EXTRASYNAPTIC > 1 um.
# Cable cannot be cut at 0.2 um (presynaptic points sit ~0.35 um off the skeleton axis), so bands 1 and 2 are both
# normalised by the PRESYNAPTIC cable (<= 1 um from a presynaptic point) and band 3 by eligible cable (> 1 um):
#   ER_b      (band-b DCVs / um presynaptic cable) / (band-3 DCVs / um eligible cable), CALIBRE-MATCHED as a
#             Mantel-Haenszel rate ratio over the neuron's SWC-radius deciles:
#             sum_s n_b,s L_elig,s / L_s  /  sum_s n_3,s L_near,s / L_s   (L_s = L_near,s + L_elig,s)
#             ER_near (bands 1+2) = ER_az + ER_peri exactly, so the split says how much of the presynaptic enrichment
#             sits at the active zone.
#   *_local   the same with band 3 restricted to eligible cable 1-5 um from a presynapse: Robinson's 'nearby shaft'.
#   *_raw     unmatched (pooled) ratio, to show what calibre matching does.
#   ER = 1: no denser at/near release sites than on matched cable away from them. Robinson's axons: 2.55-3.26.
# PRESYNAPSE-CENTRED BANDS (Longden et al. bioRxiv 2024.04.21.590464, for mitochondria): share of a neuron's own
#   presynaptic points whose nearest own arbour NP-DCV is < 0.2, 0.2-1, 1-3, > 3 um.
# Placement is not release (van de Bospoort et al. 2012: DCVs fuse preferentially at synapses without accumulating there).
#
# INPUT  data/derived/presynapse/presyn_pools_strata_{fafb,banc}.csv.gz (R/process/presyn_pools_measure.R, O2): compartment x within-
#        neuron radius decile x band (near <= 1 um / local 1-5 um / far > 5 um), cable and NP-DCVs
#        data/derived/presynapse/presyn_pools_per_neuron.csv.gz (R/analysis/presyn_two_pools.R): neuron group, type, side, presynapses
#        data/derived/presynapse/presyn_pools_by_type.csv (same): the two-pool residual, for the comparison
# OUTPUT data/derived/presynapse/presyn_pools_er_per_neuron.csv.gz, data/derived/presynapse/presyn_pools_er_by_type.csv,
#        data/derived/presyn_pools_presyn_bands_by_type.csv, data/derived/presynapse/presyn_pools_er_stats.txt
#
#   Rscript R/analysis/presyn_pools_enhancement.R

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
set.seed(20261108)
OUT <- "data/derived"
MIN_TYPE <- 3L; MIN_PRE_COMP <- 5L; MIN_NEAR_UM <- 2; MIN_ELIG_UM <- 10; B_BOOT <- 1000L
ROB <- c(fraction = 2.55, intensity = 3.26)
log_lines <- character(0)
say <- function(...) { s <- sprintf(...); log_lines <<- c(log_lines, s); message(s) }
say("presyn_pools_enhancement  Date: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

st <- dplyr::bind_rows(lapply(c("fafb", "banc"), function(ds) {
  f <- file.path(OUT, sprintf("presynapse/presyn_pools_strata_%s.csv.gz", ds))
  if (!file.exists(f)) { warning("presyn_pools_enhancement: ", f, " ABSENT -- ", ds, " NOT ASSESSED", call. = FALSE); return(NULL) }
  utils::read.csv(gzfile(f), colClasses = c(id = "character"), stringsAsFactors = FALSE)
}))
pn <- utils::read.csv(gzfile(file.path(OUT, "presynapse/presyn_pools_per_neuron.csv.gz")), colClasses = c(id = "character"),
                      stringsAsFactors = FALSE)
source("R/startup/skeleton_source.R")
# skeleton use rule, per-cable scope: radius strata are skeleton geometry (BANC cell-body-only skeletons leave)
st <- skeleton_use_drop(st, "per_cable", what = "presyn_pools_enhancement"); say("%s", skeleton_use_line(st))
say("%s", skeleton_source_line(unique(st$id[st$dataset == "banc"]), "BANC neurons with strata"))
say("BANC strata are deciles of the split-skeleton radius within the neuron (caliber matching on those radii).")
# the arbour is the three compartments summed, stratum by stratum (deciles are within-neuron, shared by compartments)
NUMS <- c("cable_near", "cable_local", "cable_far", "n_az100", "n_az", "n_az300", "n_peri", "n_local", "n_far")
st <- dplyr::bind_rows(st, st |> dplyr::group_by(dataset, id, dec) |>
                         dplyr::summarise(dplyr::across(dplyr::all_of(NUMS), sum), .groups = "drop") |>
                         dplyr::mutate(comp = "arbour"))
mh <- function(nb, ln, n3, l3) {          # Mantel-Haenszel rate ratio over strata: band b on presynaptic cable vs band 3
  L <- ln + l3; k <- L > 0
  num <- sum(nb[k] * l3[k] / L[k]); den <- sum(n3[k] * ln[k] / L[k])
  if (den > 0) num / den else NA_real_
}
rr <- function(nb, ln, n3, l3) if (sum(n3) > 0 && sum(ln) > 0 && sum(l3) > 0) (sum(nb) / sum(ln)) / (sum(n3) / sum(l3)) else NA_real_
er <- st |> dplyr::group_by(dataset, id, comp) |>
  # Order matters: summarise() masks a column with its summary as soon as a same-named output is made, so every ratio is
  # computed from the per-stratum vectors BEFORE any total is taken (totals get new names).
  dplyr::summarise(ER_near = mh(n_az + n_peri, cable_near, n_local + n_far, cable_local + cable_far),
                   ER_az = mh(n_az, cable_near, n_local + n_far, cable_local + cable_far),
                   ER_peri = mh(n_peri, cable_near, n_local + n_far, cable_local + cable_far),
                   ER_az100 = mh(n_az100, cable_near, n_local + n_far, cable_local + cable_far),
                   ER_az300 = mh(n_az300, cable_near, n_local + n_far, cable_local + cable_far),
                   ER_near_local = mh(n_az + n_peri, cable_near, n_local, cable_local),
                   ER_az_local = mh(n_az, cable_near, n_local, cable_local),
                   ER_peri_local = mh(n_peri, cable_near, n_local, cable_local),
                   ER_near_raw = rr(n_az + n_peri, cable_near, n_local + n_far, cable_local + cable_far),
                   ER_az_raw = rr(n_az, cable_near, n_local + n_far, cable_local + cable_far),
                   L_near = sum(cable_near), L_local = sum(cable_local), L_far = sum(cable_far),
                   tot_az = sum(n_az), tot_peri = sum(n_peri), tot_off = sum(n_local + n_far),
                   .groups = "drop") |>
  dplyr::mutate(ER_cal = ER_near, ER_raw = ER_near_raw, ER_local = ER_near_local,
                az_share = ifelse(tot_az + tot_peri > 0, tot_az / (tot_az + tot_peri), NA_real_))
nd <- pn |> dplyr::select(dataset, id, comp, cell_type, fafb_cell_type, side, super_class, group, n_pre, n_pre_rows,
                          dplyr::any_of(c("pre_dcv_lt02", "pre_dcv_02_1", "pre_dcv_1_3", "pre_dcv_gt3", "ext_um"))) |>
  dplyr::inner_join(er, by = c("dataset", "id", "comp")) |>
  dplyr::filter(n_pre >= MIN_PRE_COMP, L_near >= MIN_NEAR_UM, (L_local + L_far) >= MIN_ELIG_UM)
# ER of 0 is real for a band (no band-1 DCV at all); log scales use ER > 0 and the zeros are counted
utils::write.csv(nd, gzfile(file.path(OUT, "presynapse/presyn_pools_er_per_neuron.csv.gz")), row.names = FALSE)

q <- function(x) { x <- x[is.finite(x)]; sprintf("median %.2f [IQR %.2f-%.2f]", median(x), quantile(x, .25), quantile(x, .75)) }
say("Scored compartments need >= %d own presynapses in the compartment, >= %g um presynaptic cable and >= %g um eligible cable.",
    MIN_PRE_COMP, MIN_NEAR_UM, MIN_ELIG_UM)
say("")
say("== PER NEURON (core: brain-intrinsic neurons of DCV-rich cell types, >= 20 presynapse rows)")
for (ds in unique(nd$dataset)) for (cp in c("axon", "dendrite", "pnl", "arbour")) {
  x <- nd[nd$dataset == ds & nd$comp == cp & nd$group == "core", ]
  if (!nrow(x)) next
  say("  %s %-8s n %5d", toupper(ds), cp, nrow(x))
  say("     ER band 1+2 (<= 1 um)    cal %s  raw %s  nearby-shaft %s;  > 1 in %.1f%%, >= %.2f in %.1f%%",
      q(x$ER_near), q(x$ER_near_raw), q(x$ER_near_local), 100 * mean(x$ER_near > 1, na.rm = TRUE), ROB[1],
      100 * mean(x$ER_near >= ROB[1], na.rm = TRUE))
  say("     ER band 1 AZ (<= 0.2 um) cal %s  [0.1 um %s; 0.3 um %s]  nearby-shaft %s;  > 1 in %.1f%%; zero in %d",
      q(x$ER_az), q(x$ER_az100), q(x$ER_az300), q(x$ER_az_local), 100 * mean(x$ER_az > 1, na.rm = TRUE), sum(x$ER_az == 0, na.rm = TRUE))
  say("     ER band 2 peri (0.2-1)   cal %s  nearby-shaft %s;  > 1 in %.1f%%", q(x$ER_peri), q(x$ER_peri_local),
      100 * mean(x$ER_peri > 1, na.rm = TRUE))
  say("     share of the <= 1 um pool within 0.2 um: %s", q(x$az_share))
}
fx <- nd[nd$dataset == "fafb" & nd$comp == "arbour" & nd$group == "core", ]
say("  calibre matching (FAFB core arbours): Spearman(raw, cal) %+.3f; median cal / raw %.3f (bands 1+2), %.3f (band 1)",
    cor(fx$ER_near_raw, fx$ER_near, method = "spearman", use = "complete.obs"), median(fx$ER_near / fx$ER_near_raw, na.rm = TRUE),
    median(fx$ER_az / fx$ER_az_raw, na.rm = TRUE))

# ------------------------------------------------------------------------------------------------------------- types
lg <- function(x) log10(x)
VALID <- c("s-LNv", "l-LNv", "DN1a", "DN1pA", "DN1pB", "m_NSC_DILP", "l_NSC_CRZ", "m_NSC_DH44", "DNc01", "DNc02",
           "EPG", "FB1A", "EL")
by_type <- list()
for (ds in unique(nd$dataset)) for (cp in c("arbour", "axon", "dendrite")) for (m in c("ER_near", "ER_az", "ER_peri", "ER_near_local", "ER_az_local")) {
  x <- nd[nd$dataset == ds & nd$comp == cp & is.finite(nd[[m]]), ]   # zeros kept (a band can be empty); Spearman is rank-based
  t <- x |> dplyr::group_by(cell_type, group) |>
    dplyr::summarise(n = dplyr::n(), n_left = sum(side == "left"), n_right = sum(side == "right"),
                     ER = median(.data[[m]]), frac_gt1 = mean(.data[[m]] > 1),
                     ER_left = if (sum(side == "left") >= 2) median(.data[[m]][side == "left"]) else NA_real_,
                     ER_right = if (sum(side == "right") >= 2) median(.data[[m]][side == "right"]) else NA_real_,
                     .groups = "drop")
  # bootstrap CI of the type median (neurons resampled), only where it is reported: arbour and axon, bands 1+2, 1, 2
  do_ci <- cp %in% c("arbour", "axon") && m %in% c("ER_near", "ER_az", "ER_peri")
  sp <- split(x[[m]], paste(x$cell_type, x$group, sep = "\r"))
  ci <- t(vapply(paste(t$cell_type, t$group, sep = "\r"), function(k) {
    v <- sp[[k]]
    if (!do_ci || length(v) < MIN_TYPE) return(c(NA_real_, NA_real_))
    r <- apply(matrix(v[sample.int(length(v), length(v) * B_BOOT, replace = TRUE)], nrow = B_BOOT), 1, stats::median)
    c(stats::quantile(r, 0.025, names = FALSE), stats::quantile(r, 0.975, names = FALSE)) }, numeric(2)))
  t$ER_lo <- ci[, 1]; t$ER_hi <- ci[, 2]
  t$dataset <- ds; t$comp <- cp; t$metric <- m
  core <- t$group == "core" & t$n >= MIN_TYPE
  t$pct_core <- vapply(t$ER, function(e) 100 * mean(t$ER[core] <= e), 0)
  by_type[[paste(ds, cp, m)]] <- t
  tc <- t[core, ]
  if (cp == "arbour" || m %in% c("ER_near", "ER_az", "ER_peri")) {
    lr <- tc[is.finite(tc$ER_left) & is.finite(tc$ER_right), ]
    r <- if (nrow(lr) >= 5) cor.test(lg(lr$ER_left), lg(lr$ER_right), method = "spearman", exact = FALSE) else list(estimate = NA, p.value = NA)
    say("")
    say("== %s %s %s: %d core types (>= %d neurons): type medians %s; %.1f%% of types > 1; %.1f%% >= %.2f; types with every neuron > 1: %d (%.1f%%); types whose bootstrap 95%% CI lies above 1: %d; below 1: %d",
        toupper(ds), cp, m, nrow(tc), MIN_TYPE, q(tc$ER), 100 * mean(tc$ER > 1), 100 * mean(tc$ER >= ROB[1]), ROB[1],
        sum(tc$frac_gt1 == 1), 100 * mean(tc$frac_gt1 == 1), sum(tc$ER_lo > 1), sum(tc$ER_hi < 1))
    say("   LEFT-RIGHT: Spearman of log type ER %+.3f (P = %.2g) over %d types with >= 2 neurons per side",
        r$estimate, r$p.value, nrow(lr))
    vt <- t[t$cell_type %in% VALID | t$group == "neurosecretory", ]
    vt <- vt[order(vt$ER), ]
    if (cp == "arbour" && m %in% c("ER_near", "ER_az", "ER_peri")) for (i in seq_len(nrow(vt))) with(vt[i, ], say(
      "     %-14s %-15s n %3d  ER %5.2f [%5.2f, %5.2f]  core percentile %5.1f  neurons > 1: %3.0f%%  L %5.2f R %5.2f",
      cell_type, group, n, ER, ER_lo, ER_hi, pct_core, 100 * frac_gt1, ER_left, ER_right))
    if (cp == "axon" && m %in% c("ER_near", "ER_az")) for (v in c("s-LNv", "l-LNv", "DN1a", "DN1pA", "EPG", "FB1A")) {
      z <- vt[vt$cell_type == v, ]
      if (nrow(z)) say("     axon %-8s ER %5.2f [%5.2f, %5.2f]  pct %5.1f", v, z$ER, z$ER_lo, z$ER_hi, z$pct_core)
    }
    gs <- t[t$group != "core", ] |> dplyr::group_by(group) |>
      dplyr::summarise(types = dplyr::n(), med = median(ER), gt1 = mean(ER > 1), .groups = "drop")
    for (i in seq_len(nrow(gs))) with(gs[i, ], say("   group %-15s %3d types: median type ER %.2f, %.0f%% > 1",
                                                   group, types, med, 100 * gt1))
  }
}
bt <- dplyr::bind_rows(by_type)
utils::write.csv(bt, file.path(OUT, "presynapse/presyn_pools_er_by_type.csv"), row.names = FALSE)

# ------------------------------------------------------------------------------------------ FAFB vs BANC; vs residual
say("")
for (cp in c("arbour", "axon")) {
  for (m in c("ER_near", "ER_az", "ER_peri")) {
  fa <- bt |> dplyr::filter(dataset == "fafb", comp == cp, metric == m, group == "core", n >= MIN_TYPE)
  bn <- nd |> dplyr::filter(dataset == "banc", comp == cp, group == "core", is.finite(.data[[m]]),
                            !is.na(fafb_cell_type), fafb_cell_type != "") |>
    dplyr::group_by(cell_type = fafb_cell_type) |> dplyr::summarise(n_b = dplyr::n(), ER_b = median(.data[[m]]), .groups = "drop") |>
    dplyr::filter(n_b >= MIN_TYPE)
  j <- dplyr::inner_join(fa, bn, by = "cell_type")
  if (nrow(j) >= 5) {
    r <- cor.test(lg(j$ER), lg(j$ER_b), method = "spearman", exact = FALSE)
    say("== FAFB vs BANC, %s %s: Spearman %+.3f (P = %.2g) over %d shared core types; median type ER FAFB %.2f, BANC %.2f",
        cp, m, r$estimate, r$p.value, nrow(j), median(j$ER), median(j$ER_b))
  }
  }
}
pr <- utils::read.csv(file.path(OUT, "presynapse/presyn_pools_by_type.csv"), stringsAsFactors = FALSE) |>
  dplyr::filter(x_metric == "pre_um", group == "core") |> dplyr::select(dataset, cell_type, resid)
for (ds in unique(bt$dataset)) {
  j <- bt |> dplyr::filter(dataset == ds, comp == "arbour", metric == "ER_near", group == "core", n >= MIN_TYPE) |>
    dplyr::inner_join(pr[pr$dataset == ds, ], by = "cell_type")
  r <- cor.test(lg(j$ER), j$resid, method = "spearman", exact = FALSE)
  say("== %s: Spearman(log type ER_near, two-pool residual) %+.3f (P = %.2g) over %d types", toupper(ds), r$estimate,
      r$p.value, nrow(j))
}
# ------------------------------------------------------------------- presynapse-centred bands (Longden-style), per type
say("")
say("== PRESYNAPSE-CENTRED: share of own presynaptic points whose nearest own arbour NP-DCV is < 0.2 / 0.2-1 / 1-3 / > 3 um (arbour)")
pb <- pn |> dplyr::filter(comp == "arbour", n_pre >= 20) |>
  dplyr::mutate(s_lt02 = pre_dcv_lt02 / n_pre, s_02_1 = pre_dcv_02_1 / n_pre, s_1_3 = pre_dcv_1_3 / n_pre, s_gt3 = pre_dcv_gt3 / n_pre)
pbt <- pb |> dplyr::group_by(dataset, cell_type, group) |>
  dplyr::summarise(lt02_left = if (sum(side == "left") >= 2) median(s_lt02[side == "left"]) else NA_real_,   # before s_lt02 is masked
                   lt02_right = if (sum(side == "right") >= 2) median(s_lt02[side == "right"]) else NA_real_,
                   n = dplyr::n(), n_left = sum(side == "left"), n_right = sum(side == "right"),
                   s_lt02 = median(s_lt02), s_02_1 = median(s_02_1), s_1_3 = median(s_1_3), s_gt3 = median(s_gt3), .groups = "drop")
utils::write.csv(pbt, file.path(OUT, "presyn_pools_presyn_bands_by_type.csv"), row.names = FALSE)
for (ds in unique(pb$dataset)) {
  x <- pb[pb$dataset == ds & pb$group == "core", ]
  tt <- pbt[pbt$dataset == ds & pbt$group == "core" & pbt$n >= MIN_TYPE, ]
  lr <- tt[is.finite(tt$lt02_left) & is.finite(tt$lt02_right), ]
  r <- cor.test(lr$lt02_left, lr$lt02_right, method = "spearman", exact = FALSE)
  say("  %s neurons %d: medians < 0.2 %.3f, 0.2-1 %.3f, 1-3 %.3f, > 3 %.3f; types %d: median share < 0.2 um %.3f [IQR %.3f-%.3f]; L-R Spearman of the < 0.2 share %+.3f (%d types)",
      toupper(ds), nrow(x), median(x$s_lt02), median(x$s_02_1), median(x$s_1_3), median(x$s_gt3), nrow(tt), median(tt$s_lt02),
      quantile(tt$s_lt02, .25), quantile(tt$s_lt02, .75), r$estimate, nrow(lr))
  for (v in intersect(VALID, tt$cell_type)) with(tt[tt$cell_type == v, ], say("     %-10s < 0.2 %.2f  0.2-1 %.2f  1-3 %.2f  > 3 %.2f",
                                                                             v, s_lt02, s_02_1, s_1_3, s_gt3))
}

# ------------------------------------------------- two-pool relation with the presynaptic side split into bands 1 and 2
say("")
say("== TWO POOLS with x split: band-1 (AZ) and band-2 (perisynaptic) NP-DCVs per um of presynaptic cable, vs extrasynaptic per um")
ms <- dplyr::bind_rows(lapply(c("fafb", "banc"), function(ds) {
  f <- file.path(OUT, sprintf("presynapse/presyn_pools_measures_%s.csv.gz", ds))
  if (file.exists(f)) utils::read.csv(gzfile(f), colClasses = c(id = "character"), stringsAsFactors = FALSE) else NULL }))
if (all(c("n_az", "n_perisyn") %in% names(ms))) {
  ms$n_peri <- ms$n_perisyn           # band 2 = within 1 um minus within 0.2 um (measure column n_perisyn)
  stopifnot(all(ms$n_peri == ms$n_syn - ms$n_az, na.rm = TRUE))
  xx <- pn |> dplyr::filter(comp == "arbour", group == "core") |> dplyr::select(dataset, id, cell_type, side, ext_um, cable_near_um) |>
    dplyr::inner_join(ms |> dplyr::filter(comp == "arbour") |> dplyr::select(dataset, id, n_az, n_peri), by = c("dataset", "id")) |>
    dplyr::mutate(az_um = n_az / cable_near_um, peri_um = n_peri / cable_near_um)
  for (ds in unique(xx$dataset)) for (xc in c("az_um", "peri_um")) {
    a <- xx[xx$dataset == ds & is.finite(xx[[xc]]), ]
    t <- a |> dplyr::group_by(cell_type) |> dplyr::summarise(n = dplyr::n(), ext = median(ext_um), x = median(.data[[xc]]),
           .groups = "drop") |> dplyr::filter(n >= MIN_TYPE, ext > 0, x > 0)
    f <- robustbase::lmrob(lg(ext) ~ lg(x), data = t, setting = "KS2014")
    sd_ <- a |> dplyr::filter(side %in% c("left", "right")) |> dplyr::group_by(cell_type, side) |>
      dplyr::summarise(n = dplyr::n(), ext = median(ext_um), x = median(.data[[xc]]), .groups = "drop") |>
      dplyr::filter(n >= 2, ext > 0, x > 0) |> dplyr::mutate(r = lg(ext) - predict(f, newdata = data.frame(x = x))) |>
      tidyr::pivot_wider(id_cols = cell_type, names_from = side, values_from = r) |> dplyr::filter(!is.na(left), !is.na(right))
    r1 <- cor.test(lg(t$x), lg(t$ext), method = "spearman", exact = FALSE)
    r2 <- cor.test(sd_$left, sd_$right, method = "spearman", exact = FALSE)
    say("  %s x = %-7s %d types: Spearman %+.3f, slope %.2f; L-R residual %+.3f (%d types)", toupper(ds), xc, nrow(t),
        r1$estimate, coef(f)[2], r2$estimate, nrow(sd_))
  }
}
writeLines(log_lines, file.path(OUT, "presynapse/presyn_pools_er_stats.txt"))
message("wrote ", file.path(OUT, "presynapse/presyn_pools_er_stats.txt"))
