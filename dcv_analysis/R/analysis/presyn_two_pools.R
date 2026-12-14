########################################################################
#### Two pools: does a cell type's EXTRASYNAPTIC NP-DCV load follow    ####
#### its PRESYNAPTIC load? Outliers = candidate volume transmitters   ####
########################################################################
#
# INPUT  data/derived/presynapse/presyn_pools_measures_{fafb,banc}.csv.gz  (R/process/presyn_pools_measure.R, O2; one row per neuron x
#        compartment: NP-DCVs at / away from own presynapses, cable, eligible cable, presynapse rows, SWC calibre)
#        data/derived/presynapse/presyn_pools_cohort.csv                    (same producer, `cohort` stage)
#        data/derived/presynapse/dcv_packets_per_compartment.csv.gz      (python/presynapse/dcv_packets.py; validation of the FAFB geometry)
# OUTPUT data/derived/presynapse/presyn_pools_by_type.csv        type x dataset: loads, robust-fit residual, bootstrap CI, L/R, calibre
#        data/derived/presynapse/presyn_pools_per_neuron.csv.gz  neuron x dataset x compartment metrics used here
#        data/derived/presynapse/presyn_pools_cross_dataset.csv  FAFB-BANC type-level join (fafb_cell_type)
#        data/derived/f3r_demand_scaling_refresh.csv  demand-scaling partial Spearman, every arm and variant
#        data/derived/presynapse/presyn_pools_stats.txt          every number the report quotes
#
# UNITS (why no shared denominator induces the correlation):
#   EXTRASYNAPTIC LOAD  ext_um  = off-synapse NP-DCVs / eligible cable (um; cable > 1 um from every own presynapse)
#   PRESYNAPTIC LOAD    pre_syn = NP-DCVs within 1 um of an own presynapse / presynapse rows   (primary, as asked)
#                       pre_um  = the same DCVs / presynapse-proximal cable (um; cable <= 1 um from a presynapse)
#   The two loads share neither numerator (disjoint DCV pools) nor denominator, and both divide size out (per um, per
#   presynapse). What they share is the neuron's overall NP-DCV supply, which is the biology the scatter is about.
#   pre_syn = pre_um x (proximal cable per presynapse), so it also carries how tightly presynapses are bunched; pre_um
#   is the pure concentration. Both are reported; the residual of each is tested for reproducibility.
#
#   Rscript R/analysis/presyn_two_pools.R

suppressPackageStartupMessages({ library(dplyr); library(robustbase) })
source("R/startup/presyn_flow_rule.R")
source("R/startup/o2_paths.R")   # np_dcv_source(): the NP-DCV call (settings/np_dcv_source.csv)
set.seed(20261108)
OUT <- "data/derived"
B_BOOT <- 1000L
MIN_PRE <- 20L      # a5 cohort floor (own presynapse rows)
MIN_TYPE <- 1L       # no type-size floor. Fits are weighted by n; CIs need >= 2 neurons
MIN_TYPE_OLD <- 3L   # a >= 3 floor, sensitivity lines only
wspear <- function(a, b, w) { ra <- rank(a); rb <- rank(b); stats::cov.wt(cbind(ra, rb), wt = w / sum(w), cor = TRUE)$cor[1, 2] }
     # neurons per type, as data/derived/presynapse/packet_shares_by_type.csv
log_lines <- character(0)
say <- function(...) { s <- sprintf(...); log_lines <<- c(log_lines, s); message(s) }

co <- utils::read.csv(file.path(OUT, "presynapse/presyn_pools_cohort.csv"), colClasses = c(id = "character"), stringsAsFactors = FALSE)
rd <- function(ds) {
  f <- file.path(OUT, sprintf("presynapse/presyn_pools_measures_%s.csv.gz", ds))
  if (!file.exists(f)) { warning("presyn_two_pools: ", f, " ABSENT -- ", ds, " NOT ASSESSED", call. = FALSE); return(NULL) }
  utils::read.csv(gzfile(f), colClasses = c(id = "character"), stringsAsFactors = FALSE)
}
ms <- dplyr::bind_rows(rd("fafb"), rd("banc"))
say("presyn_two_pools  Date: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
say("Measures: %s", paste(sprintf("%s %d neurons", unique(ms$dataset),
                                  tapply(ms$id, ms$dataset, dplyr::n_distinct)[unique(ms$dataset)]), collapse = "; "))

# ------------------------------------------------------------------------------------------------ FAFB geometry check
# The FAFB measurements should reproduce python/presynapse/dcv_packets.py on the neurons both scored (same NP call, same pieces,
# same soma and 1 um rules); any difference is a port defect, not biology.
pk <- utils::read.csv(gzfile(file.path(OUT, "presynapse/dcv_packets_per_compartment.csv.gz")),
                      colClasses = c(root_783 = "character"), stringsAsFactors = FALSE)
pkw <- pk |> dplyr::select(id = root_783, comp, pool, n, cable_um) |>
  tidyr::pivot_wider(names_from = pool, values_from = c(n, cable_um), names_prefix = "pk_")
val <- ms |> dplyr::filter(dataset == "fafb", comp %in% c("pnl", "axon", "dendrite")) |>
  dplyr::inner_join(pkw, by = c("id", "comp"))
if (nrow(val)) {
  say("FAFB GEOMETRY CHECK against dcv_packets_per_compartment (%d neuron x compartment rows, %d neurons):",
      nrow(val), dplyr::n_distinct(val$id))
  for (v in list(c("cable_um", "cable_um_pk_all"), c("cable_elig_um", "cable_um_pk_off"), c("n_all", "n_pk_all"),
                 c("n_off", "n_pk_off"))) {
    a <- val[[v[1]]]; b <- val[[v[2]]]
    say("  %-14s vs packets %-13s exact (|diff| < 0.5) %.1f%%, within 1%% %.1f%%, Spearman %.4f",
        v[1], v[2], 100 * mean(abs(a - b) < 0.5, na.rm = TRUE),
        100 * mean(abs(a - b) <= 0.01 * pmax(abs(b), 1), na.rm = TRUE), suppressWarnings(cor(a, b, method = "spearman",
                                                                                               use = "complete.obs")))
  }
}

# ------------------------------------------------------------------------------------------------------- per neuron
cm <- co |> dplyr::select(dataset, id, cell_type, fafb_cell_type, side, super_class, flow, dcv_rich_type, in_fig3, n_np)
# POPULATION, one rule in both datasets. The FIT and the candidate call use the CORE: brain-contained intrinsic cell types
# (super_class in BRAIN, flow intrinsic) with >= MIN_PRE presynapse rows. Other DCV-rich neurons are placed against the
# core line but never fitted: neurosecretory / visceral-circulatory efferents (release mostly outside the CNS, few CNS
# presynapses; no presynapse floor, >= 1 needed), descending neurons (FAFB truncates their cord arbour), motor neurons
# (output outside the CNS) and BANC nerve-cord intrinsic types (no FAFB counterpart).
BRAIN <- c("central_brain_intrinsic", "optic_lobe_intrinsic", "visual_projection", "visual_centrifugal")
nd <- ms |> dplyr::filter(status == "ok") |>
  dplyr::inner_join(cm, by = c("dataset", "id")) |>
  dplyr::filter(dcv_rich_type, n_np >= 100, n_pre_rows >= 1) |>
  dplyr::mutate(group = dplyr::case_when(
                  super_class %in% BRAIN & flow == "intrinsic" & n_pre_rows >= MIN_PRE ~ "core",
                  super_class %in% BRAIN & flow == "intrinsic" ~ "core_few_presynapses",
                  super_class %in% c("visceral_circulatory", "ascending_visceral_circulatory") ~ "neurosecretory",
                  super_class == "descending" ~ "descending",
                  super_class == "motor" ~ "motor",
                  super_class == "ventral_nerve_cord_intrinsic" ~ "vnc_intrinsic",
                  TRUE ~ "other"),
                cable_near_um = cable_um - cable_elig_um,
                ext_um  = ifelse(cable_elig_um > 0, n_off / cable_elig_um, NA_real_),
                pre_syn = ifelse(n_pre > 0, n_syn / n_pre, NA_real_),
                pre_um  = ifelse(cable_near_um > 0, n_syn / cable_near_um, NA_real_),
                side = tolower(side))
for (ds in unique(nd$dataset)) {
  g <- nd[nd$dataset == ds & nd$comp == "arbour", ]
  say("%s neurons by group (DCV-rich cell type, >= 100 NP-DCVs, >= 1 presynapse row): %s", toupper(ds),
      paste(names(table(g$group)), table(g$group), collapse = ", "))
}
for (ds in unique(nd$dataset)) {
  a <- nd[nd$dataset == ds & nd$comp == "arbour" & nd$group == "core", ]
  say("%s CORE for analysis: %d neurons (brain intrinsic, >= %d presynapse rows), %d cell types; %d types with >= %d neurons",
      toupper(ds), nrow(a), MIN_PRE, dplyr::n_distinct(a$cell_type), sum(table(a$cell_type) >= MIN_TYPE), MIN_TYPE)
  say("  arbour medians: ext %.3f DCV/um eligible cable; pre %.3f DCV/presynapse; pre %.3f DCV/um proximal cable; share off %.1f%%; presynapse rows per unique site %.3f",
      median(a$ext_um), median(a$pre_syn), median(a$pre_um, na.rm = TRUE),
      100 * median(a$n_off / (a$n_off + a$n_syn)), sum(a$n_pre) / sum(a$n_pre_sites))
  say("  zeros: n_off = 0 in %d, n_syn = 0 in %d neurons; median DCV-to-node %.0f nm, presynapse-to-piece %.0f nm",
      sum(a$n_off == 0), sum(a$n_syn == 0), median(a$dcv_node_med_nm), median(a$pre_piece_med_nm))
}
# per_neuron keeps every neuron (with an `efferent` flag): its readers outside the presynapse analyses (compartment shares,
# membrane contact stats) keep efferents. Every analysis BELOW is presynapse-based, so efferents leave here.
nd$efferent <- presyn_is_efferent(nd$id, nd$dataset)
# SKELETON USE RULE (R/startup/skeleton_source.R): pools are per-cable measures, so BANC neurons whose skeleton is for cell-body /
# whole-cell measures only leave before per_neuron is written (its readers -- compartment shares, bands, window -- inherit this)
source("R/startup/skeleton_source.R")
nd <- skeleton_use_drop(nd, "per_cable", what = "presyn_two_pools")
say("%s", skeleton_use_line(nd))
utils::write.csv(nd, gzfile(file.path(OUT, "presynapse/presyn_pools_per_neuron.csv.gz")), row.names = FALSE)
# EFFERENT RULE (R/startup/presyn_flow_rule.R): efferent neurons' axons leave the dataset, so their own
# presynapses are incomplete; they are dropped from every presynapse-based number below (presyn_pools_by_type.csv etc.).
# In practice this removes the neurosecretory and motor groups entirely (all flow efferent in both datasets).
.nd_arb <- nd[nd$comp == "arbour", ]
.ex <- attr(presyn_drop_efferent(.nd_arb, what = "presyn_two_pools"), "presyn_excluded")
say("%s", presyn_rule_line(.ex))
say("%s", skeleton_source_line(nd$id[nd$dataset == "banc" & nd$comp == "arbour" & !nd$efferent], "BANC neurons after the efferent rule"))
nd <- nd[!nd$efferent, ]
for (ds in unique(nd$dataset)) {
  g <- nd[nd$dataset == ds & nd$comp == "arbour", ]
  say("%s neurons by group after the efferent rule: %s", toupper(ds), paste(names(table(g$group)), table(g$group), collapse = ", "))
}

# --------------------------------------------------------------------------------------------------------- per type
lg <- function(x) log10(x)
type_fit <- function(a, xcol) {
  # type medians over neurons (house: median = geometric mean in log space), log10, robust MM line
  t <- a |> dplyr::group_by(cell_type) |>
    dplyr::summarise(n = dplyr::n(), n_left = sum(side == "left"), n_right = sum(side == "right"),
                     super_class = names(which.max(table(super_class))), ext = median(ext_um), x = median(.data[[xcol]], na.rm = TRUE),
                     r_med_nm = median(r_med_nm), r_elig_nm = median(r_med_elig_nm, na.rm = TRUE),
                     cable_um = median(cable_um), n_pre = median(n_pre), off_share = median(n_off / (n_off + n_syn)),
                     .groups = "drop") |>
    dplyr::filter(n >= MIN_TYPE, ext > 0, x > 0)
  # KS2014: the robust MM settings recommended for small samples and skewed residuals.
  f <- robustbase::lmrob(lg(ext) ~ lg(x), data = t, weights = n, setting = "KS2014")   # weights = neurons per type
  t$fit <- predict(f, newdata = t); t$resid <- lg(t$ext) - t$fit
  list(t = t, f = f)
}
boot_resid <- function(a, xcol, f, types) {
  # neurons resampled within type; residual against the FIXED type-level line
  co_ <- coef(f)
  sp <- split(a, a$cell_type)[types]
  t(vapply(sp, function(d) {
    if (nrow(d) < 2L) return(c(lo = NA_real_, hi = NA_real_))    # one neuron: no CI, drawn as a point
    r <- replicate(B_BOOT, { i <- sample.int(nrow(d), replace = TRUE)
      e <- median(d$ext_um[i]); x <- median(d[[xcol]][i], na.rm = TRUE)
      if (e > 0 && isTRUE(x > 0)) lg(e) - (co_[1] + co_[2] * lg(x)) else NA_real_ })
    c(lo = unname(stats::quantile(r, 0.025, na.rm = TRUE)), hi = unname(stats::quantile(r, 0.975, na.rm = TRUE)))
  }, numeric(2)))
}
side_resid <- function(a, xcol, f, min_side = 1L) {   # >= 1 neuron a side (definitional)
  co_ <- coef(f)
  a |> dplyr::filter(side %in% c("left", "right")) |> dplyr::group_by(cell_type, side) |>
    dplyr::summarise(n = dplyr::n(), ext = median(ext_um), x = median(.data[[xcol]], na.rm = TRUE), .groups = "drop") |>
    dplyr::filter(n >= min_side, ext > 0, x > 0) |>
    dplyr::mutate(resid = lg(ext) - (co_[1] + co_[2] * lg(x))) |>
    tidyr::pivot_wider(id_cols = cell_type, names_from = side, values_from = c(resid, ext, x, n)) |>
    dplyr::filter(!is.na(resid_left), !is.na(resid_right))
}
VALID <- c("s-LNv", "l-LNv", "m_NSC_DILP", "l_NSC_CRZ", "m_NSC_DH44", "m_NSC_DMS", "l_NSC_ITP", "l_NSC_DH31",
           "SEZ_NSC_CAPA", "SEZ_NSC_Hugin", "DNc01", "DNc02", "EPG", "FB1A", "VP1m+VP2_lvPN1")

types <- list(); lr_all <- list()
for (ds in unique(nd$dataset)) for (xcol in c("pre_syn", "pre_um")) {
  a <- nd[nd$dataset == ds & nd$comp == "arbour" & nd$group == "core" & is.finite(nd[[xcol]]), ]
  tf <- type_fit(a, xcol); t <- tf$t
  ci <- boot_resid(a, xcol, tf$f, t$cell_type)
  t$resid_lo <- ci[t$cell_type, "lo"]; t$resid_hi <- ci[t$cell_type, "hi"]
  # within type: share of the type's neurons above the type-level line
  co_ <- coef(tf$f)
  wp <- a |> dplyr::filter(ext_um > 0, .data[[xcol]] > 0) |>
    dplyr::mutate(r = lg(ext_um) - (co_[1] + co_[2] * lg(.data[[xcol]]))) |>
    dplyr::group_by(cell_type) |> dplyr::summarise(frac_above = mean(r > 0), n_scored = dplyr::n(), .groups = "drop")
  t <- t |> dplyr::left_join(wp, by = "cell_type")
  lr <- side_resid(a, xcol, tf$f)
  t <- t |> dplyr::left_join(dplyr::select(lr, cell_type, resid_left, resid_right), by = "cell_type")
  t$dataset <- ds; t$x_metric <- xcol; t$group <- "core"
  t$resid_pct <- 100 * rank(t$resid) / nrow(t)
  # candidate: CI above 0 and top decile; the >= 2/3-of-neurons rule only where n >= 3 (undefined below); n = 2 types are
  # called on the CI alone ("CI-only"); n = 1 types have no CI and are drawn, not called
  t$call_basis <- ifelse(t$n >= 3, "ci+within", ifelse(t$n == 2, "CI-only", "n1_point"))
  t$candidate <- t$n >= 2 & t$resid_lo > 0 & t$resid_pct >= 90 & (t$n < 3 | is.na(t$frac_above) | t$frac_above >= 2/3)
  # extras: placed against the core line, never fitted; every type with >= 1 neuron, n reported
  ex <- nd[nd$dataset == ds & nd$comp == "arbour" & nd$group != "core" & is.finite(nd[[xcol]]), ] |>
    dplyr::group_by(cell_type, group) |>
    dplyr::summarise(n = dplyr::n(), n_left = sum(side == "left"), n_right = sum(side == "right"),
                     super_class = names(which.max(table(super_class))), ext = median(ext_um),
                     x = median(.data[[xcol]], na.rm = TRUE), r_med_nm = median(r_med_nm),
                     r_elig_nm = median(r_med_elig_nm, na.rm = TRUE), cable_um = median(cable_um), n_pre = median(n_pre),
                     off_share = median(n_off / (n_off + n_syn)), .groups = "drop") |>
    dplyr::filter(ext > 0, x > 0) |>
    dplyr::mutate(fit = coef(tf$f)[1] + coef(tf$f)[2] * lg(x), resid = lg(ext) - fit,
                  resid_pct = 100 * vapply(resid, function(r) mean(t$resid <= r), 0),
                  dataset = ds, x_metric = xcol, candidate = NA)
  exn <- nd[nd$dataset == ds & nd$comp == "arbour" & nd$group != "core" & is.finite(nd[[xcol]]) &
              nd$ext_um > 0 & nd[[xcol]] > 0, ] |>
    dplyr::mutate(resid = lg(ext_um) - (coef(tf$f)[1] + coef(tf$f)[2] * lg(.data[[xcol]]))) |>
    dplyr::group_by(cell_type) |> dplyr::summarise(frac_above = mean(resid > 0), .groups = "drop")
  ex <- ex |> dplyr::left_join(exn, by = "cell_type")
  t <- dplyr::bind_rows(t, ex)
  types[[paste(ds, xcol)]] <- t
  lr_all[[paste(ds, xcol)]] <- lr |> dplyr::mutate(dataset = ds, x_metric = xcol)
  tc <- t[t$group == "core", ]
  rho_t <- cor.test(lg(tc$x), lg(tc$ext), method = "spearman", exact = FALSE)
  say("")
  say("== %s, x = %s (%s): %d types (>= %d neuron; robust line weighted by n)", toupper(ds), xcol,
      if (xcol == "pre_syn") "NP-DCVs within 1 um of own presynapses per presynapse row" else
        "NP-DCVs within 1 um of own presynapses per um of presynapse-proximal cable", nrow(tc), MIN_TYPE)
  say("  type-level Spearman(log x, log ext) = %+.3f (P = %.2g); robust MM slope %.3f (SE %.3f), intercept %.3f; OLS slope %.3f",
      rho_t$estimate, rho_t$p.value, coef(tf$f)[2], summary(tf$f)$coefficients[2, 2], coef(tf$f)[1],
      coef(lm(lg(ext) ~ lg(x), data = tc))[2])
  say("  residual SD %.3f log10 units; robust scale %.3f", sd(tc$resid), tf$f$scale)
  if (nrow(lr) >= 5) {
    r <- cor.test(lr$resid_left, lr$resid_right, method = "spearman", exact = FALSE)
    say("  LEFT-RIGHT residual reproducibility: Spearman %+.3f (P = %.2g) over %d types with >= 1 neuron per side; weighted by min(nL, nR) %+.3f",
        r$estimate, r$p.value, nrow(lr), wspear(lr$resid_left, lr$resid_right, pmin(lr$n_left, lr$n_right)))
    l2 <- lr[lr$n_left >= 2 & lr$n_right >= 2, ]
    if (nrow(l2) >= 5) say("    sensitivity (old floor, >= 2 per side): Spearman %+.3f over %d types",
                           stats::cor(l2$resid_left, l2$resid_right, method = "spearman"), nrow(l2))
    r2 <- cor.test(lg(lr$ext_left), lg(lr$ext_right), method = "spearman", exact = FALSE)
    r3 <- cor.test(lg(lr$x_left), lg(lr$x_right), method = "spearman", exact = FALSE)
    say("    (for scale: L-R Spearman of ext %+.3f, of x %+.3f)", r2$estimate, r3$estimate)
  }
  # calibre
  rc <- cor.test(tc$resid, lg(tc$r_elig_nm), method = "spearman", exact = FALSE)
  rc2 <- cor.test(lg(tc$ext), lg(tc$r_elig_nm), method = "spearman", exact = FALSE)
  f2 <- robustbase::lmrob(lg(ext) ~ lg(x) + lg(r_elig_nm), data = tc, weights = n, setting = "KS2014")
  say("  CALIBRE: Spearman(residual, log median radius of eligible cable) %+.3f (P = %.2g); Spearman(log ext, log radius) %+.3f; in lg(ext) ~ lg(x) + lg(radius) the radius coefficient is %.3f (SE %.3f), robust scale %.3f -> %.3f",
      rc$estimate, rc$p.value, rc2$estimate, coef(f2)[3], summary(f2)$coefficients[3, 2], tf$f$scale, f2$scale)
  say("  CANDIDATES (bootstrap 95%% CI of residual above 0, top decile of residual, >= 2/3 of neurons above the line where n >= 3; n = 2 CI-only; n = 1 not called): %d types (%d CI-only); with the old n >= 3 floor %d",
      sum(tc$candidate, na.rm = TRUE), sum(tc$candidate %in% TRUE & tc$n == 2), sum(tc$candidate %in% TRUE & tc$n >= MIN_TYPE_OLD))
  say("    candidate super classes: %s", paste(names(table(tc$super_class[tc$candidate %in% TRUE])),
                                             table(tc$super_class[tc$candidate %in% TRUE]), collapse = ", "))
  top <- tc |> dplyr::arrange(dplyr::desc(resid)) |> head(25)
  for (i in seq_len(nrow(top))) with(top[i, ], say(
    "    %-22s n %3d (L %d R %d)  ext %7.3f/um  x %8.3f  resid %+.2f [%+.2f, %+.2f]  above %3.0f%%  L %+.2f R %+.2f  radius %3.0f nm  %s",
    cell_type, n, n_left, n_right, ext, x, resid, resid_lo, resid_hi, 100 * frac_above, resid_left, resid_right,
    r_elig_nm, if (isTRUE(candidate)) "CANDIDATE" else ""))
  vt <- t |> dplyr::filter(cell_type %in% VALID | group == "neurosecretory") |> dplyr::arrange(dplyr::desc(resid))
  say("  VALIDATION / exemplar types (residual vs the core line; percentile among %d core types; extras NOT fitted):", nrow(tc))
  for (i in seq_len(nrow(vt))) with(vt[i, ], say(
    "    %-16s %-15s n %3d  ext %7.3f  x %8.3f  resid %+.2f [%+.2f, %+.2f]  pct %5.1f  above %3.0f%%  L %+.2f R %+.2f  median presynapse rows %.0f",
    cell_type, group, n, ext, x, resid, resid_lo, resid_hi, resid_pct, 100 * frac_above, resid_left, resid_right, n_pre))
  for (gx in c("neurosecretory", "descending", "motor", "vnc_intrinsic")) {
    e <- t[t$group == gx, ]
    if (nrow(e)) say("  group %-15s %3d types: median residual %+.2f, %.0f%% above the core line; median core-percentile %.0f",
                     gx, nrow(e), median(e$resid), 100 * mean(e$resid > 0), median(e$resid_pct))
  }
  miss <- setdiff(VALID, t$cell_type)
  if (length(miss)) say("    absent (not in this dataset's DCV-rich cohort, no presynapse rows, or core type with < %d neurons): %s",
                        MIN_TYPE, paste(miss, collapse = ", "))
}
bt <- dplyr::bind_rows(types)
# PER COMPARTMENT (axon, dendrite), x = pre_um only, no bootstrap: does the type-level relation and its residual
# reproducibility hold within one compartment? Compartments need >= 5 presynapse rows and >= 10 um eligible cable.
say("")
say("== PER COMPARTMENT (x = pre_um; core neurons with >= 5 presynapse rows and >= 10 um eligible cable in that compartment)")
for (ds in unique(nd$dataset)) for (cp in c("axon", "dendrite")) {
  a <- nd[nd$dataset == ds & nd$comp == cp & nd$group == "core" & nd$n_pre >= 5 & nd$cable_elig_um >= 10 &
            is.finite(nd$pre_um) & nd$pre_um > 0 & nd$ext_um > 0, ]
  if (dplyr::n_distinct(a$cell_type) < 20) next
  tf <- type_fit(a, "pre_um"); tt <- tf$t
  lr <- side_resid(a, "pre_um", tf$f)
  r1 <- cor.test(lg(tt$x), lg(tt$ext), method = "spearman", exact = FALSE)
  r2 <- if (nrow(lr) >= 5) cor.test(lr$resid_left, lr$resid_right, method = "spearman", exact = FALSE) else list(estimate = NA, p.value = NA)
  ar <- bt_arb <- dplyr::bind_rows(types)
  ar <- ar[ar$dataset == ds & ar$x_metric == "pre_um" & ar$group == "core", c("cell_type", "resid")]
  jj <- dplyr::inner_join(tt[, c("cell_type", "resid")], ar, by = "cell_type", suffix = c("_comp", "_arbour"))
  say("  %s %-8s %d neurons, %d types: Spearman %+.3f (P = %.2g), slope %.2f; L-R residual %+.3f (P = %.2g, %d types); residual vs arbour residual %+.3f (%d types)",
      toupper(ds), cp, nrow(a), nrow(tt), r1$estimate, r1$p.value, coef(tf$f)[2], r2$estimate, r2$p.value, nrow(lr),
      cor(jj$resid_comp, jj$resid_arbour, method = "spearman"), nrow(jj))
}

utils::write.csv(bt, file.path(OUT, "presynapse/presyn_pools_by_type.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------------------------- FAFB vs BANC (types)
if (all(c("fafb", "banc") %in% bt$dataset)) {
  say("")
  say("== FAFB vs BANC, type level (BANC types joined on pooled fafb_cell_type; BANC neurons pooled per FAFB type)")
  cx <- list()
  for (xcol in c("pre_syn", "pre_um")) {
    fa <- bt |> dplyr::filter(dataset == "fafb", x_metric == xcol, group == "core")
    bn <- nd |> dplyr::filter(dataset == "banc", comp == "arbour", group == "core", !is.na(fafb_cell_type), fafb_cell_type != "") |>
      dplyr::group_by(cell_type = fafb_cell_type) |>
      dplyr::summarise(n_banc = dplyr::n(), ext_banc = median(ext_um), x_banc = median(.data[[xcol]], na.rm = TRUE),
                       sc_banc = names(which.max(table(super_class))), .groups = "drop") |>
      dplyr::filter(n_banc >= MIN_TYPE, ext_banc > 0, x_banc > 0)
    j <- fa |> dplyr::inner_join(bn, by = "cell_type")
    fb <- robustbase::lmrob(lg(ext_banc) ~ lg(x_banc), data = j, weights = n_banc, setting = "KS2014")
    j$resid_banc <- lg(j$ext_banc) - predict(fb, newdata = j)
    j$x_metric <- xcol
    s <- function(a, b) { r <- cor.test(a, b, method = "spearman", exact = FALSE); sprintf("%+.3f (P = %.2g)", r$estimate, r$p.value) }
    say("  x = %s: %d shared core types. Spearman FAFB vs BANC: ext %s; x %s; RESIDUAL %s (each dataset's own line); residual weighted by min(n) %+.3f",
        xcol, nrow(j), s(lg(j$ext), lg(j$ext_banc)), s(lg(j$x), lg(j$x_banc)), s(j$resid, j$resid_banc), wspear(j$resid, j$resid_banc, pmin(j$n, j$n_banc)))
    j3 <- j[j$n >= MIN_TYPE_OLD & j$n_banc >= MIN_TYPE_OLD, ]
    say("    sensitivity (old floor, >= 3 in both): %d types, residual Spearman %+.3f", nrow(j3), stats::cor(j3$resid, j3$resid_banc, method = "spearman"))
    say("    BANC line on the shared types: slope %.3f, intercept %.3f", coef(fb)[2], coef(fb)[1])
    vv <- j |> dplyr::filter(candidate) |> dplyr::arrange(dplyr::desc(resid))
    say("    FAFB candidates with a BANC match (%d): %s", nrow(vv),
        paste(sprintf("%s %+.2f/%+.2f", vv$cell_type, vv$resid, vv$resid_banc), collapse = "; "))
    if (nrow(vv)) say("    of these, BANC residual > 0 in %d", sum(vv$resid_banc > 0))
    j$banc_pct <- 100 * rank(j$resid_banc) / nrow(j)
    rep_c <- j |> dplyr::filter(candidate %in% TRUE, banc_pct >= 75) |> dplyr::arrange(dplyr::desc(resid + resid_banc))
    say("    REPRODUCIBLE CANDIDATES (FAFB candidate AND BANC residual in the top quartile of the %d shared types): %d -- %s",
        nrow(j), nrow(rep_c), paste(sprintf("%s (FAFB L %+.2f R %+.2f / BANC %+.2f)", rep_c$cell_type, rep_c$resid_left,
                                            rep_c$resid_right, rep_c$resid_banc), collapse = "; "))
    j$reproducible_candidate <- j$cell_type %in% rep_c$cell_type
    cx[[xcol]] <- j
  }
  # PARITY TABLE (FAFB/BANC): what each dataset contributed, and the one measured difference that
  # matters here -- presynapse rows per um of cable in the same cell types
  pa <- nd |> dplyr::filter(comp == "arbour", group == "core") |>
    dplyr::mutate(pre_per_um = n_pre / cable_um) |> dplyr::group_by(dataset) |>
    dplyr::summarise(neurons = dplyr::n(), cell_types = dplyr::n_distinct(cell_type),
                     types_ge3 = sum(table(cell_type) >= MIN_TYPE), np_dcvs = sum(n_all),
                     median_presyn_rows_per_um = median(pre_per_um), median_offsyn_share = median(n_off / (n_off + n_syn)),
                     median_cable_um = median(cable_um), median_swc_radius_nm = median(r_med_nm), .groups = "drop")
  fa_p <- nd |> dplyr::filter(dataset == "fafb", comp == "arbour", group == "core") |> dplyr::group_by(cell_type) |>
    dplyr::summarise(f = median(n_pre / cable_um), .groups = "drop")
  bn_p <- nd |> dplyr::filter(dataset == "banc", comp == "arbour", group == "core", !is.na(fafb_cell_type)) |>
    dplyr::group_by(cell_type = fafb_cell_type) |> dplyr::summarise(b = median(n_pre / cable_um), .groups = "drop")
  pp <- dplyr::inner_join(fa_p, bn_p, by = "cell_type")
  say("  PARITY: presynapse rows per um of arbour cable, BANC / FAFB in %d matched core types: median %.2f (Spearman %+.3f)",
      nrow(pp), median(pp$b / pp$f), cor(pp$f, pp$b, method = "spearman"))
  for (i in seq_len(nrow(pa))) with(pa[i, ], say(
    "  PARITY %s: %d neurons, %d types (%d with >= %d neurons), %s NP-DCVs; median presynapse rows/um %.3f, off-synapse share %.3f, cable %.0f um, SWC radius %.0f nm",
    toupper(dataset), neurons, cell_types, types_ge3, MIN_TYPE, format(np_dcvs, big.mark = ","), median_presyn_rows_per_um,
    median_offsyn_share, median_cable_um, median_swc_radius_nm))
  par <- data.frame(item = c("cohort rule", "NP call", "NP-DCV source", "detection reduction", "presynapses",
                             "presynapse rows per um (core, median)", "skeleton", "soma exclusion", "1 um rule", "fit set",
                             "type join"),
    fafb = c("DCV-rich pooled cell type (fafb threshold), >= 100 NP-DCVs, >= 20 presynapse rows",
             paste0("is_np, NP-DCV source ", np_dcv_source()), "fafb_783_cell_dcv_v2_detections (pinned export)", "one row per detection already",
             "fafb_783_synapses.parquet pre rows (x,y,z), confidence >= 51, PARTIAL pre coverage (852 cohort neurons have none)",
             sprintf("%.3f", pa$median_presyn_rows_per_um[pa$dataset == "fafb"]), "swc_cache split SWC (nm)",
             "5 um geodesic or 10 um Euclidean from SWC root", "Euclidean, 0.5 um pieces", "brain-intrinsic types >= 3 neurons",
             "cell_type (pooled)"),
    banc = c("DCV-rich pooled cell type (banc threshold), >= 100 NP-DCVs, >= 20 presynapse rows",
             paste0("is_np, NP-DCV source ", np_dcv_source()), "NP-only table cut from the flags (per section)",
             "is_rep section (root, position)", "banc_888_synapses_v3_enriched presyn_x/y/z x (16,16,45) nm, no score filter",
             sprintf("%.3f", pa$median_presyn_rows_per_um[pa$dataset == "banc"]), "banc_banc_space_split_swc (nm)",
             "same", "same", "same", "fafb_cell_type (pooled)"),
    reason = c("same rule; thresholds are each dataset's calibrated soma cut", "same rule", "pinned exports",
               "BANC export is per section", sprintf("DIFFERENT SYNAPSE PIPELINES: BANC has %.1fx the presynapse rows per um in the same types; absolute pool sizes are not comparable, ranks are", median(pp$b / pp$f)),
               "measured", "both published split SWCs", "", "", "", "cell types matched on fafb_cell_type"))
  utils::write.csv(par, file.path(OUT, "presyn_pools_parity.csv"), row.names = FALSE)
  utils::write.csv(dplyr::bind_rows(cx), file.path(OUT, "presynapse/presyn_pools_cross_dataset.csv"), row.names = FALSE)
}

# --------------------------------------------------------------------------------------------------- demand scaling
# Refresh of S11(a) cell_dcv_demand_scaling_fafb (R/figures/panels_within_neuron_placement.R .pcor): Spearman between
# the off-synapse count and the presynapse count with log10 cable partialled out of BOTH, per compartment.
#   v1 'as published'  cable = the compartment's soma-excluded cable, for both counts (the panel's statistic)
#   v2 'eligible'      the off count partialled on ELIGIBLE cable, the presynapse count on compartment cable. v1 has a
#                      mechanical negative built in: at fixed cable, more presynapses leave less eligible cable, so
#                      fewer off-synapse DCVs even at constant density. v2 removes that.
#   all-NP control     n_all (both pools) in place of n_off, v1 partialling.
pcor <- function(y, x, cy, cx, min_n = 30L) {
  ok <- is.finite(y) & y > 0 & is.finite(x) & x > 0 & is.finite(cy) & cy > 0 & is.finite(cx) & cx > 0
  if (sum(ok) < min_n) return(c(rho = NA, p = NA, n = sum(ok)))
  ry <- residuals(lm(log10(y[ok]) ~ log10(cy[ok]))); rx <- residuals(lm(log10(x[ok]) ~ log10(cx[ok])))
  ct <- suppressWarnings(cor.test(rx, ry, method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}
ds_rows <- list()
say("")
say("== DEMAND SCALING refresh (partial Spearman; numbers.csv: axon -0.24 n 6,831, dendrite +0.044 n 6,584, all-DCV axon +0.07)")
for (ds in unique(nd$dataset)) for (pop in c("rule", "fig3")) {
  if (pop == "fig3" && ds != "fafb") next
  base <- if (pop == "rule") nd[nd$dataset == ds & nd$group == "core", ] else
    ms |> dplyr::filter(dataset == "fafb", status == "ok") |> dplyr::inner_join(cm, by = c("dataset", "id")) |>
      dplyr::filter(in_fig3) |> dplyr::mutate(side = tolower(side))
  for (cp in c("axon", "dendrite")) {
    d <- base[base$comp == cp & base$n_pre > 0 & base$n_off > 0 & base$cable_um > 0, ]
    for (v in c("v1", "v2", "allnp")) {
      y <- if (v == "allnp") d$n_all else d$n_off
      cy <- if (v == "v2") d$cable_elig_um else d$cable_um
      r <- pcor(y, d$n_pre, cy, d$cable_um)
      lrr <- vapply(c("left", "right"), function(s) { k <- d$side == s
        pcor((if (v == "allnp") d$n_all else d$n_off)[k], d$n_pre[k], (if (v == "v2") d$cable_elig_um else d$cable_um)[k],
             d$cable_um[k])[["rho"]] }, 0)
      wt <- d |> dplyr::group_by(cell_type) |> dplyr::filter(dplyr::n() >= 8) |>
        dplyr::group_modify(~ { yy <- if (v == "allnp") .x$n_all else .x$n_off; cc <- if (v == "v2") .x$cable_elig_um else .x$cable_um
          as.data.frame(as.list(pcor(yy, .x$n_pre, cc, .x$cable_um, min_n = 8L))) }) |>
        dplyr::ungroup() |> dplyr::filter(is.finite(rho))
      neg <- sum(wt$rho < 0); nt <- nrow(wt)
      bp <- if (nt) binom.test(neg, nt)$p.value else NA
      ds_rows[[length(ds_rows) + 1]] <- data.frame(dataset = ds, population = pop, comp = cp, variant = v,
        rho = r[["rho"]], p = r[["p"]], n = r[["n"]], rho_left = lrr[["left"]], rho_right = lrr[["right"]],
        types_neg = neg, types = nt, sign_p = bp)
      say("  %s %-4s %-8s %-5s rho %+.3f (P = %.2g, n = %d)  L %+.3f R %+.3f  within type %d of %d negative (sign P = %.2g)",
          toupper(ds), pop, cp, v, r[["rho"]], r[["p"]], r[["n"]], lrr[["left"]], lrr[["right"]], neg, nt, bp)
    }
  }
}
utils::write.csv(dplyr::bind_rows(ds_rows), file.path(OUT, "f3r_demand_scaling_refresh.csv"), row.names = FALSE)
writeLines(log_lines, file.path(OUT, "presynapse/presyn_pools_stats.txt"))
message("wrote ", file.path(OUT, "presynapse/presyn_pools_stats.txt"))
