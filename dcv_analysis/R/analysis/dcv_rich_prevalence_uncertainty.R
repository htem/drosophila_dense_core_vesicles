#### DCV-rich prevalence with uncertainty (review item A3) ####
# THE DCV-RICH RULE: BANC is the reference,
# cut at the START OF ITS J PLATEAU (most inclusive cut with J >= max J - one bootstrap SE), trained CNS-wide on
# protein-level positives, KC types excluded; FAFB follows by TYPE-CONCORDANCE (argmax Cohen's kappa against BANC's
# calls over types shared on fafb_cell_type), ties toward FAFB's own Youden.
# (a) BANC prevalence under BANC's OWN Youden cut beside the exported (plateau-start) cut,
#     types and neurons, brain and nerve cord separately -> data/derived/a3_banc_own_youden.csv
# (b) threshold sweep (type-median percentile +/- 5 points; the range of cuts whose sensitivity
#     on the protein-level positives is within 0.05 of the chosen cut's) -> data/derived/a3_threshold_sweep.csv
#     and a bootstrap over CELL TYPES (1,000 resamples) with the cut REFITTED inside every
#     resample by the paper's own rule -> data/derived/dcv_calls/dcv_rich_prevalence_bootstrap.csv (+ _draws.csv)
#
# REUSES THE PAPER'S RULES EXACTLY, copied (not re-derived) from:
#   R/text/numbers.R  ct_rich_frac() / rich_neurons()  -- prevalence: per-type MEDIAN of
#       soma density > 0, cell_type non-empty, KC types INCLUDED in the denominator;
#       neuron share = neurons belonging to a DCV-rich type.
#   R/process/compute_threshold.R celltype_threshold() -- the ROC set: KC types EXCLUDED,
#       is_pep = any protein_expression evidence, CNS-wide for BANC; .youden_scan() and the plateau edge
#       (the SE is held at the exported banc_plateau_se, as compute_threshold's own resamples do);
#       FAFB cut = argmax kappa against BANC's calls over shared types (comma-valued and KC dropped),
#       candidate cuts = midpoints of the sorted FAFB medians, ties toward FAFB's Youden.
# Run from repo root:  Rscript R/analysis/dcv_rich_prevalence_uncertainty.R
suppressMessages({ source("R/startup/load_light.R"); library(dplyr); library(pROC) })
set.seed(20261024)
.HIGH_CONF_EVIDENCE <- "protein_expression"
thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
# The rule runs on soma NP-DCV density, the column the exported cuts were fitted on.
FCOL <- dcv_rich_density_col("fafb", thr); BCOL <- dcv_rich_density_col("banc", thr)
NB <- 1000L

# ---- per-type tables (one row per type, both rules' columns) --------------------------
type_tab <- function(d, dens, region_col = NULL) {
  d <- d %>% dplyr::filter(!is.na(.data[[dens]]), .data[[dens]] > 0, !is.na(cell_type), cell_type != "")
  d$is_vnc <- if (is.null(region_col)) FALSE else d[[region_col]] %in% "ventral_nerve_cord"
  d %>% dplyr::group_by(cell_type) %>%
    dplyr::summarise(md = median(.data[[dens]]), n = dplyr::n(),
                     n_vnc = sum(is_vnc), n_brain = sum(!is_vnc),
                     is_pep = as.integer(any(known_peptides_evidence %in% .HIGH_CONF_EVIDENCE &
                                               !is.na(known_peptides) & known_peptides != "")),
                     is_kc = grepl("^KC", cell_type[1]), .groups = "drop")
}
ft <- type_tab(fafb.meta, FCOL)
bt <- type_tab(banc.dcv, BCOL, "banc_region")
# BANC ROC training set = every non-KC type, CNS-wide (the 2026-10-23 rule trains on brain AND nerve cord).
bt_train <- bt %>% dplyr::filter(!is_kc)

# Youden-optimal cut for positives pos01 on score x.
youden <- function(pos01, x) {
  r <- pROC::roc(pos01, x, direction = "<", quiet = TRUE)
  pROC::coords(r, "best", best.method = "youden", ret = "threshold")$threshold[1]
}
# shared types for the kappa calibration, exactly as compute_threshold.R
bx <- banc.dcv %>%
  dplyr::filter(!is.na(.data[[BCOL]]), .data[[BCOL]] > 0,
                !is.na(fafb_cell_type), fafb_cell_type != "",
                !grepl(",", fafb_cell_type), !grepl("^KC", fafb_cell_type)) %>%
  dplyr::group_by(cell_type = fafb_cell_type) %>%
  dplyr::summarise(banc_med = median(.data[[BCOL]]), .groups = "drop")
sh <- dplyr::inner_join(ft %>% dplyr::filter(!is_kc) %>% dplyr::select(cell_type, fafb_med = md),
                        bx, by = "cell_type")
# BANC: Youden's J at every candidate cut (copied from compute_threshold.R .youden_scan) and the plateau edge.
youden_scan <- function(med, is_pep) {
  o <- order(med); m <- med[o]; y <- is_pep[o]; u <- unique(m)
  cuts <- c(u[1] / 2, (utils::head(u, -1) + utils::tail(u, -1)) / 2)
  k <- findInterval(cuts, m); cp <- c(0, cumsum(y)); P <- sum(y); N <- length(y) - P
  sens <- (P - cp[k + 1]) / P; spec <- (k - cp[k + 1]) / N
  data.frame(cut = cuts, sens = sens, spec = spec, J = sens + spec - 1)
}
SE <- thr$banc_plateau_se
plateau_cut <- function(med, is_pep) { s <- youden_scan(med, is_pep); s$cut[min(which(s$J >= max(s$J) - SE))] }
# FAFB: argmax kappa against BANC's calls over the shared types, candidate cuts = midpoints of the sorted FAFB
# medians plus 0.5*min and 2*max, ties toward FAFB's own Youden (compute_threshold.R, "THE RULE SINCE 2026-10-23").
concord_cut <- function(fafb_med, bcall, youden_f) {
  cand <- sort(unique(fafb_med))
  cuts <- c(cand[1] * 0.5, (utils::head(cand, -1) + utils::tail(cand, -1)) / 2, cand[length(cand)] * 2)
  o <- order(fafb_med); fm <- fafb_med[o]; bo <- bcall[o]; n <- length(fm)
  k_below <- findInterval(cuts, fm)
  cum_b <- c(0, cumsum(bo)); n_rich_f <- n - k_below
  b1_and_f1 <- sum(bo) - cum_b[k_below + 1]; b0_and_f0 <- k_below - cum_b[k_below + 1]
  po <- (b1_and_f1 + b0_and_f0) / n; pa <- mean(bcall); pb <- n_rich_f / n
  pe <- pa * pb + (1 - pa) * (1 - pb); ks <- ifelse(pe < 1, (po - pe) / (1 - pe), NA_real_)
  top <- which(!is.na(ks) & ks == max(ks, na.rm = TRUE))
  cuts[top[which.min(abs(cuts[top] - youden_f))]]
}

# ---- sanity: reproduce the exported cuts and the headline -------------------------------
f_you0 <- youden(ft$is_pep[!ft$is_kc], ft$md[!ft$is_kc])
b_you0 <- youden(bt_train$is_pep, bt_train$md)
b_cut0 <- plateau_cut(bt_train$md, bt_train$is_pep)
f_cut0 <- concord_cut(sh$fafb_med, as.integer(sh$banc_med > b_cut0), f_you0)
stopifnot(abs(b_cut0 - thr$banc_threshold) < 1e-12, abs(f_cut0 - thr$threshold) < 1e-12,
          abs(b_you0 - thr$banc_threshold_youden) < 1e-12)
prev_t <- function(tab, cut) mean(tab$md > cut)                          # share of types DCV-rich
prev_n <- function(tab, cut, w = tab$n) sum(w[tab$md > cut]) / sum(w)    # share of neurons in a DCV-rich type
cat(sprintf("reproduced: FAFB cut %.4e -> %.2f%% of %d types; BANC cut %.4e -> %.2f%% of %d types\n",
            f_cut0, 100 * prev_t(ft, f_cut0), nrow(ft), b_cut0, 100 * prev_t(bt, b_cut0), nrow(bt)))

# ---- (a) BANC: own Youden vs exported cut ----------------------------------------------
pn <- function(d, dens, cut, vnc) {   # per-NEURON share above the cut, numbers.R pep_prevalence_*
  v <- d %>% dplyr::filter(if (vnc) banc_region %in% "ventral_nerve_cord" else !banc_region %in% "ventral_nerve_cord",
                           is.finite(.data[[dens]]), .data[[dens]] > 0)
  c(frac = mean(v[[dens]] > cut), n = nrow(v))
}
a_rows <- list()
for (nm in c("exported_plateau", "banc_own_youden")) {
  cut <- if (nm == "exported_plateau") b_cut0 else b_you0
  # REGION OF A TYPE: types with any brain neuron / any nerve-cord neuron; type call is the
  # CNS-wide median (the paper's call), counted in each region where the type has neurons.
  tb <- bt %>% dplyr::filter(n_brain > 0); tv <- bt %>% dplyr::filter(n_vnc > 0)
  pb <- pn(banc.dcv, BCOL, cut, FALSE); pv <- pn(banc.dcv, BCOL, cut, TRUE)
  add <- function(scope, unit, k, n) data.frame(rule = nm, cut = cut, scope = scope, unit = unit,
                                                n_rich = k, n_total = n, frac = k / n)
  a_rows[[nm]] <- rbind(
    add("CNS", "cell types", sum(bt$md > cut), nrow(bt)),
    add("brain", "cell types (with >=1 brain neuron)", sum(tb$md > cut), nrow(tb)),
    add("nerve cord", "cell types (with >=1 nerve-cord neuron)", sum(tv$md > cut), nrow(tv)),
    add("CNS", "neurons in a DCV-rich type", sum(bt$n[bt$md > cut]), sum(bt$n)),
    add("brain", "neurons in a DCV-rich type", sum(bt$n_brain[bt$md > cut]), sum(bt$n_brain)),
    add("nerve cord", "neurons in a DCV-rich type", sum(bt$n_vnc[bt$md > cut]), sum(bt$n_vnc)),
    add("brain", "neurons individually above cut", round(pb[["frac"]] * pb[["n"]]), pb[["n"]]),
    add("nerve cord", "neurons individually above cut", round(pv[["frac"]] * pv[["n"]]), pv[["n"]]))
}
a_tab <- do.call(rbind, a_rows); rownames(a_tab) <- NULL
# sensitivity / specificity of each BANC cut on BANC's CNS-wide training set (the cord is no longer held out)
for (nm in c("exported_plateau", "banc_own_youden")) {
  cut <- if (nm == "exported_plateau") b_cut0 else b_you0
  a_tab <- rbind(a_tab,
    data.frame(rule = nm, cut = cut, scope = "CNS (training)", unit = "protein-positive types above cut (sensitivity)",
               n_rich = sum(bt_train$md[bt_train$is_pep == 1] > cut), n_total = sum(bt_train$is_pep),
               frac = mean(bt_train$md[bt_train$is_pep == 1] > cut)),
    data.frame(rule = nm, cut = cut, scope = "CNS (training)", unit = "negative types above cut (1 - specificity)",
               n_rich = sum(bt_train$md[bt_train$is_pep == 0] > cut), n_total = sum(bt_train$is_pep == 0),
               frac = mean(bt_train$md[bt_train$is_pep == 0] > cut)))
}
write.csv(a_tab, "data/derived/a3_banc_own_youden.csv", row.names = FALSE)

# ---- (b1) sweep ---------------------------------------------------------------------------
sens_at <- function(tab, cut) mean(tab$md[tab$is_pep == 1] > cut)
# Prevalence at cuts +/- 2.5 and 5 type-median percentile points, and at both ends of the
# contiguous band of cuts whose sensitivity is within 0.05 of the chosen cut's.
sweep_one <- function(ds, tab_prev, tab_roc, cut0) {
  p0 <- 100 * mean(tab_prev$md[!tab_prev$is_kc] <= cut0)   # numbers.R thr_pctile: KC excluded
  s0 <- sens_at(tab_roc, cut0)
  rows <- list()
  for (dp in c(-5, -2.5, 0, 2.5, 5)) {
    cut <- if (dp == 0) cut0 else unname(quantile(tab_prev$md[!tab_prev$is_kc], (p0 + dp) / 100, type = 7))
    rows[[length(rows) + 1]] <- data.frame(dataset = ds, sweep = "type-median percentile",
      step = sprintf("%+.1f pts", dp), cut = cut, type_pctile = p0 + dp,
      sens_protein = sens_at(tab_roc, cut), types_frac = prev_t(tab_prev, cut),
      neurons_frac = prev_n(tab_prev, cut), n_types = nrow(tab_prev), n_neurons = sum(tab_prev$n))
  }
  # sensitivity-band: every candidate cut (midpoints of all type medians) with |sens - s0| <= 0.05
  cand <- sort(unique(tab_prev$md)); mids <- (head(cand, -1) + tail(cand, -1)) / 2
  ss <- vapply(mids, function(t) sens_at(tab_roc, t), numeric(1))
  ok <- abs(ss - s0) <= 0.05 + 1e-12
  # contiguous band containing cut0
  i0 <- which.min(abs(mids - cut0)); lo <- i0; hi <- i0
  while (lo > 1 && ok[lo - 1]) lo <- lo - 1
  while (hi < length(mids) && ok[hi + 1]) hi <- hi + 1
  for (nm in c("band low end", "band high end")) {
    cut <- if (nm == "band low end") mids[lo] else mids[hi]
    rows[[length(rows) + 1]] <- data.frame(dataset = ds, sweep = "sensitivity within 0.05 of chosen",
      step = nm, cut = cut, type_pctile = 100 * mean(tab_prev$md[!tab_prev$is_kc] <= cut),
      sens_protein = sens_at(tab_roc, cut), types_frac = prev_t(tab_prev, cut),
      neurons_frac = prev_n(tab_prev, cut), n_types = nrow(tab_prev), n_neurons = sum(tab_prev$n))
  }
  out <- do.call(rbind, rows); out$sens_chosen <- s0; out$n_pos_roc <- sum(tab_roc$is_pep); out
}
sw <- rbind(sweep_one("FAFB", ft, ft %>% dplyr::filter(!is_kc), f_cut0),
            sweep_one("BANC", bt, bt_train, b_cut0))
# full curve for the panel: prevalence across a log grid of cuts
grid <- 10^seq(log10(0.001), log10(0.03), length.out = 120)
curve <- rbind(
  data.frame(dataset = "FAFB", cut = grid, types_frac = vapply(grid, function(t) prev_t(ft, t), 0),
             neurons_frac = vapply(grid, function(t) prev_n(ft, t), 0),
             sens_protein = vapply(grid, function(t) sens_at(ft[!ft$is_kc, ], t), 0)),
  data.frame(dataset = "BANC", cut = grid, types_frac = vapply(grid, function(t) prev_t(bt, t), 0),
             neurons_frac = vapply(grid, function(t) prev_n(bt, t), 0),
             sens_protein = vapply(grid, function(t) sens_at(bt_train, t), 0)))
write.csv(sw, "data/derived/a3_threshold_sweep.csv", row.names = FALSE)
write.csv(curve, "data/derived/a3_threshold_curve.csv", row.names = FALSE)

# ---- (b2) bootstrap over cell types, cut refitted by the paper's rule in each resample ------
# BANC: resample BANC types (all, KC included) -> plateau-start cut on the non-KC resample (SE held at the
#       exported value) -> prevalence; BANC Youden on the same resample, for the own-Youden scenario.
# FAFB: resample FAFB types -> FAFB Youden on the non-KC resample (tie-break only); resample the SHARED types ->
#       concordance cut against the SAME draw's BANC calls -> prevalence over the resampled FAFB types.
draws <- vector("list", NB)
t0 <- Sys.time()
for (b in seq_len(NB)) {
  i_b <- sample.int(nrow(bt), replace = TRUE); bb <- bt[i_b, ]; tr <- bb[!bb$is_kc, ]
  if (sum(tr$is_pep) < 10) next   # compute_threshold.R skips such resamples too
  bcut <- plateau_cut(tr$md, tr$is_pep); byou <- youden(tr$is_pep, tr$md)
  i_f <- sample.int(nrow(ft), replace = TRUE); fb <- ft[i_f, ]
  fyou <- youden(fb$is_pep[!fb$is_kc], fb$md[!fb$is_kc])
  i_s <- sample.int(nrow(sh), replace = TRUE)
  fcut <- concord_cut(sh$fafb_med[i_s], as.integer(sh$banc_med[i_s] > bcut), fyou)
  draws[[b]] <- data.frame(b = b, fafb_cut = fcut, fafb_types = prev_t(fb, fcut), fafb_neurons = prev_n(fb, fcut),
                           banc_cut = bcut, banc_types = prev_t(bb, bcut), banc_neurons = prev_n(bb, bcut),
                           banc_youden_cut = byou, banc_types_youden = prev_t(bb, byou),
                           banc_neurons_youden = prev_n(bb, byou))
  if (b %% 200 == 0) cat(sprintf("  bootstrap %d/%d (%.0fs)\n", b, NB, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
dr <- do.call(rbind, draws)
if (nrow(dr) < 0.95 * NB) warning("a3: only ", nrow(dr), " of ", NB, " resamples had >= 10 positives", call. = FALSE)
write.csv(dr, "data/derived/a3_bootstrap_draws.csv", row.names = FALSE)
pt <- c(fafb_cut = f_cut0, fafb_types = prev_t(ft, f_cut0), fafb_neurons = prev_n(ft, f_cut0),
        banc_cut = b_cut0, banc_types = prev_t(bt, b_cut0), banc_neurons = prev_n(bt, b_cut0),
        banc_youden_cut = b_you0, banc_types_youden = prev_t(bt, b_you0), banc_neurons_youden = prev_n(bt, b_you0))
bs <- data.frame(quantity = names(pt), point = unname(pt),
                 lo95 = vapply(names(pt), function(q) unname(quantile(dr[[q]], 0.025)), 0),
                 hi95 = vapply(names(pt), function(q) unname(quantile(dr[[q]], 0.975)), 0),
                 boot_median = vapply(names(pt), function(q) median(dr[[q]]), 0),
                 n_boot = NB,
                 n_types = ifelse(grepl("^fafb", names(pt)), nrow(ft), nrow(bt)),
                 n_neurons = ifelse(grepl("^fafb", names(pt)), sum(ft$n), sum(bt$n)))
# Sampling-only interval: the cut held FIXED at the exported value, cell types resampled.
# Separates "which types happen to be in the connectome" from "where the cut lands".
fx <- t(vapply(seq_len(NB), function(b) {
  fb <- ft[sample.int(nrow(ft), replace = TRUE), ]; bb <- bt[sample.int(nrow(bt), replace = TRUE), ]
  c(fafb_types = prev_t(fb, f_cut0), fafb_neurons = prev_n(fb, f_cut0),
    banc_types = prev_t(bb, b_cut0), banc_neurons = prev_n(bb, b_cut0))
}, numeric(4)))
bs$fixedcut_lo95 <- NA_real_; bs$fixedcut_hi95 <- NA_real_
for (q in colnames(fx)) {
  bs$fixedcut_lo95[bs$quantity == q] <- quantile(fx[, q], 0.025)
  bs$fixedcut_hi95[bs$quantity == q] <- quantile(fx[, q], 0.975)
}
bs$boot_q25 <- vapply(names(pt), function(q) unname(quantile(dr[[q]], 0.25)), 0)
bs$boot_q75 <- vapply(names(pt), function(q) unname(quantile(dr[[q]], 0.75)), 0)
write.csv(bs, "data/derived/dcv_calls/dcv_rich_prevalence_bootstrap.csv", row.names = FALSE)
print(bs, digits = 4)
print(a_tab, digits = 4)
print(sw, digits = 4)
