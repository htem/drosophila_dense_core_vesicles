#!/usr/bin/env Rscript
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))  # sidecars keep the multiplication sign as UTF-8
# =============================================================================
# Figure 3 v3: row 4 (j, k), the 3d PN exemplar, and S14 panels, on the CONTINUOUS synapse load (ASB 2026-11-09):
# load_s = sum_j exp(-d_sj / 250 nm) over the PN's own NP-DCVs at each T-bar site (medoid point, k = 256), and the
# PN -> receptor-neuron (RN) contrast WITHIN THE DENDRITE (an axon-dendrite difference is not a partner preference).
# Data: data/derived/al_tbar_load/rn_load/
# (R/analysis/al_tbar_load_load_tables.R; O2 R/process/al_tbar_load_load_measure.R).
#   j  cell_dcv_v3_al_pn_rn_ratio_combined      (7/28) per PN, dendritic RN-site / other-site mean load; significance by shuffle
#   k  cell_dcv_v3_al_rn_fold_combined          (7/28) pooled fold by hemisphere, FAFB and BANC
#   d  cell_dcv_v3_exemplar_pn_fafb             (14/28) the rule-chosen PN (rule in al_tbar_load_load_tables.R); alternative
#      cell_dcv_v3_exemplar_pn_alt_fafb         (14/28) the candidate with the strongest RN excess (for the coordinator)
#   S14 cell_dcv_v3_al_rn_band_split_combined   (14/28) the RN excess split into active-zone / perisynaptic / beyond-1-um load
#       cell_dcv_v3_al_rn_fold_definitions_combined (12/28) readouts, comparator, whole neuron vs dendrite
#       cell_dcv_v3_al_rn_fold_partners_combined (9/28) the fold by identified partners at the T-bar
#       cell_dcv_v3_al_density_combined          (9/28) NP-DCV density by AL class (re-save of the row-4 density panel)
#   /usr/local/bin/Rscript R/figures/al_tbar_load_continuous_panels.R [j k d s]
# 3-D renders are exempt from the chart functions: theme_void() + house text.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
if (!exists("write_stat_sidecar")) source("R/startup/stats_sidecar.R")
FIG <- "figure_3"; PAGE_W <- 6.85; S <- 0.625
slot_w <- function(cols) house_w(cols / 28 * PAGE_W)
ROW_H <- 2.15 / S                                           # printed 2.15 in, as the v2 rows
D <- "data/derived/al_tbar_load/rn_load"; STUB <- function(n) file.path("figures", FIG, "links", n)
CF <- paper_col("fafb"); CB <- paper_col("banc"); DSC <- c(FAFB = CF, BANC = CB); DSN <- c(fafb = "FAFB", banc = "BANC")
NOGRID <- theme(panel.grid = element_blank()); .ln <- function(...) sprintf(...)
want <- commandArgs(trailingOnly = TRUE); if (!length(want)) want <- c("j", "k", "d", "s")
FOLD_BR <- c(1/16, 1/4, 1, 4)
.fold_lab <- function(x) vapply(x, function(v) if (v >= 1) paste0(format(v, drop0trailing = TRUE), "\u00d7") else paste0("1/", format(1 / v, drop0trailing = TRUE)), "")
.fmtp <- function(p) if (p < 1e-3) { e <- floor(log10(p)); sprintf("%.0fe%d", p / 10^e, as.integer(e)) } else sprintf("%.2g", p)

#' A key drawn INVISIBLE: its space is kept so the plot area does not move (S14 v3 review: the dataset key appears once per page).
.key_hidden <- function(aes_name) list(
  ggplot2::guides(!!aes_name := ggplot2::guide_legend(nrow = 1, override.aes = list(alpha = 0, colour = NA, fill = NA))),
  ggplot2::theme(legend.text = ggplot2::element_text(colour = NA)))
# ---- shared: pooled folds and the fold chart ------------------------------------------------------------------------------
.fo <- function() { f <- fread(file.path(D, "al_tbar_load_rn_fold.csv")); f[, ds := factor(DSN[dataset], c("BANC", "FAFB"))]; f }
BRK <- c(0.5, 0.75, 1, 1.5, 2, 3)
.fold_plot <- function(f, xlab, key = TRUE, xlim = NULL, ylab = NULL) {
  ggplot(f, aes(fold, row, colour = ds)) + ref_vline(1) +
    geom_errorbar(aes(xmin = lo95, xmax = hi95), width = 0, linewidth = 0.4, orientation = "y", position = position_dodge(width = 0.6)) +
    geom_point(size = 1.2, position = position_dodge(width = 0.6)) +
    scale_x_log10(breaks = BRK, labels = format(BRK, drop0trailing = TRUE, trim = TRUE)) + logticks_paper("b") +
    scale_colour_manual(values = DSC, breaks = c("FAFB", "BANC"), name = NULL, guide = if (key) guide_house_keys() else "none") +
    labs(x = xlab, y = ylab) + theme_house(legend = if (key) "bottom" else "none") + NOGRID +
    (if (!is.null(xlim)) coord_cartesian(xlim = xlim) else NULL) }
# figure 3 (j) and (k) show the same fold side by side: one shared x range (dcv-laptop2 review 2026-11-09); it holds every
# CI of both panels (j 0.89-1.66, k 0.66-1.77)
JK_XLIM <- c(0.6, 1.8)
# v5 (ASB 2026-11-09: "axes not easily understood"): plain-words x title shared by j and k; save_panel reflows it onto two
# lines at 7/28. k takes a y title with short distance categories (long category labels would squeeze the data region);
# j takes the parallel y title "PN hemisphere".
# The title is a plotmath atop() so the two lines are ours (save_panel's wrapper re-flows character titles into balanced
# lines of ~30 characters, which clip at 7/28: ~21 fit when centred on the data region). The block is right-aligned to the
# data region (hjust = 1) so it also spans the y-label gutter; its lines stay centred within it.
JK_XLAB_TXT <- "DCV load at synapses onto receptor neurons \u00f7 others"
JK_XLAB <- quote(atop("DCV load at synapses onto", "receptor neurons \u00f7 others"))
JK_XTH <- theme(axis.title.x = element_text(hjust = 1))

# ---- j: per PN, RN vs other dendritic T-bars ------------------------------------------------------------------------------
if ("j" %in% want) {
  # S14 since v3 (ASB 2026-11-09): re-saved at 14/28 with the PNs split into uniglomerular and multiglomerular, which the
  # width allows and which shows where the pooled excess sits (multiglomerular PNs lean positive).
  pp <- fread(file.path(D, "al_tbar_load_rn_pn.csv"), colClasses = list(character = "pre"))[testable == TRUE & class5 %in% c("uPN", "mPN")]
  CL2 <- c(uPN = "uniglom.", mPN = "multiglom.")
  pp[, grp := factor(paste(DSN[dataset], CL2[class5], sep = "\n"), paste(rep(c("FAFB", "BANC"), each = 2), CL2, sep = "\n"))]
  pp[, ds := DSN[dataset]]
  pp[, sig := fcase(P < 0.05, "higher", P_low < 0.05, "lower", default = "n.s.")]
  pp[, r := pmin(pmax(ratio, 1/30), 30)]
  pp[, fillc := fifelse(sig == "n.s.", house_col("context"), DSC[ds])]
  gs <- pp[, .(n = .N, n_hi = sum(sig == "higher"), n_lo = sum(sig == "lower"), med = stats::median(ratio)), by = grp]
  y_hi <- max(pp$r) * 1.25; y_lo <- min(pp$r) / 1.25
  tx <- rbind(gs[, .(grp, y = y_hi, lab = sprintf("%d higher\nof %d", n_hi, n), vj = 0)], gs[, .(grp, y = y_lo, lab = sprintf("%d lower", n_lo), vj = 1)])
  p <- ggplot(pp, aes(grp, r)) + ref_hline(1) +
    geom_point(aes(fill = I(fillc)), shape = 21, colour = "white", stroke = 0.1, size = 0.9,
               position = position_jitter(width = 0.28, height = 0, seed = 1)) +
    geom_point(data = pp[dm6 == TRUE], shape = 21, fill = NA, colour = house_col("ink"), stroke = 0.45, size = 1.6,
               position = position_jitter(width = 0.28, height = 0, seed = 1)) +
    stat_summary(fun = stats::median, geom = "crossbar", width = 0.6, linewidth = 0.3, colour = house_col("ink")) +
    house_text(data = tx, aes(grp, y, label = lab, vjust = vj), colour = house_col("ink"), lineheight = 0.9) +
    scale_y_continuous(trans = "log2", breaks = FOLD_BR, labels = .fold_lab(FOLD_BR), expand = expansion(mult = c(0.12, 0.16))) +
    labs(x = NULL, y = "DCV load: RN T-bars \u00f7 other T-bars", title = "Per PN, receptor-neuron T-bars are loaded more in some PNs and less in more",
         subtitle = "Dendrite, load (\u03bb 250 nm); filled, P < 0.05 by label shuffle; ringed, DM6; bar, median") +
    theme_house(legend = "none") + NOGRID
  save_panel(p, "cell_dcv_v3_al_pn_rn_ratio_combined", w = slot_w(14), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  ps <- fread(file.path(D, "al_tbar_load_rn_pn_summary.csv"))[!is.na(n_p05)]
  write_stat_sidecar(STUB("cell_dcv_v3_al_pn_rn_ratio_combined"), "S14 v3: per-PN load at receptor-neuron vs other dendritic T-bars (14/28)",
    c("Load at a T-bar site = sum over the PN's own NP-DCVs (final cut033 call, 256 nearest) of exp(-d / 250 nm), d from the site's medoid presynaptic point.",
      "Within the DENDRITE (split-SWC label; BANC neuropil stand-in for 22 PNs without a split: AL = dendrite): mean load at sites with >= 1 receptor-neuron",
      "(ORN/HRN/TRN) partner over sites with identified partners and no RN partner. PNs with >= 30 AL rows and >= 5 dendritic RN and other sites, split by",
      "uniglomerular / multiglomerular (12 BANC PNs without that class are not drawn; they are in the dataset totals below).",
      "Significance per PN: one-sided label shuffle among its dendritic sites (2,000); filled = RN higher (P < 0.05) or lower (P_low < 0.05). Axis capped at 1/30 and 30x.",
      vapply(seq_len(nrow(gs)), function(i) with(gs[i], .ln("%s: %d PNs, median ratio %.2f, RN higher in %d, lower in %d.", gsub("\n", " ", grp), n, med, n_hi, n_lo)), ""),
      vapply(seq_len(nrow(ps)), function(i) with(ps[i], .ln("%s, all testable PNs: %d; median ratio %.2f (shuffle median %.2f); %.0f%% above their shuffle median (binomial P = %s); RN higher in %d (P < 0.05; %.1f expected), lower in %d.",
        DSN[dataset], n_pn, median_ratio, median_null_ratio, 100 * share_above_null_med, .fmtp(p_binom_null), n_p05, expected_p05, n_p05_low)), ""),
      vapply(seq_len(nrow(ps)), function(i) with(ps[i], .ln("%s DM6 PNs: ratios %s; one-sided P %s.", DSN[dataset], dm6_ratios, dm6_P)), ""),
      "Source: data/derived/al_tbar_load/rn_load/al_tbar_load_rn_pn.csv, al_tbar_load_rn_pn_summary.csv."))
}

# ---- k (v3 main): the band folds only, no key (j, the hemisphere fold, carries it) -----------------------------------------
if ("k" %in% want) {
  bs <- fread(file.path(D, "al_tbar_load_rn_band_split.csv"))[side == "all" & grepl("^fold_", quantity)]
  bs[, ds := factor(DSN[dataset], c("BANC", "FAFB"))]
  BL <- c(total = "all", az = "\u2264 0.2 \u00b5m", peri = "0.2\u20131 \u00b5m", far = "> 1 \u00b5m")
  bs[, part := sub("fold_", "", quantity)]; bs[, row := factor(BL[part], rev(BL))]; setnames(bs, "value", "fold")
  p <- .fold_plot(bs, JK_XLAB, key = FALSE, xlim = JK_XLIM, ylab = "DCV distance from T-bar") + JK_XTH +
    labs(title = "The excess is strongest closest to the T-bar", subtitle = "DCV load (\u03bb 250 nm) at PN dendritic synapses onto receptor neurons \u00f7 onto other partners, counting only DCVs at each distance from the T-bar; 95% CI over PNs")
  save_panel(p, "cell_dcv_v3_al_rn_band_fold_combined", w = slot_w(7), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  bt <- fread(file.path(D, "al_tbar_load_rn_band_split.csv"))
  q <- function(d, k) { r <- bt[dataset == d & side == "all" & quantity == k]; .ln("%.2f [%.2f-%.2f]", r$value, r$lo95, r$hi95) }
  write_stat_sidecar(STUB("cell_dcv_v3_al_rn_band_fold_combined"), "Figure 3(k) v3: PN -> RN fold of load (lambda 250 nm), split by the DCV's distance from the T-bar",
    c(.ln("x axis (two lines on the panel): \"%s\" = the fold below; log scale, shared range %.1f-%.1f with (j). y axis: \"DCV distance from T-bar\", rows all / <= 0.2 um / 0.2-1 um / > 1 um.", JK_XLAB_TXT, JK_XLIM[1], JK_XLIM[2]),
      "Load = sum exp(-d/250 nm) over the PN's 256 nearest own NP-DCVs (final cut033 call), split into DCVs <= 0.2 um (active zone), 0.2-1 um (perisynaptic), > 1 um.",
      "Fold of each part: mean at dendritic RN-partner T-bar sites over dendritic sites with identified non-RN partners, pooled over PNs >= 30 AL rows;",
      "95% CI over 2,000 PN resamples (seed 42). Source: data/derived/al_tbar_load/rn_load/al_tbar_load_rn_band_split.csv. No dataset key: (j) carries it.",
      vapply(c("fafb", "banc"), function(d) .ln("%s: total %s; <= 0.2 um %s; 0.2-1 um %s; > 1 um %s.", DSN[d], q(d, "fold_total"), q(d, "fold_az"), q(d, "fold_peri"), q(d, "fold_far")), ""),
      vapply(c("fafb", "banc"), function(d) .ln("%s: extra mean load (RN - other) %s = <= 0.2 um %s + 0.2-1 um %s + > 1 um %s (the full split is S14 cell_dcv_v3_al_rn_band_split_combined).",
        DSN[d], q(d, "diff_total"), q(d, "diff_az"), q(d, "diff_peri"), q(d, "diff_far")), "")),
    table = bs[order(dataset, match(part, names(BL))), .(dataset, part, fold = signif(fold, 3), lo95 = signif(lo95, 3), hi95 = signif(hi95, 3), n_pn)])
}

# ---- k: pooled fold by hemisphere -----------------------------------------------------------------------------------------
if ("j" %in% want || "k" %in% want) {   # the hemisphere fold: figure 3(j) since v3
  f <- .fo()[scope == "dendrite" & comparator == "identified non-RN" & readout == "load_250" & stratum %in% c("all", "pn_side")]
  f[, row := factor(fcase(level == "left", "left PNs", level == "right", "right PNs", default = "both sides"), rev(c("left PNs", "right PNs", "both sides")))]
  p <- .fold_plot(f, JK_XLAB, xlim = JK_XLIM, ylab = "PN hemisphere") + JK_XTH +
    labs(title = "Pooled over PNs, receptor-neuron T-bars carry more load", subtitle = "DCV load (\u03bb 250 nm) at PN dendritic synapses onto receptor neurons \u00f7 onto other partners, by PN hemisphere; 95% CI over PNs")
  save_panel(p, "cell_dcv_v3_al_rn_fold_combined", w = slot_w(7), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  g <- function(d, lv) { r <- f[dataset == d & level == lv]; .ln("%.2f [%.2f-%.2f]", r$fold, r$lo95, r$hi95) }
  write_stat_sidecar(STUB("cell_dcv_v3_al_rn_fold_combined"), "Figure 3(j) v3: PN -> receptor-neuron fold in synapse load, by hemisphere",
    c(.ln("x axis (two lines on the panel): \"%s\" = the fold below; log scale, shared range %.1f-%.1f with (k). y axis: \"PN hemisphere\", rows left PNs / right PNs / both sides. Carries the dataset key for the row.", JK_XLAB_TXT, JK_XLIM[1], JK_XLIM[2]),
      "Synapses = the PN's dendritic T-bar sites; 'onto receptor neurons' = sites with >= 1 ORN/HRN/TRN partner; 'others' = sites with identified partners, none a receptor neuron.",
      "Ratio of mean load (lambda 250 nm) at dendritic RN-partner T-bar sites over dendritic sites with identified non-RN partners, pooled over PNs with >= 30 AL rows;",
      "95% CI over 2,000 PN resamples (seed 42). Source: data/derived/al_tbar_load/rn_load/al_tbar_load_rn_fold.csv.",
      vapply(c("fafb", "banc"), function(d) .ln("%s: left PNs %s, right PNs %s, both sides %s (%d PNs).", DSN[d], g(d, "left"), g(d, "right"), g(d, "all"),
        f[dataset == d & level == "all"]$n_pn), "")),
    table = f[order(dataset, level), .(dataset, level, fold = signif(fold, 3), lo95 = signif(lo95, 3), hi95 = signif(hi95, 3), n_pn, n_rn, n_oth)])
}

# ---- S14 --------------------------------------------------------------------------------------------------------------------
if ("s" %in% want) {
  # band split
  bs <- fread(file.path(D, "al_tbar_load_rn_band_split.csv"))[side == "all"]
  bs[, ds := factor(DSN[dataset], c("BANC", "FAFB"))]
  BL <- c(total = "total load", az = "DCVs \u2264 0.2 \u00b5m", peri = "0.2\u20131 \u00b5m", far = "> 1 \u00b5m")
  b1 <- bs[grepl("^fold_", quantity)][, part := sub("fold_", "", quantity)]
  b1[, row := factor(BL[part], rev(BL))]; b1[, facet := "fold, RN / other T-bars"]; setnames(b1, "value", "fold")
  # additive decomposition: each band's contribution to the RN - other difference in mean load (stable under resampling;
  # the shares are ratios with a near-zero denominator in BANC and are reported as point estimates only)
  b2 <- bs[quantity %in% c("diff_total", "diff_az", "diff_peri", "diff_far")][, part := sub("diff_", "", quantity)]
  b2[, row := factor(BL[part], rev(BL))]; b2[, facet := "extra load, RN \u2212 other"]
  # v4 (dcv-laptop2 review row 5): the fold facet repeated figure 3k, so S14 f shows the additive split only; the band folds
  # stay in this panel's stats file
  pb <- ggplot(b2, aes(value, row, colour = ds)) + ref_vline(0) +
    geom_errorbar(aes(xmin = lo95, xmax = hi95), width = 0, linewidth = 0.4, orientation = "y", position = position_dodge(width = 0.6)) +
    geom_point(size = 1.2, position = position_dodge(width = 0.6)) +
    scale_x_continuous(labels = house_minus) + scale_colour_manual(values = DSC, guide = "none") +
    labs(x = "RN \u2212 other DCV load", y = NULL, title = "Most of the extra load is perisynaptic",
         subtitle = "Difference in mean load (\u03bb 250 nm), RN minus other dendritic T-bars, by the DCV's distance from the T-bar; 95% CI over PNs") +
    theme_house(legend = "none") + NOGRID
  save_panel(pb, "cell_dcv_v3_al_rn_band_split_combined", w = slot_w(14), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  bt <- fread(file.path(D, "al_tbar_load_rn_band_split.csv"))
  q <- function(d, k) { r <- bt[dataset == d & side == "all" & quantity == k]; if (is.na(r$lo95)) .ln("%.2f", r$value) else .ln("%.2f [%.2f-%.2f]", r$value, r$lo95, r$hi95) }
  write_stat_sidecar(STUB("cell_dcv_v3_al_rn_band_split_combined"), "S14 v3: PN -> RN excess in load_250 split by band",
    c("x axis (long form): RN-partner minus other dendritic T-bars, difference in mean load (lambda 250 nm), per band. No dataset key (drawn once, on S14a).",
      "v4: the panel shows the additive split only; the per-band folds (same estimates as figure 3k) are given below for the legend.",
      "load_250 = sum exp(-d/250 nm) over the PN's 256 nearest own NP-DCVs, split into DCVs <= 0.2 um (active zone), 0.2-1 um (perisynaptic), > 1 um.",
      "Fold of each part (RN-partner vs identified non-RN dendritic T-bar sites, pooled over PNs >= 30 AL rows) and each part's share of the RN - other",
      "difference in mean load_250; 95% CI over 2,000 PN resamples (seed 42). Source: data/derived/al_tbar_load/rn_load/al_tbar_load_rn_band_split.csv.",
      vapply(c("fafb", "banc"), function(d) .ln("%s: fold total %s; active zone %s; perisynaptic %s; > 1 um %s.", DSN[d], q(d, "fold_total"), q(d, "fold_az"), q(d, "fold_peri"), q(d, "fold_far")), ""),
      vapply(c("fafb", "banc"), function(d) .ln("%s: extra mean load (RN - other) total %s = active zone %s + perisynaptic %s + > 1 um %s.",
        DSN[d], q(d, "diff_total"), q(d, "diff_az"), q(d, "diff_peri"), q(d, "diff_far")), ""),
      vapply(c("fafb", "banc"), function(d) { r <- bt[dataset == d & side == "all"]; v <- function(k) r[quantity == k, value]
        .ln("%s: share of the extra load (point estimates; their bootstrap CIs are unstable, the denominator nears 0): active zone %.0f%%, perisynaptic %.0f%%, > 1 um %.0f%%; active-zone part of the load at RN sites %.1f%% vs other %.1f%%.",
            DSN[d], 100 * v("share_az.tot_r"), 100 * v("share_peri.tot_r"), 100 * v("share_far.tot_r"), 100 * v("az_of_load_rn"), 100 * v("az_of_load_oth")) }, ""),
      vapply(c("fafb", "banc"), function(d) .ln("%s per PN (PNs with a positive RN - other difference, n = %s): median active-zone share %s, perisynaptic %s.", DSN[d],
        q(d, "per_pn_n_positive"), q(d, "per_pn_median_share_az"), q(d, "per_pn_median_share_peri")), "")),
    table = bt[, .(dataset, side, quantity, value = signif(value, 3), lo95 = signif(lo95, 3), hi95 = signif(hi95, 3))])

  # readouts and scope
  f <- .fo()[stratum == "all"]
  RL <- c(`dendrite|identified non-RN|load_250` = "load (\u03bb 250 nm), primary", `dendrite|PN/LN only|load_250` = "vs PN/LN partners only",
          `dendrite|identified non-RN|load_500` = "load (\u03bb 500 nm)", `dendrite|identified non-RN|load_1000` = "load (\u03bb 1000 nm)",
          `dendrite|identified non-RN|count_1um` = "count \u2264 1 \u00b5m", `dendrite|identified non-RN|count_b1` = "count \u2264 0.2 \u00b5m",
          `whole|identified non-RN|load_250` = "whole neuron (axon + dendrite)", `whole|PN/LN only|load_250` = "whole neuron, vs PN/LN only")
  f[, key := paste(scope, comparator, readout, sep = "|")]; f <- f[key %in% names(RL)]; f[, row := factor(RL[key], rev(RL))]
  p <- .fold_plot(f, "RN / other") + .key_hidden("colour") + labs(title = "The dendritic excess survives every readout; the whole-neuron contrast mixes in the axon",
                                                       subtitle = "Pooled over PNs; 95% CI over PNs")
  save_panel(p, "cell_dcv_v3_al_rn_fold_definitions_combined", w = slot_w(12), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  write_stat_sidecar(STUB("cell_dcv_v3_al_rn_fold_definitions_combined"), "S14 v3: PN -> RN fold under each readout and scope",
    c("x axis (long form): fold, mean at receptor-neuron T-bars over other T-bars. No dataset key (drawn once, on S14a).",
      "Ratio of means over sites pooled over PNs (>= 30 AL rows); 95% CI over 2,000 PN resamples. Whole neuron = every T-bar site of the PN (axon, dendrite,",
      "primary neurite); its comparator includes axonal T-bars in LH / MB calyx, so it contrasts compartments as well as partners.",
      "Source: data/derived/al_tbar_load/rn_load/al_tbar_load_rn_fold.csv; axon-dendrite classification of all partner contrasts in al_tbar_load_rn_axdend.csv."),
    table = f[order(dataset, match(key, names(RL))), .(dataset, readout = RL[key], fold = signif(fold, 3), lo95 = signif(lo95, 3), hi95 = signif(hi95, 3), n_pn, n_rn, n_oth)])

  # partners at the T-bar
  f <- .fo()[scope == "dendrite" & comparator == "identified non-RN" & readout == "load_250" & stratum == "poly_id" & level %in% c("1", "2", "3+")]
  f[, row := factor(paste0(level, ifelse(level == "1", " partner", " partners")), rev(c("1 partner", "2 partners", "3+ partners")))]
  # one-line x title at 9/28 (aesthetic review; the stats / legend give RN / other); no key: one per page, on S14a
  p <- .fold_plot(f, "DCV load fold", key = FALSE) + labs(title = "By identified partners at the T-bar", subtitle = "Dendrite, load (\u03bb 250 nm); 95% CI over PNs")
  save_panel(p, "cell_dcv_v3_al_rn_fold_partners_combined", w = slot_w(9), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  write_stat_sidecar(STUB("cell_dcv_v3_al_rn_fold_partners_combined"), "S14 v3: PN -> RN fold by identified partners at the T-bar site",
    c("x axis (long form): fold of load (lambda 250 nm), receptor-neuron T-bars over other dendritic T-bars. No dataset key (drawn once, on S14a).",
      "As 3(k), stratified by the number of identified partners at the site (n_part_id). Source: data/derived/al_tbar_load/rn_load/al_tbar_load_rn_fold.csv."),
    table = f[order(dataset, level), .(dataset, partners = level, fold = signif(fold, 3), lo95 = signif(lo95, 3), hi95 = signif(hi95, 3), n_pn, n_rn, n_oth)])

  # density re-save at 9/28 (same data and chart as cell_dcv_al_row_density_combined)
  dn <- fread("data/derived/al_tbar_load/al_tbar_load_density_neurons.csv", colClasses = list(character = "id"))
  sm <- fread("data/derived/al_tbar_load/al_tbar_load_density_summary.csv")[subset == "all"]
  ORD <- c("RN", "uPN", "mPN", "LN", "CN"); C5_LAB <- c(RN = "receptor", uPN = "uniglom. PN", mPN = "multiglom. PN", LN = "local", CN = "centrifugal")
  dn <- dn[density > 0]; dn[, ly := log10(density)]; dn[, cls := factor(class5, rev(ORD))]; dn[, ds := factor(dataset, c("BANC", "FAFB"))]
  sm[, cls := factor(class5, rev(ORD))]; sm[, ds := factor(dataset, c("BANC", "FAFB"))]
  hd <- data.table(class5 = c("RN", "uPN", "LN"), v = c((0.32 + 0.38) / 2, 0.21, 1.60))[, cls := factor(class5, rev(ORD))]
  BR <- c(0.1, 0.3, 1, 3, 10)
  wk <- dn[, { q <- quantile(ly, c(.25, .75)); i <- 1.5 * diff(q); .(lo = min(ly[ly >= q[1] - i]), hi = max(ly[ly <= q[2] + i])) }, by = .(cls, ds)]
  lim <- range(c(wk$lo, wk$hi, log10(hd$v))); lim <- lim + c(-1, 1) * 0.03 * diff(lim)
  p <- house_box(dn, cls, ly, fill = ds, horizontal = TRUE, legend = "none") +
    geom_point(data = sm, aes(cls, log10(mean), group = ds), position = position_dodge(width = 0.6), shape = 23, size = 1.1,
               fill = "white", colour = house_col("ink"), stroke = 0.3, inherit.aes = FALSE) +
    geom_point(data = hd, aes(cls, log10(v), shape = "DM6 (hand)"), size = 1.3, stroke = 0.5, colour = house_col("ink"), inherit.aes = FALSE) +
    scale_fill_manual(values = DSC, breaks = c("FAFB", "BANC"), name = NULL, guide = guide_house_keys(order = 1)) +
    scale_shape_manual(values = c(`DM6 (hand)` = 4), name = NULL, guide = guide_house_keys(order = 2)) +
    scale_y_continuous(breaks = log10(BR), labels = format(BR, drop0trailing = TRUE, trim = TRUE)) + scale_x_discrete(labels = C5_LAB) +
    labs(x = NULL, y = "DCVs per \u00b5m", title = "Local neurons are the densest and most variable",
         subtitle = "Box, quartiles; whiskers 1.5 IQR; diamond, mean; cross, Somhegyi 2018 DM6 class mean") +
    house_legend("bottom") + NOGRID + theme(plot.margin = margin(4, 10, 4, 4), legend.location = "plot", legend.spacing.x = grid::unit(.pu(4), "pt")) +
    coord_flip(ylim = lim)
  save_panel(p, "cell_dcv_v3_al_density_combined", w = slot_w(9), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  file.copy(paste0(STUB("cell_dcv_al_row_density_combined"), "_stats.txt"), paste0(STUB("cell_dcv_v3_al_density_combined"), "_stats.txt"), overwrite = TRUE)
}

# ---- d: the PN exemplar -------------------------------------------------------------------------------------------------------
if ("d" %in% want) {
  source("R/figures/panels_presyn_exemplars.R")                 # guarded: defines the v2 render helpers, runs nothing
  V2_MESH <- "data/cache/al_tbar_load/meshes"
  suppressPackageStartupMessages({ library(nat); library(nat.ggplot); library(patchwork) })
  ex <- fread(file.path(D, "al_tbar_load_rn_exemplar.csv"), colClasses = list(character = "pre"))
  dets <- fread("data/derived/al_tbar_load/o2_inputs/al_tbar_load_load_exemplar_dcv_fafb.csv.gz", colClasses = list(character = "root"))
  # every detection (NP and non-NP) of the exemplar roots, same reader / pin / cut033 core3 flags (O2 R/process/al_tbar_load_exemplar_dcv_all.R)
  dall <- fread("data/derived/al_tbar_load/o2_inputs/al_tbar_load_exemplar_dcv_all_fafb.csv.gz", colClasses = list(character = c("root", "group_id")))
  sites <- fread("data/cache/al_tbar_load/al_tbar_load_load_sites_fafb.csv.gz", colClasses = list(character = c("pre", "tbar_id")))[pre %in% ex$pre]
  # ---- v6 (ASB 2026-11-09): zoom >= 2x tighter (5 um), every own T-bar site drawn, and a mesh whose cable edges read ----
  ZOOM_NM <- 5000; ZOOM_BAR <- 1; ZOOM_PX <- 700L; DEPTH_EDGE_NM <- 150; SMOOTH_IT <- 10L
  # the 5 um window: candidate centres on a 120 x 120 grid over the dendritic T-bar sites; count, in the window's inner 80%,
  # dendritic RN T-bar sites, dendritic other-partner sites and NP-DCVs; take the centre with the most of the scarcer kind
  # (max of min(n_RN, n_other)), ties broken by more RN sites, then more other sites, then more NP-DCVs
  .win_balanced <- function(rn, ot, d, S) {
    inn <- 0.4 * S
    g <- CJ(cx = seq(min(c(rn$X, ot$X)), max(c(rn$X, ot$X)), length.out = 120), cy = seq(min(c(rn$Y, ot$Y)), max(c(rn$Y, ot$Y)), length.out = 120))
    cnt <- function(t, cx, cy) sum(abs(t$X - cx) < inn & abs(t$Y - cy) < inn)
    g[, `:=`(nr = mapply(cnt, list(rn), cx, cy), no = mapply(cnt, list(ot), cx, cy), nd = mapply(cnt, list(d), cx, cy))]
    setorder(g[, sc := pmin(nr, no)], -sc, -nr, -no, -nd)
    list(x = g$cx[1] + c(-1, 1) * S / 2, y = g$cy[1] + c(-1, 1) * S / 2, inner = g[1])
  }
# z-buffer render of a mesh in window win (rotated X = x, Y = -y; viewer at low z): returns depth, shade and mask rasters
.zbuf <- function(m, win, N) {
  vb <- m$vb[1:3, , drop = FALSE]; it <- m$it
  X <- vb[1, ]; Y <- -vb[2, ]; Z <- vb[3, ]
  px <- diff(win$x) / N; ny <- round(diff(win$y) / px)
  zb <- matrix(Inf, ny, N); sb <- matrix(NA_real_, ny, N)
  gx <- (X - win$x[1]) / px; gy <- (win$y[2] - Y) / px          # column, row (row 1 = top)
  a <- vb[, it[1, ]]; b <- vb[, it[2, ]]; c <- vb[, it[3, ]]; u <- b - a; v <- c - a
  nz <- u[1, ] * v[2, ] - u[2, ] * v[1, ]; nn <- sqrt((u[2, ] * v[3, ] - u[3, ] * v[2, ])^2 + (u[3, ] * v[1, ] - u[1, ] * v[3, ])^2 + nz^2)
  sh <- abs(nz) / pmax(nn, 1e-12)
  for (f in seq_len(ncol(it))) {
    i <- it[, f]; x <- gx[i]; y <- gy[i]; z <- Z[i]
    c0 <- max(1, ceiling(min(x) - 0.5)); c1 <- min(N, floor(max(x) - 0.5) + 1)
    r0 <- max(1, ceiling(min(y) - 0.5)); r1 <- min(ny, floor(max(y) - 0.5) + 1)
    if (c0 > c1 || r0 > r1) next
    cc <- rep(c0:c1, each = r1 - r0 + 1); rr <- rep(r0:r1, times = c1 - c0 + 1); xs <- cc - 0.5; ys <- rr - 0.5
    d <- (y[2] - y[3]) * (x[1] - x[3]) + (x[3] - x[2]) * (y[1] - y[3]); if (abs(d) < 1e-12) next
    l1 <- ((y[2] - y[3]) * (xs - x[3]) + (x[3] - x[2]) * (ys - y[3])) / d
    l2 <- ((y[3] - y[1]) * (xs - x[3]) + (x[1] - x[3]) * (ys - y[3])) / d; l3 <- 1 - l1 - l2
    ins <- l1 >= -1e-9 & l2 >= -1e-9 & l3 >= -1e-9; if (!any(ins)) next
    zz <- l1[ins] * z[1] + l2[ins] * z[2] + l3[ins] * z[3]; k <- cbind(rr[ins], cc[ins])
    w <- zz < zb[k]; if (any(w)) { zb[k[w, , drop = FALSE]] <- zz[w]; sb[k[w, , drop = FALSE]] <- sh[f] }
  }
  list(z = zb, s = sb, px = px)
}
.shift <- function(M, dr, dc, fill) { R <- matrix(fill, nrow(M), ncol(M)); nr <- nrow(M); nc <- ncol(M)
  R[max(1, 1 + dr):min(nr, nr + dr), max(1, 1 + dc):min(nc, nc + dc)] <- M[max(1, 1 - dr):min(nr, nr - dr), max(1, 1 - dc):min(nc, nc - dc)]; R }
.outline_raster <- function(zb, thr, close_px = 2, edge_px = 1, fill_lo = 0.84, fill_hi = 0.95, edge_grey = 0.45) {
  z <- zb$z; mask <- is.finite(z)
  # close hairline cracks (mesh chunk seams): a pixel off-mask with on-mask pixels on both sides along a row or column
  for (k in seq_len(close_px)) {
    zf <- z; zf[!mask] <- NA
    for (dd in list(c(0, 1), c(1, 0))) {
      a <- .shift(zf, dd[1], dd[2], NA); b <- .shift(zf, -dd[1], -dd[2], NA)
      g <- !mask & !is.na(a) & !is.na(b) & abs(a - b) < thr
      z[g] <- pmin(a[g], b[g]); zb$s[g] <- 0.5; mask <- mask | g }
  }
  zf <- z; zf[!mask] <- NA; e <- matrix(FALSE, nrow(z), ncol(z))
  for (dd in list(c(0, 1), c(1, 0), c(0, -1), c(-1, 0))) {
    n <- .shift(zf, dd[1], dd[2], NA)
    # silhouette: on-mask pixel next to background; occlusion: neighbour is nearer by > thr (the edge goes on the FAR side's
    # boundary pixel, i.e. on the pixel that is occluded, so the front cable keeps its outline)
    e <- e | (mask & is.na(n)) | (mask & !is.na(n) & (zf - n) > thr)
  }
  e[c(1, nrow(e)), ] <- FALSE; e[, c(1, ncol(e))] <- FALSE        # the raster border is the zoom frame, not a silhouette
  if (edge_px > 1) { e0 <- e; for (dd in list(c(0, 1), c(1, 0), c(0, -1), c(-1, 0))) e <- e | .shift(e0, dd[1], dd[2], FALSE) }
  zr <- z[mask]; dn <- (z - min(zr)) / max(diff(range(zr)), 1)            # 0 near .. 1 far
  sh <- zb$s; sh[is.na(sh)] <- 0.5
  gval <- fill_hi - (fill_hi - fill_lo) * (0.6 * dn + 0.4 * (1 - sh))
  gval[e] <- edge_grey; gval[!mask | !is.finite(gval)] <- 1
  rgba <- array(0, c(nrow(z), ncol(z), 4)); for (ch in 1:3) rgba[, , ch] <- gval; rgba[, , 4] <- as.numeric(mask)
  rgba[is.na(rgba)] <- 0; rgba
}
  render <- function(id, stem, why) {
    me <- ex[pre == id]; d <- dets[root == id]; s <- sites[pre == id]
    nn <- dall[root == id & !is_np]; nn <- cbind(nn, .v2_rot(nn$x, nn$y, nn$z))     # own non-NP DCVs
    stopifnot(nrow(d) == dall[root == id & is_np == TRUE, .N])                          # the NP set is the one already drawn
    d <- cbind(d, .v2_rot(d$x, d$y, d$z)); s <- cbind(s, .v2_rot(s$x, s$y, s$z))
    s[, n_id := n_rn_rows + n_pn_rows + n_ln_rows + n_cn_rows + n_oth_rows]
    s[, kind := fifelse(n_rn_rows > 0, "rn", "oth")]
    rn <- s[kind == "rn"]; ot <- s[kind == "oth"]          # every own T-bar site (all 29 RN sites of VM5v are dendritic)
    m <- .v2_mesh_dec(id); mv <- .v2_rot(m$vb[1, ], m$vb[2, ], m$vb[3, ])
    xr <- range(mv$X); yr <- range(mv$Y); span <- max(diff(xr), diff(yr)); pad <- 0.04 * span
    win <- .win_balanced(rn[comp == "dendrite"], ot[comp == "dendrite"], d, ZOOM_NM)
    mesh_col <- paper_col("mid_grey"); RNC <- paper_col("olfactory_receptor_neuron"); OTC <- "#963DA8"   # settings/paper_colours.csv "right" (misc, purple); ASB 2026-11-09: purple, not red, so it parts from the olive NP-DCVs
    # draw order: mesh, NP-DCVs (small, slightly transparent), other-partner T-bars, RN T-bars; T-bars ringed in ink
    NNC <- "#4D4D4D"   # settings/paper_colours.csv "other" (misc, dark grey): own non-NP DCVs
    # layer order (ASB 2026-11-09): mesh, non-NP DCVs, NP-DCVs, other-partner T-bars, RN T-bars
    marks <- function(sz) list(
      geom_point(data = nn, aes(X, Y), colour = NNC, size = sz$nn, stroke = 0, shape = 16, alpha = sz$alpha),
      geom_point(data = d, aes(X, Y), colour = paper_col("dcv"), size = sz$dcv, stroke = 0, shape = 16, alpha = sz$alpha),
      geom_point(data = ot, aes(X, Y), fill = OTC, colour = house_col("ink"), size = sz$ot, stroke = sz$st_ot, shape = 21),
      geom_point(data = rn, aes(X, Y), fill = RNC, colour = house_col("ink"), size = sz$rn, stroke = sz$st_rn, shape = 21))
    top <- yr[2] + pad
    whole <- ggplot() + nat.ggplot::geom_neuron(m, rotation_matrix = V2_ROT, cols = c(mesh_col, mesh_col), alpha = 1) +
      marks(list(nn = 0.25, dcv = 0.35, alpha = 1, ot = 0.55, st_ot = 0.08, rn = 1.25, st_rn = 0.25)) +
      theme_void(base_family = "Helvetica") + theme(legend.position = "none") +
      annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[1], ymax = win$y[2], fill = NA, colour = house_col("ink"), linewidth = 0.3) +
      annotate("text", x = xr[1] - pad, y = top + 0.09 * span, label = me$type, hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$title), family = "Helvetica") +
      .v2_bar(xr + c(-pad, pad), NULL, y0 = yr[1] - pad - 0.03 * span, um = 20) +
      coord_equal(xlim = xr + c(-pad, pad), ylim = c(yr[1] - pad - 0.07 * span, top + 0.10 * span), expand = FALSE, clip = "off")
    # zoom mesh: full-resolution crop, lightly Taubin-smoothed, z-buffered at ~7 nm per pixel (viewer at low z, the frontal
    # view); light fill shaded by depth and facing, outline (grey 45%) where the cable meets background or a nearer cable
    # (depth step > 150 nm), so overlapping neurites separate. Rendered as one raster under the marks.
    mc <- .v2_crop(.v2_ply(id), win); if (SMOOTH_IT > 0) mc <- Rvcg::vcgSmooth(mc, type = "taubin", iteration = SMOOTH_IT)
    img <- .outline_raster(.zbuf(mc, win, ZOOM_PX), DEPTH_EDGE_NM, edge_px = 2, edge_grey = 0.55)   # 55% (v6.1): parts the outline from the dark-grey non-NP DCVs
    band <- diff(win$y) * 0.12
    zoom <- ggplot() + annotation_raster(img, xmin = win$x[1], xmax = win$x[2], ymin = win$y[1], ymax = win$y[2], interpolate = FALSE) +
      marks(list(nn = 0.55, dcv = 0.6, alpha = 0.9, ot = 1.5, st_ot = 0.25, rn = 2.0, st_rn = 0.3)) +
      theme_void(base_family = "Helvetica") + theme(legend.position = "none") +
      annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[1] - band, ymax = win$y[1], fill = "white", colour = NA) +
      annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[1], ymax = win$y[2], fill = NA, colour = house_col("ink"), linewidth = 0.4) +
      .v2_bar(win$x, win$y, y0 = win$y[1] - band / 2, um = ZOOM_BAR) + coord_equal(xlim = win$x, ylim = c(win$y[1] - band, win$y[2]), expand = FALSE)
    dd <- s[comp == "dendrite" & n_id > 0]; dr <- dd[n_rn_rows > 0]; do <- dd[n_rn_rows == 0]
    azr <- sum(dr$l250_az) / sum(dr$load_250); azo <- sum(do$l250_az) / sum(do$load_250)
    f2 <- function(v) format(signif(v, 2), nsmall = if (v >= 1) 1 else 0)   # 3.0, 0.72
    rat <- mean(dr$load_250) / mean(do$load_250)
    key <- .v2_key(data.frame(t = c("own DCVs", "own excluded DCVs", "own T-bars onto receptor neurons", "own T-bars onto other partners"),
                              col = c(paper_col("dcv"), NNC, house_col("ink"), house_col("ink")), shape = c(16, 16, 21, 21),
                              fill = c(NA, NA, RNC, OTC)))
    body <- (whole + zoom + plot_layout(widths = c(1.0, 1.0))) / key + plot_layout(heights = c(v2_h() - V2_KEY_H, V2_KEY_H))
    p <- body + plot_annotation(title = .ln("A DCV-rich projection neuron's T-bars onto receptor neurons (%s)", me$type),
      subtitle = .ln("FAFB root %s, %s side. Load = sum exp(-d / 250 nm) over own NP-DCVs. %s Box: %g um window at right.", id, me$side, why, ZOOM_NM / 1000),
      theme = theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold", family = "Helvetica"),
                    plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text), family = "Helvetica")))
    save_panel(p, stem, v2_w(14), v2_h() + 0.9, fig = FIG, h_main = v2_h(), p_main = body)
    if (stem == "cell_dcv_v3_exemplar_pn_fafb") {
      # ---- compact variant (ASB 2026-11-10): the EM-scale zoom alone, under the AL schematic (7/28 wide, ~0.97 in printed) ----
      # S12 aesthetic review (ASB 2026-11-11, "a small exemplar"): 8/28 (was 7/28); the drawing grows with the width, the key row
      # (house-size text, KH) does not
      # placement classes (ASB 2026-11-30): the gray entry is named in full ("DCVs in placement classes enriched in DCV-poor
      # neurons", the S11 lead's words), so it takes the right column in three lines beside the other three: key 0.50 (was
      # 0.30). The drawing gives up 0.13 in so the panel fits the S11 cell under the schematic (beside g and h) as before
      ZC <- 8; KH <- 0.50
      ZH <- (1.55 - 0.30) * v2_w(ZC) / v2_w(7) - 0.13 + KH   # drawing as at 7/28 (1.55 tall with a 0.30 key), scaled, less 0.13, + the key
      # v2 (ASB 2026-11-10 "there is enough space"): whole-neuron thumbnail with the zoom box | zoom; key below
      kc <- data.frame(t = c("DCVs", "T-bars onto RNs", "T-bars onto others", "DCVs in placement\nclasses enriched in\nDCV-poor neurons"),
                       col = c(paper_col("dcv"), house_col("ink"), house_col("ink"), NNC), shape = c(16, 21, 21, 16),
                       fill = c(NA, RNC, OTC, NA), sz = c(1.1, 1.6, 1.4, 1.1),
                       x = c(0.02, 0.02, 0.02, 0.47), y = c(0.83, 0.50, 0.17, 0.50))
      vkey <- ggplot(kc) + geom_point(aes(x, y), colour = kc$col, fill = kc$fill, shape = kc$shape, size = kc$sz, stroke = 0.3) +
        geom_text(aes(x + 0.035, y, label = t), hjust = 0, vjust = 0.5, size = pt_size(HOUSE_PT$text), lineheight = 0.85,
                  family = "Helvetica", colour = "black") +
        scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
        theme_void(base_family = "Helvetica")
      thumb <- ggplot() + nat.ggplot::geom_neuron(m, rotation_matrix = V2_ROT, cols = c(mesh_col, mesh_col), alpha = 1) +
        marks(list(nn = 0.12, dcv = 0.18, alpha = 1, ot = 0.3, st_ot = 0.05, rn = 0.6, st_rn = 0.15)) +
        theme_void(base_family = "Helvetica") + theme(legend.position = "none") +
        annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[1], ymax = win$y[2], fill = NA, colour = house_col("ink"), linewidth = 0.3) +
        annotate("text", x = xr[1] - pad, y = top + 0.12 * span, label = me$type, hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$text), family = "Helvetica") +
        .v2_bar(xr + c(-pad, pad), NULL, y0 = yr[1] - pad - 0.03 * span, um = 20) +
        coord_equal(xlim = xr + c(-pad, pad), ylim = c(yr[1] - pad - 0.07 * span, top + 0.12 * span), expand = FALSE, clip = "off")
      cbody <- (thumb + zoom + plot_layout(widths = c(1, 1.15))) / vkey + plot_layout(heights = c(ZH - KH, KH))
      save_panel(cbody, "cell_dcv_v4_exemplar_pn_zoom_fafb", v2_w(ZC), ZH, fig = FIG, h_main = ZH, p_main = cbody)
      write_stat_sidecar(STUB("cell_dcv_v4_exemplar_pn_zoom_fafb"), .ln("Figure S11: compact %s zoom (under the schematic)", me$type),
        c(.ln("The %g um zoom window of cell_dcv_v3_exemplar_pn_fafb (same root %s, same marks and colours), without the whole-neuron view (ASB 2026-11-10: fit under the AL schematic).", ZOOM_NM / 1000, id),
          "All numbers for the legend are in cell_dcv_v3_exemplar_pn_fafb_stats.txt."))
    }
    wz <- function(t) sum(t$X >= win$x[1] & t$X <= win$x[2] & t$Y >= win$y[1] & t$Y <= win$y[2])
    write_stat_sidecar(STUB(stem), .ln("Figure 3(d) v3 PN exemplar: %s", me$type),
      c(.ln("Root %s (%s, %s side), FAFB v783. %s", id, me$type, me$side, why),
        "Choice rule (R/analysis/al_tbar_load_load_tables.R, data/derived/al_tbar_load/rn_load/al_tbar_load_rn_exemplar.csv): the soma DCV-rich PN types (presyn_pools_cohort.csv)",
        "make <= 1 receptor-neuron T-bar site per neuron in FAFB (old 3d PN 720575940626682682, VP1m+VP2_lvPN1: 1 site), below the 5-site connection minimum;",
        .ln("so: FAFB uniglomerular PNs in the top quartile of AL-PN NP-DCV density (>= %.2f per um; this PN %.2f) with >= 20 dendritic RN T-bar sites (7 PNs),", me$density_q75, me$density),
        "the one whose dendritic RN / other load ratio is nearest the set's median.",
        "No statistics on the panel (ASB 2026-11-09, v6); the ratio below goes to the legend.",
        .ln("For the legend: dendritic T-bar sites onto receptor neurons %d, mean load (lambda 250 nm) %s; onto identified other partners only %d, %s; ratio %s; one-sided shuffle P = %s.",
            nrow(dr), f2(mean(dr$load_250)), nrow(do), f2(mean(do$load_250)), fmt_fold(rat), signif(me$P, 2)),
        .ln("Share of the load from DCVs <= 0.2 um of the T-bar: RN sites %.0f%%, other dendritic sites %.0f%%.", 100 * azr, 100 * azo),
        .ln("Own non-NP DCVs (all detections minus the cut033 NP call; same pin and flags; R/process/al_tbar_load_exemplar_dcv_all.R on O2): %d on the whole neuron, %d inside the zoom window. Drawn dark grey (#4D4D4D) under the NP-DCVs.", nrow(nn), wz(nn)),
        "Colours (v6.1, ASB 2026-11-09): T-bars onto other partners purple #963DA8 (paper_colours 'right', misc) with an ink ring; onto receptor neurons yellow with an ink ring; NP-DCVs olive.",
        .ln("NP-DCVs drawn: %d (all own NP-DCVs, final cut033 call; no soma exclusion). T-bar sites drawn: %d (all compartments); RN-partner sites (yellow): %d, all dendritic.",
            nrow(d), nrow(s), nrow(rn)),
        .ln("Zoom window %g um square (v6; was 15 um). Centring rule: candidate centres on a 120 x 120 grid over the PN's dendritic T-bar sites; in the window's inner 80%%, count dendritic RN T-bar sites, dendritic other-partner sites and NP-DCVs; take the centre maximising min(n RN, n other), ties broken by more RN, then more other, then more NP-DCVs. Inner 80%%: %d RN, %d other, %d NP-DCVs.", ZOOM_NM / 1000, win$inner$nr, win$inner$no, win$inner$nd),
        .ln("Inside the drawn %g um window: own T-bar sites onto receptor neurons %d; onto other partners only %d (%s); NP-DCVs %d. Scale bar %g um.", ZOOM_NM / 1000, wz(rn), wz(ot),
            paste(sprintf("%s %d", c("dendrite", "axon", "other compartments"), c(wz(ot[comp == "dendrite"]), wz(ot[comp == "axon"]), wz(ot[!comp %in% c("dendrite", "axon")]))), collapse = ", "), wz(d), ZOOM_BAR),
        "Mesh: FlyWire v783 (flywire_v141_m783), fetched on O2 (O2 script f3r_main_fetch_meshes.py, job f182802a); whole view decimated to 30,000 faces (mid grey).",
        .ln("Zoom mesh (v6): full-resolution crop, Taubin-smoothed (%d iterations), z-buffered at %.1f nm per pixel in the frontal view (viewer at low z); light fill shaded by depth and facing; grey (55%%) outline where the cable meets background or a nearer cable (depth step > %g nm), so overlapping neurites separate. Marks drawn in order: mesh, NP-DCVs, other-partner T-bars (red, ringed), RN T-bars (yellow, ringed). T-bar mark = the site's medoid presynaptic point, one per T-bar site (the load rule).", SMOOTH_IT, ZOOM_NM / ZOOM_PX, DEPTH_EDGE_NM)))
  }
  # ASB 2026-11-09 ("population excess" framing): 3d is VM5v_adPN, the candidate with the largest RN / other ratio, which shows
  # where the pooled excess comes from. The median-rule neuron (DM3_adPN) is kept as an unused asset.
  ch <- ex[chosen == TRUE]$pre
  alt <- ex[order(-ratio)][1]$pre
  render(alt, "cell_dcv_v3_exemplar_pn_fafb", "ASB's choice (2026-11-09): the candidate with the largest RN / other ratio, from the PNs that carry the pooled excess.")
  render(ch, "cell_dcv_v3_exemplar_pn_dm3_fafb", "Unused: the median-rule neuron of the candidate set (nearest the median RN / other ratio).")
}
message("al_tbar_load_continuous_panels: done (", paste(want, collapse = " "), ")")
