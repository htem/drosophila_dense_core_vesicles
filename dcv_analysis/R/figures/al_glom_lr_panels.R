#!/usr/bin/env Rscript
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
# =============================================================================
# Figure 3m / S12: is the PN -> receptor-neuron NP-DCV preference a property of a
# glomerulus? Inputs: data/derived/al_glom_lr/type/ (R/analysis/al_glom_lr.R).
#   heatmap  cell_dcv_glom_lr_heatmap_combined   (6/28, row-4 height)  S12, on the winsorised within-PN fold (the
#            estimator with the best within-animal agreement that keeps the cargo meaning): PN type x copy (FAFB left, right; BANC
#            right, left).
#   rnload   cell_dcv_glom_lr_rnload_heatmap_combined (6/28, row-4 height)  candidate 3m: UNNORMALISED NP-DCV load at RN T-bars
#            per type x copy, relative to the dataset median (ASB 2026-11-10).
#   ladder   cell_dcv_glom_lr_ladder_combined    (FIGURE 3m: 6/28, row 2.2 in printed)  agreement of the RN preference between two estimates
#            that share less and less: one PN's two halves, two PNs of a type on one side, on opposite sides, in the other
#            animal; baseline load (other T-bars) beside it as the stereotyped reference. Proposed for S12 page B (or 3m).
#   ceiling  cell_dcv_glom_lr_ceiling_combined   (14/28, S12 page B candidate)  per estimator, measured copy-vs-copy agreement against the
#            site split-half ceiling.
#   forest   cell_dcv_al_rn_az_robustness_combined (FIGURE 3p: 6/28 x 1.15 in; rows 1-9 of the pre-stated criterion) and
#            cell_dcv_al_rn_az_robustness_full_combined (S12, 6/28 x 2.3 in; all variants + null). Robustness of the 3o active-zone result.
#   loadglom cell_dcv_al_pn_rn_load_by_glom_combined (3p candidate 2, 6/28 x 1.15 in): load-weighted PN -> RN connection per glomerulus.
#   glomenrich cell_dcv_al_glom_rn_enrich_combined (FIGURE 3p from 2026-11-11: 6/28 x 2.2 in; band GE_BAND, default az) and
#            cell_dcv_al_glom_rn_enrich_bands_combined (S12, 14/28, both bands, names on every row): PN -> RN enrichment by glomerulus.
#   tdd      cell_dcv_al_tbar_dcv_distance_combined (S12, 20/28 x 1.35 in): own NP-DCVs around T-bar points, FAFB vs BANC.
#   /Library/Frameworks/R.framework/Resources/bin/Rscript R/figures/al_glom_lr_panels.R [heatmap rnload ladder ceiling forest loadglom glomenrich tdd]
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
if (!exists("write_stat_sidecar")) source("R/startup/stats_sidecar.R")
FIG <- "figure_3"; PAGE_W <- 6.85; S <- 0.625
slot_w <- function(cols) house_w(cols / 28 * PAGE_W)
ROW_H <- 2.15 / S
D <- "data/derived/al_glom_lr/type"; STUB <- function(n) file.path("figures", FIG, "links", n)
CF <- paper_col("fafb"); CB <- paper_col("banc"); INK <- paper_col("other")
NOGRID <- theme(panel.grid = element_blank()); .ln <- function(...) sprintf(...)
want <- commandArgs(trailingOnly = TRUE); if (!length(want)) want <- c("heatmap", "ladder", "ceiling")
HM_EST <- "wins"; HM_COLS <- 6
f2 <- function(v) ifelse(is.na(v), "NA", sprintf("%.2f", v))

# ---- heatmap: figure 3m on the winsorised within-PN fold (wins) -------------------------------------------------------------
# Rows: PN types with >= 10 RN T-bar sites in all four copies, ordered by the mean of their four copy values; columns FAFB left,
# FAFB right, BANC right, BANC left (ASB's order, v9); fill = log2 within-PN O/E of NP-DCV load with every T-bar's load capped at
# its PN's other-site 95th percentile, so a handful of extreme T-bars cannot carry a copy.
if ("heatmap" %in% want) {
  cp <- fread(file.path(D, "al_glom_lr_copy.csv"))[estimator == HM_EST & level == "copy"]
  q4 <- cp[, .N, by = glom][N == 4, glom]; h <- cp[glom %in% q4]
  h[, g0 := sub("_[^_]*PN[0-9]*$", "", glom)]; h[, lab := if (anyDuplicated(unique(h[, .(glom, g0)])$g0)) glom else g0]
  ord <- h[, .(m = mean(v)), by = lab][order(m), lab]
  h[, g := factor(lab, ord)]; h[, ds := factor(toupper(dataset), c("FAFB", "BANC"))]
  CPY <- c("FAFB left", "FAFB right", "BANC right", "BANC left"); h[, cpy := factor(paste(ds, side), CPY)]
  h[, lf := pmin(pmax(v, -2), 2)]
  p <- ggplot(h, aes(cpy, g, fill = lf)) + geom_tile(colour = "white", linewidth = 0.4) +
    facet_grid(~ds, scales = "free_x", space = "free_x") +
    scale_fill_paper_div(midpoint = 0, limits = c(-2, 2), breaks = c(-2, 0, 2), labels = c("1/4", "1", "4"), name = "DCV load fold",
                         guide = guide_colourbar(title.position = "top", direction = "horizontal", barheight = grid::unit(5, "pt"),
                                                 barwidth = grid::unit(55, "pt"), order = 1)) +
    scale_x_discrete(expand = c(0, 0), labels = function(x) sub("^(FAFB|BANC) ", "", x)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "Per glomerulus, the RN fold with extreme T-bars capped",
         subtitle = "PN types with \u2265 10 RN T-bar sites in all four hemispheres; rows by mean") +
    theme_house(legend = "bottom") + NOGRID +
    theme(axis.text.y = element_text(size = pt_theme(HOUSE_PT$dense), face = ifelse(grepl("^DM6", levels(h$g)), "bold", "plain")),
          axis.text.x = element_text(size = pt_theme(HOUSE_PT$dense)), axis.ticks = element_blank(), axis.line = element_blank(),
          legend.location = "plot", legend.title = element_text(size = pt_theme(HOUSE_PT$text)), strip.text.x = element_text(face = "plain"),
          legend.justification = "center", legend.margin = margin(0, 8, 0, 8), panel.spacing.x = grid::unit(4, "pt"))
  save_panel(p, "cell_dcv_glom_lr_heatmap_combined", w = slot_w(HM_COLS), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  rr <- fread(file.path(D, "al_glom_lr_rho.csv"))[estimator %in% c(HM_EST, "a")]
  CMPN <- c(lr_fafb = "FAFB left vs right", lr_banc = "BANC left vs right", fb_same_side = "FAFB vs BANC, same side", fb_pooled = "FAFB vs BANC, sides pooled")
  rl <- vapply(seq_len(nrow(rr)), function(i) with(rr[i], .ln("%s, %s: %d types, rho %s [%s to %s], P = %s; ceiling %s.", ifelse(estimator == "a", "within-PN O/E (current)", "winsorised O/E (panel)"),
                                                            CMPN[[comparison]], as.integer(n), f2(rho), f2(lo), f2(hi), signif(p_perm, 2), f2(ceiling))), "")
  tb <- dcast(h, lab ~ cpy, value.var = "v")[, lapply(.SD, function(z) if (is.numeric(z)) sprintf("%.2f", 2^z) else z)]
  write_stat_sidecar(STUB("cell_dcv_glom_lr_heatmap_combined"), "S12 (al_glom_lr; 3m until 2026-11-10): PN -> RN NP-DCV load fold per glomerulus and hemisphere, winsorised within-PN estimator",
    c("Cell = within-PN O/E of NP-DCV load (load_250, lambda 250 nm, final-chain NP-DCVs) with each T-bar's load capped at its PN's 95th percentile of other-T-bar load: sum over the copy's PNs of capped load at RN T-bars / sum of n_RN x the PN's mean capped load at its other identified-partner dendritic T-bars.",
      "The cap keeps the quantity (NP-DCV cargo at RN T-bars relative to the PN's other T-bars) but stops the few heaviest T-bars from carrying a copy; on the uncapped fold FAFB left vs right is 0.37, on the capped one 0.63 (rows below).",
      .ln("Rows: the %d uniglomerular PN types with >= 10 RN T-bar sites in all four hemispheres (unit = PN cell type); %d qualify in >= 2. Ordered by the mean of the four log2 copy values. DM6 bold. Fill capped at 1/4 and 4.", length(q4), cp[, .N, by = glom][N >= 2, .N]),
      "For the legend: Spearman rho between copies over all types qualifying in both copies (not only the rows drawn), 95% CI over type resamples, one-sided permutation P, and the site split-half ceiling (R/analysis/al_glom_lr.R):", rl,
      "Cell values (fold, not log):"), table = tb)
}

# ---- rnload: candidate 3m on the UNNORMALISED NP-DCV load at RN T-bars (ASB 2026-11-10) ---------------------------------------
# Same rows and columns as the heatmap. Fill = log2 of the copy's mean capped load_250 per RN T-bar over its dataset's median copy
# (BANC loads run lower overall; the dataset median is the semantic 1). Source R/analysis/al_glom_lr_unnorm.R.
if ("rnload" %in% want) {
  U <- "data/derived/al_glom_lr/unnorm"
  cu <- fread(file.path(U, "al_glom_lr_unnorm_copy.csv")); q4 <- cu[, .N, by = glom][N == 4, glom]; h <- cu[glom %in% q4]
  h[, v := rn_load_w - stats::median(cu[dataset == .BY$dataset, rn_load_w]), by = dataset]
  h[, g0 := sub("_[^_]*PN[0-9]*$", "", glom)]; h[, lab := if (anyDuplicated(unique(h[, .(glom, g0)])$g0)) glom else g0]
  ord <- h[, .(m = mean(v)), by = lab][order(m), lab]; h[, g := factor(lab, ord)]
  h[, ds := factor(toupper(dataset), c("FAFB", "BANC"))]; CPY <- c("FAFB left", "FAFB right", "BANC right", "BANC left"); h[, cpy := factor(paste(ds, side), CPY)]
  h[, lf := pmin(pmax(v, -2), 2)]
  p <- ggplot(h, aes(cpy, g, fill = lf)) + geom_tile(colour = "white", linewidth = 0.4) + facet_grid(~ds, scales = "free_x", space = "free_x") +
    scale_fill_paper_div(midpoint = 0, limits = c(-2, 2), breaks = c(-2, 0, 2), labels = c("1/4", "1", "4"), name = "DCV load at RN T-bars",
                         guide = guide_colourbar(title.position = "top", direction = "horizontal", barheight = grid::unit(5, "pt"), barwidth = grid::unit(55, "pt"), order = 1)) +
    scale_x_discrete(expand = c(0, 0), labels = function(x) sub("^(FAFB|BANC) ", "", x)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "Per glomerulus, DCV load at RN T-bars (not normalised)",
         subtitle = "Relative to the dataset's median type; rows by mean") +
    theme_house(legend = "bottom") + NOGRID +
    theme(axis.text.y = element_text(size = pt_theme(HOUSE_PT$dense), face = ifelse(grepl("^DM6", levels(h$g)), "bold", "plain")),
          axis.text.x = element_text(size = pt_theme(HOUSE_PT$dense)), axis.ticks = element_blank(), axis.line = element_blank(),
          legend.location = "plot", legend.title = element_text(size = pt_theme(HOUSE_PT$text)), strip.text.x = element_text(face = "plain"),
          legend.justification = "center", legend.margin = margin(0, 8, 0, 8), panel.spacing.x = grid::unit(4, "pt"))
  save_panel(p, "cell_dcv_glom_lr_rnload_heatmap_combined", w = slot_w(HM_COLS), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  rr <- fread(file.path(U, "al_glom_lr_unnorm_rho.csv"))[quantity %in% c("rn_load_w", "oth_load_w", "ratio_w", "dens_um")]
  CMPN <- c(lr_fafb = "FAFB left vs right", lr_banc = "BANC left vs right", fb_pooled = "FAFB vs BANC, sides pooled")
  QN <- c(rn_load_w = "load at RN T-bars (panel)", oth_load_w = "load at other T-bars", ratio_w = "RN / other ratio (3m)", dens_um = "dendritic NP-DCVs per um")
  rl <- vapply(seq_len(nrow(rr)), function(i) with(rr[i], .ln("%s, %s: %d types, rho %s [%s to %s]; ceiling %s.", QN[[quantity]], CMPN[[comparison]], as.integer(n), f2(rho), f2(lo), f2(hi), f2(ceiling))), "")
  vc <- fread(file.path(U, "al_glom_lr_unnorm_varcomp.csv"))[quantity == "rn_load_w"]
  tb <- dcast(h, lab ~ cpy, value.var = "v")[, lapply(.SD, function(z) if (is.numeric(z)) sprintf("%.2f", 2^z) else z)]
  write_stat_sidecar(STUB("cell_dcv_glom_lr_rnload_heatmap_combined"), "S12 (al_glom_lr): unnormalised NP-DCV load at RN T-bars per glomerulus and hemisphere",
    c(.ln("Cell = mean load_250 (lambda 250 nm, final-chain NP-DCVs) over the type's dendritic T-bars onto receptor neurons, each T-bar capped at its PN's 95th percentile of other-T-bar load, divided by the median over that dataset's qualifying copies (FAFB %d, BANC %d). Not normalised by the PN's other T-bars.", cu[dataset == "fafb", .N], cu[dataset == "banc", .N]),
      .ln("Rows: the %d PN types with >= 10 RN T-bar sites in all four hemispheres (as 3m); ordered by the mean of the four log2 values; DM6 bold; fill capped at 1/4 and 4.", length(q4)),
      "For the legend (Spearman over all types qualifying in both copies; 95% CI over type resamples; ceiling = site split-half, Spearman-Brown; densities: binomial split; R/analysis/al_glom_lr_unnorm.R):", rl,
      .ln("Variance of PN-level load at RN T-bars (capped; %d PNs): shared type %.0f%%, animal-specific type %.0f%%, side-specific %.0f%%, individual PN %.0f%%.", vc$n_pn[1],
          100 * vc[term == "shared type (both animals)", share], 100 * vc[term == "animal-specific type", share], 100 * vc[term == "side-specific", share], 100 * vc[term == "individual PN", share]),
      "Cell values (fold over the dataset median):"), table = tb)
}

# ---- loadglom: figure 3p candidate 2 (ASB 2026-11-10) "PN-RN synapses, weighted by DCV-load, by glomerulus" ------------------
# Transposed heatmap: rows = FAFB left, FAFB right, BANC right, BANC left; columns = glomeruli (uPN types pooled) with >= 10 PN -> RN
# T-bars in all four hemispheres, ordered by the FAFB mean (high to low). Fill = log2 of the summed load_250 over the copy's PN -> RN
# T-bars, over its dataset's median copy. Source R/analysis/al_pn_load_pn_rn_load_by_glom.R.
if ("loadglom" %in% want) {
  L <- "data/derived/al_glom_lr/load_by_glom"
  cu <- fread(file.path(L, "al_pn_load_pn_rn_load_by_glom_copy.csv"))[side != "both"]; q4 <- cu[, .N, by = glom][N == 4, glom]
  cu[, v := total - stats::median(total), by = dataset]; h <- cu[glom %in% q4]
  ord <- h[dataset == "fafb", .(m = mean(v)), by = glom][order(-m), glom]; h[, g := factor(glom, ord)]
  CPY <- c("FAFB left", "FAFB right", "BANC right", "BANC left"); h[, cpy := factor(paste(toupper(dataset), side), rev(CPY))]
  h[, lf := pmin(pmax(v, -2), 2)]
  p <- ggplot(h, aes(g, cpy, fill = lf)) + geom_tile(colour = "white", linewidth = 0.4) +
    scale_fill_paper_div(midpoint = 0, limits = c(-2, 2), breaks = c(-2, 0, 2), labels = c("1/4", "1", "4"), name = "Summed load, PN \u2192 RN",
                         guide = guide_colourbar(title.position = "top", direction = "horizontal", barheight = grid::unit(5, "pt"), barwidth = grid::unit(45, "pt"), order = 1)) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0), labels = function(x) sub(" (l|r)(eft|ight)$", " \\U\\1", x, perl = TRUE)) +
    labs(x = NULL, y = NULL, title = "DCV load summed over PN \u2192 RN T-bars, per glomerulus") +
    theme_house(legend = "bottom") + NOGRID +
    theme(axis.text.x = element_text(size = pt_theme(HOUSE_PT$dense), angle = 90, hjust = 1, vjust = 0.5),
          axis.text.y = element_text(size = pt_theme(HOUSE_PT$dense)), axis.ticks = element_blank(), axis.line = element_blank(),
          legend.location = "plot", legend.title = element_text(size = pt_theme(HOUSE_PT$dense), hjust = 0.5), legend.text = element_text(size = pt_theme(HOUSE_PT$dense)),
          legend.justification = "center", legend.margin = margin(0, 4, 0, 4), legend.box.spacing = grid::unit(2, "pt"))
  save_panel(p, "cell_dcv_al_pn_rn_load_by_glom_combined", w = slot_w(6), h = 1.15 / S + 0.9, fig = FIG, h_main = 1.15 / S)
  rr <- fread(file.path(L, "al_pn_load_pn_rn_load_by_glom_rho.csv")); ex <- fread(file.path(L, "al_pn_load_pn_rn_load_by_glom_explained.csv"))
  CMPN <- c(lr_fafb = "FAFB left vs right", lr_banc = "BANC left vs right", fb_pooled = "FAFB vs BANC, sides pooled")
  QN <- c(total = "summed load (panel)", per_syn = "load per PN -> RN synapse", per_tbar = "load per PN -> RN T-bar", n_syn = "PN -> RN synapse count", dens = "dendritic NP-DCVs per um")
  rl <- vapply(seq_len(nrow(rr)), function(i) with(rr[i], .ln("%s, %s: %d glomeruli, rho %s [%s to %s], permutation P = %s.", QN[[quantity]], CMPN[[comparison]], as.integer(n), f2(rho), f2(lo), f2(hi), signif(p_perm, 2))), "")
  el <- vapply(seq_len(nrow(ex)), function(i) with(ex[i], .ln("%s ~ %s: R2 added %s; rho with predictor FAFB %s, BANC %s; residual agreement FAFB L-R %s, BANC L-R %s, FAFB-BANC %s.", QN[[quantity]], predictor,
     f2(r2_added), f2(rho_with_fafb), f2(rho_with_banc), f2(resid_lr_fafb), f2(resid_lr_banc), f2(resid_fb_pooled))), "")
  tb <- dcast(h, glom ~ cpy, value.var = "v")[, lapply(.SD, function(z) if (is.numeric(z)) sprintf("%.2f", 2^z) else z)]
  write_stat_sidecar(STUB("cell_dcv_al_pn_rn_load_by_glom_combined"), "Figure 3p candidate 2 (al_glom_lr): PN -> RN connection weighted by NP-DCV load, per glomerulus and hemisphere",
    c(.ln("Cell = sum of load_250 (lambda 250 nm, final-chain NP-DCVs) over the glomerulus's uniglomerular-PN dendritic T-bars with >= 1 receptor-neuron partner, divided by the median over that dataset's qualifying copies (FAFB %d, BANC %d; copy = glomerulus x side with >= 10 such T-bars). Uncapped, not normalised.", cu[dataset == "fafb", .N], cu[dataset == "banc", .N]),
      .ln("Columns: the %d glomeruli qualifying in all four hemispheres, ordered by the FAFB mean; fill capped at 1/4 and 4.", length(q4)),
      "For the legend (Spearman over all glomeruli qualifying in both copies; 95% CI over glomerulus resamples; one-sided permutation P, 10,000):", rl,
      "What explains it (lm on log2 values with dataset; residual agreement = Spearman of residuals):", el, "Cell values (fold over the dataset median):"), table = tb)
}

# ---- forest: figure 3p (ASB 2026-11-10) robustness of the AL active-zone result in 3o -------------------------------------------
# One row per variant; FAFB and BANC side by side (dodged); point = pooled within-PN O/E of NP-DCV occupancy within 0.2 um (row 2 =
# median PN), bar = 95% CI over PNs; grey band = RN labels shuffled within PN (2.5-97.5% of 200 shuffles); filled point = CI excludes
# 1; dashed line at 1. Two assets: the 3p panel (the nine rows of the pre-stated criterion, 6/28 x 1.15 in) and the full forest
# (all variants, S12). Source R/analysis/al_pn_load_rn_az_robust.R.
if ("forest" %in% want) {
  A <- "data/derived/al_glom_lr/az_robust"; fo <- fread(file.path(A, "al_pn_load_rn_az_robust.csv"), encoding = "UTF-8")
  fo[, ds := factor(toupper(dataset), c("BANC", "FAFB"))]; fo[, sig := lo > 1 | hi < 1]
  SHORT <- c("all PNs, pooled" = "pooled", "median PN" = "median PN", "without the most loaded 5% of PNs" = "drop top 5% PNs", "NP-DCV count, capped per T-bar" = "capped count",
             "within 0.15 \u00b5m" = "\u2264 0.15 \u00b5m", "within 0.3 \u00b5m" = "\u2264 0.3 \u00b5m", "matched on partner count" = "match: partners", "matched on cable caliber" = "match: caliber",
             "olfactory RNs only" = "olfactory RNs", "hygro-/thermo-RNs only" = "hygro/thermo RNs", "left PNs" = "left PNs", "right PNs" = "right PNs", "uniglomerular PNs" = "uPNs",
             "multiglomerular PNs" = "mPNs", "all DCVs" = "all DCVs", "non-NP DCVs only" = "non-NP DCVs", "RN labels shuffled within PN" = "shuffled null")
  stopifnot(all(fo$label %in% names(SHORT)))
  # S12 type sizes: house type ladder (6 pt ticks and row names, 7 pt axis title), the dataset key as a one-line bottom
  # key like (h) and (l), the x title in the page's one wording for this ratio, and the S12 slot (8/28 x 1.40 in).
  draw <- function(x, name, h_print, title, w_cols = 8) {
    x <- copy(x); x[, lab := factor(SHORT[label], rev(unique(SHORT[x[order(order), label]])))]
    pd <- position_dodge(width = 0.7)
    p <- ggplot(x, aes(y = lab, colour = ds, group = ds)) +
      geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.3, colour = INK) +
      geom_linerange(aes(xmin = null_lo, xmax = null_hi), position = pd, linewidth = 1.6, colour = "grey85") +
      geom_linerange(aes(xmin = lo, xmax = hi), position = pd, linewidth = 0.35) +
      geom_point(aes(x = fold, fill = ifelse(sig, as.character(ds), "none")), position = pd, shape = 21, size = 0.9, stroke = 0.35) +
      scale_colour_manual(values = c(FAFB = CF, BANC = CB), breaks = c("FAFB", "BANC"), name = NULL) +
      scale_fill_manual(values = c(FAFB = CF, BANC = CB, none = "white"), guide = "none") +
      scale_x_continuous(trans = "log2", breaks = c(0.5, 1, 2), labels = c("1/2", "1", "2"), limits = c(0.35, 2.6), oob = scales::squish) +
      guides(colour = guide_house_keys(override.aes = list(shape = 16, size = 1.2, linewidth = 0))) +
      labs(x = "RN \u00f7 other T-bars (fold)", y = NULL, title = title) +
      theme_house(legend = "bottom") + theme(panel.grid = element_blank())
    save_panel(p, name, w = slot_w(w_cols), h = h_print / S + 0.9, fig = FIG, h_main = h_print / S, axis_one_line = TRUE) }
  MAIN <- 1:9   # pooled, median PN, drop 5%, capped, 0.15 and 0.3 um, partner count, caliber, ORN only
  # titles (auto-collected legend; ASB 2026-11-13): the band by distance, never "active zone" (FAFB and BANC synapse points differ by ~0.1-0.2 um)
  draw(fo[order %in% MAIN], "cell_dcv_al_rn_az_robustness_combined", 1.40, "Robustness of the RN preference within 0.2 \u00b5m of the T-bar")
  draw(fo, "cell_dcv_al_rn_az_robustness_full_combined", 2.3, "Robustness of the RN preference within 0.2 \u00b5m of the T-bar, all variants", w_cols = 6)
  rl <- vapply(seq_len(nrow(fo)), function(i) with(fo[i], .ln("%2d %s, %s: %s [%s to %s]; shuffle null %s to %s; %d PNs, %d RN T-bars%s", order, toupper(dataset), label, f2(fold), f2(lo), f2(hi), f2(null_lo), f2(null_hi), as.integer(n_pn), as.integer(n_rn),
                ifelse(is.na(robust_both), "", ifelse(robust_both, "; ROBUST in both", "; not robust in both")))), "")
  for (nm in c("cell_dcv_al_rn_az_robustness_combined", "cell_dcv_al_rn_az_robustness_full_combined"))
    write_stat_sidecar(STUB(nm), "S12 (al_glom_lr): robustness of the PN -> RN NP-DCV preference within 0.2 um of the T-bar",
      c("Fold = pooled within-PN O/E: sum over PNs of NP-DCV occupancy (>= 1 final-chain NP-DCV within 0.2 um of the T-bar) at RN T-bars / sum of n_RN x the PN's occupancy at its other identified-partner dendritic T-bars (figure 3k population: AL PNs >= 30 AL rows; a PN enters with >= 1 RN and >= 5 other T-bars). Row 2 = median per-PN fold over PNs with >= 5 RN T-bars.",
        "95% CI over PN resamples (2,000); grey band = 2.5-97.5% of the same estimator after shuffling RN labels among each PN's T-bars (200). Filled point = CI excludes 1.",
        "Pre-stated criterion: 'robust' = fold > 1 with CI excluding 1 in both datasets, for variants 1-9 (the 3p panel shows the variants of 1-6 plus ORN only; the full forest adds hygro/thermo RNs, hemispheres, PN classes, vesicle sets and the null).",
        "Rows (order, dataset, variant: fold [95% CI]; null band; n):", rl), table = fo[, .(order, dataset, label, fold = f2(fold), lo = f2(lo), hi = f2(hi), null_lo = f2(null_lo), null_hi = f2(null_hi), n_pn, n_rn, robust_both)])
}

# ---- glomenrich: FIGURE 3p (ASB 2026-11-11) PN -> RN synapse NP-DCV enrichment, glomerulus by glomerulus -------------------------
# Rows = glomeruli (uniglomerular PNs, sides pooled) qualifying in both datasets, ordered by the mean of the FAFB and BANC log2 folds;
# point = pooled within-glomerulus fold (RN vs other T-bars of the same PNs), bar = 95% CI (PNs, then T-bars, resampled), FAFB / BANC
# dodged, filled = CI excludes 1; left strip = odour scene of the glomerulus's receptor neurons (S14 key); asterisk = CI excludes 1
# in both datasets, same direction. 3p: one band, 6/28 x 2.2 in; S12: both bands, names on every row.
# Source R/analysis/al_pn_load_glom_rn_enrich.R.
if ("glomenrich" %in% want) {
  E <- "data/derived/al_glom_lr/glom_enrich"; ge <- fread(file.path(E, "al_pn_load_glom_rn_enrich_glom.csv"))[side == "both"]
  BANDN <- c(az = "\u2264 0.2 \u00b5m (occupancy)", peri = "0.2\u20131 \u00b5m (NP-DCV count)", peri_vol = "0.2\u20131 \u00b5m, per cable volume")
  SCN <- function(x) { k <- fifelse(is.na(x), NA_character_, x)
    hx <- vapply(k, function(z) { if (is.na(z)) return("grey85"); if (grepl("^(cooling|heating)", z)) return(paper_col("thermosensory", type = "modality"))
      if (grepl("^(dry|humid|evaporation)", z)) return(paper_col("hygrosensory", type = "modality"))
      tryCatch(paper_col(z, type = "odour_class"), error = function(e) "grey85") }, "")
    unname(hx) }
  draw_ge <- function(bands, name, w_cols, h_print, label_all = TRUE, gset = NULL) {
    x <- ge[band %in% bands]; q2 <- x[, .N, by = .(glom, band)][N == 2, unique(glom)]; x <- x[glom %in% q2]
    if (!is.null(gset)) x <- x[glom %in% gset]
    ordb <- bands[1]; ord <- x[band == ordb, .(m = mean(log2(fold))), by = glom][order(m), glom]
    x[, g := factor(glom, ord)]; x[, ds := factor(toupper(dataset), c("BANC", "FAFB"))]; x[, bandf := factor(BANDN[band], BANDN[bands])]
    x[, sig := lo > 1 | hi < 1]; x[, lf := pmin(pmax(log2(fold), -2.9), 2.4)]
    x[, `:=`(llo = pmin(pmax(log2(lo), -2.9), 2.4), lhi = pmin(pmax(log2(hi), -2.9), 2.4))]
    both <- x[, .(both = all(lo > 1) || all(hi < 1)), by = .(glom, bandf)][both == TRUE]
    sc <- unique(x[, .(g, scene)]); sc[, hex := SCN(scene)]; sc <- sc[, .(bandf = factor(BANDN[bands], BANDN[bands])), by = .(g, scene, hex)]
    pd <- position_dodge(width = 0.6)
    # S12 aesthetic review (ASB 2026-11-11): the odour-scene strip had no key on any built page (its S14 key is parked), so it
    # gets one here, two lines at most; the dataset key gives way to it (a third key line would break the two-line rule; the
    # FAFB / BANC hues are keyed in (d), (g), (h), (j) and (k) of the same page). House type ladder (was 5 pt throughout).
    SCL <- c(pheromone_volatile = "pheromone", fruity_volatile = "fruity", decaying_fruit_volatile = "decaying",
             yeasty_volatile = "yeasty", alcoholic_fermentation_volatile = "fermentation", aversive_volatile = "aversive",
             carbon_dioxide_volatile = "CO\u2082", none = "none")
    sc[, sk := fifelse(is.na(scene) | scene == "" | !scene %in% names(SCL), "none", scene)]
    SCH <- setNames(vapply(names(SCL), function(k) if (k == "none") "grey85" else SCN(k), ""), names(SCL))
    lv_sc <- intersect(names(SCL), unique(sc$sk))
    p <- ggplot(x, aes(y = g)) +
      geom_tile(data = sc, aes(x = -3.25, y = g, fill = sk), width = 0.3, height = 0.9, inherit.aes = FALSE) +
      geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = INK) +
      geom_linerange(aes(xmin = llo, xmax = lhi, colour = ds, group = ds), position = pd, linewidth = 0.3) +
      geom_point(aes(x = lf, colour = ds, group = ds, shape = sig), position = pd, size = 0.75, stroke = 0.3, fill = "white") +
      geom_text(data = both, aes(x = 2.55, y = glom, label = "*"), inherit.aes = FALSE, size = pt_size(HOUSE_PT$text), vjust = 0.75) +
      scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21), guide = "none") +
      scale_colour_manual(values = c(FAFB = CF, BANC = CB), breaks = c("FAFB", "BANC"), name = NULL, guide = "none") +
      scale_fill_manual(values = SCH, breaks = lv_sc, labels = SCL[lv_sc], name = NULL,
                        guide = guide_house_keys(nrow = 2)) +
      scale_x_continuous(breaks = c(-2, -1, 0, 1, 2), labels = c("1/4", "1/2", "1", "2", "4"), limits = c(-3.45, 2.75), expand = c(0, 0)) +
      labs(x = "RN \u00f7 other T-bars (fold)", y = NULL) +
      theme_house(legend = "bottom") + theme(panel.grid = element_blank(), legend.key.spacing.x = grid::unit(2, "pt"), legend.location = "plot",
        axis.ticks.y = element_blank(), strip.text.x = element_text(face = "plain"), panel.spacing.x = grid::unit(4, "pt"))
    if (length(bands) > 1) p <- p + facet_grid(~bandf)
    if (!label_all) { lv <- levels(x$g); keep <- seq_along(lv) %% 2 == 0
      p <- p + scale_y_discrete(labels = ifelse(keep, lv, "")) }
    save_panel(p, name, w = slot_w(w_cols), h = h_print / S + 0.9, fig = FIG, h_main = h_print / S)
    list(x = x, both = both) }
  B3P <- Sys.getenv("GE_BAND", "az")
  G30 <- fread(file.path(E, "al_pn_load_glom_rn_enrich30_set.csv"))$glom   # ASB 2026-11-11: >= 30 PN -> RN T-bars in both datasets
  r3 <- draw_ge(B3P, "cell_dcv_al_glom_rn_enrich_combined", 9, as.numeric(Sys.getenv("GE_H", "1.90")), label_all = TRUE, gset = G30)   # S12 (2026-11-11 aesthetic review): 9/28 x 1.90 in
  r12 <- draw_ge(c("az", "peri", "peri_vol"), "cell_dcv_al_glom_rn_enrich_bands_combined", 20, 4.2, label_all = TRUE)
  rr <- fread(file.path(E, "al_pn_load_glom_rn_enrich_rho.csv")); cal <- fread(file.path(E, "al_pn_load_glom_rn_enrich_calib.csv")); scn <- fread(file.path(E, "al_pn_load_glom_rn_enrich_scene.csv"))
  CMPN <- c(lr_fafb = "FAFB left vs right", lr_banc = "BANC left vs right", fb_pooled = "FAFB vs BANC (sides pooled)")
  rl <- vapply(seq_len(nrow(rr)), function(i) with(rr[i], .ln("%s, %s: %d glomeruli, rho %s [%s to %s], permutation P = %s.", band, CMPN[[comparison]], as.integer(n), f2(rho), f2(lo), f2(hi), signif(p_perm, 2))), "")
  cnt <- ge[band %in% c("az", "peri", "peri_vol"), .(n = .N, enr = sum(call == "enriched"), dep = sum(call == "depleted")), by = .(dataset, band)]
  cl2 <- cal[, .(enr = mean(n_enriched), dep = mean(n_depleted)), by = .(dataset, band)]
  cnl <- vapply(seq_len(nrow(cnt)), function(i) with(cnt[i], { k <- cl2[dataset == cnt$dataset[i] & band == cnt$band[i]]
            .ln("%s %s: %d glomeruli, %d enriched, %d depleted%s.", toupper(dataset), band, n, enr, dep, if (nrow(k)) sprintf(" (RN-label shuffle: %.1f enriched, %.1f depleted on average)", k$enr, k$dep) else "") }), "")
  scl <- vapply(seq_len(nrow(scn)), function(i) with(scn[i], .ln("%s %s: %d of %d enriched glomeruli are food (of %d food glomeruli in %d); Fisher OR %s, P = %s; median fold food %s vs other %s, Wilcoxon P = %s; Kruskal-Wallis over classes P = %s.",
            toupper(dataset), band, n_enriched_food, n_enriched, n_food, n_glom, f2(fisher_or), signif(fisher_p, 2), f2(median_fold_food), f2(median_fold_other), signif(wilcox_p, 2), signif(kruskal_class_p, 2))), "")
  tb <- dcast(ge[band %in% c("az", "peri", "peri_vol")], glom + scene ~ dataset + band, value.var = "fold")[, lapply(.SD, function(z) if (is.numeric(z)) sprintf("%.2f", z) else z)]
  s30 <- fread(file.path(E, "al_pn_load_glom_rn_enrich30_summary.csv")); r30 <- fread(file.path(E, "al_pn_load_glom_rn_enrich30_rho.csv"))
  l30 <- c(.ln("3p ROWS: the %d glomeruli with >= 30 PN -> RN T-bar sites (sides pooled) in BOTH datasets: %s. Every row named; ordered by the mean of the FAFB and BANC log2 folds. Axis 1/8 to 4: CIs whose lower bound is 0 (a resample with no occupied RN T-bar) run to the left edge; no point is clipped in this set.", length(G30), paste(sort(G30), collapse = ", ")),
           vapply(seq_len(nrow(s30)), function(i) with(s30[i], .ln("Filtered set, %s %s: %d glomeruli, %d enriched, %d depleted%s.", dataset, band, n, enriched, depleted, if (is.na(median_fold)) "" else sprintf(", median fold %.2f", median_fold))), ""),
           vapply(seq_len(nrow(r30)), function(i) with(r30[i], .ln("Filtered set, %s, %s: %d glomeruli, rho %s [%s to %s], permutation P = %s.", band, CMPN[[comparison]], as.integer(n), f2(rho), f2(lo), f2(hi), signif(p_perm, 2))), ""))
  for (nm in c("cell_dcv_al_glom_rn_enrich_combined", "cell_dcv_al_glom_rn_enrich_bands_combined"))
    write_stat_sidecar(STUB(nm), if (nm == "cell_dcv_al_glom_rn_enrich_combined") "Figure S11 (al_glom_lr): PN -> RN synapse NP-DCV enrichment by glomerulus, glomeruli with >= 30 PN -> RN T-bars in both datasets" else "S12 (al_glom_lr): PN -> RN synapse NP-DCV enrichment by glomerulus, all qualifying glomeruli, three bands",
      c("Fold = pooled within-glomerulus O/E: sum over the glomerulus's uniglomerular PNs of the readout at T-bars onto receptor neurons / sum of n_RN x the PN's mean readout at its other identified-partner dendritic T-bars. Readouts: <= 0.2 um = occupancy (>= 1 own final-chain NP-DCV within 0.2 um of the T-bar point); 0.2-1 um = NP-DCV count in that shell.",
        .ln("A PN enters with >= 1 RN and >= 5 other T-bars; a glomerulus (sides pooled) with >= 10 RN T-bars. Rows: glomeruli qualifying in both datasets, ordered by the mean log2 fold at %s. 95%% CI: PNs then T-bars resampled (2,000). Filled point: CI excludes 1. Asterisk: CI excludes 1 in both datasets, same direction. Strip: odour scene (modal cell_function_detailed of the glomerulus's FAFB receptor neurons; S14 key).", B3P),
        if (nm == "cell_dcv_al_glom_rn_enrich_combined") l30 else character(0),
        "Counts (all qualifying glomeruli per dataset, >= 10 RN T-bars; the S12 rows):", cnl,
        "Agreement of the per-glomerulus log2 fold (Spearman; 95% CI over glomerulus resamples; one-sided permutation P, 10,000):", rl,
        "Odour scene / valence (hemibrainr::odour_scenes classes; food = fruity, decaying fruit, yeasty, alcoholic fermentation):", scl,
        "Glomerulus folds:"), table = tb)
}

# ---- tdd: S12 / reviewer (ASB 2026-11-11, "active zone" check) own-DCV density around T-bar points, FAFB vs BANC ------------------
# a: AL synapse rows, NP-DCV g(r) (observed / uniform-in-cytoplasm expected) around each point definition: FAFB's single point; BANC
#    presyn, row (X,Y,Z) and postsyn. b: the same for T-bar sites by class (RN, other, axon). c: RN / other within-PN fold by distance.
# 50-nm bins to 1 um; bands = 95% CI over PNs. Source R/analysis/al_pn_load_tbar_dcv_distance.R.
if ("tdd" %in% want) {
  T <- "data/derived/al_glom_lr/tbar_distance"; g <- fread(file.path(T, "al_tbar_distance_g.csv"))[set == "np" & b < 1000]; rf <- fread(file.path(T, "al_tbar_distance_rnfold.csv"))[set == "np" & b < 1000]
  g[, r := (b + 25) / 1000]; rf[, r := (b + 25) / 1000]
  # tints of the dataset colours, mixed toward white from the palette (criterion 12: no hex at the call site; were #7FA7B8 /
  # #B9CED7 / #F2B27E / #F7D6B9, the same lightness steps)
  tint <- function(col, f) grDevices::colorRampPalette(c(col, "white"))(101)[round(100 * f) + 1]
  PT <- c("FAFB point" = CF, "BANC presyn" = CB, "BANC row" = tint(CB, 0.45), "BANC postsyn" = tint(CB, 0.68))
  a <- g[cls == "al_row"][, lab := factor(fifelse(dataset == "fafb", "FAFB point", paste("BANC", point)), names(PT))]
  # S12 (2026-11-11): 20/28. Aesthetic review (ASB 2026-11-11): house type ladder (was 5 pt throughout), one axis vocabulary
  # across the three plots (y: the same title for a and b, the page's RN / other wording for c; x: "distance from ..."), and
  # x titles as expressions so the wrapper keeps them on one line (they fit; the y titles wrap to two);
  # every key at the bottom in at most two lines (were one-column stacks of four and six inside the plots); 1.60 in high.
  th <- theme_house(legend = "bottom") + theme(panel.grid = element_blank(), legend.key.spacing.x = grid::unit(3, "pt"))
  xs <- scale_x_continuous(breaks = c(0, 0.2, 0.5, 1), labels = c("0", "0.2", "0.5", "1"), limits = c(0, 1), expand = c(0, 0))
  YG <- "DCV density (\u00d7 uniform)"
  pa <- ggplot(a, aes(r, g, colour = lab, fill = lab)) + annotate("rect", xmin = 0, xmax = 0.2, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, colour = INK) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.25, colour = NA) + geom_line(linewidth = 0.45) +
    scale_colour_manual(values = PT, name = NULL) + scale_fill_manual(values = PT, guide = "none") + xs + labs(x = expression("distance from synapse (\u00b5m)"), y = YG) + th +
    guides(colour = guide_house_keys(nrow = 2))
  CC <- c("FAFB RN" = CF, "FAFB other" = tint(CF, 0.45), "FAFB axon" = tint(CF, 0.68), "BANC RN" = CB, "BANC other" = tint(CB, 0.45), "BANC axon" = tint(CB, 0.68))
  b2 <- g[point == "site"][, lab := factor(paste(toupper(dataset), fifelse(cls == "rn", "RN", cls)), names(CC))]
  pb <- ggplot(b2, aes(r, g, colour = lab, fill = lab)) + annotate("rect", xmin = 0, xmax = 0.2, ymin = -Inf, ymax = Inf, fill = "grey93") +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, colour = INK) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) + geom_line(linewidth = 0.45) +
    scale_colour_manual(values = CC, name = NULL, labels = c("FAFB RN", "other", "axon", "BANC RN", "other", "axon")) +
    scale_fill_manual(values = CC, guide = "none") + xs + labs(x = expression("distance from T-bar (\u00b5m)"), y = YG) + th +
    guides(colour = guide_house_keys(nrow = 2))
  rf[, ds := factor(toupper(dataset), c("FAFB", "BANC"))]
  pc <- ggplot(rf, aes(r, fold, colour = ds, fill = ds)) + annotate("rect", xmin = 0, xmax = 0.2, ymin = 0, ymax = Inf, fill = "grey93") +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, colour = INK) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.25, colour = NA) + geom_line(linewidth = 0.45) +
    scale_colour_manual(values = c(FAFB = CF, BANC = CB), name = NULL) + scale_fill_manual(values = c(FAFB = CF, BANC = CB), guide = "none") +
    scale_y_continuous(trans = "log2", breaks = c(0.5, 1, 2), labels = c("1/2", "1", "2")) + coord_cartesian(ylim = c(0.4, 3)) + xs +
    labs(x = expression("distance from T-bar (\u00b5m)"), y = "RN \u00f7 other T-bars (fold)") + th + guides(colour = guide_house_keys(nrow = 1))
  p <- patchwork::wrap_plots(pa, pb, pc, nrow = 1)
  save_panel(p, "cell_dcv_al_tbar_dcv_distance_combined", w = slot_w(20), h = 1.60 / S + 0.9, fig = FIG, h_main = 1.60 / S)
  on <- fread(file.path(T, "al_tbar_distance_onset.csv")); pts <- rbindlist(lapply(c("fafb", "banc"), function(d) fread(file.path(T, sprintf("al_tbar_distance_points_%s.csv", d)))))
  ol <- vapply(seq_len(nrow(on)), function(i) with(on[i], .ln("%s %s %s (%s): first 50-nm bin with lower CI > 1 at %s nm, run to %s nm; peak %s at %s nm; 0-50 %s, 50-100 %s, 100-150 %s, 150-200 %s, 200-250 %s; 1-1.5 um %s.",
        toupper(dataset), cls, point, measure, first_excess_nm, run_end_nm, f2(peak), peak_nm, f2(v_0_50), f2(v_50_100), f2(v_100_150), f2(v_150_200), f2(v_200_250), f2(v_far))), "")
  write_stat_sidecar(STUB("cell_dcv_al_tbar_dcv_distance_combined"), "S12 / reviewer (al_glom_lr): own NP-DCVs around AL PN T-bar points, FAFB vs BANC (the 'active zone' check)",
    c("g = observed own NP-DCVs at each distance / expected if the PN's DCVs filled its own cytoplasm uniformly, compartment by compartment (SWC cable volume; 10 simulated points per detection; expected scaled by the PN's NP fraction). 50-nm bins; CI over PNs (1,000). Grey = 0-0.2 um.",
      "a: up to 300 AL synapse rows per PN, every point the table holds (FAFB one point; BANC presyn_xyz, X,Y,Z, postsyn_xyz). b: T-bar sites (FAFB = the row point; BANC = presyn) by class; axon sites <= 400 per PN. c: within-PN O/E of the NP-DCV count in each bin, RN vs other dendritic T-bars.",
      "Point separations (BANC, nm, quantiles) and FAFB prepost tabulation:", paste(pts$dataset, pts$what, signif(pts$value, 4)),
      "Curve summaries:", ol))
}

# ---- ladder -----------------------------------------------------------------------------------------------------------------
if ("ladder" %in% want) {
  pp <- fread(file.path(D, "al_glom_lr_pn_pairs.csv"))[metric %in% c(HM_EST, "base")]
  REL <- c("same PN, split halves" = "one PN, halves", "same side" = "same side",
           "opposite side" = "opposite sides", "other dataset" = "FAFB vs BANC")
  pp[, rel := factor(REL[cls], rev(REL))]
  pp[, grp := fifelse(ds == "fafb", "FAFB", fifelse(ds == "banc", "BANC", "FAFB vs BANC"))]
  pp[, what := factor(fifelse(metric == HM_EST, "RN T-bars", "other T-bars"), c("RN T-bars", "other T-bars"))]
  dodge <- c(FAFB = 0.16, BANC = -0.16, "FAFB vs BANC" = 0)
  pp[, y := as.numeric(rel) + dodge[grp]]
  COLS <- c(FAFB = CF, BANC = CB, "FAFB vs BANC" = INK)
  p <- ggplot(pp, aes(x = icc, y = y, colour = grp, shape = what)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = house_col("ref"), linewidth = 0.3) +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.35, alpha = 0.7, orientation = "y", show.legend = FALSE) +
    geom_point(size = pt_size(5), stroke = 0.5, fill = "white") +
    scale_colour_manual(values = COLS, guide = "none") +
    scale_shape_manual(values = c("RN T-bars" = 16, "other T-bars" = 21), name = NULL,
                       labels = c("RN T-bars" = "RN fold", "other T-bars" = "baseline")) +
    scale_y_continuous(breaks = seq_along(levels(pp$rel)), labels = levels(pp$rel), expand = expansion(add = 0.4)) +
    scale_x_continuous(limits = c(-0.3, 1.02), breaks = c(0, 0.5, 1), labels = house_minus) +
    labs(x = "agreement (r)", y = NULL,
         title = "The RN preference belongs to the PN, not its glomerulus",
         subtitle = "Uniglomerular PNs with \u2265 5 RN T-bar sites; pairs of PNs of one type") +
    theme_house(legend = "bottom") + NOGRID +
    theme(legend.margin = margin(0, 0, 0, 0), legend.box.spacing = grid::unit(2, "pt"), legend.justification = "left",
          legend.location = "plot")
  # figure 3m (ASB approved 2026-11-10, wording B): 6/28 of the page, row 2.2 in printed
  save_panel(p, "cell_dcv_glom_lr_ladder_combined", w = slot_w(6), h = 2.2 / S + 0.9, fig = FIG, h_main = 2.2 / S)
  tb <- pp[order(metric, rel, grp), .(readout = fifelse(metric == HM_EST, "RN fold (winsorised within-PN O/E, as 3m)", "other-T-bar load (log2 mean)"),
                                      relation = as.character(rel), dataset = grp, pairs, units, icc = f2(icc), lo = f2(lo), hi = f2(hi))]
  write_stat_sidecar(STUB("cell_dcv_glom_lr_ladder_combined"), "Figure 3m (al_glom_lr): agreement of the PN -> RN NP-DCV preference between PNs",
    c("Per PN (uniglomerular, >= 30 AL rows, >= 5 RN T-bar sites, >= 5 other identified-partner dendritic T-bar sites): RN fold = log2 of mean load_250 at RN T-bars over mean at the PN's other T-bars, each T-bar capped at the PN's other-site 95th percentile (lambda 250 nm, final-chain NP-DCVs; the 3m estimator);",
      "other-T-bar load = log2 mean load_250 at those other T-bars (the stereotyped reference). Agreement = double-entry pair correlation (ICC) over all pairs of PNs of one PN cell type in the stated relation;",
      "'one PN, two halves' = the PN's T-bar sites split at random within RN / other (one seed), the noise-only agreement of a PN with itself. Bars: 95% CI over 2,000 resamples of PN types (halves: of PNs).",
      "R/analysis/al_glom_lr.R -> data/derived/al_glom_lr/type/al_glom_lr_pn_pairs.csv. Opposite-minus-same-side differences are tested by shuffling side labels among a type's PNs (P in the table file)."),
    table = tb)
}

# ---- ceiling ----------------------------------------------------------------------------------------------------------------
if ("ceiling" %in% want) {
  r <- fread(file.path(D, "al_glom_lr_rho.csv"))[comparison %in% c("lr_fafb", "lr_banc", "fb_pooled")]
  LAB <- c(a = "within-PN O/E (current)", vol = "cable-volume expected", cal = "calibre-matched", pos = "tuft-depth matched",
           nbr = "T-bar-clustering matched", calpos = "calibre x depth", wins = "winsorised O/E", vol_wins = "winsorised, volume expected",
           top10 = "upper-tail share", occ = "occupancy \u2264 0.2 \u00b5m", shrink = "empirical-Bayes shrunk", rank = "within-PN rank",
           rank_cal = "rank, calibre-matched")
  r <- r[estimator %in% names(LAB)]
  r[, est := factor(LAB[estimator], rev(LAB))]
  r[, cmp := factor(c(lr_fafb = "FAFB L\u2013R", lr_banc = "BANC L\u2013R", fb_pooled = "FAFB\u2013BANC")[comparison],
                    c("FAFB L\u2013R", "BANC L\u2013R", "FAFB\u2013BANC"))]
  r[, col := fifelse(comparison == "lr_fafb", "FAFB", fifelse(comparison == "lr_banc", "BANC", "both"))]
  p <- ggplot(r, aes(y = est)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = house_col("ref"), linewidth = 0.3) +
    geom_point(aes(x = ceiling), shape = 124, size = pt_size(9), colour = "grey55", na.rm = TRUE) +
    geom_errorbar(aes(xmin = lo, xmax = hi, colour = col), width = 0, linewidth = 0.35, alpha = 0.7, orientation = "y") +
    geom_point(aes(x = rho, colour = col), size = pt_size(5)) +
    facet_grid(~cmp) +
    scale_colour_manual(values = c(FAFB = CF, BANC = CB, both = INK), guide = "none") +
    scale_x_continuous(limits = c(-0.6, 1), breaks = c(-0.5, 0, 0.5, 1), labels = house_minus) +
    labs(x = "Spearman rho between copies (grey tick: split-half ceiling)", y = NULL,
         title = "No estimator brings glomerulus agreement to its ceiling",
         subtitle = "Uniglomerular PN types with \u2265 10 RN T-bar sites per copy") +
    theme_house(legend = "none") + NOGRID + theme(axis.text.y = element_text(size = pt_theme(HOUSE_PT$dense)),
                                                   panel.spacing.x = grid::unit(6, "pt"))
  save_panel(p, "cell_dcv_glom_lr_ceiling_combined", w = slot_w(14), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  tb <- r[order(cmp, -as.numeric(est)), .(comparison = as.character(cmp), estimator = as.character(est), n, rho = f2(rho), lo = f2(lo), hi = f2(hi),
                                          p_perm = signif(p_perm, 2), ceiling = f2(ceiling), frac_of_ceiling = f2(frac_ceiling))]
  write_stat_sidecar(STUB("cell_dcv_glom_lr_ceiling_combined"), "S12 page B candidate (al_glom_lr): glomerulus-level agreement of the PN -> RN NP-DCV preference against its ceiling, per estimator",
    c("Copy = PN cell type x dataset x side with >= 10 RN T-bar sites; the same copies for every estimator. rho = Spearman over types qualifying in both copies (FAFB vs BANC: sides pooled);",
      "95% CI over 2,000 type resamples; p_perm = one-sided label permutation (10,000). Ceiling = site split-half reliability (sites split within PN x RN class, 20 seeds, Spearman-Brown corrected): the agreement two copies would show if they shared one truth and differed only by T-bar sampling; FAFB vs BANC = geometric mean of the two datasets' ceilings.",
      "Estimators are defined in R/analysis/al_glom_lr.R. Calibre and volume rows use the PN's SWC cable (O2 R/process/al_glom_lr_calibre.R, job 61e760aa: K250 = cytoplasm near the T-bar weighted exp(-d / 250 nm)); tuft depth = geodesic distance from the SWC root, terciles within PN. Empirical-Bayes shrinkage has no split-half ceiling (it uses the full-data SE)."),
    table = tb)
}
