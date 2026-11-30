#!/usr/bin/env Rscript
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
# =============================================================================
# Figure 3 row 4 v4 (ASB 2026-11-09): three questions on PN -> partner-class NP-DCV load in the antennal lobe.
#   q1  cell_dcv_v4_al_class_fold_combined      (9/28; 7/28 until v4.1)  Q1 class-level fold, dendrite and axon; carries the dataset key
#   q2  cell_dcv_v4_al_class_band_combined      (9/28; 7/28 until v4.1)  Q2 fold by DCV distance band x dendritic class (FAFB | BANC)
#   q3  cell_dcv_v4_al_type_fold_combined       (28/28, S14) Q3 RN fold per uniglomerular type, four hemispheres
#   r   cell_dcv_v4_al_type_repro_combined      (14/28, S14) Q3 reproducibility against ceiling and null
#   g   cell_dcv_v4_al_glom_compact_combined    (10/28) compact glomerulus scatter, copy vs copy (exploratory / S14 candidate)
#   h   cell_dcv_v4_al_glom_heatmap_combined    (10/28) figure 3k: glomerulus x hemisphere heatmap of the RN fold
# Inputs: data/derived/al_tbar_load/class_load/ (R/analysis/al_tbar_load_class_tables.R).
#   /usr/local/bin/Rscript R/figures/al_tbar_load_class_panels.R [q1 q2 q3 r]
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
if (!exists("write_stat_sidecar")) source("R/startup/stats_sidecar.R")
FIG <- "figure_3"; PAGE_W <- 6.85; S <- 0.625
slot_w <- function(cols) house_w(cols / 28 * PAGE_W)
ROW_H <- 2.15 / S
D <- "data/derived/al_tbar_load/class_load"; STUB <- function(n) file.path("figures", FIG, "links", n)
CF <- paper_col("fafb"); CB <- paper_col("banc"); DSC <- c(FAFB = CF, BANC = CB); DSN <- c(fafb = "FAFB", banc = "BANC")
NOGRID <- theme(panel.grid = element_blank()); .ln <- function(...) sprintf(...)
want <- commandArgs(trailingOnly = TRUE); if (!length(want)) want <- c("q1", "q2", "q3", "r")
XL <- c(0.5, 2.4); BRK <- c(0.5, 1, 2)
XTH <- theme(axis.title.x = element_text(hjust = 1))   # two-line plotmath titles span the y-label gutter (as figure 3 j, k v5)
ci <- function(r) .ln("%.2f [%.2f-%.2f]", r$fold, r$lo95, r$hi95)
cf <- fread(file.path(D, "al_tbar_load_byclass_class_fold.csv")); cf[, ds := factor(DSN[dataset], c("BANC", "FAFB"))]
# short labels (ASB 2026-11-09, panel i at 7/28); the long names are in the stats file
DLAB <- c("receptor neurons" = "RNs", "ORN" = "ORNs", "HRN/TRN" = "hygro-/thermo-RNs", "uniglomerular PN" = "uPNs",
          "multiglomerular PN" = "mPNs", "LN" = "LNs", "CN/other" = "centrifugal/other")
ALAB <- c("KC" = "KCs", "LH neuron" = "LH neurons", "PN" = "PNs", "APL" = "APL", "other" = "other")

# ---- Q1 -----------------------------------------------------------------------------------------------------------------
if ("q1" %in% want) {
  f <- cf[stratum == "both" & readout == "load_250"]
  f[, lab := fifelse(comp == "dendrite", DLAB[class], ALAB[class])]
  f[, row := factor(lab, rev(c(DLAB, ALAB)))]
  f[, cmp := factor(comp, c("dendrite", "axon"))]
  p <- ggplot(f, aes(fold, row, colour = ds)) + ref_vline(1) +
    geom_errorbar(aes(xmin = lo95, xmax = hi95), width = 0, linewidth = 0.4, orientation = "y", position = position_dodge(width = 0.6)) +
    geom_point(size = 1.1, position = position_dodge(width = 0.6)) +
    facet_grid(cmp ~ ., scales = "free_y", space = "free_y") +
    scale_x_log10(breaks = BRK, labels = format(BRK, drop0trailing = TRUE, trim = TRUE)) + logticks_paper("b") + coord_cartesian(xlim = XL) +
    scale_colour_manual(values = DSC, breaks = c("FAFB", "BANC"), name = NULL, guide = guide_house_keys()) +
    labs(x = "DCV load fold", y = NULL,   # one line (aesthetic review 2026-11-09, criterion 1); the legend defines the fold
         title = "At the PN dendrite, receptor-neuron synapses carry more DCV load; at the axon, Kenyon-cell synapses do",
         subtitle = "Within each PN: load (\u03bb 250 nm) at its T-bars onto the class \u00f7 at its other T-bars in that compartment; 95% CI over PNs") +
    theme_house(legend = "bottom") + NOGRID + XTH +
    theme(strip.text.y = element_text(angle = -90, face = "plain", size = pt_theme(HOUSE_PT$text)))
  save_panel(p, "cell_dcv_v4_al_class_fold_combined", w = slot_w(7), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  hs <- cf[readout == "load_250"]
  write_stat_sidecar(STUB("cell_dcv_v4_al_class_fold_combined"), "Figure S11, Q1: class-level DCV load at PN synapses, dendrite and axon",
    c("x axis (one line): \"NP-DCV load fold\" = the within-PN fold below (class sites / the PN's other identified sites in the compartment). Row labels: RNs = receptor neurons (ORN + HRN/TRN), ORNs, hygro-/thermo-RNs, uPNs / mPNs = uni- / multiglomerular PNs, LNs = local neurons, centrifugal/other; axon: KCs = Kenyon cells, LH neurons = LH* types, PNs, APL, other; log scale, range 0.5-2.4 (shared with Q2). Carries the row's dataset key.",
      "Site = a T-bar site of an AL PN (>= 30 AL rows) with >= 1 identified partner, at its medoid presynaptic point; load = sum exp(-d / 250 nm) over the PN's 256 nearest own NP-DCVs.",
      "Fold (within PN, paired) = sum over PNs of the load at the PN's sites onto the class / sum over PNs of (n class sites x the PN's mean load at its other identified sites in the same compartment).",
      "A polyadic site belongs to every class it contacts. PNs need >= 1 class site and >= 5 other sites. 95% CI over 2,000 PN resamples (seed 42).",
      "Classes, dendrite: ORN; HRN/TRN (incl. AC neurons); receptor neurons = both; uni-/multiglomerular PNs; LN; centrifugal + all other identified types. Axon: KC*, LH* types, PNs, APL, other (incl. CB-named).",
      vapply(seq_len(nrow(hs)), function(i) with(hs[i], .ln("%s %s %s, %s: %s (%d PNs, %d sites).", DSN[dataset], comp, class, stratum, ci(hs[i]), n_pn, n_sites)), ""),
      "v3 ratio of pooled means (not within-PN) for receptor neurons at the dendrite, for continuity: see column fold_rom of data/derived/al_tbar_load/class_load/al_tbar_load_byclass_class_fold.csv.",
      "Source: data/derived/al_tbar_load/class_load/al_tbar_load_byclass_class_fold.csv (R/analysis/al_tbar_load_class_tables.R)."),
    table = hs[, .(dataset, stratum, comp, class, fold = signif(fold, 3), lo95 = signif(lo95, 3), hi95 = signif(hi95, 3), n_pn, n_sites)])
}

# ---- Q2 -----------------------------------------------------------------------------------------------------------------
QC <- c("receptor neurons" = paper_col("olfactory_receptor_neuron"), "uniglomerular PN" = paper_col("uniglomerular_projection_neuron"),
        "multiglomerular PN" = paper_col("multiglomerular_projection_neuron"), "LN" = paper_col("antennal_lobe_local_neuron"),
        "CN/other" = paper_col("centrifugal"))
QL <- c("receptor neurons" = "receptor neurons", "multiglomerular PN" = "multiglom. PNs", "CN/other" = "centrifugal, other",
        "uniglomerular PN" = "uniglom. PNs", "LN" = "local neurons")   # key fills by column: the long labels share column 1
if ("q2" %in% want) {
  BND <- c(az = "\u2264 0.2", peri = "0.2\u20131", far = "> 1")
  f <- cf[stratum == "both" & comp == "dendrite" & class %in% names(QC) & readout %in% names(BND)]
  f[, band := factor(BND[readout], BND)]; f[, cls := factor(QL[class], QL)]; f[, ds := factor(DSN[dataset], c("FAFB", "BANC"))]
  f[, rn := class == "receptor neurons"]
  # v4.1 (coordinator 2026-11-09): receptor neurons dominant -- other classes thin, light and drawn first; the RN line thick,
  # ink-cased so the pale yellow reads, with its CIs, drawn last
  fo <- f[rn == FALSE]; fr <- f[rn == TRUE]
  p <- ggplot(f, aes(band, fold, group = cls, colour = cls)) + ref_hline(1) +
    geom_line(data = fo, linewidth = 0.35, alpha = 0.75) +
    geom_point(data = fo, aes(fill = cls), shape = 21, colour = NA, size = 0.9, alpha = 0.85) +
    geom_errorbar(data = fr, aes(ymin = lo95, ymax = hi95), width = 0.12, linewidth = 0.45, colour = house_col("ink")) +
    geom_line(data = fr, linewidth = 1.6, colour = house_col("ink")) + geom_line(data = fr, linewidth = 1.1) +
    geom_point(data = fr, aes(fill = cls), shape = 21, colour = house_col("ink"), stroke = 0.35, size = 1.7) +
    facet_wrap(~ds, ncol = 1) +
    scale_y_log10(breaks = BRK, labels = format(BRK, drop0trailing = TRUE, trim = TRUE)) + coord_cartesian(ylim = XL) +
    scale_colour_manual(values = setNames(QC[names(QL)], QL), breaks = unname(QL), name = NULL, guide = guide_house_keys(nrow = 3)) +
    scale_fill_manual(values = setNames(QC[names(QL)], QL), guide = "none") +
    labs(x = "DCV distance from T-bar (\u00b5m)", y = "DCV load: class \u00f7 others",
         title = "Only the receptor-neuron excess grows toward the active zone",
         subtitle = "Within-PN fold of each part of the load, PN dendrites; receptor neurons thick, bars 95% CI (others' CIs in the stats file)") +
    theme_house(legend = "bottom") + NOGRID + theme(legend.location = "plot")
  save_panel(p, "cell_dcv_v4_al_class_band_combined", w = slot_w(9), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  sh <- fread(file.path(D, "al_tbar_load_byclass_class_share.csv"))[comp == "dendrite"]
  hs <- cf[comp == "dendrite" & stratum == "both" & readout %in% c("az", "peri", "far", "density", "count_az")]
  write_stat_sidecar(STUB("cell_dcv_v4_al_class_band_combined"), "Figure 3 row 4 v4, Q2: where the class differences live (fold by DCV distance band)",
    c("x: the part of load_250 from own NP-DCVs <= 0.2 um of the T-bar (active zone), 0.2-1 um (perisynaptic) and > 1 um (context; for locally uniform DCVs 98% of that weight lies 1-2 um).",
      "y: within-PN fold of that part, class sites / the PN's other identified sites in the dendrite (as Q1); log scale, range 0.5-2.4 (shared with Q1). No dataset key (Q1 carries it).",
      "Also computed (stats only): the active-zone COUNT (own NP-DCVs <= 0.2 um) and the regional density (own NP-DCVs per um^3 inside the 256-nearest-DCV radius, median 9 um at the dendrite).",
      vapply(seq_len(nrow(hs)), function(i) with(hs[i], .ln("%s %s, %s: %s.", DSN[dataset], class, readout, ci(hs[i]))), ""),
      "Share of each class's extra load (observed - expected) by band (point estimates; for classes whose extra load is near 0 the shares are unstable):",
      vapply(seq_len(nrow(sh)), function(i) with(sh[i], .ln("%s %s: extra %.3g; <= 0.2 um %.0f%%, 0.2-1 um %.0f%%, > 1 um %.0f%%.", DSN[dataset], class, load_250, 100 * share_az, 100 * share_peri, 100 * share_far)), ""),
      "CNS-wide comparison: reproducible partner differences in load are 89% (FAFB) / 85% (BANC) perisynaptic, and the 0.2 um count gives no reproducible preference.",
      "Source: data/derived/al_tbar_load/class_load/al_tbar_load_byclass_class_fold.csv, al_tbar_load_byclass_class_share.csv."))
}

# ---- Q3 -----------------------------------------------------------------------------------------------------------------
if ("q3" %in% want) {
  tf <- fread(file.path(D, "al_tbar_load_byclass_type_fold.csv"))[readout == "load_250"]
  keep <- tf[, .N, by = type][N >= 2, type]; tf <- tf[type %in% keep]
  tf[, glom := sub("_[^_]*PN[0-9]*$", "", type)]
  if (anyDuplicated(unique(tf[, .(type, glom)])$glom)) tf[, glom := type]
  ord <- unique(tf[, .(glom, pooled_fold)])[order(-pooled_fold), glom]
  tf[, g := factor(glom, ord)]; tf[, copy := factor(paste(DSN[dataset], side), c("FAFB left", "FAFB right", "BANC left", "BANC right"))]
  CL <- 1 / 8; CH <- 8
  tf[, `:=`(fc = pmin(pmax(fold, CL), CH), lc = pmin(pmax(lo95, CL), CH), hc = pmin(pmax(hi95, CL), CH))]
  dm6 <- which(levels(tf$g) == "DM6")
  p <- ggplot(tf, aes(g, fc, colour = copy, fill = copy)) +
    (if (length(dm6)) annotate("rect", xmin = dm6 - 0.5, xmax = dm6 + 0.5, ymin = CL, ymax = CH, fill = house_col("context"), alpha = 0.5) else NULL) +
    ref_hline(1) +
    geom_linerange(aes(ymin = lc, ymax = hc), linewidth = 0.25, position = position_dodge(width = 0.75)) +
    geom_point(aes(shape = copy), size = 1.1, stroke = 0.4, position = position_dodge(width = 0.75)) +
    scale_shape_manual(values = c(16, 1, 16, 1), name = NULL) +
    scale_colour_manual(values = c(CF, CF, CB, CB), name = NULL) + scale_fill_manual(values = c(CF, CF, CB, CB), name = NULL) +
    scale_y_continuous(trans = "log2", breaks = c(1/8, 1/4, 1/2, 1, 2, 4, 8), labels = c("1/8", "1/4", "1/2", "1", "2", "4", "8")) +
    coord_cartesian(ylim = c(CL, CH)) + guides(colour = guide_house_keys(nrow = 1), shape = guide_house_keys(nrow = 1), fill = "none") +
    labs(x = "glomerulus (ranked by pooled fold)", y = "DCV load: RN T-bars \u00f7 other T-bars",
         title = "Type by type, the receptor-neuron enrichment does not repeat across hemispheres or datasets",
         subtitle = "Within-PN fold per type and hemisphere (>= 10 RN T-bar sites); bars, 95% CI over sites; grey band, DM6") +
    theme_house(legend = "bottom") + NOGRID +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = ifelse(levels(tf$g) == "DM6", "bold", "plain")))
  save_panel(p, "cell_dcv_v4_al_type_fold_combined", w = slot_w(28), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  t2 <- fread(file.path(D, "al_tbar_load_byclass_type_fold.csv"))
  write_stat_sidecar(STUB("cell_dcv_v4_al_type_fold_combined"), "S14 v4, Q3: receptor-neuron fold per uniglomerular PN type, by hemisphere and dataset",
    c("Per uniglomerular PN type x dataset x side (copy): within-PN O/E of load (lambda 250 nm), RN-partner dendritic sites vs the PN's other identified dendritic sites, over the type's PNs.",
      "Copies need >= 10 RN T-bar sites; types drawn need >= 2 qualifying copies. 95% CI: 1,000 resamples of sites within each PN. Folds and CIs clipped at 1/8 and 8 on the axis.",
      .ln("Types drawn: %d (types with 1 qualifying copy: %d; all 4 copies: %d).", length(keep), t2[readout == "load_250", .N, by = type][N == 1, .N], t2[readout == "load_250", .N, by = type][N == 4, .N]),
      vapply(c("load_250", "count_az"), function(r) { x <- t2[type == "DM6_adPN" & readout == r][order(dataset, side)]
        .ln("DM6_adPN, %s: %s.", r, paste(sprintf("%s %s %.2f [%.2f-%.2f], %d RN sites, %d PNs", DSN[x$dataset], x$side, x$fold, x$lo95, x$hi95, x$n_rn, x$n_pn), collapse = "; ")) }, ""),
      "Source: data/derived/al_tbar_load/class_load/al_tbar_load_byclass_type_fold.csv (also the active-zone count readout, count_az)."),
    table = tf[order(g, copy), .(type, copy = as.character(copy), fold = signif(fold, 3), lo95 = signif(lo95, 3), hi95 = signif(hi95, 3), n_rn, n_pn, pooled_fold = signif(pooled_fold, 3))])
}

# ---- Q3 reproducibility -------------------------------------------------------------------------------------------------
if ("r" %in% want) {
  rp <- fread(file.path(D, "al_tbar_load_byclass_type_repro.csv"))
  CMP <- c(lr_fafb = "FAFB, left vs right", lr_banc = "BANC, left vs right", fb_same_side = "FAFB vs BANC, same side", fb_pooled = "FAFB vs BANC, sides pooled")
  RL <- c(load_250 = "DCV load", count_az = "DCVs \u2264 0.2 \u00b5m")   # load = lambda 250 nm (stats)
  rp[, cmp := factor(CMP[comparison], rev(CMP))]; rp[, rd := factor(RL[readout], RL)]
  bands <- rbind(rp[, .(cmp, rd, lo = ceiling_lo, hi = ceiling_hi, nl = "ceiling (same fold)")], rp[, .(cmp, rd, lo = null_lo, hi = null_hi, nl = "no type differences")])
  bands[, nl := factor(nl, c("ceiling (same fold)", "no type differences"))]
  p <- ggplot(bands, aes(y = cmp, colour = nl)) + ref_vline(0) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 1.6, alpha = 0.55, position = position_dodge(width = 0.55)) +
    geom_point(data = rp, aes(rho, cmp, shape = "observed"), inherit.aes = FALSE, size = 2, colour = house_col("ink")) +
    facet_wrap(~rd, nrow = 1) +
    scale_shape_manual(values = c(observed = 18), name = NULL, guide = guide_house_keys(order = 2)) +
    scale_colour_manual(values = c("ceiling (same fold)" = CB, "no type differences" = house_col("mark")), name = NULL, guide = guide_house_keys(order = 1)) +
    scale_x_continuous(breaks = c(-0.5, 0, 0.5, 1), labels = house_minus) + coord_cartesian(xlim = c(-0.55, 1)) +
    labs(x = "Spearman \u03c1 of type folds between copies", y = NULL, title = "Type-level folds stay far below their reliability ceiling",
         subtitle = "Diamond, observed; bands, 95% of 2,000 simulations (ceiling) or permutations (no type differences)") +
    theme_house(legend = "bottom") + NOGRID + theme(legend.box = "vertical", legend.spacing.y = grid::unit(0, "pt"))
  save_panel(p, "cell_dcv_v4_al_type_repro_combined", w = slot_w(14), h = 0.8 * ROW_H + 0.9, fig = FIG, h_main = 0.8 * ROW_H)
  write_stat_sidecar(STUB("cell_dcv_v4_al_type_repro_combined"), "S14 v4, Q3: reproducibility of type-level receptor-neuron folds",
    c("Spearman rho of log2 type folds between copies (types qualifying in both). Ceiling: each type has one fold (its pooled log2 fold) in both copies and copies differ only by their bootstrap noise (2,000 simulations; generous).",
      "No type differences: copy-B folds permuted over types (2,000). Between-type SD tau: tau^2 = cov(copy A, copy B) over types; 95% CI over 2,000 type resamples.",
      "Readouts: load (lambda 250 nm); the active-zone count (own NP-DCVs <= 0.2 um; log2 with 0.5 added to observed and expected).",
      vapply(seq_len(nrow(rp)), function(i) with(rp[i], .ln("%s, %s: %d types, rho %.2f (null 95%% %.2f to %.2f, P = %s); ceiling %.2f [%.2f-%.2f], P(below ceiling) = %s; tau %.2f [%.2f-%.2f]; mean SE %.2f.",
        CMP[comparison], readout, n_types, rho, null_lo, null_hi, signif(p_null, 2), ceiling_med, ceiling_lo, ceiling_hi, signif(p_below_ceiling, 2), tau, tau_lo, tau_hi, mean_se)), ""),
      "Source: data/derived/al_tbar_load/class_load/al_tbar_load_byclass_type_repro.csv."),
    table = rp[, .(comparison, readout, n_types, rho = signif(rho, 2), ceiling_med = signif(ceiling_med, 2), null_lo = signif(null_lo, 2), null_hi = signif(null_hi, 2), tau = signif(tau, 2), tau_lo = signif(tau_lo, 2), tau_hi = signif(tau_hi, 2))])
}
# ---- g: compact glomerulus panel (figure 3 row 4, 10/28; ASB 2026-11-09) ---------------------------------------------------
# Each uniglomerular type's PN -> RN fold (within-PN O/E of NP-DCV load, lambda 250 nm) in one copy against another:
# FAFB left vs right, BANC left vs right, FAFB vs BANC (each dataset's fold with both sides pooled). Copies need >= 10 RN sites.
if ("g" %in% want) {
  suppressPackageStartupMessages(library(ggrepel))
  t <- fread(file.path(D, "al_tbar_load_byclass_type_fold.csv"))[readout == "load_250"]
  dsf <- fread(file.path(D, "al_tbar_load_byclass_type_fold_ds.csv"))[readout == "load_250"]
  lr <- dcast(t, type + dataset ~ side, value.var = "fold")[!is.na(left) & !is.na(right)]
  fb <- dcast(dsf, type ~ dataset, value.var = "fold")[!is.na(fafb) & !is.na(banc)]
  SETS <- c("FAFB, left vs right", "BANC, left vs right", "FAFB vs BANC")
  pts <- rbind(lr[, .(type, x = left, y = right, set = fifelse(dataset == "fafb", SETS[1], SETS[2]))], fb[, .(type, x = fafb, y = banc, set = SETS[3])])
  pts[, set := factor(set, SETS)]; pts[, glom := sub("_[^_]*PN[0-9]*$", "", type)]
  CL <- 1 / 8; CH <- 8; pts[, `:=`(xc = pmin(pmax(x, CL), CH), yc = pmin(pmax(y, CL), CH))]
  top <- unique(t[, .(type, pooled_fold)])[order(-pooled_fold)][1:3, type]; LABT <- c(top, "DM6_adPN")
  lab <- pts[type %in% LABT]
  SC <- c(CF, CB, house_col("ink")); SS <- c(16, 16, 5)
  BR <- c(1/8, 1/4, 1/2, 1, 2, 4, 8); BL <- c("1/8", "1/4", "1/2", "1", "2", "4", "8")
  p <- ggplot(pts, aes(xc, yc, colour = set, shape = set)) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.3, colour = house_col("mark")) + ref_hline(1) + ref_vline(1) +
    geom_point(size = 1.1, stroke = 0.45, alpha = 0.9) +
    ggrepel::geom_text_repel(data = lab, aes(label = glom, fontface = ifelse(type == "DM6_adPN", "bold", "plain")), size = pt_size(HOUSE_PT$text) * 0.9,
                             family = "Helvetica", min.segment.length = Inf, box.padding = 0.25, point.padding = 0.3, force = 3, max.overlaps = Inf, seed = 3, show.legend = FALSE) +
    scale_colour_manual(values = setNames(SC, SETS), name = NULL) + scale_shape_manual(values = setNames(SS, SETS), name = NULL) +
    guides(colour = guide_house_keys(nrow = 2), shape = guide_house_keys(nrow = 2)) +
    scale_x_continuous(trans = "log2", breaks = BR, labels = BL) + scale_y_continuous(trans = "log2", breaks = BR, labels = BL) +
    coord_equal(xlim = c(CL, CH), ylim = c(CL, CH)) +
    labs(x = quote(atop("DCV load fold (RN),", "left PNs or FAFB")), y = quote(atop("DCV load fold (RN),", "right PNs or BANC")),
         title = "Glomerulus by glomerulus, the receptor-neuron fold does not repeat",
         subtitle = "Per uniglomerular PN type: within-PN NP-DCV load at RN T-bars \u00f7 other T-bars, one copy against another; dashed, equal") +
    theme_house(legend = "bottom") + NOGRID + theme(legend.location = "plot")
  save_panel(p, "cell_dcv_v4_al_glom_compact_combined", w = slot_w(10), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  rp <- fread(file.path(D, "al_tbar_load_byclass_type_repro.csv"))
  CMPN <- c(lr_fafb = "FAFB left vs right", lr_banc = "BANC left vs right", fb_same_side = "FAFB vs BANC, same side", fb_pooled = "FAFB vs BANC, sides pooled")
  write_stat_sidecar(STUB("cell_dcv_v4_al_glom_compact_combined"), "Figure 3 row 4 (v4, compact): PN -> RN NP-DCV load fold per glomerulus, copy against copy",
    c("Fold per uniglomerular PN type (glomerulus) and copy: within-PN O/E of NP-DCV load (lambda 250 nm) at the PN's dendritic T-bars onto receptor neurons (ORN/HRN/TRN)",
      "vs its other identified dendritic T-bars, summed over the type's PNs (R/analysis/al_tbar_load_class_tables.R). A copy needs >= 10 RN T-bar sites (threshold).",
      "Point sets: FAFB left vs right (x left, y right; vermillion), BANC left vs right (slate), FAFB vs BANC with both sides pooled per dataset (x FAFB, y BANC; open diamonds).",
      "Axes log2, clipped at 1/8 and 8 (clipped points sit on the frame). Dashed diagonal, equal fold in both copies; lines at 1, no enrichment. No dataset key (j carries it).",
      .ln("Points: FAFB L-R %d glomeruli, BANC L-R %d, FAFB vs BANC %d. Labelled: the three largest pooled folds (%s) and DM6 (Somhegyi 2018; bold).", lr[dataset == "fafb", .N], lr[dataset == "banc", .N], nrow(fb),
          paste(sub("_[^_]*PN[0-9]*$", "", top), collapse = ", ")),
      "For the legend (Spearman rho of log2 folds; ceiling = rho expected if every glomerulus had one fold in both copies, given each copy's bootstrap noise, 2,000 simulations):",
      vapply(seq_len(nrow(rp[readout == "load_250"])), function(i) with(rp[readout == "load_250"][i], .ln("%s: %d glomeruli, rho %.2f (null 95%% %.2f to %.2f, P = %s); ceiling %.2f [%.2f-%.2f].",
        CMPN[comparison], n_types, rho, null_lo, null_hi, signif(p_null, 2), ceiling_med, ceiling_lo, ceiling_hi)), ""),
      vapply(seq_len(nrow(rp[readout == "count_az"])), function(i) with(rp[readout == "count_az"][i], .ln("Active-zone count (NP-DCVs <= 0.2 um), %s: rho %.2f, ceiling %.2f.", CMPN[comparison], rho, ceiling_med)), ""),
      vapply(LABT, function(g) { a <- pts[type == g]; .ln("%s: %s.", sub("_[^_]*PN[0-9]*$", "", g), paste(sprintf("%s %.2f / %.2f", a$set, a$x, a$y), collapse = "; ")) }, ""),
      "Source: data/derived/al_tbar_load/class_load/al_tbar_load_byclass_type_fold.csv, al_tbar_load_byclass_type_fold_ds.csv, al_tbar_load_byclass_type_repro.csv."),
    table = pts[order(set, type), .(set = as.character(set), type, x = signif(x, 3), y = signif(y, 3))])
}
# ---- h: glomerulus heatmap (figure 3k; replaces the compact scatter, ASB 2026-11-09 "very hard to interpret") ----------------
# Rows: uniglomerular PN types qualifying in all four hemispheres (>= 10 RN T-bar sites per copy), ordered by the pooled fold;
# columns FAFB left/right, BANC left/right; fill = log2 within-PN fold of NP-DCV load (lambda 250 nm), house diverging ramp
# centred at 1 and capped at 1/4 and 4. No CI dots (coordinator 2026-11-09: site-resample CIs ignore between-PN variation, so
# dots would overstate certainty; the per-cell CIs stay in the sidecar).
if ("h" %in% want) {
  t <- fread(file.path(D, "al_tbar_load_byclass_type_fold.csv"))[readout == "load_250"]
  ncp <- t[, .N, by = type]; keep <- ncp[N == 4, type]
  h_all <- t[type %in% keep]; h_all[, glom := sub("_[^_]*PN[0-9]*$", "", type)]
  h <- h_all[dataset == "fafb"]   # FAFB only on the panel (ASB 2026-11-09, 6/28); BANC folds stay in the sidecar
  ord <- unique(h[, .(glom, pooled_fold)])[order(pooled_fold), glom]                 # factor bottom-up: highest at top
  h[, g := factor(glom, ord)]; h[, ds := factor(DSN[dataset], c("FAFB", "BANC"))]; h[, sd := factor(side, c("left", "right"))]
  # column order (ASB 2026-11-09): FAFB left, FAFB right, BANC right, BANC left
  CPY <- c("FAFB left", "FAFB right", "BANC right", "BANC left"); h[, cp := factor(paste(ds, side), CPY[1:2])]
  h_all[, ds := factor(DSN[dataset], c("FAFB", "BANC"))]; h_all[, cp := factor(paste(ds, side), CPY)]; h_all[, g := factor(glom, ord)]
  h[, lf := pmin(pmax(log2(fold), -2), 2)]; h[, sig := lo95 > 1 | hi95 < 1]
  p <- ggplot(h, aes(cp, g, fill = lf)) + geom_tile(colour = "white", linewidth = 0.4) +
    facet_grid(~ds, scales = "free_x", space = "free_x") +
    scale_fill_paper_div(midpoint = 0, limits = c(-2, 2), breaks = c(-2, 0, 2), labels = c("1/4", "1", "4"),
                         name = "DCV load fold",   # one line (aesthetic review); the legend says RN / other T-bars
                         guide = guide_colourbar(title.position = "top", direction = "horizontal", barheight = grid::unit(5, "pt"),
                                                 barwidth = grid::unit(55, "pt"), order = 1)) +
    scale_x_discrete(expand = c(0, 0), labels = function(x) sub("^(FAFB|BANC) ", "", x)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "Per glomerulus, the receptor-neuron fold does not repeat across hemispheres or datasets",
         subtitle = "Uniglomerular PN types with >= 10 RN T-bar sites in all four hemispheres; rows by pooled fold") +
    theme_house(legend = "bottom") + NOGRID +
    theme(axis.text.y = element_text(face = ifelse(levels(h$g) == "DM6", "bold", "plain")), axis.ticks = element_blank(),
          axis.line = element_blank(), legend.location = "plot", legend.box = "vertical", legend.spacing.y = grid::unit(1, "pt"),
          legend.title = element_text(size = pt_theme(HOUSE_PT$text)), strip.text.x = element_text(face = "plain"),
          legend.justification = "center", legend.box.just = "center", legend.margin = margin(0, 8, 0, 8),
          panel.spacing.x = grid::unit(4, "pt"))
  save_panel(p, "cell_dcv_v4_al_glom_heatmap_combined", w = slot_w(6), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  rp <- fread(file.path(D, "al_tbar_load_byclass_type_repro.csv"))
  CMPN <- c(lr_fafb = "FAFB left vs right", lr_banc = "BANC left vs right", fb_same_side = "FAFB vs BANC, same side", fb_pooled = "FAFB vs BANC, sides pooled")
  write_stat_sidecar(STUB("cell_dcv_v4_al_glom_heatmap_combined"), "Figure 3k (v4): PN -> RN NP-DCV load fold per glomerulus and hemisphere (heatmap)",
    c("Cell = within-PN O/E of NP-DCV load (lambda 250 nm): the type's PNs' dendritic T-bars onto receptor neurons (ORN/HRN/TRN) vs their other identified dendritic T-bars",
      "(R/analysis/al_tbar_load_class_tables.R). Panel columns: FAFB left, FAFB right (6/28, FAFB only since 2026-11-09); BANC right / left folds are listed below for the legend. Fill: log2 fold on the house blue-white-red ramp, white = 1, capped at 1/4 and 4. No CI marks on the panel: the per-cell 95% CIs below (1,000 site resamples within PN) ignore between-PN variation (1-3 PNs per type and hemisphere) and overstate certainty.",
      .ln("Rows: the %d uniglomerular PN types with >= 10 RN T-bar sites in all four hemispheres (threshold per copy); %d types qualify in >= 3 copies, %d in >= 2. Rows ordered by the fold pooled over all four copies; DM6 bold.",
          length(keep), ncp[N >= 3, .N], ncp[N >= 2, .N]),
      .ln("Sidecar only (FAFB cells): site-level CI excluding 1 in %d of %d (above 1: %d; below 1: %d).", h[, sum(sig)], nrow(h), h[, sum(lo95 > 1)], h[, sum(hi95 < 1)]),
      "For the legend (Spearman rho of log2 type folds between copies, over all types qualifying in both copies, not only the rows drawn; ceiling = rho expected if every glomerulus had one fold in both copies given each copy's bootstrap noise, 2,000 simulations):",
      vapply(seq_len(nrow(rp[readout == "load_250"])), function(i) with(rp[readout == "load_250"][i], .ln("%s: %d glomeruli, rho %.2f (null 95%% %.2f to %.2f, P = %s); ceiling %.2f [%.2f-%.2f].",
        CMPN[comparison], n_types, rho, null_lo, null_hi, signif(p_null, 2), ceiling_med, ceiling_lo, ceiling_hi)), ""),
      vapply(seq_len(nrow(rp[readout == "count_az"])), function(i) with(rp[readout == "count_az"][i], .ln("Active-zone count (NP-DCVs <= 0.2 um), %s: rho %.2f, ceiling %.2f.", CMPN[comparison], rho, ceiling_med)), ""),
      vapply(levels(h$g)[length(levels(h$g)):1], function(gg) { a <- h_all[g == gg][order(cp)]; .ln("%s (pooled %.2f): %s.", gg, a$pooled_fold[1], paste(sprintf("%s %s %.2f [%.2f-%.2f]", a$ds, a$side, a$fold, a$lo95, a$hi95), collapse = "; ")) }, ""),
      "Source: data/derived/al_tbar_load/class_load/al_tbar_load_byclass_type_fold.csv, al_tbar_load_byclass_type_repro.csv."),
    table = h_all[order(-pooled_fold, cp), .(type, dataset, side, fold = signif(fold, 3), lo95 = signif(lo95, 3), hi95 = signif(hi95, 3), n_rn, n_pn, pooled_fold = signif(pooled_fold, 3))])
}
# ---- m: in which glomeruli PN -> RN synapses are DCV-loaded (figure 3m) -------------------------------------------------------
# Reports in which glomeruli DCV-loaded PN-RN connections occur, without normalising between them: within each PN, RN
# synapses are not more loaded than its others, so a ratio per glomerulus would misdescribe the effect. Cell = share of the glomerulus's uniglomerular
# PN dendritic T-bars onto receptor neurons (ORN/HRN/TRN) with an own NP-DCV within 200 nm ("DCV-loaded", as 3i-j), per
# hemisphere; no normalisation. Rows: glomeruli (uPN types pooled by glomerulus) with >= 10 such T-bars in BOTH FAFB
# hemispheres, ordered by the pooled share. FAFB on the panel (6/28, as h); BANC per glomerulus in the sidecar.
# Inputs: data/cache/al_tbar_load/al_tbar_load_load_sites_<ds>.csv.gz (n_200, n_rn_rows), data/derived/al_tbar_load/o2_inputs/
# al_tbar_load_load_neurons_<ds>.csv (side, cell type), data/derived/al/al_dcv_neuron_density.csv (uPN class).
if ("m" %in% want) {
  MIN_RN <- 10L
  upn <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))[class == "PN" & pn_sub == "uPN", .(dataset = tolower(dataset), id)]
  G <- rbindlist(lapply(c("fafb", "banc"), function(ds) {
    st <- fread(sprintf("data/cache/al_tbar_load/al_tbar_load_load_sites_%s.csv.gz", ds), select = c("pre", "tbar_id", "neuropil", "n_200", "n_rn_rows"),
                colClasses = list(character = c("pre", "tbar_id")))
    nn <- fread(sprintf("data/derived/al_tbar_load/o2_inputs/al_tbar_load_load_neurons_%s.csv", ds), colClasses = list(character = "id"))
    s <- merge(st[pre %in% upn[dataset == ds, id] & neuropil == "AL" & n_rn_rows > 0], nn[, .(pre = id, side, type = cell_type)], by = "pre")
    s[side %in% c("left", "right"), .(n = .N, loaded = sum(n_200 >= 1), pns = uniqueN(pre)), by = .(glom = sub("_[^_]*PN[0-9]*$", "", type), side)][, dataset := ds]
  }))
  G[, share := loaded / n]
  both <- G[n >= MIN_RN, .N, by = .(dataset, glom)][N == 2]
  m <- G[dataset == "fafb" & glom %in% both[dataset == "fafb", glom]]
  pooled <- m[, .(pool = sum(loaded) / sum(n)), by = glom]
  m <- pooled[m, on = "glom"]; m[, g := factor(glom, pooled[order(pool), glom])]
  m[, sd := factor(side, c("left", "right"))]
  # thin line-grey outlines: the ramp starts at white, so a 0% cell must still read as a cell, not a gap
  p <- ggplot(m, aes(sd, g, fill = 100 * share)) + geom_tile(colour = paper_col("line_grey"), linewidth = 0.25) +
    scale_fill_paper_seq(limits = c(0, 50), breaks = c(0, 25, 50), oob = scales::squish, name = "DCV-loaded (%)",
                         guide = guide_colourbar(title.position = "top", direction = "horizontal", barheight = grid::unit(5, "pt"),
                                                 barwidth = grid::unit(55, "pt"))) +
    scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL, title = "Glomeruli whose PN synapses onto receptor neurons carry NP-DCVs",
         subtitle = sprintf("FAFB uniglomerular PN dendritic T-bars onto RNs with an own NP-DCV within 200 nm; >= %d T-bars per hemisphere", MIN_RN)) +
    theme_house(legend = "bottom") + NOGRID +
    theme(axis.text.y = element_text(face = ifelse(levels(m$g) == "DM6", "bold", "plain")), axis.ticks = element_blank(),
          axis.line = element_blank(), legend.location = "plot", legend.title = element_text(size = pt_theme(HOUSE_PT$text)),
          legend.justification = "center", legend.margin = margin(0, 8, 0, 8))
  save_panel(p, "cell_dcv_v4_al_glom_loaded_fafb", w = slot_w(6), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  W <- dcast(G[glom %in% both[, glom]], dataset + glom ~ side, value.var = c("n", "share"))
  rl <- W[n_left >= MIN_RN & n_right >= MIN_RN, .(n = .N, rho = suppressWarnings(cor(share_left, share_right, method = "spearman"))), by = dataset]
  write_stat_sidecar(STUB("cell_dcv_v4_al_glom_loaded_fafb"), "Figure 3m: share of PN -> RN T-bars that are DCV-loaded, per glomerulus and hemisphere",
    c("Cell = share of the glomerulus's uniglomerular PN dendritic (antennal-lobe) T-bars onto receptor neurons (ORN/HRN/TRN) with one of the PN's own NP-DCVs within 200 nm; no normalisation.",
      .ln("Rows: glomeruli with >= %d such T-bars in both FAFB hemispheres (%d of %d with any), ordered by the share pooled over both; DM6 bold. Fill squished at 50%%.",
          MIN_RN, uniqueN(m$glom), G[dataset == "fafb", uniqueN(glom)]),
      .ln("All FAFB uPN -> RN T-bars: %d, DCV-loaded %.0f%%. BANC: %d, %.0f%%.", G[dataset == "fafb", sum(n)], 100 * G[dataset == "fafb", sum(loaded) / sum(n)],
          G[dataset == "banc", sum(n)], 100 * G[dataset == "banc", sum(loaded) / sum(n)]),
      vapply(seq_len(nrow(rl)), function(i) .ln("%s: Spearman left vs right share over %d glomeruli (>= %d T-bars each side) %.2f.", toupper(rl$dataset[i]), rl$n[i], MIN_RN, rl$rho[i]), ""),
      "Within-PN context: within each PN the RN / other-partner ratio is below 1 (median), so this panel reports where loaded PN -> RN synapses occur, not a preference."),
    table = G[order(dataset, glom, side), .(dataset, glom, side, n_rn_tbars = n, loaded, share = signif(share, 3), pns)])
}
message("al_tbar_load_class_panels: done (", paste(want, collapse = " "), ")")
