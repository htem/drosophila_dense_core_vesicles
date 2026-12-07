#!/usr/bin/env Rscript
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))  # sidecars keep the multiplication / inequality signs as UTF-8
# =============================================================================
# Figure 3 row 4: the antennal lobe, asked as Somhegyi (2018, PhD dissertation ch. 2, DM6) asked it, and the
# antennal-lobe supplement panels.
# Grid (28 columns over PAGE_W 6.85 in): h schematic (6) | i density by class (8) | j loaded T-bar sites by class (6) |
# k PN -> receptor-neuron fold (8). Supplement: Somhegyi's definition, the type ceiling, her clustering test.
# Panels are saved at their slot, w = house_w(cols / 28 * PAGE_W), into figures/figure_3/links/ (save_panel); legend
# numbers go to each panel's _stats.txt (write_stat_sidecar). ggplot2 throughout; the schematic is a ggplot drawing.
#   /usr/local/bin/Rscript R/figures/al_tbar_load_panels.R [h i j k s]      (default: every panel whose inputs exist)
# Inputs
#   data/derived/al_tbar_load/al_tbar_load_density_{neurons,summary}.csv        R/analysis/al_tbar_load_density.R
#   data/derived/al_tbar_load/al_tbar_load_occupancy_*.csv, _fold_*.csv, _cluster.csv   R/analysis/al_tbar_load_tables.R
#   data/derived/al_pn_load/al_pn_load_pooled_folds.csv, al_pn_load_ceiling_*.csv     R/analysis/al_pn_load_{pooled,ceiling}.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
if (!exists("write_stat_sidecar")) source("R/startup/stats_sidecar.R")
FIG <- "figure_3"; PAGE_W <- 6.85; S <- 0.625
slot_w <- function(cols) house_w(cols / 28 * PAGE_W)          # saved width of a cols/28 cell
ROW_H <- 2.05 / S                                              # saved height of the row-4 plots (2.05 in printed)
D <- "data/derived/al_tbar_load"; DAL <- "data/derived/al_pn_load"
STUB <- function(name) file.path("figures", FIG, "links", name)
CF <- paper_col("fafb"); CB <- paper_col("banc"); DSC <- c(FAFB = CF, BANC = CB)
C5 <- c(RN = paper_col("olfactory_receptor_neuron"), uPN = paper_col("antennal_lobe_projection_neuron"),
        mPN = paper_col("multiglomerular_projection_neuron"), LN = paper_col("alln"),
        CN = paper_col("antennal_lobe_centrifugal_neuron"))
C5_LAB <- c(RN = "receptor", uPN = "uniglom. PN", mPN = "multiglom. PN", LN = "local", CN = "centrifugal")
# Somhegyi 2018 ch. 2 (DM6, hand-annotated FAFB): class means quoted in her Results (dissertation p. 42-43 / 58-59 of the PDF)
H_DENS <- data.table(class5 = c("RN", "uPN", "LN"), v = c((0.32 + 0.38) / 2, 0.21, 1.60))   # ORN L/R averaged; PN; LN
H_OCC  <- data.table(class5 = c("RN", "uPN", "LN"), v = c(0.39, 0.27, 0.93))
want <- commandArgs(trailingOnly = TRUE); if (!length(want)) want <- c("h", "i", "j", "k", "s")
NOGRID <- theme(panel.grid = element_blank())
.ln <- function(...) sprintf(...)

# ---- h: the olfactory system of one antennal lobe, five classes keyed by direct labels ----------------------------------------
# Simplified drawing (the thesis graphic, data/derived/al/olfactory_system_simple.pdf, is 1.4 x wider than tall and carries only
# three classes; a 6/28 cell is 1.47 in). One antennal lobe with five glomeruli; receptor neurons from the antenna (below),
# a uniglomerular PN (one glomerulus), a multiglomerular PN (three), a local neuron (all) and a centrifugal neuron entering
# from the protocerebrum (above). Each class is named in its own colour (darkened where the class colour is pale).
panel_h <- function() {
  th <- seq(0, 2 * pi, length.out = 200)
  al <- data.frame(x = 5 + 3.7 * cos(th), y = 6.2 + 3.1 * sin(th))
  gl <- data.frame(id = 1:5, x = c(3.2, 5.1, 7.0, 3.9, 6.3), y = c(7.4, 8.2, 7.2, 5.0, 4.9))
  circ <- function(i, r = 0.95) data.frame(id = i, x = gl$x[i] + r * cos(th), y = gl$y[i] + r * sin(th))
  glc <- do.call(rbind, lapply(1:5, circ))
  tuft <- function(i, col, n = 4, r = 0.65, from = c(0, 1)) {               # a dendritic tuft inside glomerulus i
    a <- seq(-0.9, 0.9, length.out = n) + pi / 2 * from[1]
    data.frame(x = gl$x[i] + from[2] * 0, y = gl$y[i], xend = gl$x[i] + r * cos(a + pi), yend = gl$y[i] + r * sin(a + pi), col = col) }
  seg <- function(x, y, xend, yend, col) data.frame(x = x, y = y, xend = xend, yend = yend, col = col)
  # Labels sit outside the lobe beside their somata and no neurite crosses text: the PN somata are above the
  # lobe with their names directly above them; PN axons (the projections leaving the lobe for the LH/MB) are not
  # drawn, only the soma-to-glomerulus dendrites (the names say "PN"); the centrifugal neuron enters through the gap between the two PN names.
  L <- rbind(
    # receptor neurons: antenna (bottom left) -> glomeruli 4 and 1
    seg(0.6, 0.6, 3.9, 4.2, "RN"), seg(0.2, 1.4, 3.0, 6.6, "RN"),
    seg(3.9, 4.2, 3.9, 5.6, "RN"), seg(3.0, 6.6, 3.2, 7.9, "RN"),
    # uniglomerular PN: soma upper left, neurite into glomerulus 1
    seg(1.2, 10.6, 3.2, 7.4, "uPN"),
    # multiglomerular PN: soma upper right, neurites into glomeruli 3, 2 and 5
    seg(9.3, 10.6, 7.0, 7.2, "mPN"), seg(7.0, 7.2, 5.1, 8.2, "mPN"), seg(7.0, 7.2, 6.3, 4.9, "mPN"),
    # local neuron: soma bottom right, branches to every glomerulus
    seg(9.0, 2.6, 5.6, 6.2, "LN"), do.call(rbind, lapply(1:5, function(i) seg(5.6, 6.2, gl$x[i], gl$y[i], "LN"))),
    # centrifugal neuron: from above, between the two PN names, into glomeruli 2 and 3
    seg(5.0, 13.7, 5.0, 9.9, "CN"), seg(5.0, 9.9, 5.1, 8.6, "CN"), seg(5.0, 9.9, 6.8, 7.9, "CN"))
  so <- data.frame(x = c(0.6, 1.2, 9.3, 9.0), y = c(0.6, 10.6, 10.6, 2.6), col = c("RN", "uPN", "mPN", "LN"))
  LABC <- C5; LABC["RN"] <- "#A89A00"                                   # pale yellow text darkened for legibility
  lab <- data.frame(x = c(0.2, -0.2, 10.6, 10.4, 5.0, 5.0), y = c(-0.5, 12.1, 12.1, 1.4, 14.4, 2.4),
                    t = c("receptor", "uniglomerular\nPN", "multiglomerular\nPN", "local", "centrifugal", "antennal lobe"),
                    col = c(LABC[c("RN", "uPN", "mPN", "LN", "CN")], house_col("mark_dark")),
                    hj = c(0, 0, 1, 1, 0.5, 0.5))
  ggplot() +
    geom_polygon(data = al, aes(x, y), fill = "grey93", colour = NA) +
    geom_polygon(data = glc, aes(x, y, group = id), fill = "grey82", colour = NA) +
    geom_segment(data = L, aes(x, y, xend = xend, yend = yend, colour = col), linewidth = 0.55, lineend = "round") +
    geom_point(data = so, aes(x, y, colour = col), size = 2.4) +
    house_text(data = lab, aes(x, y, label = t, hjust = hj), colour = lab$col, vjust = 0.5, lineheight = 0.85) +
    scale_colour_manual(values = C5, guide = "none") +
    coord_fixed(xlim = c(-0.2, 10.6), ylim = c(-1.1, 15.0), expand = FALSE, clip = "off") +
    theme_void(base_family = "Helvetica")
}
if ("h" %in% want) {
  save_panel(panel_h(), "cell_dcv_al_row_schematic_combined", w = slot_w(6), h = ROW_H, fig = FIG, h_main = ROW_H)
  write_stat_sidecar(STUB("cell_dcv_al_row_schematic_combined"), "Figure 3(h): antennal-lobe schematic",
    c("Drawing only (no data). One antennal lobe, five glomeruli; classes in their paper colours (settings/paper_colours.csv):",
      "receptor (olfactory_receptor_neuron), uniglomerular PN (antennal_lobe_projection_neuron), multiglomerular PN",
      "(multiglomerular_projection_neuron), local (alln), centrifugal (antennal_lobe_centrifugal_neuron)."))
}

# ---- i: NP-DCV density by class, FAFB and BANC (Somhegyi Q1-3) --------------------------------------------------------------
if ("i" %in% want) {
  dn <- fread(file.path(D, "al_tbar_load_density_neurons.csv"), colClasses = list(character = "id"))
  sm <- fread(file.path(D, "al_tbar_load_density_summary.csv"))[subset == "all"]
  ORD <- c("RN", "uPN", "mPN", "LN", "CN")
  dn[, cls := factor(class5, rev(ORD))]; dn[, ds := factor(dataset, c("BANC", "FAFB"))]   # BANC first: coord_flip draws FAFB on top
  dn <- dn[density > 0]; dn[, ly := log10(density)]
  sm[, cls := factor(class5, rev(ORD))]; sm[, ds := factor(dataset, c("BANC", "FAFB"))]
  hd <- copy(H_DENS)[, cls := factor(class5, rev(ORD))]
  BR <- c(0.1, 0.3, 1, 3, 10)
  p <- house_box(dn, cls, ly, fill = ds, horizontal = TRUE, legend = "none") +
    geom_point(data = sm, aes(cls, log10(mean), group = ds), position = position_dodge(width = 0.6), shape = 23, size = 1.1,
               fill = "white", colour = house_col("ink"), stroke = 0.3, inherit.aes = FALSE) +
    geom_point(data = hd, aes(cls, log10(v), shape = "DM6 (hand)"), size = 1.3, stroke = 0.5, colour = house_col("ink"), inherit.aes = FALSE) +
    scale_fill_manual(values = DSC, breaks = c("FAFB", "BANC"), name = NULL, guide = guide_house_keys(order = 1)) +
    scale_shape_manual(values = c(`DM6 (hand)` = 4), name = NULL, guide = guide_house_keys(order = 2)) +
    scale_y_continuous(breaks = log10(BR), labels = format(BR, drop0trailing = TRUE, trim = TRUE)) +
    scale_x_discrete(labels = C5_LAB) +
    labs(x = NULL, y = "NP-DCVs per \u00b5m", title = "NP-DCV density by antennal lobe class",   # no ranking in the title: which class is densest differs between the datasets (sidecar)
         subtitle = "Box, quartiles; whiskers 1.5 IQR; diamond, mean; cross (key), Somhegyi 2018 DM6 class mean") +
    house_legend("bottom") + NOGRID +
    theme(plot.margin = margin(4, 10, 4, 4), legend.location = "plot", legend.spacing.x = grid::unit(.pu(4), "pt"))
  # the y range must keep Hannah's PN mean (0.21) and the LN means
  wk <- dn[, { q <- quantile(ly, c(.25, .75)); i <- 1.5 * diff(q); .(lo = min(ly[ly >= q[1] - i]), hi = max(ly[ly <= q[2] + i])) }, by = .(cls, ds)]
  lim <- range(c(wk$lo, wk$hi, log10(hd$v))); lim <- lim + c(-1, 1) * 0.03 * diff(lim)
  p <- p + coord_flip(ylim = lim)
  save_panel(p, "cell_dcv_al_row_density_combined", w = slot_w(8), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  source("R/figures/helpers_al_density_sidecar.R", local = TRUE)
  al_density_sidecar(STUB("cell_dcv_al_row_density_combined"), sm, C5_LAB[ORD])
}

# ---- shared: occupancy and fold tables ---------------------------------------------------------------------------------------
ORD <- c("RN", "uPN", "mPN", "LN", "CN")
DSN <- c(fafb = "FAFB", banc = "BANC")
.has <- function(f) file.exists(file.path(D, f))
.occ_neurons <- function() {
  n <- fread(file.path(D, "al_tbar_load_occupancy_neurons.csv"), colClasses = list(character = "id"))[included == TRUE & class5 %in% ORD]
  n[, ds := factor(DSN[dataset], c("BANC", "FAFB"))]; n[, cls := factor(class5, rev(ORD))]; n }
.occ_summary <- function() { s <- fread(file.path(D, "al_tbar_load_occupancy_summary.csv"))
  s <- s[class5 %in% ORD]; s[, ds := factor(DSN[dataset], c("BANC", "FAFB"))]; s[, cls := factor(class5, rev(ORD))]; s }

#' The dataset key is drawn once per row, on (i). Row-mates j and k keep the key's space, drawn invisible, so their plot
#' areas and x-axis line line up and the row height does not change (the assembler aligns row-mates' x axes by padding,
#' which would otherwise grow the row).
.key_hidden <- function(aes_name) list(
  ggplot2::guides(!!aes_name := ggplot2::guide_legend(nrow = 1, override.aes = list(alpha = 0, colour = NA, fill = NA))),
  ggplot2::theme(legend.text = ggplot2::element_text(colour = NA)))
# ---- j: share of each neuron's T-bar sites with >= 1 own NP-DCV at the active zone (band 1), by class ------------------------
# On the page: our definition (<= 0.2 um of the T-bar point), the definition of 3(c-g, k). Somhegyi's radius (0.62-0.88 um,
# bands 1 + 2, one site per DCV) saturates (65-94% of sites in every class) and goes to the supplement with her 93/39/27%.
# Class labels are those of (i), its row-mate, in the same order; a class-coloured dot at the left keys each row.
panel_j <- function(def = "b1", xlab = "% T-bars with an NP-DCV \u2264 0.2 \u00b5m", marks = FALSE, labels = FALSE, key = TRUE) {
  n <- .occ_neurons(); s <- .occ_summary()[subset == "all" & definition == def]
  oc <- paste0("occ_", def); n <- n[!is.na(get(oc))]; n[, y := get(oc)]
  p <- house_box(n, cls, y, fill = ds, horizontal = TRUE, legend = "none") +
    geom_point(data = s, aes(cls, occ_mean, group = ds), position = position_dodge(width = 0.6), shape = 23, size = 1.1,
               fill = "white", colour = house_col("ink"), stroke = 0.3, inherit.aes = FALSE) +
    scale_fill_manual(values = DSC, breaks = c("FAFB", "BANC"), name = NULL, guide = guide_house_keys()) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "50", "100"), expand = expansion(mult = c(0.02, 0.04))) +
    labs(x = NULL, y = xlab) + house_legend("bottom") + NOGRID
  if (marks) p <- p + geom_point(data = H_OCC[, .(cls = factor(class5, rev(ORD)), v)], aes(cls, v), shape = 4, size = 1.3,
                                 stroke = 0.5, colour = house_col("ink"), inherit.aes = FALSE)
  if (labels) p <- p + scale_x_discrete(labels = C5_LAB) else
    p <- p + geom_point(data = data.frame(cls = factor(ORD, rev(ORD))), aes(cls, -0.06, colour = cls), size = 1.6, inherit.aes = FALSE) +
      scale_colour_manual(values = setNames(C5, ORD), guide = "none") + theme(axis.text.y = element_blank())
  p <- p + coord_flip(ylim = c(-0.08, 1), clip = "off")
  if (!key) p <- p + .key_hidden("fill")
  p
}
if ("j" %in% want && .has("al_tbar_load_occupancy_neurons.csv")) {
  pj <- panel_j(key = FALSE) + labs(title = "Uniglomerular PNs load the fewest T-bars", subtitle = "Per neuron; box quartiles, diamond mean; classes as in (i)")
  save_panel(pj, "cell_dcv_al_row_tbar_loaded_combined", w = slot_w(6), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  s <- .occ_summary()[subset == "all"]
  t <- s[order(definition, dataset, match(class5, ORD)), .(definition, dataset, class = C5_LAB[class5], n_neurons, occ_mean = signif(occ_mean, 3),
          occ_median = signif(occ_median, 3), occ_q25 = signif(occ_q25, 3), occ_q75 = signif(occ_q75, 3), occ_pooled = signif(occ_pooled, 3),
          n_sites, share_dcv_at_site = signif(share_dcv_at_site, 3))]
  g <- function(dd, cl, def = "b1", col = "occ_mean") s[dataset == dd & class5 == cl & definition == def][[col]]
  dsl <- intersect(c("fafb", "banc"), s$dataset)
  write_stat_sidecar(STUB("cell_dcv_al_row_tbar_loaded_combined"), "Figure 3(j): AL T-bar sites carrying an own NP-DCV at the active zone, by class",
    c("Unit: T-bar site (complete-linkage 200 nm clusters of a neuron's AL presynaptic points), scored at its medoid point;",
      "loaded = >= 1 own NP-DCV within 200 nm. Per neuron share of its AL T-bar sites; neurons >= 30 AL presynapse rows.",
      "Source: data/derived/al_tbar_load/al_tbar_load_occupancy_{neurons,summary}.csv (R/analysis/al_tbar_load_tables.R; O2 R/process/al_tbar_load_measure.R).",
      vapply(dsl, function(d) .ln("%s mean per-neuron share (band 1): local %.0f%%, receptor %.0f%%, uniglomerular PN %.0f%%, multiglomerular PN %.0f%%, centrifugal %.0f%%.",
        DSN[d], 100 * g(d, "LN"), 100 * g(d, "RN"), 100 * g(d, "uPN"), 100 * g(d, "mPN"), 100 * g(d, "CN")), ""),
      "Somhegyi 2018 (DM6, her radius 616/881/720 nm, one site per DCV): LN 93%, ORN 39%, PN 27%. Same class order (LN > ORN > PN) as band 1 here;",
      vapply(dsl, function(d) .ln("at her radius here (%s): local %.0f%%, receptor %.0f%%, uniglomerular PN %.0f%% (supplement, cell_dcv_al_row_tbar_loaded_somhegyi_combined).",
        DSN[d], 100 * g(d, "LN", "h"), 100 * g(d, "RN", "h"), 100 * g(d, "uPN", "h")), "")),
    table = t)
}

# ---- k: PN -> receptor-neuron fold in band-1 NP-DCV count per T-bar site ----------------------------------------------------
.fold_tab <- function() { f <- fread(file.path(D, "al_tbar_load_fold.csv")); f[, ds := factor(DSN[dataset], c("BANC", "FAFB"))]; f }
panel_k <- function(rd = "b1_mean") {
  f <- .fold_tab()[readout == rd]
  f[, row := fcase(stratum == "pn_side" & level == "left", "left PNs", stratum == "pn_side" & level == "right", "right PNs",
                   stratum == "all", "both sides", stratum == "poly_id", paste0(level, ifelse(level == "1", " partner", " partners")))]
  f[, grp := factor(fifelse(stratum == "poly_id", "Partners at the T-bar", "Hemisphere"), c("Hemisphere", "Partners at the T-bar"))]
  f[, row := factor(row, rev(c("left PNs", "right PNs", "both sides", "1 partner", "2 partners", "3+ partners")))]
  BR <- c(1, 2, 3)
  ggplot(f, aes(fold, row, colour = ds)) + ref_vline(1) +
    geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0, linewidth = 0.4, position = position_dodge(width = 0.6)) +
    geom_point(size = 1.2, position = position_dodge(width = 0.6)) +
    facet_wrap(~ grp, ncol = 1, scales = "free_y") +
    scale_x_log10(breaks = BR, labels = format(BR, drop0trailing = TRUE, trim = TRUE)) + logticks_paper("b") +
    scale_colour_manual(values = DSC, breaks = c("FAFB", "BANC"), name = NULL, guide = guide_house_keys()) +
    labs(x = "Fold, receptor-neuron T-bars / others", y = NULL) + theme_house() + NOGRID
}
if ("k" %in% want && .has("al_tbar_load_fold.csv")) {
  pk <- panel_k() + .key_hidden("colour") + labs(title = "PN T-bars onto receptor neurons carry more NP-DCVs",
                         subtitle = "Band-1 count per T-bar site (\u2264 0.2 \u00b5m); 95% CI over PNs")
  save_panel(pk, "cell_dcv_al_row_rn_fold_combined", w = slot_w(8), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  f <- .fold_tab()
  t <- f[readout %in% c("b1_mean", "b1_occ", "h_mean", "h_occ"), .(dataset, stratum, level, readout, fold = signif(fold, 3), lo95 = signif(lo95, 3),
         hi95 = signif(hi95, 3), n_pn, n_rn_sites, n_pnln_sites)]
  g <- function(d, st, lv, rd = "b1_mean") { r <- f[dataset == d & stratum == st & level == lv & readout == rd]; .ln("%.2f [%.2f-%.2f]", r$fold, r$lo95, r$hi95) }
  dsl <- intersect(c("fafb", "banc"), f$dataset)
  write_stat_sidecar(STUB("cell_dcv_al_row_rn_fold_combined"), "Figure 3(k): PN -> receptor-neuron fold, band-1 NP-DCV count per T-bar site",
    c("Ratio of mean band-1 count (own NP-DCVs <= 200 nm of the site medoid) at AL PN T-bar sites with >= 1 receptor-neuron partner",
      "(ORN+HRN+TRN) over sites with PN or LN partners only; pooled over PNs with >= 30 AL presynapse rows; 95% CI over 2,000 PN resamples, seed 42.",
      "Source: data/derived/al_tbar_load/al_tbar_load_fold.csv (R/analysis/al_tbar_load_tables.R). Reproduces data/derived/al_pn_load/al_pn_load_pooled_folds.csv.",
      vapply(dsl, function(d) .ln("%s: left PNs %s, right PNs %s, both sides %s (%d PNs); 1 identified partner %s, 2 %s, 3+ %s.", DSN[d],
        g(d, "pn_side", "left"), g(d, "pn_side", "right"), g(d, "all", "all"), f[dataset == d & stratum == "all" & readout == "b1_mean"]$n_pn,
        g(d, "poly_id", "1"), g(d, "poly_id", "2"), g(d, "poly_id", "3+")), ""),
      vapply(dsl, function(d) .ln("%s at Somhegyi's radius and assignment (supplement): mean count %s, occupancy (>= 1 DCV, her readout) %s.", DSN[d],
        g(d, "all", "all", "h_mean"), g(d, "all", "all", "h_occ")), "")),
    table = t)
}

# ---- supplement ------------------------------------------------------------------------------------------------------------------
if ("s" %in% want && .has("al_tbar_load_occupancy_neurons.csv")) {
  # S-a: the class shares under Somhegyi's definition, her values as crosses
  # one-line x title (17-character budget at 9/28) and no dataset key (it is drawn once, on S14a)
  ps1 <- panel_j(def = "h", xlab = "% T-bars with an NP-DCV", marks = TRUE, labels = TRUE, key = FALSE) +
    labs(title = "At the Somhegyi radius most T-bars carry a DCV", subtitle = "Radius 616 / 881 / 720 nm, one site per DCV; cross, Somhegyi 2018 (DM6)")
  save_panel(ps1, "cell_dcv_al_row_tbar_loaded_somhegyi_combined", w = slot_w(9), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  s <- .occ_summary()[subset == "all" & definition == "h"]
  write_stat_sidecar(STUB("cell_dcv_al_row_tbar_loaded_somhegyi_combined"), "Supplement: AL T-bar sites with a DCV under Somhegyi's definition (FAFB and BANC)",
    c("x axis (long form): % of the neuron's AL T-bar sites with >= 1 own NP-DCV assigned within the Somhegyi radius (616 / 881 / 720 nm). No dataset key (drawn once, on S14a).",
      "Each own NP-DCV assigned to its nearest own AL T-bar site (Euclidean; hers path length) and counted there when within the class's",
      "mean presynaptic site size (receptor 616, PN 881, LN 720 nm); centrifugal neurons not in her data (not drawn). Neurons >= 30 AL rows.",
      "Somhegyi 2018 DM6 (crosses): LN 93%, ORN 39%, PN 27%; ~60% of DCVs at presynaptic sites.",
      "Share of AL NP-DCVs (within 2 um of an own AL synapse point) assigned to a site, here: ",
      paste(s[order(dataset, match(class5, ORD)), .ln("%s %s %.0f%%", DSN[dataset], C5_LAB[class5], 100 * share_dcv_at_site)], collapse = "; ")),
    table = s[order(dataset, match(class5, ORD)), .(dataset, class = C5_LAB[class5], n_neurons, occ_mean = signif(occ_mean, 3),
              occ_median = signif(occ_median, 3), occ_pooled = signif(occ_pooled, 3), share_dcv_at_site = signif(share_dcv_at_site, 3))])

  # S-b: the PN -> RN fold under each definition, both sides pooled
  f <- .fold_tab()[stratum == "all" & readout %in% c("b1_mean", "b1_occ", "n100_mean", "n300_mean", "n1000_band2_mean", "r_mean", "h_mean", "h_occ")]
  RL <- c(b1_mean = "band 1, count", b1_occ = "band 1, \u2265 1 DCV", n100_mean = "\u2264 0.1 \u00b5m, count", n300_mean = "\u2264 0.3 \u00b5m, count",
          n1000_band2_mean = "band 2 (0.2\u20131 \u00b5m), count", r_mean = "Somhegyi radius, count", h_mean = "Somhegyi radius + assignment, count",
          h_occ = "Somhegyi radius + assignment, \u2265 1 DCV")
  f[, row := factor(RL[readout], rev(RL))]
  BR <- c(0.75, 1, 1.5, 2, 3)
  ps2 <- ggplot(f, aes(fold, row, colour = ds)) + ref_vline(1) +
    geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0, linewidth = 0.4, position = position_dodge(width = 0.6)) +
    geom_point(size = 1.2, position = position_dodge(width = 0.6)) +
    scale_x_log10(breaks = BR, labels = format(BR, drop0trailing = TRUE, trim = TRUE)) +
    scale_colour_manual(values = DSC, breaks = c("FAFB", "BANC"), name = NULL, guide = guide_house_keys()) +
    labs(x = "receptor-neuron T-bars / other T-bars", y = NULL, title = "The receptor-neuron excess is a count, not an occupancy, at the Somhegyi radius",
         subtitle = "PN T-bar sites, both sides pooled; 95% CI over PNs") + theme_house() + NOGRID
  save_panel(ps2, "cell_dcv_al_row_rn_fold_definitions_combined", w = slot_w(12), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  write_stat_sidecar(STUB("cell_dcv_al_row_rn_fold_definitions_combined"), "Supplement: PN -> receptor-neuron fold under each definition",
    c("Ratio of means over sites (RN-partner vs PN/LN-only), PNs >= 30 AL rows, 95% CI over 2,000 PN resamples (seed 42).",
      "Source: data/derived/al_tbar_load/al_tbar_load_fold.csv."),
    table = f[order(dataset, match(readout, names(RL))), .(dataset, readout = RL[readout], fold = signif(fold, 3), lo95 = signif(lo95, 3), hi95 = signif(hi95, 3), n_pn, n_rn_sites)])

  # S-c: DM6 uniglomerular PNs, Somhegyi's own glomerulus: occupancy at RN vs other sites, per PN, both definitions
  dm <- fread(file.path(D, "al_tbar_load_dm6_pn.csv"), colClasses = list(character = "pre"))[n_rn_sites >= 5]
  dl <- rbind(dm[, .(dataset, pre, side, def = "band 1", rn = b1_occ_rn, oth = b1_occ_oth, P = P_b1)],
              dm[, .(dataset, pre, side, def = "Somhegyi radius", rn = h_occ_rn, oth = h_occ_oth, P = P_h)])
  dl[, ds := factor(DSN[dataset], c("FAFB", "BANC"))]; dl[, def := factor(def, c("band 1", "Somhegyi radius"))]
  dl2 <- melt(dl, measure.vars = c("oth", "rn"), variable.name = "site", value.name = "occ")
  dl2[, site := factor(fifelse(site == "rn", "receptor", "other"), c("other", "receptor"))]
  ps3 <- ggplot(dl2, aes(site, occ, group = pre, colour = ds)) + geom_line(linewidth = 0.35, alpha = 0.8) + geom_point(size = 1) +
    facet_grid(. ~ def) + scale_colour_manual(values = DSC, breaks = c("FAFB", "BANC"), name = NULL, guide = guide_house_keys()) +
    scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = c("0", "50", "100")) +
    labs(x = "partner at the DM6 PN T-bar", y = "T-bars with an NP-DCV (%)", title = "In DM6, PN T-bars onto receptor neurons are not more often loaded",
         subtitle = "Uniglomerular DM6 PNs with \u2265 5 receptor-neuron T-bar sites; one line per PN") + theme_house() + NOGRID + .key_hidden("colour")
  save_panel(ps3, "cell_dcv_al_row_dm6_pn_combined", w = slot_w(11), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
  write_stat_sidecar(STUB("cell_dcv_al_row_dm6_pn_combined"), "Supplement: Somhegyi's DM6 PN test, both connectomes",
    c("No dataset key (drawn once, on S14a); FAFB vermillion, BANC slate.",
      "Per DM6_adPN: share of its AL T-bar sites with >= 1 own NP-DCV, at sites with >= 1 receptor-neuron partner vs sites with PN/LN partners only.",
      "P: one-sided, RN labels shuffled among the PN's sites 10,000 times (seed 20261109). Somhegyi 2018: 5 FAFB DM6 PNs, Friedman test, RN sites more often loaded.",
      "Source: data/derived/al_tbar_load/al_tbar_load_dm6_pn.csv."),
    table = dm[, .(dataset, pre, side, n_sites, n_rn_sites, b1_occ_rn = signif(b1_occ_rn, 2), b1_occ_oth = signif(b1_occ_oth, 2), P_b1 = signif(P_b1, 2),
                   h_occ_rn = signif(h_occ_rn, 2), h_occ_oth = signif(h_occ_oth, 2), P_h = signif(P_h, 2))])

  # S-d: Somhegyi's clustering test: do a PN's receptor-neuron T-bars sit together along its cable?
  if (.has("al_tbar_load_cluster.csv")) {
    cu <- fread(file.path(D, "al_tbar_load_cluster.csv"), colClasses = list(character = "pre"))[!is.na(z_path) & class5 %in% c("uPN", "mPN")]
    cu[, ds := factor(DSN[dataset], c("FAFB", "BANC"))]; cu[, cls := factor(C5_LAB[class5], C5_LAB[c("uPN", "mPN")])]
    cu[, zc := pmin(z_path, 12)]
    ps4 <- ggplot(cu, aes(zc, cls)) + ref_vline(qnorm(0.95)) +
      geom_point(aes(colour = ds), position = position_jitter(height = 0.25, width = 0, seed = 1), size = 0.7, alpha = 0.7) +
      geom_point(data = cu[dm6 == TRUE], aes(zc, cls), shape = 21, size = 1.6, stroke = 0.5, colour = house_col("ink"), fill = NA,
                 position = position_jitter(height = 0.25, width = 0, seed = 1)) +
      facet_grid(ds ~ .) + scale_colour_manual(values = DSC, guide = "none") +
      scale_x_continuous(breaks = c(-2, 0, 2, 4, 8, 12), labels = cap_labels(-Inf, 12)) +
      labs(x = "clustering z", y = NULL,
           title = "Receptor-neuron T-bars cluster along PN cable", subtitle = "Ringed, DM6 PNs; dashed, one-sided P = 0.05") + theme_house() + NOGRID
    save_panel(ps4, "cell_dcv_al_row_rn_cluster_combined", w = slot_w(10), h = ROW_H + 0.9, fig = FIG, h_main = ROW_H)
    cs <- fread(file.path(D, "al_tbar_load_cluster_summary.csv"))
    write_stat_sidecar(STUB("cell_dcv_al_row_rn_cluster_combined"), "Supplement: Somhegyi's clustering test, every PN with >= 5 receptor-neuron T-bar sites",
      c("x axis (long form): clustering of a PN's receptor-neuron T-bar sites along its cable, z against label shuffles.",
        "Score (Somhegyi 2018 Methods): for each RN-partner site, sum over every other site of +1/d (RN site) or -1/d (other), d = path length",
        "on the PN's own skeleton (sites snapped to the nearest node, d floored at 100 nm); PN value = median over its RN sites. Null: RN labels",
        "shuffled among sites with >= 1 identified AL partner, 10,000 times (DM6 PNs) or 1,000 (others). z = (obs - null mean) / null SD, capped at 12 on the axis.",
        "Somhegyi 2018: 4 of 5 FAFB DM6 PNs clustered. Source: data/derived/al_tbar_load/al_tbar_load_cluster{,_summary}.csv."),
      table = cs)
  }

  # S-e: the type-level reliability ceiling (al_pn_load), restyled
  if (file.exists(file.path(DAL, "al_pn_load_ceiling_summary.csv"))) {
    cs <- fread(file.path(DAL, "al_pn_load_ceiling_summary.csv"))[readout == "mean" & min_rn == 10]
    CMP <- c(lr_fafb = "FAFB, left vs right", lr_banc = "BANC, left vs right", fb_half = "FAFB vs BANC, one side each",
             fb_pooled = "FAFB vs BANC, sides pooled")
    cs[, cmp := factor(CMP[comparison], rev(CMP))]
    nd <- fread(file.path(DAL, "al_pn_load_ceiling_null.csv.gz"))[readout == "mean" & min_rn == 10 & null %in% c("identity", "none")]
    nd[, cmp := factor(CMP[comparison], rev(CMP))]
    NL <- c(identity = "ceiling (same fold)", none = "no type differences")
    nd[, nl := factor(NL[null], NL)]
    pp <- fread(file.path(DAL, "al_pn_load_ceiling_parametric.csv"))[scenario == "sigma_hi95"]; pp[, cmp := factor(CMP[comparison], rev(CMP))]
    q <- nd[, .(lo = quantile(rho, .025), hi = quantile(rho, .975), md = median(rho)), by = .(cmp, nl)]
    ps5 <- ggplot(q, aes(md, cmp, colour = nl)) + ref_vline(0) +
      geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 1.6, alpha = 0.55, position = position_dodge(width = 0.55)) +
      geom_errorbar(data = pp, aes(xmin = lo95, xmax = hi95, y = cmp, linetype = "type SD"), inherit.aes = FALSE,
                    width = 0.15, linewidth = 0.3, orientation = "y", colour = house_col("mark_dark"), position = position_nudge(y = 0.38)) +
      geom_point(data = cs, aes(rho_obs, cmp, shape = "observed"), inherit.aes = FALSE, size = 2, colour = house_col("ink")) +
      scale_shape_manual(values = c(observed = 18), name = NULL, guide = guide_house_keys(order = 3)) +
      scale_linetype_manual(values = "solid", name = NULL, guide = guide_house_keys(order = 4)) +
      scale_colour_manual(values = c(setNames(CB, NL[["identity"]]), setNames(house_col("mark"), NL[["none"]])), name = NULL, guide = guide_house_keys(order = 1)) +
      coord_cartesian(xlim = c(-0.6, 0.85)) + scale_x_continuous(labels = house_minus) +
      labs(x = "Spearman \u03c1 between copies", y = NULL,
           title = "Type-level folds sit at their reliability ceiling",
           subtitle = .ln("Diamond, observed; bands, 95%% of 2,000 permutations; bar, expected if type SD were %.2f", pp$sd_used[1])) +
      theme_house() + NOGRID + theme(legend.location = "plot", legend.spacing.x = grid::unit(.pu(4), "pt"))
    # 70% of the row height, so the interval plot does not leave most of its area empty
    save_panel(ps5, "cell_dcv_al_row_type_ceiling_combined", w = slot_w(14), h = 0.7 * ROW_H + 0.9, fig = FIG, h_main = 0.7 * ROW_H)
    vc <- fread(file.path(DAL, "al_pn_load_glmm_varcomp.csv"))
    write_stat_sidecar(STUB("cell_dcv_al_row_type_ceiling_combined"), "Supplement: AL PN type-level reliability ceiling (restyle of al_pn_load)",
      c("x axis (long form): Spearman rho of the type-level PN -> RN fold between copies (hemispheres or connectomes).",
        "Types with >= 10 receptor-neuron T-bar sites per copy; band-1 mean count; pooled log2 fold per type copy (pseudo-count 0.5).",
        "Identity null: neurons permuted between copies within type (the ceiling); no-structure null: type labels permuted within copy; 2,000 each.",
        "Key: blue band 'ceiling (same fold)' = identity null (same true fold in both copies); grey band = no type differences; black diamond = observed rho;",
        "thin dark bracket above each row, keyed 'type SD' = 95% range expected if the between-type SD of the log fold were 0.81, the GLMM's upper 95% profile bound (500 simulations).",
        .ln("For the legend: bars, 95%% range expected if the between-type SD were %.2f (GLMM upper 95%% bound); %s.", pp$sd_used[1],
            paste(sprintf("%s %.2f [%.2f, %.2f]", CMP[pp$comparison], pp$median, pp$lo95, pp$hi95), collapse = "; ")),
        "GLMM (R/analysis/al_pn_load_glmm.R): between-type SD of the log fold 0.42 [0-0.81] FAFB, 0.19 [0-0.49] BANC (n.s.);",
        "between-PN SD 0.97 FAFB, 0.52 BANC (both P < 0.001). Sources: data/derived/al_pn_load/al_pn_load_ceiling_{summary,parametric}.csv, al_pn_load_ceiling_null.csv.gz."),
      table = merge(cs[, .(comparison, cmp = as.character(cmp), rho_obs = signif(rho_obs, 2), n_types)],
                    dcast(q[, .(cmp = as.character(cmp), nl, r = sprintf("%.2f [%.2f, %.2f]", md, lo, hi))], cmp ~ nl, value.var = "r"), by = "cmp"))
  }
}
message("al_tbar_load_panels: done (", paste(want, collapse = " "), ")")
