########################################################################
#### Figure 3 v2, rows 2-3: exemplars (d, e), ER by type (f),         ####
#### active-zone occupancy vs Poisson (g)                             ####
########################################################################
# POSITIONAL framing only: a static EM snapshot shows where DCVs sit, not release. Bands are measured from the neuron's
# OWN presynaptic (T-bar) points: active zone <= 0.2 um, perisynaptic 0.2-1 um, extrasynaptic > 1 um. NP-DCVs only (the
# final cut033 call). Grid: 28 columns over PAGE_W; d 14, e 14 | f 16, g 12. Each panel is saved at
# house_w(cols / 28 * PAGE_W) (the slot less the 8 pt tag gutter, / PANEL_SCALE) and h_main = V2_ROW_H / 0.625.
#
#   d cell_dcv_v2_exemplar_cb1508_fafb   one CB1508 neuron (typical)
#   e cell_dcv_v2_exemplar_slnv_fafb     one s-LNv_b neuron with fusion (omega) annotation (the exception)
#   f cell_dcv_v2_er_by_type_axon_fafb   calibre-matched presynaptic enhancement ratio per cell type, FAFB axon
#   g cell_dcv_v2_az_poisson_combined    share of T-bar sites with >= 1 own NP-DCV within 0.2 um vs 1 - exp(-m)
#
# INPUTS
#   f  data/derived/presynapse/presyn_pools_er_by_type.csv, presyn_pools_er_per_neuron.csv.gz (R/analysis/presyn_pools_enhancement.R)
#   g  data/derived/cns_partner_load/cns_partner_load_polyady.csv (R/analysis/cns_partner_load_partner_load.R)
#   d,e data/derived/presyn_exemplars/presyn_exemplar_{dcv,pre,neurons}.csv(.gz) (R/process/presyn_exemplar_bands.R, from the
#      dcv_packets.py detail tables: the a5 NP cache of run_final_20261107, soma excluded by the a5 rule), the omega points
#      data/derived/presynapse/omega_slnv_points.csv, and meshes data/cache/presyn_exemplars/<root>.ply (FlyWire v783, fetched on O2 by
#      O2 script f3r_main_fetch_meshes.py; decimated here to 30,000 faces and cached as <root>_dec.rds).
#
#   Rscript R/figures/panels_presyn_exemplars.R            (from the repo root; all four)
#   Rscript R/figures/panels_presyn_exemplars.R f g        (a subset)
#   Rscript R/figures/panels_presyn_exemplars.R v3         (figure 3 v3 e + the S11 v3 copies, below)
# 3-D renders are exempt from the chart functions: theme_void() + house text.

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")

V2_FIG   <- "figure_3"
V2_COLS  <- 28
V2_ROW_H <- 2.15                                   # printed row height (in), inside the 1.9-2.3 target
v2_w <- function(cols) house_w(cols / V2_COLS * PAGE_W)
v2_h <- function(printed = V2_ROW_H) printed / 0.625
ROB <- c(2.55, 3.26)                               # Robinson et al. 2016 Biophys J 111:852, bouton/shaft ER range
CK <- paper_col("dark_grey"); CM <- paper_col("mid_grey"); CP <- paper_col("pale_grey"); INK <- house_col("ink")
NOGRID <- theme(panel.grid = element_blank())
.stats <- function(stem, lines) writeLines(c(paste("Date:", Sys.Date()), "Producer: R/figures/panels_presyn_exemplars.R", lines),
                                           file.path("figures", V2_FIG, "links", paste0(stem, "_stats.txt")))
.sp <- function(x, y) suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
.fmtp <- function(p) if (!is.finite(p) || p < 1e-300) "< 1e-300 (underflow)" else if (p < 1e-3) { e <- floor(log10(p)); sprintf("%.0fe%d", p / 10^e, as.integer(e)) } else sprintf("%.2g", p)

# Band colours for d and e, by name (settings/paper_colours.csv): active-zone DCVs near-black (they sit on the red
# T-bar dots), perisynaptic the DCV gold-brown, extrasynaptic the amber used for DCVs on mesh renders; own presynapses
# synapse red. Row 1 (c) should shade its bands the same way.
V2_BANDS <- c(az = "active zone \u2264 0.2 \u00b5m", peri = "perisynaptic 0.2\u20131 \u00b5m", extra = "extrasynaptic > 1 \u00b5m")
V2_BAND_COL <- setNames(c(paper_col("near_black"), paper_col("dcv"), paper_col("dcv_em")), V2_BANDS)

# =====================================================================================================================
# f -- calibre-matched presynaptic enhancement ratio by cell type, FAFB axon
# =====================================================================================================================
# ER_near = NP-DCVs per um of cable within 1 um of an own presynapse over NP-DCVs per um beyond 1 um, Mantel-Haenszel over
# the neuron's SWC-radius deciles; type value = median over its neurons. Core: soma DCV-rich brain-intrinsic types with
# >= 3 neurons. NEUROSECRETORY TYPES AND THE SIFa NEURONS (DNc01, DNc02) HAVE NO AXON LABEL in the FAFB split SWC
# (presyn_pools_er_by_type.csv has only arbour and dendrite rows for them), so they cannot sit on the axon ranking. They are
# drawn in a separate strip on their WHOLE-ARBOUR ER, beside the core types' arbour median (5.98 vs 3.10 on axon), which
# makes the comparison conservative: arbour ER runs higher than axon ER for core types.
# v3 (ASB 2026-11-09): named types carry their known peptides in brackets, from data/fafb/fafb_783_peptide_map.csv
# (s-LNv pools the map's s-LNv_b, PDF and sNPF, and s-LNv_a, ITP); EPG and CB1508 have no entry.
V2_F_LAB <- c(`s-LNv` = "s-LNv (PDF, sNPF, ITP)", `l-LNv` = "l-LNv (NPF, PDF)", DN1a = "DN1a (CCHa1, DH44)",
              DN1pA = "DN1pA (AstC, CNMa, DH31)", EL = "EL (SIFa)", EPG = "EPG",
              CB1508 = "CB1508",
              # v3 (ASB 2026-11-09: "canaries" at the high end, preferably with a cell_function or known peptide). Rule:
              # no type above the 90th percentile has a cell_function, so these are the known_peptides types
              # (data/fafb/fafb_783_peptide_map.csv) ranked above the 75th percentile: FB7J 86th, CB1215 81st, SMP540 76th.
              FB7J = "FB7J (DH44)", CB1215 = "CB1215 (AstA, AstC, DH31, DH44)", SMP540 = "SMP540 (AstA)")
V2_NSC_LAB <- c(m_NSC_DILP = "IPC (ILP2, 3, 5)", m_NSC_DH44 = "m-NSC DH44", l_NSC_CRZ = "l-NSC CRZ (+ sNPF)",
                l_NSC_DH31 = "l-NSC DH31", m_NSC_DMS = "m-NSC DMS", SEZ_NSC_CAPA = "SEZ CAPA (+ MS)",
                SEZ_NSC_Hugin = "SEZ Hugin", CB2748 = "CB2748 (CCAP, Hugin)",
                DNc01 = "DNc01 (SIFa)", DNc02 = "DNc02 (SIFa)")

# v3 (figure 3 v3, panel e, 14/28; ASB 2026-11-09: "f looks interesting but hard to understand from the plot panel
# alone, as axis labels are pretty opaque"): the same data and marks, with self-explaining labels on the panel itself --
# y "DCV enrichment near own synapses", the ratio stated in words at the top left, x "cell types, ranked", the ER = 1 line
# labelled "no enrichment", the Robinson band "cultured neurons (Robinson et al. 2016)", the strip titled plainly.
panel_v2_er_by_type <- function(v3 = FALSE) {
  bt <- utils::read.csv("data/derived/presynapse/presyn_pools_er_by_type.csv", stringsAsFactors = FALSE)
  core <- bt |> filter(dataset == "fafb", comp == "axon", metric == "ER_near", group == "core", n >= 3, ER > 0) |>
    arrange(ER) |> mutate(rank = row_number(), lab = unname(V2_F_LAB[cell_type]))
  arb_core <- bt |> filter(dataset == "fafb", comp == "arbour", metric == "ER_near", group == "core", n >= 3)
  ex <- bt |> filter(dataset == "fafb", comp == "arbour", metric == "ER_near",
                     group == "neurosecretory" | cell_type %in% c("DNc01", "DNc02")) |>
    mutate(kind = ifelse(cell_type %in% c("DNc01", "DNc02"), "SIFa", "neurosecretory"))
  stopifnot(nrow(core) == 868, all(names(V2_F_LAB) %in% core$cell_type))
  # statistics, recomputed here and checked against data/derived/presynapse/presyn_pools_er_stats.txt
  lr <- core |> filter(is.finite(ER_left), is.finite(ER_right), ER_left > 0, ER_right > 0)
  rlr <- .sp(log10(lr$ER_left), log10(lr$ER_right))
  pn <- utils::read.csv(gzfile("data/derived/presynapse/presyn_pools_er_per_neuron.csv.gz"), stringsAsFactors = FALSE,
                        colClasses = c(id = "character"))
  bn <- pn |> filter(dataset == "banc", comp == "axon", group == "core", is.finite(ER_near), !is.na(fafb_cell_type),
                     fafb_cell_type != "") |>
    group_by(cell_type = fafb_cell_type) |> summarise(n_b = n(), ER_b = median(ER_near), .groups = "drop") |> filter(n_b >= 3)
  fb <- inner_join(bt |> filter(dataset == "fafb", comp == "axon", metric == "ER_near", group == "core", n >= 3), bn,
                   by = "cell_type")
  rfb <- .sp(fb$ER, fb$ER_b)
  med <- median(core$ER); gt1 <- mean(core$ER > 1)
  # THE STRIP sits on the same x axis, right of the ranking (a facet with space = "free_x" gave it zero width): a gap,
  # a thin separator, then one diamond per type spread left to right by ER, names to their right; the core types'
  # ARBOUR median as a dotted reference across the strip only.
  N <- nrow(core); amed <- median(arb_core$ER)
  x0 <- N + 0.08 * N; x1 <- x0 + 0.20 * N; xsep <- N + 0.04 * N
  ex <- ex |> arrange(ER) |> mutate(x = seq(x0, x1, length.out = n()), lab = unname(V2_NSC_LAB[cell_type]))
  YL <- c(0.15, 20)
  p <- ggplot() + theme_house(legend = "none") +
    # v3 (ASB 2026-11-09): no Robinson band on the panel (rat hippocampal culture, not fly); its 2.55-3.26 range is in the
    # legend and the Results cite it
    (if (!v3) annotate("rect", xmin = -Inf, xmax = xsep, ymin = ROB[1], ymax = ROB[2], fill = CP, alpha = 0.6)) +
    geom_hline(yintercept = 1, colour = house_col("ref"), linewidth = 0.3, linetype = "dashed") +
    annotate("segment", x = xsep, xend = xsep, y = YL[1], yend = YL[2], colour = paper_col("line_grey"), linewidth = 0.3) +
    annotate("segment", x = x0 - 0.02 * N, xend = x1 + 0.40 * N, y = amed, yend = amed, colour = CM, linewidth = 0.4,
             linetype = "dotted") +
    annotate("text", x = x1 + 0.40 * N, y = amed * 1.1, label = if (v3) "median of ranked types,\nwhole arbor" else
             "core-type arbor median", hjust = 1, vjust = 0, lineheight = 0.9,
             size = pt_size(HOUSE_PT$dense), family = "Helvetica", colour = CK) +
    # v3 (ASB 2026-11-09): the left side names its measure too, matching the strip's header
    (if (v3) annotate("text", x = 0.02 * N, y = YL[2], label = "cell types (axon)", hjust = 0, vjust = 1, lineheight = 0.95,
                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK)) +
    annotate("text", x = xsep + 0.02 * N, y = YL[2], label = if (v3) "neurosecretory and SIFa\n(whole arbor)" else
             "no axon label: whole arbor", hjust = 0, vjust = 1, lineheight = 0.95,
             size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK) +
    geom_point(data = core, aes(rank, ER), colour = CM, size = 0.5, stroke = 0, shape = 16) +
    geom_point(data = filter(core, !is.na(lab)), aes(rank, ER), shape = 21, size = 1.5, colour = INK, fill = INK, stroke = 0.3) +
    (if (!v3) house_labels(data = filter(core, !is.na(lab), rank < 0.3 * N), aes(rank, ER, label = lab), nudge_x = 0.1 * N,
                 nudge_y = -0.05, direction = "y", hjust = 0, box.padding = 0.18, force = 2, seed = 4,
                 xlim = c(NA, 0.35 * N)) else {
      # v3: the five low-ranked names at fixed heights clear of the ER = 1 line (repel put l-LNv on it), with leaders
      lo <- filter(core, !is.na(lab), rank < 0.3 * N) |> arrange(ER) |>
        mutate(ly = c(0.38, 0.465, 0.57, 0.70, 0.86)[seq_len(n())], lx = 0.13 * N)  # below ER = 1; lowest type to the lowest label, so leaders do not cross
      list(geom_segment(data = lo, aes(x = rank, y = ER, xend = lx - 0.01 * N, yend = ly), colour = "grey45", linewidth = 0.25),
           geom_text(data = lo, aes(lx, ly, label = lab), hjust = 0, vjust = 0.5, size = pt_size(HOUSE_PT$text),
                     family = "Helvetica", colour = INK))
    }) +
    # the mid-ranked named types (EPG, CB1508) labelled below the curve, where the ranking leaves the space empty
    # v3: the known-peptide types at the high end, at fixed heights in the empty space above the curve, with leaders
    (if (v3) {
      hi <- filter(core, !is.na(lab), rank >= 0.7 * N) |> arrange(rank) |>
        mutate(ly = c(7.5, 10, 13.5)[seq_len(n())], lx = rank - c(0.06, 0.01, 0.04)[seq_len(n())] * N)  # CB1215's long label clears the y axis
      list(geom_segment(data = hi, aes(x = rank, y = ER, xend = lx, yend = ly), colour = "grey45", linewidth = 0.25),
           geom_text(data = hi, aes(lx, ly, label = lab), hjust = 1, vjust = 0, size = pt_size(HOUSE_PT$text),
                     family = "Helvetica", colour = INK))
    }) +
    house_labels(data = filter(core, !is.na(lab), rank >= 0.3 * N, !v3 | rank < 0.7 * N), aes(rank, ER, label = lab),
                 nudge_y = if (v3) 0.3 else -0.3, nudge_x = if (v3) -0.06 * N else 0.04 * N, direction = "x",
                 hjust = if (v3) 1 else 0, box.padding = 0.2, seed = 5) +
    geom_point(data = ex, aes(x, ER, fill = kind), shape = 23, size = 1.5, colour = INK, stroke = 0.3) +
    house_labels(data = ex, aes(x, ER, label = lab), dense = TRUE, nudge_x = 0.05 * N, direction = "y", hjust = 0,
                 box.padding = 0.06, point.padding = 0.05, force = 1, seed = 3, xlim = c(x0, NA)) +
    scale_fill_manual(values = c(neurosecretory = "white", SIFa = INK)) +
    (if (!v3) annotate("text", x = xsep - 0.01 * N, y = ROB[1] / 1.06, label = "Robinson et al. 2016", hjust = 1, vjust = 1,
             lineheight = 0.95, size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = CK)) +
    # v3 (ASB 2026-11-09): no explanatory block on the panel; the definition and the type summary are legend text
    (if (!v3) annotate("text", x = 0.02 * N, y = YL[2],
               label = sprintf("%d cell types, ranked: median %.2f, %.1f%% > 1", N, med, 100 * gt1),
             hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK, lineheight = 0.95))
  if (v3) p <- p + annotate("text", x = xsep - 0.01 * N, y = 1.06, label = "no enrichment", hjust = 1, vjust = 0,
                            size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = CK)
  p <- p + scale_y_log10(breaks = c(0.3, 1, 3, 10), labels = log_labels_plain, limits = YL) +
    scale_x_continuous(limits = c(0, x1 + 0.42 * N), expand = expansion(mult = c(0.005, 0))) +
    labs(title = "NP-DCVs concentrate at a neuron's own presynapses on cable of equal caliber; least so in clock and neurosecretory cells",
         subtitle = sprintf(paste("FAFB. Caliber-matched presynaptic enhancement ratio (ER): NP-DCVs per um of cable within 1 um",
           "of an own presynapse over NP-DCVs per um beyond 1 um, Mantel-Haenszel over the neuron's SWC-radius deciles, soma",
           "excluded; median over the type's neurons. Grey: %d soma DCV-rich brain-intrinsic cell types with >= 3 neurons, axon,",
           "ranked; black: named types. Right: neurosecretory types (open) and the SIFa neurons DNc01/DNc02 (filled) have no axon",
           "label and are shown on whole-arbor ER beside the core types' arbor median (dotted, %.2f). Shaded: bouton/shaft",
           "range 2.55-3.26 in rat hippocampal axons (Robinson et al. 2016). Dashed: ER = 1."), N, amed),
         x = if (v3) "cell types, ranked" else NULL,
         y = if (v3) "NP-DCV enrichment near own synapses" else "enhancement ratio") + NOGRID +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
          axis.title.x = element_text(hjust = 0.33))
  p <- p + logticks_paper(sides = "l")
  stem <- if (v3) "cell_dcv_v3_er_by_type_axon_fafb" else "cell_dcv_v2_er_by_type_axon_fafb"
  save_panel(p, stem, v2_w(if (v3) 14 else 16), v2_h() + 1.4, fig = V2_FIG, h_main = v2_h(), axis_one_line = TRUE)
  named <- core |> filter(!is.na(lab)) |> transmute(s = sprintf("  %-7s ER %.2f [bootstrap 95%% %.2f-%.2f], n %d, core percentile %.1f",
                                                                cell_type, ER, ER_lo, ER_hi, n, pct_core))
  exl <- ex |> transmute(s = sprintf("  %-14s %-14s whole-arbor ER %.2f, n %d, core arbor percentile %.1f", cell_type, kind, ER, n,
                                     pct_core))
  .stats(stem, c(
    "Source: data/derived/presynapse/presyn_pools_er_by_type.csv (axon ER_near, FAFB), presyn_pools_er_per_neuron.csv.gz (BANC per neuron);",
    "  producer R/analysis/presyn_pools_enhancement.R; every value below recomputed here and equal to data/derived/presynapse/presyn_pools_er_stats.txt.",
    sprintf("Core types (>= 3 neurons), FAFB axon: %d; type-median ER median %.2f [IQR %.2f-%.2f]; share > 1 %.1f%%; share >= 2.55 %.1f%%",
            N, med, quantile(core$ER, .25), quantile(core$ER, .75), 100 * gt1, 100 * mean(core$ER >= ROB[1])),
    sprintf("Bootstrap 95%% CI above 1: %d of %d types; below 1: %d", sum(core$ER_lo > 1, na.rm = TRUE), N, sum(core$ER_hi < 1, na.rm = TRUE)),
    sprintf("Left-right: Spearman of log type ER %+.2f (P = %s) over %d types with >= 2 neurons per side", rlr$estimate, .fmtp(rlr$p.value), nrow(lr)),
    sprintf("FAFB vs BANC (ranks only; BANC absolute ER is ~3-4x higher with its synapse-row density): Spearman %+.3f (P = %s) over %d shared core types (BANC neurons pooled by fafb_cell_type, >= 3)",
            rfb$estimate, .fmtp(rfb$p.value), nrow(fb)),
    sprintf("Core-type ARBOR ER median (reference for the strip): %.2f over %d types", amed, nrow(arb_core)),
    "Named core types (axon):", named$s,
    "No axon label in the FAFB split SWC (whole-arbor ER_near, any n):", exl$s,
    sprintf("Robinson et al. 2016 (Biophys J 111:852): %.2f (fraction occupied) - %.2f (mean intensity)", ROB[1], ROB[2])))
  invisible(p)
}

# =====================================================================================================================
# g -- active-zone occupancy vs the Poisson prediction, FAFB and BANC (axon)
# =====================================================================================================================
# One point per neuron x axon with >= 20 T-bar sites (complete-linkage 200 nm clusters of the neuron's presynaptic points).
# x = 1 - exp(-m), m = mean own NP-DCVs within 0.2 um of a site; y = share of sites with >= 1. Axon only, the compartment
# of panel f and the legend fragment of figure_3_synthesis.md (FAFB 6,781; BANC 6,376); dendrite numbers in the stats.
panel_v2_az_poisson <- function(stem = "cell_dcv_v2_az_poisson_combined", w = v2_w(12)) {
  po <- utils::read.csv("data/derived/cns_partner_load/cns_partner_load_polyady.csv", colClasses = c(pre = "character"), stringsAsFactors = FALSE)
  po <- po |> filter(is.finite(vmr), comp %in% c("axon", "dendrite"), is.na(pbin) | pbin == "")
  v <- po |> filter(comp == "axon") |> mutate(ds = factor(toupper(dataset), c("BANC", "FAFB")))
  st <- po |> group_by(dataset, comp) |>
    summarise(n = n(), rho = .sp(occ, occ_pois)$estimate, p = .sp(occ, occ_pois)$p.value, occ = median(occ),
              pois = median(occ_pois), d = median(occ - occ_pois), vmr = median(vmr), .groups = "drop")
  sa <- st |> filter(comp == "axon")
  stopifnot(sa$n[sa$dataset == "fafb"] == 6781, sa$n[sa$dataset == "banc"] == 6376)
  cols <- c(FAFB = paper_col("fafb"), BANC = paper_col("banc"))
  set.seed(1); v <- v[sample(nrow(v)), ]                       # interleave the datasets so neither hides the other
  lab <- sa |> mutate(ds = toupper(dataset), y = ifelse(ds == "FAFB", 0.16, 0.06),
                      s = sprintf('"%s  %s,"~rho == "%.2f"', ds, format(n, big.mark = ","), rho))
  p <- ggplot(v, aes(occ_pois, occ)) + theme_house(legend = "none") +
    geom_point(aes(colour = ds), size = 0.35, alpha = 0.3, stroke = 0, shape = 16) +
    geom_abline(slope = 1, intercept = 0, colour = house_col("ref"), linewidth = 0.3, linetype = "dashed") +
    geom_text(data = lab, aes(x = 0.98, y = y, label = s, colour = ds), hjust = 1, vjust = 0, size = pt_size(HOUSE_PT$text),
              family = "Helvetica", inherit.aes = FALSE, parse = TRUE) +
    scale_colour_manual(values = cols) +
    coord_equal(xlim = c(-0.01, 1.01), ylim = c(-0.01, 1.01), expand = FALSE, clip = "off") +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(title = "Which T-bars carry an NP-DCV is what chance at the neuron's own density predicts",
         subtitle = paste("Per neuron (axon, >= 20 T-bar sites; sites = 200 nm complete-linkage clusters of its presynaptic points):",
           "share of sites with >= 1 own NP-DCV within 0.2 um (active zone) against 1 - exp(-m), m the neuron's mean count",
           "per site. Soma DCV-rich cell types, neurons with >= 100 NP-DCVs. Dashed: identity. No position is permuted."),
         x = "loaded share, Poisson", y = "loaded share, observed") + NOGRID +
    theme(plot.margin = margin(4, 8, 4, 4))
  save_panel(p, stem, w, v2_h() + 1.0, fig = V2_FIG, h_main = v2_h(), axis_one_line = TRUE)
  .stats(stem, c(
    "Source: data/derived/cns_partner_load/cns_partner_load_polyady.csv (rows with finite vmr, no pbin), producer R/analysis/cns_partner_load_partner_load.R;",
    "  checked against data/derived/cns_partner_load/cns_partner_load_stats.txt lines (0).",
    sprintf("%s %-8s n %5d  Spearman(observed, Poisson) %.3f (P = %s); median observed %.3f vs Poisson %.3f; median obs - pred %+.4f; site variance/mean median %.2f",
            toupper(st$dataset), st$comp, st$n, st$rho, vapply(st$p, .fmtp, ""), st$occ, st$pois, st$d, st$vmr),
    "Drawn: axon rows only. The median obs - pred here is the median of per-row differences; cns_partner_load_stats.txt prints",
    "  -0.003 (FAFB axon) and -0.025 (BANC axon) for its own summary, so quote the Spearman and the medians, not this difference."))
  invisible(p)
}

# =====================================================================================================================
# d, e -- exemplar renders
# =====================================================================================================================
# Pattern: R/figures/panels_cluster_exemplar_mesh.R (opaque mid_grey mesh via nat.ggplot::geom_neuron, frontal view with
# dorsal up, whole arbour left + a boxed zoom right, scale bar in a band under the frame, the type named on the render in
# bold when DCV-rich). Both exemplars use the SAME view (V2_ROT) and the same dot sizes; the zoom side differs (V2_ZOOM_UM:
# d 15 um, e 6 um, coordinator review 2026-11-09, so e's single varicosity fills its inset),
# so the two compare directly. DCVs are coloured by band (V2_BAND_COL); own T-bars (unique presynaptic points) synapse
# red; in (e) annotated fusion sites (omega) are open diamonds drawn last. Draw order: extrasynaptic, perisynaptic,
# T-bars, active zone, fusion. Zoom window: the V2_ZOOM_UM square whose inner 80% holds the most own T-bars on axon (d)
# or the most fusion sites (e). The zoom draws the FULL-RESOLUTION mesh cropped to the window; the whole view the mesh
# decimated to 30,000 faces (house CXM_FACES). The band key is drawn once, under (d); (e) carries only the fusion key.
V2_ROT <- local({ m <- diag(4); m[2, 2] <- -1; m })      # frontal, dorsal up (CXM_ROT / .EX_ROT)
V2_ZOOM_UM <- c(d = 15, e = 6)                   # zoom side (um): d 15; e tighter, so its one varicosity fills the inset
V2_ZOOM_BAR <- c(d = 2, e = 1)                   # zoom scale bar (um)
V2_ZOOM_PT <- c(d = 0.42, e = 0.75)              # zoom dot size: e's 2.5x tighter window has room for larger dots
V2_FACES <- 30000L
V2_IN <- "data/derived/presyn_exemplars"
V2_MESH <- "data/cache/presyn_exemplars"
V2_KEY_H <- 0.42                                         # saved inches of the key strip
V2_EX <- list(d = list(type = "CB1508", stem = "cell_dcv_v2_exemplar_cb1508_fafb", zoom_on = "pre"),
              e = list(type = "s-LNv", stem = "cell_dcv_v2_exemplar_slnv_fafb", zoom_on = "omega"))

.v2_rot <- function(x, y, z, rot = V2_ROT) { r <- rot[1:3, 1:3] %*% rbind(x, y, z); data.frame(X = r[1, ], Y = r[2, ]) }
.v2_ply <- function(id) {
  f <- file.path(V2_MESH, paste0(id, ".ply"))
  if (!file.exists(f)) stop("panels_presyn_exemplars: mesh ", f, " ABSENT. Fetch it on O2 with O2 script f3r_main_fetch_meshes.py")
  Rvcg::vcgPlyRead(f, updateNormals = FALSE, clean = FALSE)
}
.v2_mesh_dec <- function(id) {
  f <- file.path(V2_MESH, paste0(id, "_dec.rds"))
  if (!file.exists(f)) { m <- .v2_ply(id); if (ncol(m$it) > V2_FACES) m <- Rvcg::vcgQEdecim(m, tarface = V2_FACES, silent = TRUE)
    saveRDS(m, f) }
  readRDS(f)
}
#' full-resolution faces whose three vertices project inside the window (padded by 5%), re-indexed as a mesh3d
.v2_crop <- function(m, win, rot = V2_ROT) {
  v <- .v2_rot(m$vb[1, ], m$vb[2, ], m$vb[3, ], rot)
  px <- diff(win$x) * 0.05; py <- diff(win$y) * 0.05
  inside <- v$X >= win$x[1] - px & v$X <= win$x[2] + px & v$Y >= win$y[1] - py & v$Y <= win$y[2] + py
  it <- m$it[, colSums(matrix(inside[m$it], nrow = 3)) == 3, drop = FALSE]
  keep <- sort(unique(as.vector(it))); idx <- integer(ncol(m$vb)); idx[keep] <- seq_along(keep)
  rgl::tmesh3d(m$vb[1:3, keep, drop = FALSE], matrix(idx[it], nrow = 3), homogeneous = FALSE)
}
#' the window (side s, nm) whose inner 80% holds the most of `h` (rotated X, Y)
.v2_window <- function(h, s) {
  g <- expand.grid(cx = seq(min(h$X), max(h$X), length.out = 60), cy = seq(min(h$Y), max(h$Y), length.out = 60))
  g$n <- mapply(function(cx, cy) sum(abs(h$X - cx) < 0.4 * s & abs(h$Y - cy) < 0.4 * s), g$cx, g$cy)
  b <- g[which.max(g$n), ]
  # every centre within +-0.1 s of the best one ties, so the first grid maximum can leave the marks at an edge: re-centre
  # on the centroid of the marks in the chosen inner window
  i <- abs(h$X - b$cx) < 0.4 * s & abs(h$Y - b$cy) < 0.4 * s
  cx <- mean(h$X[i]); cy <- mean(h$Y[i])
  list(x = cx + c(-1, 1) * s / 2, y = cy + c(-1, 1) * s / 2, n = b$n)
}
#' scale bar in a band below the frame (mirrors .cxm_bar of panels_cluster_exemplar_mesh.R)
.v2_bar <- function(xl, yl, y0, um = NULL) {
  if (is.null(um)) um <- max(Filter(function(u) u * 1000 <= diff(xl) / 5, c(1, 2, 5, 10, 20, 50, 100)))
  x0 <- xl[1] + diff(xl) * 0.02
  list(annotate("segment", x = x0, xend = x0 + um * 1000, y = y0, yend = y0, colour = INK, linewidth = 0.6, lineend = "butt"),
       annotate("text", x = x0 + um * 1000 + diff(xl) * 0.02, y = y0, label = paste(um, "\u00b5m"), hjust = 0, vjust = 0.5,
                size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK))
}
.v2_key <- function(entries) {   # entries: data.frame(t, col, shape, fill); two per row
  k <- entries; n <- nrow(k)
  k$x <- ifelse(seq_len(n) %% 2 == 1, 0.02, 0.52); k$y <- 0.75 - 0.45 * ((seq_len(n) - 1) %/% 2)
  ggplot(k) + geom_point(aes(x, y), colour = k$col, fill = k$fill, shape = k$shape, size = 1.5, stroke = 0.35) +
    geom_text(aes(x + 0.025, y, label = t), hjust = 0, vjust = 0.5, size = pt_size(HOUSE_PT$text), family = "Helvetica",
              colour = "black") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void(base_family = "Helvetica")
}

panel_v2_exemplar <- function(which = c("d", "e"), stem = NULL, w = v2_w(14)) {
  which <- match.arg(which); cfg <- V2_EX[[which]]
  if (!is.null(stem)) cfg$stem <- stem
  suppressPackageStartupMessages({ library(nat); library(nat.ggplot); library(patchwork); library(data.table) })
  nr <- fread(file.path(V2_IN, "presyn_exemplar_neurons.csv"), colClasses = list(character = "root_783"))
  me <- nr[type == cfg$type & chosen == TRUE]; stopifnot(nrow(me) == 1); id <- me$root_783
  d <- fread(file.path(V2_IN, "presyn_exemplar_dcv.csv.gz"), colClasses = list(character = "root_783"))[root_783 == id]
  pre <- fread(file.path(V2_IN, "presyn_exemplar_pre.csv.gz"), colClasses = list(character = "root_783"))[root_783 == id]
  om <- fread(file.path(V2_IN, "presyn_exemplar_omega.csv"), colClasses = list(character = "root_783"))[root_783 == id]
  stopifnot(nrow(d) == me$n_dcv, nrow(pre) == me$n_pre)
  d <- cbind(d, .v2_rot(d$x, d$y, d$z)); d$bandl <- factor(V2_BANDS[d$band], V2_BANDS)
  pre <- cbind(pre, .v2_rot(pre$x, pre$y, pre$z)); if (nrow(om)) om <- cbind(om, .v2_rot(om$x, om$y, om$z))
  m <- .v2_mesh_dec(id); mv <- .v2_rot(m$vb[1, ], m$vb[2, ], m$vb[3, ])
  xr <- range(mv$X); yr <- range(mv$Y); span <- max(diff(xr), diff(yr)); pad <- 0.04 * span
  # zoom window
  s <- V2_ZOOM_UM[[which]] * 1000
  if (cfg$zoom_on == "pre") {
    ax <- d[comp == "axon"]; tree <- RANN::nn2(as.matrix(ax[, .(x, y, z)]), as.matrix(pre[, .(x, y, z)]), k = 1)
    hp <- pre[tree$nn.dists[, 1] < 2000]                       # T-bars on axon cable (within 2 um of an axon DCV)
    win <- .v2_window(hp, s)
  } else win <- .v2_window(om, s)
  mesh_col <- paper_col("mid_grey")
  dots <- function(pt, mesh) {
    g <- ggplot() + nat.ggplot::geom_neuron(mesh, rotation_matrix = V2_ROT, cols = c(mesh_col, mesh_col), alpha = 1) +
      geom_point(data = d[band == "extra"], aes(X, Y, colour = bandl), size = pt, stroke = 0, shape = 16) +
      geom_point(data = d[band == "peri"], aes(X, Y, colour = bandl), size = pt, stroke = 0, shape = 16) +
      geom_point(data = pre, aes(X, Y), colour = paper_col("presynapse"), size = 0.9 * pt, stroke = 0, shape = 16) +
      geom_point(data = d[band == "az"], aes(X, Y, colour = bandl), size = 1.1 * pt, stroke = 0, shape = 16)
    if (nrow(om)) g <- g + geom_point(data = om, aes(X, Y), shape = 23, fill = "white", colour = INK, size = if (pt < 0.41) 3.2 * pt + 0.6 else 1.6,
                                      stroke = 0.45)
    g + scale_colour_manual(values = V2_BAND_COL, drop = FALSE) + theme_void(base_family = "Helvetica") +
      theme(legend.position = "none")
  }
  co <- utils::read.csv("data/derived/presynapse/presyn_pools_cohort.csv", colClasses = c(id = "character"))
  rich <- isTRUE(co$dcv_rich_type[co$dataset == "fafb" & co$id == id][1])   # bold type name when DCV-rich (house)
  tot <- nrow(d); sh <- function(b) sprintf("%.0f%%", 100 * sum(d$band == b) / tot)
  nl <- c("NP-DCVs, arbor", sprintf("%s active zone", sh("az")), sprintf("%s perisynaptic", sh("peri")),
          sprintf("%s extrasynaptic", sh("extra")), "", sprintf("axon ER %.2f", me$axon_ER_near),
          sprintf("(type median %.2f)", me$type_axon_ER))
  if (nrow(om)) nl <- c(nl, "", sprintf("fusion sites, %d", nrow(om)), sprintf("%d perisynaptic", sum(om$band == "peri")),
                        sprintf("%d extrasynaptic", sum(om$band == "extra")), sprintf("%d active zone", sum(om$band == "az")))
  notecol <- ggplot() + annotate("text", x = 0.07, y = 0.97, label = paste(nl, collapse = "\n"), hjust = 0, vjust = 1,
                                 size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK, lineheight = 1.0) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void(base_family = "Helvetica")
  top <- yr[2] + pad
  whole <- dots(0.4, m) +
    annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[1], ymax = win$y[2], fill = NA, colour = INK, linewidth = 0.3) +
    annotate("text", x = xr[1] - pad, y = top + 0.09 * span, label = cfg$type, hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$title),
             family = "Helvetica", fontface = if (rich) "bold" else "plain") +
    .v2_bar(xr + c(-pad, pad), NULL, y0 = yr[1] - pad - 0.03 * span, um = 20) +
    coord_equal(xlim = xr + c(-pad, pad), ylim = c(yr[1] - pad - 0.07 * span, top + 0.10 * span), expand = FALSE, clip = "off")
  band <- diff(win$y) * 0.12
  zoom <- dots(V2_ZOOM_PT[[which]], .v2_crop(.v2_ply(id), win)) +
    annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[1] - band, ymax = win$y[1], fill = "white", colour = NA) +
    annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[1], ymax = win$y[2], fill = NA, colour = INK, linewidth = 0.4) +
    .v2_bar(win$x, win$y, y0 = win$y[1] - band / 2, um = V2_ZOOM_BAR[[which]]) +
    coord_equal(xlim = win$x, ylim = c(win$y[1] - band, win$y[2]), expand = FALSE)
  key <- if (which == "d")
    .v2_key(data.frame(t = c(V2_BANDS[["az"]], V2_BANDS[["peri"]], V2_BANDS[["extra"]], "own T-bars (presynaptic points)"),
                       col = c(V2_BAND_COL[[1]], V2_BAND_COL[[2]], V2_BAND_COL[[3]], paper_col("presynapse")),
                       shape = 16, fill = NA)) else
    .v2_key(data.frame(t = "fusion site (omega), annotated", col = INK, shape = 23, fill = "white"))
  p <- (whole + zoom + notecol + plot_layout(widths = c(1.0, 1.0, 0.78))) / key + plot_layout(heights = c(v2_h() - V2_KEY_H, V2_KEY_H))
  p <- p + plot_annotation(
    title = if (which == "d") "A typical neuron: NP-DCVs gather around its own T-bars" else
      "The exception: s-LNv keep most NP-DCVs > 1 um from their T-bars; annotated fusion is mostly perisynaptic",
    subtitle = paste("FAFB root", id, sprintf("(%s, %s side). Every NP-DCV of the final call outside the soma exclusion,", cfg$type, me$side),
      "colored by its distance to the neuron's nearest own presynaptic point; red, own T-bars.",
      if (nrow(om)) "Diamonds: annotated fusion (omega) profiles (registration ~0.26 um, so no active-zone call is resolved)." else "",
      sprintf("Box: %g um window shown at right (full-resolution mesh).", V2_ZOOM_UM[[which]])),
    theme = theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold", family = "Helvetica"),
                  plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text), family = "Helvetica")))
  save_panel(p, cfg$stem, w, v2_h() + 0.9, fig = V2_FIG, h_main = v2_h(),
             p_main = (whole + zoom + notecol + plot_layout(widths = c(1.0, 1.0, 0.78))) / key + plot_layout(heights = c(v2_h() - V2_KEY_H, V2_KEY_H)))
  wz <- function(dd) sum(dd$X >= win$x[1] & dd$X <= win$x[2] & dd$Y >= win$y[1] & dd$Y <= win$y[2])
  .stats(cfg$stem, c(
    sprintf("Root %s (%s, %s side), FAFB v783. Chosen by the rule in R/process/presyn_exemplar_bands.R (%s).", id, cfg$type, me$side,
            if (which == "d") "clean axon/dendrite split, then nearest the type's axon ER" else "most fusion sites, then nearest the type's axon ER"),
    "Source: data/derived/presyn_exemplars/presyn_exemplar_{dcv,pre,omega,neurons} (from the dcv_packets.py detail tables, a5 NP cache of run_final_20261107).",
    sprintf("NP-DCVs drawn (arbor, soma excluded): %d; active zone <= 0.2 um %d (%.1f%%), perisynaptic 0.2-1 um %d (%.1f%%), extrasynaptic > 1 um %d (%.1f%%)",
            tot, sum(d$band == "az"), 100 * mean(d$band == "az"), sum(d$band == "peri"), 100 * mean(d$band == "peri"),
            sum(d$band == "extra"), 100 * mean(d$band == "extra")),
    sprintf("  axon only: active zone %d, perisynaptic %d, extrasynaptic %d", me$n_az_axon, me$n_peri_axon, me$n_extra_axon),
    sprintf("Own presynaptic points (unique): %d; %.1f%% of those on kept cable are on axon; kept cable axon %.0f um, dendrite %.0f um, primary neurite + linker %.0f um",
            nrow(pre), 100 * me$pre_axon_share, me$axon_um, me$dendrite_um, me$pnl_um),
    sprintf("Caliber-matched ER (data/derived/presynapse/presyn_pools_er_per_neuron.csv.gz, axon): ER_near %.2f, ER_az %.2f, ER_peri %.2f; type median ER_near %.2f",
            me$axon_ER_near, me$axon_ER_az, me$axon_ER_peri, me$type_axon_ER),
    if (nrow(om)) sprintf("Fusion (omega) sites of this neuron: %d; by the same bands: active zone %d, perisynaptic %d, extrasynaptic %d (unsnapped, unrestricted; the test is R/analysis/slnv_fusion_bands.R)",
                          nrow(om), sum(om$band == "az"), sum(om$band == "peri"), sum(om$band == "extra")) else NULL,
    sprintf("Zoom window %g um square (d 15 um, e 6 um: the two zooms do NOT share a window side; whole views share view and scale-bar rule); inside it: %d NP-DCVs, %d own T-bars%s", V2_ZOOM_UM[[which]], wz(d), wz(pre),
            if (nrow(om)) sprintf(", %d fusion sites", wz(om)) else ""),
    sprintf("Mesh: FlyWire v783 (flywire_v141_m783), whole view decimated to %d faces, zoom at full resolution cropped to the window.", V2_FACES)))
  invisible(p)
}
build_v2_exemplars <- function(which = c("d", "e")) for (w in which) panel_v2_exemplar(w)

if (sys.nframe() == 0) {
  what <- commandArgs(TRUE); if (!length(what)) what <- c("d", "e", "f", "g", "v3")
  if ("f" %in% what) panel_v2_er_by_type()
  # figure 3 v3 (2026-11-09): e = ER by type at 14/28 with plain labels; S12 copies of the s-LNv exemplar (6/12 of
  # PAGE_W) and the Poisson panel (4/12)
  if ("v3" %in% what) {
    panel_v2_er_by_type(v3 = TRUE)
    panel_v2_exemplar("e", stem = "cell_dcv_s12v3_exemplar_slnv_fafb", w = house_w(6 / 12 * PAGE_W))
    panel_v2_az_poisson(stem = "cell_dcv_s12v3_az_poisson_combined", w = house_w(4 / 12 * PAGE_W))
  }
  if ("g" %in% what) panel_v2_az_poisson()
  if (any(c("d", "e") %in% what) && exists("build_v2_exemplars")) build_v2_exemplars(intersect(what, c("d", "e")))
}
