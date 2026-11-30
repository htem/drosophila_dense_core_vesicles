########################################################################
#### tbar_bands_panels.R -- figure 3 v4: NP-DCV enrichment in three   ####
#### bands from the neuron's own T-bars, by cell type (e), and how    ####
#### the bands co-vary across types (correlations)                     ####
########################################################################
# NP-DCVs only (final cut033 call). Bands from
# the neuron's OWN T-bar sites (medoid points): active zone <= 0.2 um, perisynaptic 0.2-1 um, extrasynaptic > 1 um.
# O/E = observed share of the neuron's NP-DCVs in the band / share of its cable VOLUME in the band (uniform-volume null
# inside its own SWC cable, same compartment, soma excluded); 1 = uniform filling of the cytoplasm.
#
#   cell_dcv_v4_band_oe_by_type_fafb          (10/28, row-3 h_main; type names only, peptides in the sidecar) core DCV-rich types ranked by perisynaptic
#                                             O/E; three lines (running medians over 51 ranked types) with the type values
#                                             faint behind; the named types of the current 3e (V2_F_LAB) marked on each line
#                                             and named under the x axis; neurosecretory and SIFa types in a strip at right.
#                                             WHOLE ARBOR for every type: FAFB neurosecretory and SIFa neurons have no axon
#                                             label, so a whole-arbor ranking puts the strip and the ranking on one
#                                             compartment (the current 3e compares axon types to whole-arbor values).
#   cell_dcv_v4_band_oe_correlations_combined (supplement candidate, ~10/24) type-median O/E, pairwise: AZ vs peri, peri vs extra, AZ vs extra;
#                                             FAFB and BANC points in the dataset colours.
#   figures/exploratory/tbar_bands/links/cell_dcv_v4_band_oe_by_type_axon_fafb  the same ranking on the axon (reference).
# No statistics on the panels; legend lines and numbers in the _stats.txt sidecars.
#
# INPUTS data/derived/tbar_bands/tbar_bands_by_type.csv, tbar_bands_correlations.csv, tbar_bands_repro.csv
#        (R/analysis/tbar_bands_oe.R)
#   Rscript R/figures/tbar_bands_panels.R          (repo root)

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(data.table); library(patchwork) })
source("R/figures/panels_presyn_exemplars.R")        # V2_F_LAB, V2_NSC_LAB, V2_BANDS, V2_BAND_COL, v2_w, v2_h, colours, save_panel
DIR <- "data/derived/tbar_bands"
# az drawn as "<= 0.2 um of T-bar" (house rule, ASB 2026-11-11: "within 0.2 um of the T-bar" or "<= 0.2 um", never "active zone")
BLAB <- c(az = "\u2264 0.2 \u00b5m of T-bar", peri = "perisynaptic", extra = "extrasynaptic")
BSHORT <- c(az = "AZ DCVs", peri = "peri DCVs", extra = "extra DCVs")
BCOL <- setNames(unname(V2_BAND_COL), names(BLAB))      # V2_BANDS order: az, peri, extra
SIFA <- c("DNc01", "DNc02")
source("R/figures/helpers_placement_callouts.R")   # Figure 3 call-out set (ASB 2026-11-19): the only names on (m)
# strip names kept short (they are rotated under the axis); peptides as in V2_NSC_LAB go in the legend
STRIP_LAB <- c(m_NSC_DILP = "IPC", m_NSC_DH44 = "m-NSC DH44", l_NSC_CRZ = "l-NSC CRZ", l_NSC_DH31 = "l-NSC DH31",
               m_NSC_DMS = "m-NSC DMS", SEZ_NSC_CAPA = "SEZ CAPA", SEZ_NSC_Hugin = "SEZ Hugin", l_NSC_ITP = "l-NSC ITP",
               m_NSC_unknown = "m-NSC", l_NSC_unknown = "l-NSC", DNc01 = "DNc01", DNc02 = "DNc02")
K_RUN <- 51L
# GEOMETRY (ASB 2026-11-10): figure 3 row 3 is e | f | g, so e is 10/28 of PAGE_W at the row-3 height of
# cell_dcv_v3_two_pools_by_type_fafb (printed 2.1 in); the correlation panel moves to a supplement (S11/S12 candidate),
# about 10/24 of PAGE_W at the S11 row height of connection_load_panels.R (printed 2.4 in).
E_COLS <- 19; E_H <- 2.1 / 0.625   # 19/28 (row 3 = i presynapse density 9 | j band O/E 19; 2026-11-29 soma-to-synapse re-letter)
source("R/figures/helpers_n_key.R")   # shared reliability key (size + alpha = neurons per type; no type floor, ASB 2026-11-11)
C_W <- house_w(10 / 24 * PAGE_W); C_H <- 2.4 / 0.625
bt <- fread(file.path(DIR, "tbar_bands_by_type.csv"))
st_lines <- function(stem, fig, lines) writeLines(c(paste("Date:", Sys.Date()), "Producer: R/figures/tbar_bands_panels.R", lines),
                                                 file.path("figures", fig, "links", paste0(stem, "_stats.txt")))
spread_x <- function(x, gap, lo, hi) {   # label positions: sorted, >= gap apart, inside [lo, hi]
  o <- order(x); y <- x[o]
  for (i in seq_along(y)[-1]) y[i] <- max(y[i], y[i - 1] + gap)
  if (length(y) && y[length(y)] > hi) { y <- y - (y[length(y)] - hi); for (i in rev(seq_along(y))[-1]) y[i] <- min(y[i], y[i + 1] - gap) }
  y <- pmax(y, lo); r <- numeric(length(x)); r[o] <- y; r }
name_axis <- function(d, YL, gap, lo, hi) {   # ticks at x, leaders to spread positions, names rotated below the plot
  d$lx <- spread_x(d$x, gap, lo, hi)
  list(geom_segment(data = d, aes(x = x, xend = x, y = YL[1], yend = YL[1] * 1.25), colour = INK, linewidth = 0.3),
       geom_segment(data = d, aes(x = x, xend = lx, y = YL[1], yend = YL[1] / 1.25), colour = "grey45", linewidth = 0.2),
       geom_text(data = d, aes(lx, YL[1] / 1.32, label = lab), angle = 90, hjust = 1, vjust = 0.5,
                 size = pt_size(HOUSE_PT$dense), family = "Helvetica", colour = INK))
}
wide <- function(ds, cp, sel) {
  x <- bt[dataset == ds & comp == cp & ref == "site" & null == "vol" & band %in% names(BLAB)]
  x <- x[sel(x)]
  dcast(x, cell_type + group ~ band, value.var = c("oe", "oe_lo", "oe_hi", "n"))
}

# =====================================================================================================================
# e -- three bands by cell type
# =====================================================================================================================
N_KEY_POS_E <- c(0.80, 0.0)
panel_band_oe_by_type <- function(cp = "arbour", stem = "cell_dcv_v4_band_oe_by_type_fafb", fig = "figure_3",
                                  label_named = TRUE, cols = E_COLS, h_main = E_H) {
  core <- wide("fafb", cp, function(x) x$core) |> as.data.frame() |> arrange(oe_peri) |> mutate(rank = row_number())
  N <- nrow(core)
  # names on the panel: the Figure 3 call-out set only (ASB 2026-11-19; SMP540, CB1215, CB1508, FB7J dropped); V2_F_LAB
  # (with peptides) stays the sidecar's list
  callout <- intersect(FIG3_CALLOUT_CORE, core$cell_type); stopifnot(length(callout) >= 4)
  long <- bind_rows(lapply(names(BLAB), function(b) data.frame(rank = core$rank, cell_type = core$cell_type, band = b,
                                                               oe = core[[paste0("oe_", b)]], n = core[[paste0("n_", b)]])))
  long$band <- factor(long$band, names(BLAB))
  run <- long |> group_by(band) |> arrange(rank, .by_group = TRUE) |>
    mutate(run = exp(stats::runmed(log(pmax(oe, 1e-3)), K_RUN, endrule = "median"))) |> ungroup()
  # at 10/28 the peptide strings do not fit: the panel names the type only, the sidecar carries V2_F_LAB in full
  named <- long |> filter(cell_type %in% callout) |> mutate(lab = cell_type)
  nm1 <- named |> group_by(cell_type, lab, rank) |> summarise(lo = min(oe), hi = max(oe), .groups = "drop") |> arrange(rank)
  # the strip: neurosecretory types and the SIFa neurons, same compartment, any n (as the current 3e strip)
  exw <- wide("fafb", cp, function(x) x$group == "neurosecretory" | x$cell_type %in% SIFA) |> as.data.frame()
  has_strip <- nrow(exw) > 0 && cp == "arbour"
  YL <- c(0.05, 30)
  # label placement (deterministic, by rule; checked against the ranks so a changed ranking fails loudly):
  #   left stack: types in the lowest 15% of ranks, x = 0.10 N, rows upward in rank order
  #   beside:     types at 15-45% (the stack's columns): label next to the type's own vertical segment at y = 0.75
  #   right rows: types above 45%, left-aligned just right of the rank, rows DESCENDING with rank (the lowest-ranked
  #               type highest) so no leader crosses a label; a type beyond 85% is right-aligned two rows down
  ROWS <- c(6.2, 8.6, 12, 16.5, 23)
  lab_pos <- nm1 |> mutate(zone = ifelse(rank < 0.15 * N, "stack", ifelse(rank < 0.45 * N, "beside", "right"))) |>
    group_by(zone) |> arrange(rank, .by_group = TRUE) |> mutate(k = row_number()) |> ungroup() |>
    mutate(far = zone == "right" & rank > 0.85 * N,
           # final aesthetic pass 2026-11-14: the stack's rows now run DOWNWARD in rank order (the left-most type takes the
           # top row) and the stack sits just right of its right-most type, so the leaders fan out without crossing (rows
           # upward in rank order, at x = 0.10 N with types on both sides of it, crossed four times)
           ns = sum(zone == "stack"), xs = max(c(rank[zone == "stack"], 0)),
           ly = dplyr::case_when(zone == "stack" ~ ROWS[pmin(pmax(ns - k + 1L, 1L), 5)], zone == "beside" ~ 0.75, far ~ ROWS[2],
                                 TRUE ~ ROWS[pmax(6L - k, 1L)]),
           lx = dplyr::case_when(zone == "stack" ~ pmax(0.10 * N, xs + 0.03 * N), far ~ rank - 0.008 * N, TRUE ~ rank + 0.008 * N),
           hj = ifelse(far, 1, 0), lead = zone != "beside")
  if (label_named && (sum(lab_pos$zone == "stack") > 5 || sum(lab_pos$zone == "right") > 4 || sum(lab_pos$zone == "beside") > 2))
    warning(sprintf("tbar_bands_panels: %s named-label zones hold stack %d / beside %d / right %d types, more than the rows ",
                    cp, sum(lab_pos$zone == "stack"), sum(lab_pos$zone == "beside"), sum(lab_pos$zone == "right")),
            "allow -- LABELS MAY OVERLAP; open the panel", call. = FALSE)
  xsep <- N * 1.03; x0 <- N * 1.08; x1 <- x0 + 0.16 * N; XR <- if (has_strip) x1 + 0.05 * N else N * 1.01
  p <- ggplot() + theme_house() +
    geom_hline(yintercept = 1, colour = house_col("ref"), linewidth = 0.3, linetype = "dashed") +
    annotate("text", x = 0.99 * N, y = 1.08, label = "uniform", hjust = 1, vjust = 0, size = pt_size(HOUSE_PT$text),
             family = "Helvetica", colour = CK) +
    geom_point(data = long[order(long$n), ], aes(rank, oe, colour = band, size = n, alpha = n), stroke = 0, shape = 16) +
    scale_size_n(range = c(0.2, 1.1)) + scale_alpha_n(range = c(0.15, 0.6)) +
    geom_line(data = run, aes(rank, run, colour = band), linewidth = 0.55) +
    geom_segment(data = nm1, aes(x = rank, xend = rank, y = lo, yend = hi), colour = "grey55", linewidth = 0.25) +
    geom_point(data = named, aes(rank, oe, fill = band), shape = 21, size = 1.3, colour = INK, stroke = 0.3) +
    # named types: horizontal labels in the empty band above the lines, stacked in rank order, leaders to the
    # type's highest point (positions computed from the ranks, not repelled, so the build is deterministic)
    (if (label_named) list(geom_segment(data = filter(lab_pos, lead), aes(x = rank, xend = lx, y = hi * 1.06, yend = ly / 1.04), colour = "grey45",
                 linewidth = 0.2),
    geom_text(data = lab_pos, aes(lx, ly, label = lab, hjust = hj), vjust = ifelse(lab_pos$lead, 0, 0.5), size = pt_size(HOUSE_PT$dense),
              family = "Helvetica", colour = INK))) +
    # band key in words, coloured like the lines, in the empty lower left
    annotate("text", x = 0.02 * N, y = YL[1] * c(3.9, 2.7, 1.85), label = BLAB, colour = BCOL, hjust = 0, vjust = 0,   # raised 2026-11-11: the n key sits under them
             size = pt_size(HOUSE_PT$text), family = "Helvetica", fontface = "bold")
  if (has_strip) {
    ex <- exw |> arrange(oe_peri) |> mutate(x = seq(x0, x1, length.out = n()),
                                            lab = ifelse(is.na(STRIP_LAB[cell_type]), cell_type, STRIP_LAB[cell_type]))
    # a type median of 0 (no NP-DCV of the type's median neuron in the band) cannot sit on a log axis: drawn as a
    # down-triangle on a floor row just above the ticks
    Y0 <- YL[1] * 1.45
    exl <- bind_rows(lapply(names(BLAB), function(b) data.frame(x = ex$x, band = b, oe = ex[[paste0("oe_", b)]], sifa = ex$cell_type %in% SIFA))) |>
      mutate(zero = oe <= 0, y = ifelse(zero, Y0, oe))
    exl$band <- factor(exl$band, names(BLAB))
    exs <- exl |> group_by(x) |> summarise(lo = min(y), hi = max(y), .groups = "drop")
    # separator stops below the label rows (the right-hand labels may run past it); header at the strip's empty bottom
    p <- p + annotate("segment", x = xsep, xend = xsep, y = YL[1], yend = 40, colour = paper_col("line_grey"), linewidth = 0.3) +
      # header at the strip's empty bottom (top-right is taken by the right-hand type labels at 10/28)
      geom_segment(data = exs, aes(x = x, xend = x, y = lo, yend = hi), colour = "grey55", linewidth = 0.25) +
      # neurosecretory: diamonds; SIFa: rings filled by band (the call-out style), as everywhere on Figure 3
      geom_point(data = filter(exl, !zero, !sifa), aes(x, y, fill = band), shape = 23, size = 1.3, colour = INK, stroke = 0.3) +
      geom_point(data = filter(exl, !zero, sifa), aes(x, y, fill = band), shape = 21, size = 1.3, colour = INK, stroke = 0.3) +
      geom_point(data = filter(exl, zero), aes(x, y, fill = band), shape = 25, size = 1.1, colour = INK, stroke = 0.3) +
      (if (any(exl$zero)) annotate("text", x = xsep + 0.01 * N, y = Y0, label = "0", hjust = 0, vjust = 0.5,
                                   size = pt_size(HOUSE_PT$dense), family = "Helvetica", colour = CK)) +
      # one group label each under the axis (ASB 2026-11-19: neurosecretory as a group, SIFa one label), not a name per column
      # drawn horizontally in the strip's empty lower band (rotated under the axis, "neurosecretory" ran off the panel)
      geom_text(data = ex |> mutate(g = ifelse(cell_type %in% SIFA, FIG3_SIFA_LAB, "neuro-\nsecretory")) |> group_by(lab = g) |>
                  summarise(x = mean(x), .groups = "drop") |> mutate(x = pmin(x, XR - 0.07 * N)),   # keeps "secretory" inside the panel
                aes(x, YL[1] * 2.2, label = lab), vjust = 1, lineheight = 0.9,
                size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK)
  }
  p <- p + scale_colour_manual(values = BCOL) + scale_fill_manual(values = BCOL) +
    scale_y_log10(breaks = c(0.1, 0.3, 1, 3, 10), labels = log_labels_plain) +
    coord_cartesian(ylim = YL, xlim = c(0, XR), expand = FALSE, clip = "off") +
    labs(title = "DCVs sit near a neuron's own T-bars and are depleted away from them",
         subtitle = paste("FAFB, whole arbor (soma excluded). Per neuron, share of DCVs within 0.2 um of an own T-bar,",
                          "0.2-1 um and beyond 1 um, over the share of the neuron's cable volume in each band; median over the",
                          "type's neurons. Types ranked by the perisynaptic value; lines are running medians over 51 types.",
                          "Efferent neurons (motor, neurosecretory, other efferent) are excluded: their axons leave the dataset,",
                          "so their own presynapses are incomplete."),
         x = "cell types, ranked"   # one line at 10/28 (aesthetic review 2026-11-10); ranking rule in the legend
         , y = "DCV enrichment (O/E)") + NOGRID +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
          axis.title.x = element_text(hjust = 0.4, margin = margin(t = 4)), plot.margin = margin(4, 4, 30, 4))
  p <- p + logticks_paper(sides = "l") + guides(colour = "none", fill = "none") + n_key(pos = c(0, 0), tight = TRUE)
  save_panel(p, stem, v2_w(cols), h_main + 1.4, fig = fig, h_main = h_main, axis_one_line = TRUE)
  # ---- stats sidecar
  rp <- fread(file.path(DIR, "tbar_bands_repro.csv"))[comp == cp]
  q <- function(v) sprintf("median %.2f [IQR %.2f-%.2f]", median(v, na.rm = TRUE), quantile(v, .25, na.rm = TRUE), quantile(v, .75, na.rm = TRUE))
  core_ct <- core$cell_type; sifa_ct <- if (has_strip) intersect(SIFA, exw$cell_type) else character()
  nl <- core |> filter(cell_type %in% names(V2_F_LAB)) |> arrange(rank) |>
    transmute(s = sprintf("  %-7s %-34s rank %3d/%d  AZ %.2f [%.2f-%.2f]  peri %.2f [%.2f-%.2f]  extra %.2f [%.2f-%.2f]  n %d", cell_type,
                          unname(V2_F_LAB[cell_type]), rank, N, oe_az, oe_lo_az, oe_hi_az, oe_peri, oe_lo_peri, oe_hi_peri, oe_extra, oe_lo_extra, oe_hi_extra, n_peri))
  sl <- if (has_strip) exw |> arrange(oe_peri) |> transmute(s = sprintf("  %-14s %-14s n %2d  AZ %.2f  peri %.2f  extra %.2f",
                          cell_type, group, n_peri, oe_az, oe_peri, oe_extra)) else data.frame(s = "  (no strip on this compartment)")
  pnr <- fread(cmd = paste("gzip -dc", file.path(DIR, "tbar_bands_per_neuron.csv.gz")), colClasses = c(id = "character"))[
    dataset == "fafb" & comp == cp & (group == "neurosecretory" | cell_type %in% SIFA)]
  ne <- pnr[, .(n = .N, n_scored = sum(scored), sites = stats::median(as.numeric(n_sites)), e_extra = stats::median(e_extra),
                exp_az = stats::median(as.numeric(n_o) * e_az)), by = cell_type][n_scored == 0][order(cell_type)]
  nel <- if (nrow(ne)) ne[, sprintf("  %-14s %2d neurons, median %3.0f own T-bar sites, expected share beyond 1 um %.3f, expected AZ NP-DCVs %.1f",
                                    cell_type, n, sites, e_extra, exp_az)] else "  (none)"
  rl <- rp |> filter(band %in% names(BLAB)) |> transmute(s = sprintf("  %-9s %-6s rho %+.2f over %d types; reliability ceiling %+.2f [%+.2f, %+.2f]",
                                                                    comparison, band, rho, n_types, ceil_med, ceil_lo, ceil_hi))
  st_lines(stem, fig, c(
    "Source: data/derived/tbar_bands/tbar_bands_by_type.csv (ref site, null vol), tbar_bands_repro.csv; producer R/analysis/tbar_bands_oe.R",
    sprintf("FAFB %s, %d core cell types: every type with >= 1 scored neuron (>= 20 NP-DCVs and >= 5 own T-bar sites in the compartment); no type-size floor (ASB 2026-11-11; was >= 3 scored neurons: %d types). Bootstrap CI only where n >= 2.", cp, N, sum(core$n_peri >= 3)),
    N_KEY_TXT,
    sprintf("Type medians: within 0.2 um of the T-bar %s; perisynaptic %s; extrasynaptic %s.", q(core$oe_az), q(core$oe_peri), q(core$oe_extra)),
    sprintf("Types > 1: within 0.2 um of the T-bar %.1f%%, perisynaptic %.1f%%, extrasynaptic %.1f%%.", 100 * mean(core$oe_az > 1),
            100 * mean(core$oe_peri > 1), 100 * mean(core$oe_extra > 1)),
    sprintf("Lines: running medians (k = %d, log scale) of the type values in rank order.", K_RUN),
    placement_callout_line(c(core_ct, sifa_ct)),
    grep("^Efferent rule", readLines(file.path(DIR, "tbar_bands_stats.txt")), value = TRUE)[1],
    "  -> the strip holds the SIFa neurons only: every neurosecretory type is flow efferent (R/analysis/tbar_bands_oe.R drops them).",
    "Drawn names (2026-11-19): the Figure 3 call-out set only; strip names grouped as 'neurosecretory' and 'SIFa' (rings).",
    "Core types of V2_F_LAB (with peptides; NOT all drawn since 2026-11-19), rank by perisynaptic O/E, value [neuron-bootstrap 95% CI]:", nl$s,
    "Strip (neurosecretory group and the SIFa neurons DNc01/DNc02, any n):", sl$s,
    "Not drawn -- too few own T-bars in the brain for the bands to be estimated (no neuron with >= 5 expected NP-DCVs in every band;",
    "  with almost all volume beyond 1 um, the extrasynaptic O/E is pinned near 1 and the AZ O/E rests on < 5 expected NP-DCVs):", nel,
    "Reproducibility of each band's type ranking (Spearman of type medians; identity-null ceiling):", rl$s,
    "Proposed legend: (e) NP-DCV enrichment in three bands around a neuron's own T-bars, by cell type (FAFB, whole arbor).",
    "  For each neuron, the share of its NP-DCVs within 0.2 um of an own T-bar, 0.2-1 um (perisynaptic) and",
    "  beyond 1 um (extrasynaptic), divided by the share of its own cable volume in that band (points placed uniformly in",
    "  the SWC cable). 1 = uniform filling. Points: type medians; lines: running medians over 51 ranked types; named types",
    "  marked; right: the SIFa neurons (efferent neurons, incl. every neurosecretory type, excluded). Scored neurons have >= 20 NP-DCVs,",
    "  >= 5 own T-bar sites and >= 5 expected NP-DCVs in each band."))
  invisible(p)
}

# =====================================================================================================================
# correlations between bands across types
# =====================================================================================================================
panel_band_oe_correlations <- function(cp = "arbour", stem = "cell_dcv_v4_band_oe_correlations_combined", fig = "figure_3",
                                       w = C_W, h_main = C_H) {
  d <- bind_rows(lapply(c("fafb", "banc"), function(ds) wide(ds, cp, function(x) x$core) |> as.data.frame() |>
                          mutate(dataset = ds)))
  d$dataset <- factor(d$dataset, c("fafb", "banc"))
  DCOL <- c(fafb = paper_col("fafb", type = "dataset"), banc = paper_col("banc", type = "dataset"))
  LIM <- list(az = c(0.7, 16), peri = c(0.6, 5), extra = c(0.07, 1.4))
  one <- function(xb, yb, show_x = TRUE, show_y = TRUE) {
    ggplot(d, aes(.data[[paste0("oe_", xb)]], .data[[paste0("oe_", yb)]], colour = dataset)) + theme_house(legend = "none") +
      geom_hline(yintercept = 1, colour = house_col("ref"), linewidth = 0.25, linetype = "dashed") +
      geom_vline(xintercept = 1, colour = house_col("ref"), linewidth = 0.25, linetype = "dashed") +
      geom_point(size = 0.35, stroke = 0, alpha = 0.45, shape = 16) +
      scale_colour_manual(values = DCOL) +
      scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 10), labels = if (show_x) log_labels_plain else NULL) +
      scale_y_log10(breaks = c(0.1, 0.3, 1, 3, 10), labels = if (show_y) log_labels_plain else NULL) +
      coord_cartesian(xlim = LIM[[xb]], ylim = LIM[[yb]], expand = FALSE) +
      labs(x = if (show_x) BSHORT[[xb]] else NULL, y = if (show_y) BSHORT[[yb]] else NULL) + NOGRID +
      logticks_paper(sides = "bl") + theme(plot.margin = margin(2, 3, 2, 2))
  }
  key <- ggplot() + theme_void() +
    annotate("text", x = 0.05, y = c(0.95, 0.80), label = c("FAFB", "BANC"), colour = DCOL, hjust = 0, vjust = 1,
             fontface = "bold", size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    # (2026-11-10 review: the definitions text moved to the legend; no explanatory text on panels)
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE)
  # lower-triangular pairs layout: column x = AZ | peri, row y = peri | extra; the empty corner holds the key
  p <- (one("az", "peri", show_x = FALSE) + key) / (one("az", "extra") + one("peri", "extra", show_y = FALSE)) +
    plot_annotation(title = "Active-zone, perisynaptic and extrasynaptic DCV enrichment across cell types",
                    subtitle = "Type-median O/E per band, FAFB and BANC core DCV-rich types.")
  save_panel(p, stem, w, h_main + 0.8, fig = fig, h_main = h_main, axis_one_line = TRUE)
  cr <- fread(file.path(DIR, "tbar_bands_correlations.csv"))[comp == cp]
  rp <- fread(file.path(DIR, "tbar_bands_repro.csv"))[comp == cp]
  st_lines(stem, fig, c(
    "Source: data/derived/tbar_bands/tbar_bands_by_type.csv, tbar_bands_correlations.csv, tbar_bands_repro.csv; producer R/analysis/tbar_bands_oe.R",
    sprintf("Whole arbor; core types: FAFB %d, BANC %d (BANC by its own cell_type).", sum(d$dataset == "fafb"), sum(d$dataset == "banc")),
    "Spearman across types of type-median O/E, 95% CI from 2,000 type bootstraps:",
    cr[, sprintf("  %s %-6s vs %-6s rho %+.2f [%+.2f, %+.2f], P = %.2g, %d types", toupper(dataset), x, y, rho, lo, hi, p, n_types)],
    "Constraint: per neuron e_az O/E_az + e_peri O/E_peri + e_extra O/E_extra = 1, so near-T-bar enrichment forces depletion beyond 1 um.",
    "Reproducibility of each band's type ranking against the reliability ceiling (identity null, 1,000 permutations):",
    rp[, sprintf("  %-9s %-6s rho %+.2f (%d types); ceiling %+.2f [%+.2f, %+.2f]; P(ceiling <= obs) %.3f; no-structure 97.5%% %+.2f",
                 comparison, band, rho, n_types, ceil_med, ceil_lo, ceil_hi, p_le_ceiling, null_hi)],
    "Proposed legend: How the three bands co-vary across cell types. Each point is a DCV-rich cell type (median over its",
    "  neurons; FAFB red, BANC blue); axes are the type's NP-DCV share / volume share in each band; dashed lines mark 1.",
    sprintf("Supplement candidate (S11 or S12; ASB 2026-11-10): 10/24 of PAGE_W, saved %.3f x %.3f in (h_main).", w, h_main)))
  invisible(p)
}

if (sys.nframe() == 0) {
  panel_band_oe_by_type()
  panel_band_oe_correlations()
  # reference only: the named types fall in other rank zones on the axon, so they are marked but not named (ranks in stats)
  panel_band_oe_by_type(cp = "axon", stem = "cell_dcv_v4_band_oe_by_type_axon_fafb", fig = "exploratory/tbar_bands",
                        label_named = FALSE)
}
