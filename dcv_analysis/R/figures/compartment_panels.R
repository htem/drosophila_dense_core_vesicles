########################################################################
# #### compartment_panels.R -- figure 3 row 1: share of all mapped        ####
# #### NP-DCVs by compartment, one thin stacked bar per dataset          ####
########################################################################
# NP-DCVs only (the active NP-DCV call, settings/np_dcv_source.csv), every neuron with >= 1 NP-DCV (roots annotated glia / trachea / not_a_neuron left out).
#
#   cell_dcv_v4_compartment_shares_combined   4/28 of PAGE_W (3/28 cannot hold the names; see panel_comp_shares), h_main = figure 3a's _main height (row 1). Two vertical
#                                             stacked bars (FAFB, BANC); segment colours = figure 3a's compartment keys
#                                             (soma takes `nucleus`, the dark key 3a draws at the cell body, so it stays
#                                             apart from the primary-neurite magenta); unsplit / no skeleton light grey
#                                             (comp_unsplit, comp_no_skeleton). Compartment names beside the BANC bar
#                                             with leaders; no legend, no statistics (percentages in the _stats.txt).
#
# Input  data/derived/compartment/compartment_pooled.csv (R/analysis/compartment_shares.R), arm `main` by default
#   Rscript R/figures/compartment_panels.R            (repo root)
#   Rscript R/figures/compartment_panels.R strict_split   (the arm in which one-sided neurons are unsplit)

suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(data.table) })
source("R/figures/panels_presyn_exemplars.R")        # v2_w, v2_h, colours, save_panel, house text
source("R/startup/skeleton_source.R")                # volume_published_split(), stop_if_stale(), the sidecar lines
DIR <- "data/derived/compartment"
STEM <- "cell_dcv_v4_compartment_shares_combined"
CATS <- c("soma", "primary_neurite", "linker", "dendrite", "axon", "unsplit", "no_skeleton")   # bottom to top
CAT_LAB <- c(soma = "cell body", primary_neurite = "primary\nneurite", linker = "linker", dendrite = "dendrite", axon = "axon",
             unsplit = "unsplit", no_skeleton = "no\nskeleton")
CAT_COL <- c(soma = paper_col("nucleus"), primary_neurite = paper_col("primary_neurite"), linker = paper_col("linker"),
             dendrite = paper_col("dendrite"), axon = paper_col("axon"), unsplit = paper_col("comp_unsplit"),
             no_skeleton = paper_col("comp_no_skeleton"))
# label text in the segment colour, as 3a writes its compartment names; the two greys are too pale for text
TXT_COL <- CAT_COL; TXT_COL[c("unsplit", "no_skeleton")] <- paper_col("dark_grey")
# Drawn categories: "no skeleton" and "unsplit" are combined into "undetermined"; the tables and the sidecar
# keep the two apart
CATS_DRAW <- c(setdiff(CATS, c("unsplit", "no_skeleton")), "undetermined")
CAT_LAB <- c(CAT_LAB, undetermined = "undetermined"); CAT_COL <- c(CAT_COL, undetermined = paper_col("comp_unsplit"))
TXT_COL <- c(TXT_COL, undetermined = paper_col("dark_grey"))
H_MAIN <- jsonlite::fromJSON("figures/figure_3/links/cell_dcv_example_neuron_fafb_main_geom.json")$h_in

spread_y <- function(y, h, lo, hi) {   # label centres: sorted, adjacent centres >= (h_i + h_j) / 2 apart, inside [lo, hi]
  o <- order(y); z <- y[o]; hh <- h[o]
  for (i in seq_along(z)[-1]) z[i] <- max(z[i], z[i - 1] + (hh[i - 1] + hh[i]) / 2)
  n <- length(z)
  if (z[n] + hh[n] / 2 > hi) { z[n] <- hi - hh[n] / 2; for (i in rev(seq_len(n - 1))) z[i] <- min(z[i], z[i + 1] - (hh[i + 1] + hh[i]) / 2) }
  if (z[1] - hh[1] / 2 < lo) stop("compartment labels do not fit the bar height")
  r <- numeric(length(y)); r[o] <- z; r
}

# Width at least 4/28: at 3/28 (0.62 in printed) the y title + ticks (~0.35 in printed), two
# bars far enough apart for their rotated 6 pt names (~0.19 in) and 6 pt compartment names ("skeleton", "dendrite"
# ~0.31 in) do not fit. 4/28 is the narrowest whole column that holds them at 6 pt; 5/28 is used to leave a gap
# between b and c.
panel_comp_shares <- function(arm_drawn = "main", stem = STEM, w = v2_w(5), h_main = H_MAIN) {
  pl <- fread(file.path(DIR, "compartment_pooled.csv"))[arm == arm_drawn]
  stopifnot(nrow(pl) == 2 * length(CATS), setequal(pl$category, CATS))
  d <- pl[, .(ds = toupper(dataset), category = fifelse(category %in% c("unsplit", "no_skeleton"), "undetermined", category),
               pct = 100 * share)][, .(pct = sum(pct)), by = .(ds, category)]
  d[, x := match(ds, c("FAFB", "BANC"))]
  d <- d[order(x, match(category, CATS_DRAW))]
  d[, `:=`(ymax = cumsum(pct)), by = ds][, ymin := ymax - pct][, ymid := (ymin + ymax) / 2]
  stopifnot(all(abs(d[, max(ymax), by = ds]$V1 - 100) < 1e-6))
  BW <- 0.62                                                      # bar width (x units; bars at 1 and 2)
  lb <- d[ds == "BANC"]
  # label heights in y units: printed 6 pt lines on a plot of ~ (h_main * 0.625 - 0.45 in) printed height
  plot_in <- h_main * 0.625 - 0.45
  line_y <- 100 * (HOUSE_PT$text * 1.25 / 72) / plot_in
  lb[, nl := 1 + grepl("\n", CAT_LAB[category])][, hgt := nl * line_y]
  lb[, ylab := spread_y(ymid, hgt, -2, 102)]
  # physical x layout (saved inches): the y axis block takes ~AXIS_IN, the two bars BARS_IN, the rest is the label column
  AXIS_IN <- 0.56; BARS_IN <- 0.30; LEAD_IN <- 0.06
  unit_in <- BARS_IN / 2.1                                        # bars span x 0.45-2.55
  XMAX <- 0.45 + (w - AXIS_IN) / unit_in
  X0 <- 2 + BW / 2; XL <- X0 + LEAD_IN / unit_in                  # leader start / label anchor
  AX <- ggplot2::calc_element("axis.line.y.left", ggplot2::theme_grey() + theme_house())
  p <- ggplot(d) +
    geom_rect(aes(xmin = x - BW / 2, xmax = x + BW / 2, ymin = ymin, ymax = ymax, fill = category),
              colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = CAT_COL, guide = "none") +
    geom_segment(data = lb, aes(x = X0 + 0.02 / unit_in, xend = XL - 0.015 / unit_in, y = ymid, yend = ylab), colour = "grey45", linewidth = 0.25) +
    geom_text(data = lb, aes(x = XL, y = ylab, label = CAT_LAB[category], colour = category), hjust = 0, vjust = 0.5,
              lineheight = 0.85, size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    scale_colour_manual(values = TXT_COL, guide = "none") +
    # the x axis line runs under the two bars only (the label column to their right has no axis)
    annotate("segment", x = 0.5, xend = 2.5, y = -2, yend = -2, colour = AX$colour, linewidth = AX$linewidth) +
    # dataset names in the dataset colours, drawn as text under the bars (one FAFB / BANC
    # palette across the page; element_text() does not take a colour vector)
    annotate("text", x = 1:2, y = -4.5, label = c("FAFB", "BANC"), angle = 90, hjust = 1, vjust = 0.5,
             colour = c(paper_col("fafb"), paper_col("banc")), size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    scale_x_continuous(breaks = 1:2, labels = c("FAFB", "BANC"), limits = c(0.45, XMAX), expand = c(0, 0)) +   # tick text kept, invisible: it holds the room
    scale_y_continuous(breaks = seq(0, 100, 25), limits = c(-2, 102), expand = c(0, 0), oob = scales::oob_keep) +   # oob_keep: the dataset names sit below the limits
    labs(x = NULL, y = "NP-DCVs (%)", title = "NP-DCVs by compartment",
         subtitle = "all mapped NP-DCVs, every neuron with at least one") +
    theme_house(legend = "none") + NOGRID +
    theme(axis.line.x = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, colour = NA),
          axis.title.y = element_text(margin = margin(r = 1)), plot.title.position = "plot", plot.margin = margin(2, 0, 2, 0))
  p <- p + coord_cartesian(clip = "off")
  save_panel(p, stem, w, h_main + 0.9, fig = V2_FIG, h_main = h_main, axis_one_line = TRUE)

  # ------------------------------------------------------------------ stats sidecar (all numbers live here)
  pr <- fread(file.path(DIR, "compartment_pooled.csv")); ck <- fread(file.path(DIR, "compartment_checks.csv"))
  f <- function(v) sprintf("%.1f%%", 100 * v)
  line_ds <- function(a, ds) { x <- pr[arm == a & dataset == ds]; x <- x[match(intersect(CATS, x$category), category)]
    paste0(toupper(ds), ": ", paste(sprintf("%s %s", gsub("_", " ", x$category), f(x$share)), collapse = "; "),
           sprintf(" (n = %s NP-DCVs on %s roots, %s with a skeleton)", format(x$n_np_total[1], big.mark = ","),
                   format(x$n_roots[1], big.mark = ","), format(x$n_roots_skel[1], big.mark = ","))) }
  med_ds <- function(ds) { x <- pr[arm == "main" & dataset == ds & category != "no_skeleton"][match(setdiff(CATS, "no_skeleton"), category)]
    paste0(toupper(ds), ": ", paste(sprintf("%s %s", gsub("_", " ", x$category), f(x$median_share)), collapse = "; ")) }
  .st <- c(paste("Date:", Sys.Date()), "Producer: R/figures/compartment_panels.R",
    sprintf("Arm drawn: %s. Input data/derived/compartment/compartment_pooled.csv (R/analysis/compartment_shares.R).", arm_drawn),
    paste("Legend: Share of all mapped NP-DCVs by compartment, FAFB and BANC. Every neuron with at least one NP-DCV;",
          "roots annotated glia, trachea or not a neuron are left out. Each NP-DCV takes the compartment of the",
          "nearest 0.5 um piece of its neuron's split skeleton; cell body = within 5 um geodesic (via the nearest skeleton node) or",
          "10 um Euclidean of the skeleton root. Unsplit: neurons whose skeleton carries neither an axon nor a dendrite label,",
          "and unlabelled nodes. No skeleton: neurons with NP-DCVs but no skeleton. Drawn as one segment, undetermined",
          "= unsplit + no skeleton (ASB 2026-11-10)."),
    { source("R/startup/skeleton_source.R"); skeleton_source_line(file.path(DIR, "compartment_per_neuron.csv.gz"), "BANC roots with an NP-DCV") },
    { source("R/startup/held_inputs.R"); held_input_line(sprintf("data/derived/dcv_calls/np_dcv_soma_density_%s.csv.gz", c("fafb", "banc")), "soma NP-DCV density per neuron, behind the DCV-rich type call and the cohorts") },
    "POOLED SHARES (drawn)", line_ds(arm_drawn, "fafb"), line_ds(arm_drawn, "banc"),
    "PER-NEURON MEDIAN SHARE (neurons with a skeleton; arm main)", med_ds("fafb"), med_ds("banc"),
    "SENSITIVITY ARMS (pooled)",
    unlist(lapply(setdiff(c("all_roots", "strict_split", "soma_afferent", "skeleton_only"), arm_drawn), function(a)
      c(paste0("  ", a, ":"), paste0("    ", line_ds(a, "fafb")), paste0("    ", line_ds(a, "banc"))))),
    "CHECKS", sprintf("  %s | %s | %s | %s", ck$dataset, ck$check,
                      ifelse(is.na(ck$value), "", ifelse(ck$value == round(ck$value), format(ck$value, big.mark = ",", trim = TRUE),
                                                        sprintf("%.4f", ck$value))), ck$note))
  writeLines(.st, file.path("figures", V2_FIG, "links", paste0(stem, "_stats.txt")))
  invisible(p)
}

#' Figure 3c: BANC only, cell volume by compartment (left) -> NP-DCVs by compartment (right), joined by one
#' ribbon per compartment.
#' Table: data/derived/compartment/compartment_volume.csv (R/analysis/compartment_volume.R: soma export volume with the nucleus
#' excluded + cable x pi r_med^2 per neurite compartment, on the presyn_pools cohort that has radii; NP-DCVs on the same
#' neurons). Ribbons are drawn as polygons (smoothstep between the bars), not ggalluvial, so the labels column and the house
#' axis stay as in panel_comp_shares(). FAFB's bars go to the sidecar only. The two-dataset NP-DCV asset
#' (cell_dcv_v4_compartment_shares_combined) stays built, off the page.
panel_comp_volume <- function(stem = "cell_dcv_v4_compartment_volume_banc", w = v2_w(5), h_main = H_MAIN) {
  # the table must be the one R/analysis/compartment_volume.R made from the inputs as they stand: when that analysis failed, the
  # table of the run before used to be drawn without a word
  local({ e <- new.env(); sys.source("R/analysis/compartment_volume.R", envir = e)     # sys.nframe() > 0: defines, does not run
    stop_if_stale(file.path(DIR, "compartment_volume.csv"), unique(unlist(lapply(c("banc", "fafb"), e$cv_inputs))), "panel_comp_volume") })
  vt <- fread(file.path(DIR, "compartment_volume.csv"))
  b <- vt[dataset == "banc"][match(CATS_DRAW, category)]
  stopifnot(nrow(b) == length(CATS_DRAW), !anyNA(b$category))
  want_split <- if ("banc" %in% volume_published_split()) "published" else "rerun"
  if (!("radius_split" %in% names(b)) || !all(b$radius_split == want_split))
    stop("panel_comp_volume: compartment_volume.csv holds BANC volumes of the '", paste(unique(b$radius_split), collapse = ", "),
         "' split, the setting (DCV_VOLUME_PUBLISHED_SPLIT, data/derived/npdcv_run/run_settings.sh) asks for '", want_split, "'; rerun R/analysis/compartment_volume.R")
  # the drawn text says "truncated-cone sum": refuse a table whose BANC volume fell back to the r_med^2 estimate
  if (!("volume_method" %in% names(b)) || !all(grepl("^exact", b$volume_method)))
    stop("panel_comp_volume: BANC volume in compartment_volume.csv is not the exact truncated-cone sum (volume_method = ",
         paste(unique(b$volume_method), collapse = ", "), "); rerun R/analysis/compartment_volume.R with compartment_cone_volume_banc.csv.gz present")
  d <- rbind(b[, .(x = 1, category, pct = 100 * volume_share)], b[, .(x = 2, category, pct = 100 * np_share)])
  stopifnot(all(abs(d[, sum(pct), by = x]$V1 - 100) < 1e-3))     # the table is written at 6 significant digits
  d[, pct := 100 * pct / sum(pct), by = x]
  d[, ymax := cumsum(pct), by = x][, ymin := ymax - pct][, ymid := (ymin + ymax) / 2]
  BW <- 0.40                                                      # narrower bars, wider gap: the ribbons need the room
  # ribbons: for each compartment, its band on bar 1 flows into its band on bar 2 (smoothstep in x)
  tt <- seq(0, 1, length.out = 40); sm <- tt^2 * (3 - 2 * tt)
  rb <- rbindlist(lapply(CATS_DRAW, function(k) {
    a <- d[x == 1 & category == k]; z <- d[x == 2 & category == k]
    data.table(category = k, xx = 1 + BW / 2 + tt * (1 - BW), lo = a$ymin + sm * (z$ymin - a$ymin), hi = a$ymax + sm * (z$ymax - a$ymax))
  }))
  # undetermined is < 1% of both bars (BANC 0.2% / 0.1%): no label (legend and sidecar say so); its sliver stays drawn
  lb <- d[x == 2 & !(category == "undetermined" & pct < 1 & d[x == 1 & category == "undetermined"]$pct < 1)]
  plot_in <- h_main * 0.625 - 0.45
  line_y <- 100 * (HOUSE_PT$text * 1.25 / 72) / plot_in
  lb[, nl := 1 + grepl("\n", CAT_LAB[category])][, hgt := nl * line_y]
  lb[, ylab := spread_y(ymid, hgt, -2, 102)]
  AXIS_IN <- 0.56; BARS_IN <- 0.66; LEAD_IN <- 0.06
  unit_in <- BARS_IN / 2.1
  XMAX <- 0.45 + (w - AXIS_IN) / unit_in
  X0 <- 2 + BW / 2; XL <- X0 + LEAD_IN / unit_in
  AX <- ggplot2::calc_element("axis.line.y.left", ggplot2::theme_grey() + theme_house())
  p <- ggplot(d) +
    geom_ribbon(data = rb, aes(x = xx, ymin = lo, ymax = hi, fill = category, group = category), alpha = 0.35, colour = NA) +
    geom_rect(aes(xmin = x - BW / 2, xmax = x + BW / 2, ymin = ymin, ymax = ymax, fill = category), colour = "white", linewidth = 0.2) +
    scale_fill_manual(values = CAT_COL, guide = "none") +
    geom_segment(data = lb, aes(x = X0 + 0.02 / unit_in, xend = XL - 0.015 / unit_in, y = ymid, yend = ylab), colour = "grey45", linewidth = 0.25) +
    geom_text(data = lb, aes(x = XL, y = ylab, label = CAT_LAB[category], colour = category), hjust = 0, vjust = 0.5,
              lineheight = 0.85, size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    scale_colour_manual(values = TXT_COL, guide = "none") +
    annotate("segment", x = 0.5, xend = 2.5, y = -2, yend = -2, colour = AX$colour, linewidth = AX$linewidth) +
    annotate("text", x = 1:2, y = -4.5, label = c("volume", "NP-DCVs"), angle = 90, hjust = 1, vjust = 0.5,
             colour = house_col("ink"), size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    scale_x_continuous(breaks = 1:2, labels = c("volume", "NP-DCVs"), limits = c(0.45, XMAX), expand = c(0, 0)) +
    scale_y_continuous(breaks = seq(0, 100, 25), limits = c(-2, 102), expand = c(0, 0), oob = scales::oob_keep) +
    labs(x = NULL, y = "fraction\u00a0by\u00a0compartment\u00a0(%)", title = "Cell volume and NP-DCVs by compartment (BANC)",
         subtitle = "volume (cell body export, nucleus excluded; neurites truncated-cone sum over the skeleton) -> NP-DCVs, the same neurons") +
    theme_house(legend = "none") + NOGRID +
    theme(axis.line.x = element_blank(), axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, colour = NA),
          axis.title.y = element_text(margin = margin(r = 1)), plot.title.position = "plot", plot.margin = margin(2, 0, 2, 0)) +
    coord_cartesian(clip = "off")
  save_panel(p, stem, w, h_main + 0.9, fig = V2_FIG, h_main = h_main, axis_one_line = TRUE)
  f <- function(v) sprintf("%.1f%%", 100 * v)
  row <- function(ds) { x <- vt[dataset == ds][match(CATS_DRAW, category)]
    c(sprintf("%s (%s neurons with a cell body volume and skeleton radii; 3c's all-neuron NP-DCV cohort %s neurons):", toupper(ds),
              format(x$n_neurons[1], big.mark = ","), format(x$n_neurons_all[1], big.mark = ",")),
      sprintf("  %-15s volume %s [%s, %s] | cable %s | NP-DCVs %s [%s, %s] | NP-DCVs, all-neuron 3c bar %s | enrichment %s [%s, %s]",
              x$category, f(x$volume_share), f(x$volume_share_lo), f(x$volume_share_hi), f(x$cable_share), f(x$np_share), f(x$np_share_lo),
              f(x$np_share_hi), f(x$np_share_all_neurons), sprintf("%.2f", x$enrichment), sprintf("%.2f", x$enrichment_lo), sprintf("%.2f", x$enrichment_hi))) }
  .st <- c(paste("Date:", Sys.Date()), "Producer: R/figures/compartment_panels.R (panel_comp_volume); table R/analysis/compartment_volume.R -> data/derived/compartment/compartment_volume.csv",
    paste("Volume: cell body = soma_vol_nm3 of the cell body export (cytoplasm mask, NUCLEUS EXCLUDED). Neurites, BANC (drawn):",
          "EXACT, the truncated-cone sum pi/3 L (r1^2 + r1 r2 + r2^2) over every 0.5 um piece of the split skeleton, same keep mask and",
          "labels as the cable (R/process/compartment_cone_volume.R on O2 -> data/derived/compartment/compartment_cone_volume_banc.csv.gz).",
          "FAFB (not drawn) uses the estimate cable x pi x r_med^2 per compartment (r_med = median node radius, presyn_pools_measures).",
          "BANC radii are interpolated: the cable-length share (no radius) is the check."),
    { b <- vt[dataset == "banc"][match(CATS_DRAW, category)]
      if ("volume_est_share" %in% names(b)) paste0("BANC estimate (cable x pi x r_med^2) it replaces, volume share: ",
        paste(sprintf("%s %s -> %s", b$category, f(b$volume_est_share), f(b$volume_share)), collapse = "; "), ".") else NULL },
    { source("R/startup/skeleton_source.R"); banc_volume_line("compartment_volume") },
    { source("R/startup/held_inputs.R"); held_input_line(sprintf("data/derived/dcv_calls/np_dcv_soma_density_%s.csv.gz", c("fafb", "banc")), "soma NP-DCV density per neuron, behind the DCV-rich type call and the cohorts") },
    "Cohort: the presyn_pools (two-pools) neurons with radii and a cell body volume; NP-DCV shares on the SAME neurons (drawn) and 3c's every-neuron shares (for comparison). Enrichment = NP-DCV share / volume share; 95% CIs from 1,000 bootstrap resamples of neurons (seed 20261119).",
    "Drawn: BANC. FAFB (bars only, not drawn):", row("banc"), row("fafb"))
  writeLines(.st, file.path("figures", V2_FIG, "links", paste0(stem, "_stats.txt")))
  invisible(p)
}

if (sys.nframe() == 0) {
  a <- commandArgs(TRUE)
  if (length(a) && a[1] == "volume") panel_comp_volume() else panel_comp_shares(if (length(a)) a[1] else "main")
}
