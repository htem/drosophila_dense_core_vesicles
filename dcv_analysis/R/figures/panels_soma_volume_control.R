# =============================================================================
# Supplement-7c: soma DCV density against soma volume, both connectomes
# -----------------------------------------------------------------------------
# The size control for the metric survey, figure S4(a): metrics that correlate with DCV
# density largely do so through soma size.
# One parameterised implementation, called for FAFB and BANC.
#
#   Rscript R/figures/panels_soma_volume_control.R
source("R/startup/load_light.R")
suppressMessages({ library(ggplot2); library(dplyr); library(patchwork) })

.one <- function(d, vol_col, dcv_col, label, thr) {
  d <- d %>%
    dplyr::transmute(vol = suppressWarnings(as.numeric(.data[[vol_col]])),
                     dcv = suppressWarnings(as.numeric(.data[[dcv_col]]))) %>%
    dplyr::filter(is.finite(vol), vol > 0, is.finite(dcv), dcv > 0)
  rho <- suppressWarnings(cor(d$vol, d$dcv, method = "spearman"))
  .vol_stats[[label]] <<- sprintf("%s rho = %s, n = %d neurons", label, sprintf("%+.2f", rho), nrow(d))
  ggplot(d, aes(vol, dcv)) +
    geom_hex(bins = 60) +
    geom_smooth(method = "lm", colour = house_col("ink"), linewidth = 0.5, se = FALSE) +
    # label_log on both axes, so the two datasets share a number format. The red dashed line is that connectome's
    # DCV-rich threshold, from data/thresholds/peptidergic_threshold.rds.
    # Both volumes are in um^3 (four decades), so the house plain-number form fits.
    scale_x_log10(labels = log_labels_house) +   # house log ticks, 1k not 1,000
    scale_y_log10(labels = log_labels_plain) +
    # Dotted 1st-99th percentile guides. Percentiles of this connectome's scored neurons (d is all of them), so
    # within-dataset, as the paper defines them; the thinned labels sit flush right, where the hex cloud is sparse.
    percentile_layers_h(d$dcv, pcts = PCTS, label = FALSE) +
    geom_text(data = .pct_h_ref(d$dcv, PCTS)$lab, aes(x = Inf, y = q, label = lab), inherit.aes = FALSE,
              hjust = 1.08, vjust = -0.35, size = pt_size(HOUSE_PT$dense), family = "Helvetica",
              colour = unname(paper.cols[["dark_grey"]])) +
    threshold_hline(thr) +
    logticks_paper("bl") +
    # Hex count shading, no key. The two panels count neurons per hex bin over different ranges (FAFB ~1000,
    # BANC ~100), so `guides = "collect"` cannot merge their bars, and one shared scale would flatten whichever
    # connectome has the smaller counts. Magma is reserved for DCV percentile, so the hex count takes the one grey
    # ramp with no key: the shading is context for the fit, darker = more neurons (the legend says so).
    scale_fill_paper_seq(trans = "log10", guide = "none") +
    # Both annotations stack at top-left: top-right sits on the densest hexes, where a coloured label cannot be
    # read, while top-left is empty in both connectomes (the fit runs up to the right). The name stays an in-plot
    # annotation rather than the title, because save_panel strips titles from the `_main` asset.
    annotate("text", x = min(d$vol), y = max(d$dcv), hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$title),
             family = "Helvetica", fontface = "plain", colour = unname(paper.cols[[tolower(label)]]), label = label) +   # plain: the colour carries the dataset
    # pt_size(5.5), not a bare mm number: a geom_text `size` is in millimetres, and pt_size() takes the drawn pt,
    # does the conversion and warns under 5. 5.5 rather than 5.0 because the measured drawn scale (0.58) is under the
    # nominal one: 5.5 nominal is ~5.1 drawn, which clears the 5 pt floor either way.
    # No rho on the panel: rho and n go to the stats sidecar (build_soma_volume_control()).
    # x titles name which volume; no '(log)', the tick spacing says it. The units are each connectome's native measure.
    # μ, not µ: Helvetica draws the micro sign slanted and the Greek mu upright.
    labs(title = label, x = "cell body volume (\u03bcm\u00b3)", y = if (label == "BANC") NULL else AXIS_SOMA_NP_DCV) +
    theme_house(legend = "none")
}

if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # local house helpers (.hx_w: gutter-net saved width)
.vol_stats <- list()   # filled by .one(): rho and n per connectome, for the stats sidecar
build_soma_volume_control <- function() {
  .thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
  # Both in um^3: FAFB reads the DCV export's soma_vol_um3 (fafb_load_meta.R).
  .fv <- if ("soma_volume_um3" %in% names(fafb.meta)) "soma_volume_um3" else {
    warning("panels_soma_volume_control: fafb.meta has no soma_volume_um3 -- FELL BACK to the native soma_volume; ",
            "the x label is then wrong.", call. = FALSE); "soma_volume" }
  # y is soma NP-DCV density, the metric the dashed DCV-rich cut is fitted on (thr$density_col_*)
  pA <- .one(fafb.meta, .fv, dcv_rich_density_col("fafb", .thr), "FAFB", thr = .thr$threshold)
  pB <- .one(banc.dcv, "banc_soma_volume", dcv_rich_density_col("banc", .thr), "BANC", thr = .thr$banc_threshold)
  # The y title is drawn once, on FAFB (left): BANC shares its wording and the row.
  fig <- (pA | pB) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      title = "Cell body NP-DCV density tracks cell body size in both connectomes",
      subtitle = paste("The size control for the metric survey below it (c): a metric that",
                       "correlates with DCV density must beat this baseline before it is",
                       "read as biology. Both volumes are in cubic micrometers, from each",
                       "connectome's cell body segmentation. Hexagon shade: number of neurons",
                       "(darker = more), log scale. Black line: least-squares fit on log axes;",
                       "dashed gold-brown: that connectome's NP-DCV threshold; dotted:",
                       "its 1st-99th percentiles of cell body NP-DCV density (NP-DCV volume / cell body volume)."),
      theme = theme_house(legend = "none"))
  # w 6/12: this pair shares an S3 row with the fan-shaped-body panel. Each scatter gets
  # 2.74 in of saved width (a full-width save only padded it).
  save_panel(fig, "soma_dcv_vs_soma_volume_combined", w = .hx_w(6 / 12 * PAGE_W), h = 4.6,
             fig = "figure_1", h_main = 3.025)   # its x axis meets S4a's, whose
                                                 # rotated family labels and two-line key sit under its plot
  writeLines(c(paste("Date:", Sys.Date()), "Producer: R/figures/panels_soma_volume_control.R",
               "soma_dcv_vs_soma_volume_combined: Spearman rho, cell body NP-DCV density against cell body volume (um^3), per neuron.",
               unlist(.vol_stats[c("FAFB", "BANC")])),
             "figures/figure_1/links/soma_dcv_vs_soma_volume_combined_stats.txt")
  invisible(fig)
}

if (sys.nframe() == 0) build_soma_volume_control()
