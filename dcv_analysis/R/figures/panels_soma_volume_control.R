# =============================================================================
# Supplement-7c: soma DCV density against soma volume, both connectomes
# -----------------------------------------------------------------------------
# The size control for the metric survey, figure S4(a) since the 2026-09-15 re-cut (it was
# figure 2f before, and that was already one letter out): metrics that correlate with DCV
# density largely do so through soma size. This asset existed for months with NO producer
# (flagged in the 2026-08-10 code review as "panel with no source"); this script is it.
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
    # label_log on both axes (design review 2026-10-07): FAFB drew "1e-01" while BANC drew
    # "0.100" on the same row. The red dashed line is that connectome's DCV-rich threshold
    # (criterion 14), from data/thresholds/peptidergic_threshold.rds.
    # HOUSE AXES (2026-10-16): plain decimals on the DCV axis, short-scale counts (1K, 1M) on the
    # volume axis, whose eight decades would print as nine-digit numbers in plain form.
    # PLAIN NUMBERS, "1,000" not "1K" (aesthetic review 2026-11-04): both volumes are in um^3 now (four decades, not
    # the eight the short scale was chosen for), so the house plain-number form fits.
    scale_x_log10(labels = log_labels_house) +   # house log ticks, 1k not 1,000 (style spec 2026-11-09)
    scale_y_log10(labels = log_labels_plain) +
    # DOTTED 1st-99th PERCENTILE GUIDES (aesthetic review 2026-11-04: every DCV axis on S4 drew the threshold and
    # none of the house percentile lines). Percentiles of THIS connectome's scored neurons (d is all of them), so
    # within-dataset, as the paper defines them; the thinned labels sit flush right, where the hex cloud is sparse.
    percentile_layers_h(d$dcv, pcts = PCTS, label = FALSE) +
    geom_text(data = .pct_h_ref(d$dcv, PCTS)$lab, aes(x = Inf, y = q, label = lab), inherit.aes = FALSE,
              hjust = 1.08, vjust = -0.35, size = pt_size(HOUSE_PT$dense), family = "Helvetica",
              colour = unname(paper.cols[["dark_grey"]])) +
    threshold_hline(thr) +
    logticks_paper("bl") +
    # THE GUIDE IS NAMED PER DATASET AND DRAWN HORIZONTALLY (2026-09-03, found by opening the
    # assembled page rather than by any textual check). The two panels count neurons per hex bin
    # over DIFFERENT ranges -- FAFB reaches ~1000, BANC ~100 -- so `guides = "collect"` below
    # cannot merge them and never could: collect unifies guides that are IDENTICAL, and these
    # differ in their limits. The page therefore drew TWO bars both captioned "neurons", side by
    # side at the foot, which reads as one accidental duplicate rather than two honest scales.
    # Naming each by its dataset makes the duplication legible instead of confusing.
    # The overprinting had the same root: at the default bar geometry the log10 breaks collided,
    # rendering "10" and "100" on top of each other as "10100". An explicit horizontal bar with
    # real width fixes it, the same defect and the same fix as the spectral UMAP guides.
    # Merging to ONE shared scale was considered and rejected: it would force a common upper
    # limit, flattening whichever connectome has the smaller counts, and the panels already
    # share no x axis -- so a shared fill would imply a comparability the panel explicitly denies.
    # HOUSE STYLE (2026-10-16): magma is reserved for DCV percentile, so the hex COUNT takes the one
    # grey ramp -- and NO KEY. The two keys this panel carried were the price of two ranges that
    # cannot share a bar; the shading is context for the fit and rho, darker = more neurons
    # (the legend says so), and nothing on the page asks the reader to decode a bin count.
    scale_fill_paper_seq(trans = "log10", guide = "none") +
    # BOTH ANNOTATIONS STACK AT TOP-LEFT (2026-09-03). The dataset name used to sit at
    # top-RIGHT, on top of the densest hexes -- red "FAFB" over dark magma is the one place on
    # the panel where a coloured label cannot be read, and at drawn scale it disappeared into
    # the data. Top-left is empty in both connectomes (the fit runs up to the right), so the
    # name leads and rho sits under it. The name must stay an in-plot annotation rather than
    # becoming the title again: save_panel strips titles from the `_main` asset, which is what
    # once left the assembled page with two unlabelled scatters.
    annotate("text", x = min(d$vol), y = max(d$dcv), hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$title),
             family = "Helvetica", fontface = "plain", colour = unname(paper.cols[[tolower(label)]]), label = label) +   # plain: the colour carries the dataset (2026-11-04)
    # pt_size(5.5), NOT A BARE MM NUMBER (SS636bl, 2026-09-25). A geom_text `size` is in
    # MILLIMETRES, so a number typed here says nothing about what a reader gets: the panel is
    # saved at PAGE_W / 0.625 and drawn at 0.58-0.625 of that (SS636at), and the old value
    # reached the page BELOW Neuron's 5 pt floor. `pt_size()` takes the DRAWN pt and does the
    # conversion, and warns under 5 -- so the intent is in the call rather than in a comment.
    # 5.5 rather than 5.0 because the measured scale is under the nominal one: 5.5 nominal is
    # ~5.1 drawn at 0.58, which clears the floor either way and does not bake in a scale
    # correction ASB has not ruled on.
    # "label", not "text" (2026-10-07): on BANC the hex cloud reaches the top-left and hid the
    # last digit of rho; the white plaque keeps it readable without moving it off its dataset tag.
    # NO BOX (aesthetic review 2026-11-04): `label.size = 0` still drew an outline under ggplot2 4, and the house
    # stat note is plain text; the ink reads over the pale hexes it can touch.
    # NO rho ON THE PANEL (ASB 2026-11-09 panel rule): rho and n go to the stats sidecar (build_soma_volume_control()).
    # x titles name WHICH volume (review should-fix S3 b: both read 'soma volume (log)' over ranges four decades
    # apart); '(log)' is dropped, the tick spacing says it. The units are each connectome's native measure.
    # \u03bc, not \u00b5: Helvetica draws the micro sign slanted and the Greek mu upright (style spec 2026-11-09).
    labs(title = label, x = "soma volume (\u03bcm\u00b3)", y = if (label == "BANC") NULL else AXIS_SOMA_NP_DCV) +
    theme_house(legend = "none")
}

if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
.vol_stats <- list()   # filled by .one(): rho and n per connectome, for the stats sidecar
build_soma_volume_control <- function() {
  .thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
  # BOTH IN um^3 (2026-11-01 review, S4b: FAFB was the meta's native soma_volume, 1K-10M, beside BANC's um^3,
  # under one "native units" label). FAFB now reads the DCV export's soma_vol_um3 (fafb_load_meta.R).
  .fv <- if ("soma_volume_um3" %in% names(fafb.meta)) "soma_volume_um3" else {
    warning("panels_soma_volume_control: fafb.meta has no soma_volume_um3 -- FELL BACK to the native soma_volume; ",
            "the x label is then wrong.", call. = FALSE); "soma_volume" }
  # y is SOMA NP-DCV DENSITY, the metric the dashed DCV-rich cut is fitted on (thr$density_col_*)
  pA <- .one(fafb.meta, .fv, dcv_rich_density_col("fafb", .thr), "FAFB", thr = .thr$threshold)
  pB <- .one(banc.dcv, "banc_soma_volume", dcv_rich_density_col("banc", .thr), "BANC", thr = .thr$banc_threshold)
  # The y title is drawn once, on FAFB (left): BANC shares its wording and the row (style spec 2026-11-09).
  fig <- (pA | pB) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(
      title = "Soma NP-DCV density tracks soma size in both connectomes",
      subtitle = paste("The size control for the metric survey below it (c): a metric that",
                       "correlates with DCV density must beat this baseline before it is",
                       "read as biology. Both volumes are in cubic micrometers, from each",
                       "connectome's soma segmentation. Hexagon shade: number of neurons",
                       "(darker = more), log scale. Black line: least-squares fit on log axes;",
                       "dashed gold-brown: that connectome's NP-DCV threshold; dotted:",
                       "its 1st-99th percentiles of soma NP-DCV density (NP-DCV volume / soma volume)."),
      theme = theme_house(legend = "none"))
  # w 6/12: this pair shares an S3 row with the fan-shaped-body panel. Each scatter gets
  # 2.74 in of saved width (a full-width save only padded it).
  save_panel(fig, "soma_dcv_vs_soma_volume_combined", w = .hx_w(6 / 12 * PAGE_W), h = 4.6,
             fig = "figure_1", h_main = 3.025)   # 3.5 -> 3.025 (aesthetic review 2026-11-04): its x axis now meets S4a's, whose
                                                 # rotated family labels and two-line key sit under its plot
  writeLines(c(paste("Date:", Sys.Date()), "Producer: R/figures/panels_soma_volume_control.R",
               "soma_dcv_vs_soma_volume_combined: Spearman rho, soma NP-DCV density against soma volume (um^3), per neuron.",
               unlist(.vol_stats[c("FAFB", "BANC")])),
             "figures/figure_1/links/soma_dcv_vs_soma_volume_combined_stats.txt")
  invisible(fig)
}

if (sys.nframe() == 0) build_soma_volume_control()
