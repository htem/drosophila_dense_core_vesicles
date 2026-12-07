########################################################################
#### Figure 5(c): one vesicle's metric vector against the dataset     ####
########################################################################
# The drawing half of O2 script figure5_metric_vector.py. Python
# picks the vesicle, samples the reference and banks the table; this reads the bank and draws: every enriched
# metric for the selected DCV beside the whole-dataset mean, with an asterisk on normalised metrics.
#
# Each metric is drawn relative to its own reference mean (grey = 1 by construction), because
# the metrics are in different units and could not otherwise share an axis; the s.e.m. whisker
# is invisible (~1e-4 of the mean over ~7e5 vesicles), a fact about the reference, not a drawing fault.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_metric_vector.R")
#   build_figure5_metric_vector()
#
# Inputs (banked by the python producer, provenance rows beside them):
#   data/derived/dcv_appearance/dcv_metric_vector{suffix}.csv metric, label, this_dcv, dataset_mean, sem,
#                                              ratio, rel_sem, normalised
#   data/derived/dcv_appearance/dcv_metric_vector_meta.json   soma, group_id, z, reference counts
# Output: figures/figure_2/links/dcv_metric_vector.{png,pdf} + _main + .labs.tsv
# (the _stats.txt sidecar beside them is the python producer's; this writes none, so there is
# exactly one).

suppressMessages({ library(dplyr); library(ggplot2); library(readr) })
if (!exists("save_panel")) {
  source("R/startup/get_colours.R"); source("R/startup/theme.R"); source("R/startup/stats_sidecar.R")
}

# `suffix` names the family, as everywhere on figure 6: "" is BANC soma (figure_2/), "_fafbcell" the
# FAFB whole-cell model (figure_2_cell/). Each has its own bank and its own asset.
build_figure5_metric_vector <- function(slot_in = PAGE_W / 3 - 8 / 72, suffix = "") {   # Figure 2(c): third slot less the tag gutter (R page)
  MV_CSV  <- sprintf("data/derived/dcv_appearance/dcv_metric_vector%s.csv", suffix)
  MV_META <- sprintf("data/derived/dcv_appearance/dcv_metric_vector%s_meta.json", suffix)
  fig <- "figure_2"
  for (f in c(MV_CSV, MV_META)) if (!file.exists(f))
    stop("build_figure5_metric_vector: ", f, " is ABSENT -- run O2 script figure5_metric_vector.py ",
         "(it banks the table; this only draws). No fallback.")
  d <- readr::read_csv(MV_CSV, show_col_types = FALSE)
  # bigint_as_char: the soma id is 17 digits and a double rounds it (…982 printed as …984)
  meta <- jsonlite::fromJSON(MV_META, bigint_as_char = TRUE)
  stopifnot(nrow(d) >= 10, all(c("label", "ratio", "rel_sem", "normalised") %in% names(d)))

  # Labels are the producer's short aliases (the full house label sits in the same row of the
  # bank): the label column limits how much of a 1.94 in slot the bars get. Two-line wrapping collides at
  # the row pitch of 14 metrics. Normalised metrics carry the asterisk in the label, so the mark
  # cannot drift from its name; the x title explains it (ggtext markup renders literally on O2).
  if (!"short_label" %in% names(d))
    stop("build_figure5_metric_vector: the bank has no short_label column -- re-run ",
         "O2 script figure5_metric_vector.py (its display aliases live there).")
  # One metric order across Figure 2: the class x metric heatmap's row order, first at the top
  .ord_f <- sprintf("data/derived/dcv_appearance/class_metric_heatmap%s.csv", suffix)
  if (file.exists(.ord_f)) {
    .ord <- readr::read_csv(.ord_f, show_col_types = FALSE) %>% dplyr::distinct(metric, row_order)
    if (setequal(.ord$metric, d$metric)) d <- d[order(.ord$row_order[match(d$metric, .ord$metric)]), ]
    else message("  note: metric sets differ from ", .ord_f, " -- the bank's own order is kept")
  }
  d <- d %>%
    dplyr::mutate(
      disp = ifelse(normalised, paste0(short_label, " *"), short_label),
      disp = factor(disp, levels = rev(disp)))     # first metric at the top

  # House style: category x single value on a ratio axis -> house_lollipop() with its stem to the
  # semantic zero, 1 (the reference mean). No reference bars (each would sit exactly at 1); the reference
  # s.e.m. is stated instead, as it is too small to draw.
  p <- house_lollipop(d, disp, ratio, zero = 1, horizontal = TRUE, values = TRUE,
                      value_fmt = function(v) formatC(v, format = "f", digits = 2)) +
    # room either side for the values: below 1 they print left of the dot, toward the names
    scale_y_continuous(labels = house_minus, expand = expansion(mult = c(0.30, 0.32))) +
    labs(x = NULL, y = "value \u00f7 reference mean",   # the asterisk is named in the caption (no room in the axis title)
         title = "What comes out: one vesicle's measurements against the dataset",
         subtitle = sprintf(paste(
           "The same DCV as the panels before it (%s, group %s, section z=%s). Each metric",
           "is drawn relative to its own reference mean, because the metrics are in different units and",
           "could not otherwise share an axis. %s",
           "-- its s.e.m. is at most %.2g%% of the mean, too small to draw, which is a fact about",
           "the reference rather than a drawing fault. Asterisked metrics are normalized to the",
           "surrounding tissue and so are comparable across staining and section depth. Metrics in the",
           "row order of the classes x metrics heatmap."),
           if (!is.null(meta$source_label)) meta$source_label else paste("BANC cell body", meta$soma),
           meta$group_id, meta$z,
           if (isTRUE(meta$reference_is_corpus))
             sprintf("The line at 1 is that mean over EVERY detection the model made, %s vesicles, each at its largest section",
                     format(as.numeric(meta$reference_vesicles), big.mark = ","))
           else sprintf(paste("The line at 1 is that mean over %s vesicles SAMPLED from %s uniformly drawn neurons",
                              "(a sample, not the corpus; its s.e.m. is the sample's), each vesicle at its largest section"),
                        format(meta$reference_vesicles, big.mark = ","), format(meta$neurons_sampled, big.mark = ",")),
           100 * max(d$rel_sem, na.rm = TRUE))) +
    theme(plot.title.position = "plot", plot.margin = margin(2, 4, 2, 2))
  w <- slot_in * 1.6
  save_panel(p, paste0("dcv_metric_vector", suffix), w = w,
             h = 0.85 * w + label_block_height(plot_label_text(p), w),
             fig = fig, h_main = 0.95 * w * max(nrow(d), 10) / 14)
  invisible(p)
}
