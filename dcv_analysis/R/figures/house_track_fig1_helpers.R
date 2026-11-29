# Local plotting helpers for the Figure 1 / S1-S7 builders (panels_soma_dcv_validation.R): small variants
# the shared house library (R/startup/house_plots.R) does not cover. Text sizes come from HOUSE_PT via
# theme_house() / house_text(); no literal sizes here.
# Sourced on demand:  if (!exists(".hx_scatter_box")) source("R/figures/house_track_fig1_helpers.R")

#' Fixed square data box for the Figure 1 scatters; add AFTER theme_house(). `panel_in` is in saved inches.
.hx_scatter_box <- function(panel_in = get0("FIG1_SCATTER_PANEL_IN", ifnotfound = 1.65)) {
  ggplot2::theme(panel.widths = grid::unit(panel_in, "in"), panel.heights = grid::unit(panel_in, "in"))
}

#' House log ticks: grey, 0.3 pt, drawn inside the panel, tick lengths in printed pt.
.hx_logticks <- function(sides = "bl") {
  ggplot2::annotation_logticks(sides = sides, colour = "grey20", linewidth = 0.3, outside = FALSE,
                               short = grid::unit(.pu(0.8), "pt"), mid = grid::unit(.pu(1.3), "pt"),
                               long = grid::unit(.pu(2), "pt"))
}

#' Log-axis tick labels formatted per element (0.1, 1, 10, 100, 1k). house_plots.R's log_labels_house()
#' formats the >= 1000 branch over the whole vector and can print "1e+00k"; use this until that is fixed.
.hx_log_labels <- function(x) vapply(x, function(v) {
  if (is.na(v)) return(NA_character_)
  if (v >= 1000) return(paste0(format(v / 1000, trim = TRUE, drop0trailing = TRUE, scientific = FALSE), "k"))
  format(v, trim = TRUE, drop0trailing = TRUE, scientific = FALSE, digits = 6)
}, character(1))

#' Saved width for a slot of `slot_in` inches: removes the assembler's 8 pt tag gutter, then divides by the
#' 0.625 panel scale, so the panel is not shrunk at placement.
.hx_w <- function(slot_in) (slot_in - 8 / 72) / 0.625

#' One-line key of coloured words in a panel corner (npc), for panels with no room for a legend row.
#' `labels`: named vector, label -> colour. `char_w`: one character as a fraction of the panel width.
.hx_word_key <- function(labels, x = 0.03, y = 0.97, hjust = 0, vjust = 1, gap = 0.05,
                         panel_in = get0("FIG1_SCATTER_PANEL_IN", ifnotfound = 1.65),
                         char_w = 0.56 * .pu(HOUSE_PT$text) / (panel_in * 72)) {
  nm <- names(labels); w <- nchar(nm) * char_w + gap
  xs <- x + c(0, cumsum(w)[-length(w)])
  lapply(seq_along(nm), function(k)
    ggplot2::annotate("text", x = I(xs[k]), y = I(y), label = nm[k], hjust = hjust, vjust = vjust,
                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = unname(labels[k])))
}

#' Fold labels: "4×" for >= 10, two significant figures below ("2.5×").
#' Used instead of house_plots.R's fmt_fold(), which keeps trailing zeros ("4.000×").
.hx_fold <- function(x) paste0(ifelse(x >= 10, format(round(x), trim = TRUE),
                                      format(signif(x, 2), trim = TRUE, drop0trailing = TRUE)), "×")

#' Two-line axis titles (quantity, then UNIT_SOMA_DCV) aligned to the far end of the box: on the 2.38 in figure 1
#' scatters the 2.0 in unit line only stays inside the canvas when right-aligned (x) or top-aligned (y).
.hx_unit_titles <- function()
  ggplot2::theme(axis.title.x = ggplot2::element_text(hjust = 1), axis.title.y = ggplot2::element_text(hjust = 1))

#' Soma-DCV reference lines for a scatter axis: the dataset's DCV-rich threshold (dashed, gold-brown) and dotted
#' percentile guides of its scored neurons (unlabelled -- the legend names them). `x`/`y`: "fafb", "banc" or NULL.
#' Use with coord_cartesian(xlim, ylim) so a line outside the view does not stretch the scale.
#' The cut and the guides are on SOMA NP-DCV DENSITY (thr$density_col_*, ROADMAP §790): the axis they sit on must be too.
.hx_soma_refs <- function(x = NULL, y = NULL, pcts = c(50, 99)) {
  thr <- readRDS("data/peptidergic_threshold.rds")
  one <- function(w, axis) {
    if (is.null(w)) return(list())
    rc <- dcv_rich_cut(w, thr)
    d  <- if (w == "banc") banc.dcv else fafb.meta
    if (!rc$col %in% names(d)) stop(".hx_soma_refs(): ", w, " metadata has no `", rc$col, "` (NP-DCV soma density).", call. = FALSE)
    ds <- d[[rc$col]]
    ds <- ds[is.finite(ds) & ds > 0]
    q <- as.numeric(stats::quantile(ds, pcts / 100))
    t <- rc$cut
    if (axis == "x") list(ref_vline(q, "guide"), threshold_vline(t))
    else list(ref_hline(q, "guide"), threshold_hline(t))
  }
  c(one(x, "x"), one(y, "y"))
}

#' stat_note() on a white ground (no border): on the figure 1 scatters the reference lines run under the note's
#' top-left corner, and a bare note was crossed by them (review 2026-11-04).
.hx_stat_note <- function(label, x = 0.03, y = 0.97, colour = house_col("ink"), drawn_pt = 6, hjust = 0, vjust = 1, ...)
  ggplot2::annotate("label", x = I(x), y = I(y), label = label, hjust = hjust, vjust = vjust,
                    size = pt_size(drawn_pt), colour = colour, lineheight = 0.95, fill = "white",
                    border.colour = NA, label.padding = grid::unit(0.6, "pt"), label.r = grid::unit(0, "pt"), ...)

#' NOT MEASURED, drawn as a pale gray STRIPED tile and keyed "absent from atlas" (ASB 2026-11-14: "hatched" is jargon) (ASB 2026-11-10: "why so much grey in Figure S6?").
#' A mid-grey NA cell on a diverging heatmap reads as data and dominates the matrix where whole atlases lack a
#' gene; a pale tile with one diagonal per cell (the diagonals join across a block into a hatch) reads as
#' absence, and cannot be taken for white (1x / rho 0). Fill `not_measured` (settings/paper_colours.csv), hatch
#' the `context` grey. `na_df` is the plot data restricted to NA cells, `x` / `y` the DISCRETE column names; the
#' fill scale should take `na.value = NA` so these layers are the only thing drawn in those cells.
.hx_draw_key_hatch <- function(data, params, size)
  grid::grobTree(grid::rectGrob(gp = grid::gpar(fill = paper_col("not_measured"), col = NA)),
                 grid::segmentsGrob(x0 = c(0, 0, 0.5), y0 = c(0.5, 0, 0), x1 = c(0.5, 1, 1), y1 = c(1, 1, 0.5),
                                    gp = grid::gpar(col = house_col("context"), lwd = 0.6)))
.hx_not_measured <- function(na_df, x, y, linewidth = 0.15, order = 3) {
  na_df$.xn <- as.numeric(na_df[[x]]); na_df$.yn <- as.numeric(na_df[[y]])
  list(ggplot2::geom_tile(data = na_df, inherit.aes = FALSE,
                          ggplot2::aes(x = .data[[x]], y = .data[[y]], alpha = "absent from atlas"),
                          fill = paper_col("not_measured"), colour = NA, key_glyph = .hx_draw_key_hatch),
       ggplot2::geom_segment(data = na_df, inherit.aes = FALSE,
                             ggplot2::aes(x = .data$.xn - 0.5, xend = .data$.xn + 0.5,
                                          y = .data$.yn - 0.5, yend = .data$.yn + 0.5),
                             colour = house_col("context"), linewidth = linewidth),
       ggplot2::scale_alpha_manual(values = c(`absent from atlas` = 1), name = NULL,
                                   guide = ggplot2::guide_legend(order = order)))
}
