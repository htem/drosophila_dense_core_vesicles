###########################
#### Set ggplot2 theme ####
###########################

# Publication-quality theme for all figures
#' Axis-label text with underscores turned into spaces.
#'
#' ASB, 2026-08-28: *"on all plots: if a `_` appears in an axis label, replace with ` `."*
#'
#' The offenders are almost never the axis TITLE -- a builder writes that by hand and only two
#' carried an underscore. They are the discrete TICK labels, which come straight from the data:
#' `front_leg_motor_neuron`, `central_brain_intrinsic`, `wing_steering_motor_neuron`. ggplot has
#' no global hook for scale labels, so this is the house labeller to pass to a discrete scale:
#'
#'   scale_x_discrete(labels = axis_label)          # or labels = axis_label for y
#'
#' It is deliberately narrow. It does NOT touch legend keys or in-panel text, because a legend
#' key is often a data value a reader may want to match against a table, and it leaves a leading
#' or trailing underscore alone rather than producing a stray space.
axis_label <- function(x) {
  x <- as.character(x)
  out <- gsub("_", " ", x, fixed = TRUE)
  out[is.na(x)] <- NA_character_
  out
}

#' HELVETICA, and TEXT IN BLACK, and NO GRIDLINES (ASB, 2026-08-28, figure review).
#'
#' Four of the review's twelve criteria are properties of this theme rather than of any panel,
#' so they are fixed here once instead of in seventy builders:
#'   * `base_family = "Helvetica"` -- it was "", i.e. whatever the device chose. cairo_pdf
#'     resolves Helvetica to /System/Library/Fonts/Helvetica.ttc, checked rather than assumed.
#'   * every text element is BLACK. They were grey10 to grey40, which on a printed page reads
#'     as a second, weaker class of text. Colour in this paper means something -- DCV-rich,
#'     cluster identity, dataset -- and grey text spends that meaning on nothing.
#'   * NO GRIDLINES. The percentile reference lines panels draw themselves are the reader's
#'     guide (ASB: "No grid lines but do use DCV percentile markers as a guide for the reader").
#'   * LEGENDS AT THE BOTTOM. ggplot's default is the right-hand side, which costs a
#'     half-page panel a third of its width.
#'
#' The `rel()` values are unchanged and are still set for the DRAWN size, not the authored one
#' (see the note below), EXCEPT the legend and strip text, which drew at 5.5-5.8 pt against the
#' 8 pt standard and are raised to land at 8.
theme_paper <- function(base_size = 11, base_family = "Helvetica") {
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) %+replace%
    ggplot2::theme(
      # Titles
      plot.title = ggplot2::element_text(
        size = ggplot2::rel(1.1), face = "plain", colour = "black",
        hjust = 0, margin = ggplot2::margin(b = 6)
      ),
      plot.subtitle = ggplot2::element_text(
        size = ggplot2::rel(0.9), colour = "black",
        hjust = 0, margin = ggplot2::margin(b = 8)
      ),

      # Axes
      # SIZES ARE SET FOR THE DRAWN SIZE, NOT THE AUTHORED ONE.
      # Panels are placed at PANEL_SCALE = 0.625, so whatever is set here is multiplied by
      # 0.625 before a reader sees it: drawn pt = base_size * rel * 0.625 = 6.875 * rel.
      #
      # AT NEURON'S FLOOR: 6 pt for axis text and legends and 7 pt for axis titles, so:
      #     axis.text / legend.*  rel = 6 / 6.875 = 0.873
      #     axis.title            rel = 7 / 6.875 = 1.018
      # This is global, so every page shares one set of type sizes.
      #
      # They look undersized in a standalone panel preview, which is correct -- the preview is
      # 1/0.625 the printed size.
      axis.title = ggplot2::element_text(
        size = ggplot2::rel(1.018), colour = "black"
      ),
      axis.title.x = ggplot2::element_text(
        margin = ggplot2::margin(t = 6)
      ),
      axis.title.y = ggplot2::element_text(
        margin = ggplot2::margin(r = 6), angle = 90
      ),
      axis.text = ggplot2::element_text(
        size = ggplot2::rel(0.873), colour = "black"
      ),
      axis.text.x = ggplot2::element_text(
        angle = 0, hjust = 0.5, vjust = 1
      ),
      axis.text.y = ggplot2::element_text(hjust = 1),
      # L-shaped axes, near-black for print legibility (publication standard)
      axis.line = ggplot2::element_line(
        colour = "grey20", linewidth = 0.4
      ),
      axis.ticks = ggplot2::element_line(
        colour = "grey20", linewidth = 0.4
      ),
      axis.ticks.length = ggplot2::unit(3, "pt"),

      # Grid -- subtle major only (kept for log-scale readability)
      # NO GRIDLINES (ASB). Panels draw their own DCV-percentile reference lines, which is
      # the guide the reader is meant to use; a grey grid competes with them for the same job.
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),

      # Panel
      panel.background = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.border = ggplot2::element_blank(),
      panel.spacing = ggplot2::unit(1, "lines"),

      # Legend
      # Both land at 6.0 pt drawn (rel 0.873 x 6.875); see the axis note above.
      legend.text = ggplot2::element_text(
        size = ggplot2::rel(0.873), colour = "black"
      ),
      legend.title = ggplot2::element_text(
        size = ggplot2::rel(0.873), colour = "black"
      ),
      legend.background = ggplot2::element_rect(
        fill = "transparent", colour = NA
      ),
      legend.key = ggplot2::element_rect(
        fill = "transparent", colour = NA
      ),
      legend.key.size = ggplot2::unit(0.9, "lines"),

      # Facets and titles PLAIN (ASB 2026-11-12: no bold plot titles or strips). Pages take it on their next rebuild.
      strip.text = ggplot2::element_text(
        size = ggplot2::rel(1.15), face = "plain", colour = "black",
        margin = ggplot2::margin(b = 4, t = 4)
      ),
      strip.background = ggplot2::element_blank(),

      # LEGENDS AT THE BOTTOM (ASB). A panel that wants them elsewhere overrides this.
      legend.position = "bottom",
      legend.box = "horizontal",

      # Margins
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}

# A BOTTOM LEGEND WITHOUT THE DEAD BAND ABOVE IT. theme_paper() inherits
# ggplot's legend.box.spacing (2 x half_line = 11 pt) AND legend.margin (5.5 pt), so a bottom key
# sits ~16 pt below the x-axis title -- 0.2 in of white per panel, which on a fixed-scale page is
# the difference between fitting 9 in and not. Add this to a panel instead of moving its key
# off the bottom (criterion 11 keeps legends at the bottom).
compact_legend <- function(gap_pt = 2) {
  ggplot2::theme(legend.box.spacing = ggplot2::unit(gap_pt, "pt"),
                 legend.margin = ggplot2::margin(0, 0, 0, 0))
}

# Ordinal percentile labels: 1 -> "1st", 2 -> "2nd", 3 -> "3rd", else "<n>th"
# (fixes the "1th" that plain paste0(x, "th") produces). Used by percentile
# reference-line helpers across the panel scripts.
#' Require a large local input, or skip the panel loudly.
#'
#' The big detection feathers and vesicle parquets are gitignored and absent from a fresh
#' clone (README, "Data you need, and where it lives"). Reading one that is not there gives
#' an arrow error naming a temp path, several frames deep, with nothing saying which FIGURE
#' died or that the cause is a missing download. A collaborator hit exactly that shape of
#' failure in the loader; these are the same trap in the panel builders.
#'
#' Returns TRUE when the file is present. When it is absent it warns, naming the panel and
#' the file, and returns FALSE so the caller can `return(invisible(NULL))`.
require_big_input <- function(path, what = "this panel") {
  if (file.exists(path)) return(TRUE)
  warning(what, ": required input ABSENT -- ", path, "\n",
          "  It is a large gitignored file, so a fresh clone will not have it. See README.md ",
          "('Data you need, and where it lives').\n",
          "  SKIPPING rather than failing partway through with an arrow error that names ",
          "neither the panel nor the download.", call. = FALSE)
  FALSE
}

#' Percentile reference lines, as a layer plus their labels.
#' The signature move of the house style: the reader can read a percentile straight off
#' the panel instead of inferring it from the axis. ASB (2026-08-11): "this percentile
#' markers policy is a very helpful guide for readers and should be deployed across as
#' many panels as we can" -- which is why it lives HERE, in the always-loaded theme, and
#' not in one figure's panel file. It was previously defined identically in
#' panels_soma_dcv_validation.R and panels_central_complex_dcv.R.
#'
#' On a log-scaled axis pass the RAW values: quantiles are computed on the data and
#' ggplot maps them through the same transform as the layer they annotate.
PCTS <- c(1, 5, 25, 50, 75, 95, 99)

#' @param size text size for the percentile labels, in ggplot size units. Defaults to the
#'   house 8 pt drawn. PARAMETERISED rather than fixed: these labels are a geom_text at an
#'   ABSOLUTE size, so they do not shrink with the panel and swamp a small panel box. Panels
#'   with a small box pass a smaller value.
#' Percentile reference lines for a panel whose DENSITY IS ON THE Y AXIS.
#'
#' `percentile_layers()` above draws VERTICAL lines with rotated labels, for a panel whose
#' density runs along x. This is the same rule for the other orientation, EXTRACTED from
#' `panel_known_peptidergic()` on 2026-09-16 so that figure 1's threshold-separation panel could
#' take the percentile lines ASB asked for without a second copy of the constants.
#'
#' Everything below was measured on the known-peptides panel and is kept verbatim, because each
#' number has a reason that is not guessable:
#'
#'  * **The 0.25 collision threshold is NOT the helper's 0.11.** A horizontal label's footprint in
#'    the collision direction is its full text height plus the vjust offset, where a rotated
#'    label's is one line height along x. Borrowing 0.11 was tried and silently did nothing: on
#'    BANC the 50th-75th gap is 19.7% of the 50th-99th log span, so the collision sits between
#'    0.20 and 0.39. Found at 420 dpi -- invisible on a page-level render and to page_metrics.py.
#'  * **Labels are thinned, LINES ARE NOT**, and the priority is by information rather than by
#'    position: median first, then the extremes, then the quartile.
#'  * **`dark_grey`, not `reference_grey`.** At drawn size the #7A7A7A guides washed out against
#'    white and a reviewer could not read them.
#'  * **`x_at` defaults to 1.5, not 0.6 or 1.** On a discrete axis 0.6 is outside the panel's
#'    expansion and the axis CLIPPED these labels, printing "9th", "5th", "0th" -- wrong numbers
#'    rather than obviously truncated ones. At exactly 1 the axis line overprinted the leading
#'    digit. Pass a numeric for a continuous axis.
#'
#' @param x numeric vector the percentiles are taken over
#' @param pcts percentiles to draw
#' @param x_at where the labels sit along x (1.5 = just inside a discrete axis)
#' @param label if FALSE, draw the lines only
#' @param what a name used in the thinning message, so a reader knows which panel spoke
#' The same lines on a FACETED panel, one set of percentiles per facet.
#'
#' Needed because a facet here is its own dataset-region (BANC brain, BANC cord, FAFB brain) and
#' a percentile is defined WITHIN-dataset: pooling the three would draw a reference
#' scale that belongs to none of them. `df` carries the facet column and the value column by
#' name, and the returned layers carry the facet column so ggplot splits them.
percentile_layers_h_by <- function(df, facet_col, value_col, pcts = c(50, 75, 95, 99),
                                   x_at = 1.5, label = TRUE, size = 3.2) {
  parts <- split(df[[value_col]], df[[facet_col]])
  refs  <- do.call(rbind, lapply(names(parts), function(k) {
    v <- parts[[k]][is.finite(parts[[k]])]
    if (!length(v)) return(NULL)
    out <- .pct_h_ref(v, pcts)
    out$all$.f <- k; out$lab$.f <- k
    data.frame(q = c(out$all$q, out$lab$q), lab = c(out$all$lab, out$lab$lab),
               .f = k, .kind = rep(c("line", "text"), c(nrow(out$all), nrow(out$lab))),
               stringsAsFactors = FALSE)
  }))
  if (is.null(refs) || !nrow(refs)) {
    warning("percentile_layers_h_by(): no finite values in any facet -- percentile markers ",
            "OMITTED (they were requested).", call. = FALSE)
    return(list())
  }
  names(refs)[names(refs) == ".f"] <- facet_col
  ln <- refs[refs$.kind == "line", , drop = FALSE]
  tx <- refs[refs$.kind == "text", , drop = FALSE]
  c(list(ggplot2::geom_hline(data = ln, ggplot2::aes(yintercept = q), linetype = "dotted",
                             colour = unname(paper.cols[["dark_grey"]]), linewidth = 0.35,
                             inherit.aes = FALSE)),
    if (label) list(ggplot2::geom_text(data = tx, ggplot2::aes(y = q, label = lab),
                                       x = x_at, hjust = 0, vjust = -0.4, size = size,
                                       colour = unname(paper.cols[["dark_grey"]]),
                                       inherit.aes = FALSE)) else list())
}

#' The label rows percentile_layers_h_by() would draw, for callers that place the text themselves
#' (e.g. flush right with x = Inf). Same quantiles, same thinning, same facet column.
.pct_h_labels_by <- function(df, facet_col, value_col, pcts = c(50, 75, 95, 99)) {
  parts <- split(df[[value_col]], df[[facet_col]])
  out <- do.call(rbind, lapply(names(parts), function(k) {
    v <- parts[[k]][is.finite(parts[[k]])]
    if (!length(v)) return(NULL)
    r <- .pct_h_ref(v, pcts)$lab
    if (!nrow(r)) return(NULL)
    data.frame(q = r$q, lab = r$lab, .f = k, stringsAsFactors = FALSE)
  }))
  if (is.null(out)) out <- data.frame(q = numeric(), lab = character(), .f = character())
  names(out)[names(out) == ".f"] <- facet_col
  out
}

#' Shared thinning: which percentile labels survive without overprinting. Lines always survive.
.pct_h_ref <- function(v, pcts) {
  qs  <- stats::quantile(v, pcts / 100, na.rm = TRUE)
  ref <- data.frame(q = as.numeric(qs), lab = .ord_suffix(pcts), stringsAsFactors = FALSE)
  .lg <- log10(pmax(ref$q, .Machine$double.eps)); .span <- diff(range(.lg))
  .keep <- integer(0)
  for (i in order(match(ref$lab, c("50th", "99th", "95th", "75th", "25th", "5th", "1st"))))
    if (!length(.keep) || !is.finite(.span) || .span == 0 ||
        all(abs(.lg[i] - .lg[.keep]) > 0.25 * .span)) .keep <- c(.keep, i)
  list(all = ref, lab = ref[sort(.keep), , drop = FALSE])
}

percentile_layers_h <- function(x, pcts = c(50, 75, 95, 99), x_at = 1.5,
                                label = TRUE, what = NULL, size = 3.2) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    warning("percentile_layers_h(): no finite values -- percentile markers OMITTED from this ",
            "panel (they were requested).", call. = FALSE)
    return(list())
  }
  qs  <- stats::quantile(x, pcts / 100, na.rm = TRUE)
  ref <- data.frame(q = as.numeric(qs), lab = .ord_suffix(pcts))
  .lg   <- log10(pmax(ref$q, .Machine$double.eps))
  .span <- diff(range(.lg))
  .keep <- integer(0)
  # priority: median, then the extremes, then the quartiles -- see the note above
  .prio <- order(match(ref$lab, c("50th", "99th", "95th", "75th", "25th", "5th", "1st")))
  for (i in .prio)
    if (!length(.keep) || !is.finite(.span) || .span == 0 ||
        all(abs(.lg[i] - .lg[.keep]) > 0.25 * .span)) .keep <- c(.keep, i)
  ref_lab <- ref[sort(.keep), , drop = FALSE]
  if (nrow(ref_lab) < nrow(ref))
    message("  percentile labels thinned", if (is.null(what)) "" else paste0(" for ", what),
            ": dropped ", paste(setdiff(ref$lab, ref_lab$lab), collapse = ", "),
            " (line kept; the label would have overprinted a neighbour)")
  c(list(ggplot2::geom_hline(data = ref, ggplot2::aes(yintercept = q), linetype = "dotted",
                             colour = unname(paper.cols[["dark_grey"]]), linewidth = 0.35,
                             inherit.aes = FALSE)),
    if (label) list(ggplot2::geom_text(data = ref_lab, ggplot2::aes(y = q, label = lab),
                                       x = x_at, hjust = 0, vjust = -0.4, size = size,
                                       colour = unname(paper.cols[["dark_grey"]]),
                                       inherit.aes = FALSE)) else list())
}

# 6 pt labels (house ladder; 8 pt is the tag size)
percentile_layers <- function(x, pcts = PCTS, colour = "#7A7A7A", size = pt_size(6)) {
  x <- x[is.finite(x)]
  if (!length(x)) {
    warning("percentile_layers(): no finite values -- percentile markers OMITTED from ",
            "this panel (they were requested).", call. = FALSE)
    return(list())
  }
  qs <- stats::quantile(x, pcts / 100, na.rm = TRUE)
  df <- data.frame(q = as.numeric(qs), lab = .ord_suffix(pcts))
  # CROWDED LABELS ARE DROPPED, BY PRIORITY, AND THEIR LINES STAY (2026-09-03). Rotated 90
  # degrees, a label's footprint along x is its LINE HEIGHT, not its string length -- so whether
  # two collide depends only on how close their percentiles fall. On figure S8(d)
  # (`cell_dcv_orn_segregation_index_fafb`) the 25th, 50th and 75th of the ORN V-index sit 6.7%
  # and 9.1% of the 1st-99th span apart and printed as one unreadable block. Found by opening the
  # page at 340 dpi: invisible at 150, and invisible to every textual check, including
  # `page_metrics.py`, which gave that page NO FLAGS.
  #
  # STAGGERING INTO TWO LANES WAS TRIED FIRST AND IS WORSE -- recorded so it is not tried again.
  # It does separate the labels, but the lower lane hangs into the plot area, and on this panel
  # that is exactly where the histogram is: "50th" and "95th" ended up printed over the red bars.
  # A second lane is only free on a panel whose data avoids the top, which is not a property a
  # shared helper can assume.
  #
  # So: keep every LINE, and drop a LABEL that would overprint one already kept. The order is by
  # information, not by position -- the median first, then the extremes, then the quartiles -- so
  # what survives crowding is what a reader most needs. This is the same rule the gallery key
  # uses ("the bins are all still drawn; only the crowded labels are dropped").
  #
  # THE 0.11 THRESHOLD IS CALIBRATED, not picked. For a NORMAL distribution the 25th and 50th
  # percentiles sit 0.674 sigma apart against a 1st-99th span of 4.66 sigma -- 14.5% -- so a
  # Gaussian-ish panel keeps every label. It only bites on heavy-tailed data, where the quartiles
  # bunch: the ORN V-index puts 25th-50th at 6.7% and 50th-75th at 9.1%, and both of those were
  # the pairs actually overprinting. Anything between 0.10 and 0.14 would behave the same here;
  # 0.11 clears the measured 9.1% without approaching the Gaussian 14.5%.
  gaps <- diff(sort(df$q[is.finite(df$q)]))
  span <- if (length(gaps)) sum(gaps) else NA_real_
  if (is.finite(span) && span > 0) {
    prio <- order(abs(pcts - 50), decreasing = FALSE)        # 50th first
    prio <- c(prio[pcts[prio] == 50], order(-abs(pcts - 50))) # then the extremes inward
    prio <- unique(prio)
    kept <- integer(0)
    for (i in prio) {
      if (!is.finite(df$q[i])) next
      if (!length(kept) || all(abs(df$q[i] - df$q[kept]) >= 0.11 * span)) kept <- c(kept, i)
    }
    df$lab[-kept] <- ""
  }
  # Anchor labels at y = Inf with hjust = 1 so rotated text hangs DOWN into the panel.
  # (With angle = 90, hjust runs along the vertical; a negative hjust pushes the label
  # above the panel where it is silently clipped.)
  list(
    ggplot2::geom_vline(data = df, ggplot2::aes(xintercept = q), linetype = "dotted",
                        colour = colour, linewidth = 0.3, inherit.aes = FALSE),
    ggplot2::geom_text(data = df, ggplot2::aes(x = q, label = lab), y = Inf,
                       angle = 90, hjust = 1.08, vjust = -0.4, size = size,
                       colour = colour, inherit.aes = FALSE)
  )
}

.ord_suffix <- function(n) {
  suff <- ifelse(n %% 100 %in% 11:13, "th",
          ifelse(n %% 10 == 1, "st",
          ifelse(n %% 10 == 2, "nd",
          ifelse(n %% 10 == 3, "rd", "th"))))
  paste0(n, suff)
}

# Set as global default
ggplot2::theme_set(theme_paper())

# Blank theme for anatomy/morphology plots
blank_theme <- ggplot2::theme_void() +
  ggplot2::theme(
    plot.title = ggplot2::element_text(
      size = 10, face = "plain", colour = "grey10", hjust = 0
    ),
    plot.margin = ggplot2::margin(2, 2, 2, 2)
  )

source("R/startup/save_panel.R")   # Label wrapping, the asset-size guard and save_panel(): the panel save path.
#' Minimum in-panel text size, expressed as the DRAWN size a reader sees.
#'
#' ggplot's `size=` for geom_text/geom_label is in MILLIMETRES, and points = mm * .pt
#' (2.845). Panels are then placed at PANEL_SCALE = 0.625. So a familiar-looking `size = 2`
#' is 5.7 pt authored and **3.6 pt drawn** -- half the floor for any text in a scientific
#' figure, and under 3 pt after Neuron's 174 mm reduction.
#'
#' Use `pt_size(7)` instead of a bare number so the intent is the drawn size, not a magic
#' constant that looks reasonable in a standalone preview and is illegible in print.
#'
#'   geom_text(..., size = pt_size(7))   # 7 pt as the reader sees it
#'
#' @param drawn_pt desired size in points ON THE ASSEMBLED PAGE
#' @param scale the placement scale; leave at the project default
pt_size <- function(drawn_pt, scale = 0.625) {
  if (drawn_pt < 5) {
    warning("pt_size(", drawn_pt, "): below 5 pt drawn is illegible in print. ",
            "Journal floors are 7-8 pt for annotations, 8-9 pt for tick labels.")
  }
  drawn_pt / scale / .pt
}

#' Point size for a THEME element, e.g. `element_text(size = pt_theme(5))`.
#'
#' THE UNIT TRAP THIS EXISTS TO CLOSE. `pt_size()` divides by
#' `.pt` because ggplot's GEOM `size=` is in MILLIMETRES -- that is what it is for, and every
#' geom-side use of it in this repo is correct. But `element_text(size=)` is in POINTS, so
#' `pt_size()` there is short by a factor of .pt = 2.845: `pt_size(5)` sets 2.81 pt in the asset
#' and draws at 1.76 pt, against a 5 pt house floor.
#'
#' The two helpers cannot tell their own caller apart, so the guard is that the CORRECT spelling
#' exists and is named for where it goes: `pt_size` in an `element_text(` is visibly wrong.
pt_theme <- function(drawn_pt, scale = 0.625) {
  if (drawn_pt < 5)
    warning("pt_theme(", drawn_pt, "): below 5 pt drawn is illegible in print. ",
            "Journal floors are 7-8 pt for annotations, 8-9 pt for tick labels.",
            call. = FALSE)
  drawn_pt / scale
}


# =============================================================================
# THE DCV MARKER: ONE definition of how a predicted dense core vesicle is drawn
# over neuroanatomy
# =============================================================================
# DCV overlays must be light and small (alpha ~0.3, small radius), otherwise most neurons
# look entirely pink. Set at each call site, the size and alpha drift between panels that sit
# next to each other, so the policy lives HERE and nowhere else:
#   * alpha is DCV_MARKER_ALPHA for every DCV overlay, full stop;
#   * radius is a fixed FRACTION of the panel's own anatomy marker, not an absolute
#     number. It has to be relative because these panels are drawn at wildly different
#     magnifications -- a six-neuron exemplar across 4.2 in and a single-neuron zoom
#     circle cannot share one absolute point size, which is exactly why the absolute
#     numbers kept being re-tuned per panel and re-diverging.
#
# WHY ALPHA ALONE IS NOT ENOUGH. These are per-DETECTION scatters: DNc01 draws 60,000
# points over one arbour. Overplotting composites alpha, so n coincident marks reach
# 1-(1-a)^n opacity -- at a = 0.3 just eight overlapping points are already 94% opaque.
# Cutting the radius is what actually reduces n-per-pixel, so both alpha and radius are set.
#
# Anything drawing DCVs on anatomy must call `dcv_points()`. If a panel needs a different
# look, change these constants -- do not pass an override, or the drift starts again.

#' Alpha for every DCV marker drawn over anatomy. ASB, 2026-08-18: "~0.3".
DCV_MARKER_ALPHA <- 0.30

#' DCV marker radius as a fraction of the panel's own anatomy-marker radius.
#' At 0.33 the vesicle mark is a third of the size of the mesh-vertex mark it sits on, so
#' the grey of the neuron shows between detections instead of being tiled over.
DCV_MARKER_SIZE_FACTOR <- 0.33

#' Alpha for the grey mesh-vertex cloud a DCV overlay sits on.
#'
#' This is HALF of the same fix, and it is why the previous two attempts at "make the DCVs
#' lighter" did not work. The anatomy was drawn at alpha 0.35 from a 20,000-vertex sample
#' spread over a whole arbour, i.e. faint AND sparse, while the detections on top of it
#' numbered 54,000 for one cell type. Lightening the pink cannot reveal a grey that was
#' never solid enough to see: the neuron read as pink because there was no neuron drawn
#' underneath it, only a haze. The anatomy has to be an opaque surface for the DCVs to be
#' stippling ON something.
ANAT_MARKER_ALPHA <- 0.85

#' Detections drawn per panel, above which the overlay is uniformly subsampled.
#'
#' The third part of the fix, and the one that actually does the work. MEASURED, not
#' guessed: an exemplar panel is saved 4.16 in wide and rasterised at 300 dpi, so
#' `size = 0.06` is a SUB-PIXEL mark. Shrinking the radius below that changes nothing at
#' all -- 0.33 and 0.22 of the anatomy size render as the same 1-pixel dot -- which is why
#' two previous passes that only touched size and alpha had no visible effect. Once the
#' mark is a pixel, the only remaining variable is how many marks land on that pixel:
#' overplotting composites to 1-(1-alpha)^n, so at alpha 0.3 eight coincident detections
#' are already 94% opaque, and DNc01 draws 54,269 of them along one arbour.
#'
#' 15,000 is the cap `build_detection_render_panel` uses: "at 60k the dots tile the arbour solid
#' and the panel reads as a purple neuron instead of a pale neuron carrying detections". The cap
#' lives here so every panel shares it.
#'
#' The subsample is uniform, so relative density across the arbour is preserved and the
#' panel still shows where the vesicles are. Any panel that subsamples MUST say so in its
#' subtitle -- a drawn count silently smaller than the reported count is a fabricated
#' figure, not a styling choice.
DCV_MARKER_MAX_POINTS <- 15000

#' A rasterised layer of DCV detections, drawn in the paper's DCV colour at the house
#' alpha and radius.
#'
#' @param data data frame of projected detection positions
#' @param anat_size the `size` this panel uses for its own anatomy point cloud (the grey
#'   mesh-vertex scatter). The DCV marker is drawn at `anat_size * DCV_MARKER_SIZE_FACTOR`,
#'   so the two marks keep a fixed relationship at any magnification.
#' @param mapping aesthetic mapping; defaults to the projected X/Y this repo's renders use
#' @param dpi rasterisation resolution. These are 15k-60k point scatters -- as vectors they
#'   make an unreadably large PDF and look identical on the page.
dcv_points <- function(data, anat_size, mapping = ggplot2::aes(x = .data$X, y = .data$Y),
                       dpi = 300, colour = unname(paper.cols[["dcv"]])) {
  # `colour` (2026-10-16): a render whose tile also carries an EM inset passes paper.cols
  # [["dcv_em"]], so the detections on the arbour and the circles on the EM are ONE colour; the
  # gold-brown default has the lightness of a grey arbour and disappears on it.
  if (!exists("paper.cols"))
    stop("dcv_points(): paper.cols missing -- source R/startup/get_colours.R. The palette ",
         "CSV is the only colour source, so there is nothing to fall back to.")
  ggrastr::rasterise(
    ggplot2::geom_point(data = data, mapping = mapping,
                        colour = colour,
                        size = anat_size * DCV_MARKER_SIZE_FACTOR,
                        alpha = DCV_MARKER_ALPHA, shape = 16),
    dpi = dpi)
}

#' The grey mesh-vertex cloud a DCV overlay is drawn on: the neuron itself.
#'
#' Paired with `dcv_points()` so the two halves of the "neuron plain, detections on top"
#' idiom cannot be tuned independently and drift apart again.
#'
#' @param data data frame of projected mesh vertices
#' @param anat_size marker size for this panel's magnification
#' @param colour grey level. Panels differ here for good reason -- an exemplar sits on a
#'   pale neuropil surface, a standalone render on white -- so it stays a parameter.
#' @param mapping aesthetic mapping; defaults to the projected X/Y this repo's renders use
#' @param dpi rasterisation resolution
anatomy_points <- function(data, anat_size, colour = "grey55",
                           mapping = ggplot2::aes(x = .data$X, y = .data$Y), dpi = 300) {
  ggrastr::rasterise(
    ggplot2::geom_point(data = data, mapping = mapping, colour = colour,
                        size = anat_size, alpha = ANAT_MARKER_ALPHA, shape = 16),
    dpi = dpi)
}

# ---------------------------------------------------------------------------
# Figure 1(i-l): the four bottom-row scatters, drawn at ONE physical size
# ---------------------------------------------------------------------------
# The scatter plots in i-l have the same X and Y axis extents in mm in the PDF, labels run onto
# two lines at most, and their font size is standardised.
#
# WHY `aspect.ratio` DID NOT ALREADY DO THIS, since the code claimed it did. The L-R panel
# carried `theme(aspect.ratio = 1)` with a comment stating its purpose exactly -- "so this
# panel and the cross-dataset overlay beside it have the same physical plotting area". It
# cannot. `aspect.ratio` fixes the panel's SHAPE, not its SIZE: the panel box is still
# whatever is left over once the axis furniture has taken what it needs, so a longer y-axis
# title yields a smaller square. Four panels with different-length titles therefore drew four
# different-sized squares, which is precisely what ASB is looking at. The comment described
# the intent and the code delivered something weaker -- a graceful-looking near-miss.
#
# ggplot2 4.0's `panel.widths` / `panel.heights` set the panel box to an ABSOLUTE size, which
# is the actual instrument for "the same extents in mm on the page". Everything else (titles,
# ticks) then arranges itself around a fixed box instead of competing with it.
#
# NB this means the SAVED CANVAS must be big enough for the fixed panel plus the widest axis
# furniture of the four; if it is not, the content overflows rather than shrinking. Hence the
# panel size is deliberately well inside TRIO_W (2.74 in).
# 1.65 (ASB: "Plots should loose some height"): the canvas is 2.45 in tall, and the square plus
# the ROTATED x tick labels (~0.6 in) plus the x title must fit: 1.65 + 0.6 + 0.15 = 2.40 inside
# 2.45. A larger box clips an axis title to another readable string ("imputed soma" for the
# title ending in "DCV") -- the dangerous kind, because nothing on the page says it is wrong.
# If the axis titles ever grow, re-run an edge-ink sweep rather than nudging.
FIG1_SCATTER_PANEL_IN <- 1.65   # the data region, identical in all four panels.
# SQUARE (ASB: "g-j, each scatter plot to have the same extent of their x and Y axes on the
# page"), so the slope-1 identity line in (i) and (j) renders at 45 degrees.
FIG1_SCATTER_PANEL_W  <- FIG1_SCATTER_PANEL_IN   # in: the data box is SQUARE
FIG1_SCATTER_TXT      <- 10     # pt, axis text AND axis titles, identical in all four.
# 10 pt authored lands at 6.25 pt drawn, above the 5 pt floor, and panels_manual_review.R applies
# the same constant to (l), so all four panels of the row match.

#' theme_paper() plus the fixed panel box and standard type for figure 1(i-l).
#'
#' Use in ALL FOUR of `soma_dcv_lr_hemisphere_fafb`, `soma_dcv_lr_hemisphere_banc`,
#' `soma_dcv_fafb_vs_banc_overlay` and `soma_dcv_vs_cell_dcv_fafb` -- one definition, called
#' four times, rather than four call sites that drift.
#'
#' x tick labels stay at `angle = 90`: that is a deliberate anti-collision fix and un-rotating
#' them would reintroduce overlapping labels. Only the SIZE is standardised.
theme_fig1_scatter <- function() {
  theme_paper() +
    ggplot2::theme(
      panel.widths  = grid::unit(FIG1_SCATTER_PANEL_W, "in"),
      panel.heights = grid::unit(FIG1_SCATTER_PANEL_IN, "in"),
      axis.title   = ggplot2::element_text(size = FIG1_SCATTER_TXT),
      axis.text    = ggplot2::element_text(size = FIG1_SCATTER_TXT),
      axis.text.x  = ggplot2::element_text(size = FIG1_SCATTER_TXT,
                                           angle = 90, vjust = 0.5, hjust = 1),
      axis.text.y  = ggplot2::element_text(size = FIG1_SCATTER_TXT),
      # THE SECONDARY-AXIS LEAVES TOO. `axis.text` is a parent, and theme_paper() sets the
      # leaves explicitly, so setting the parent alone reaches neither the top nor
      # the right axis. Panel (l) carries a percentile sec_axis along its top; left unset, its
      # rotated labels drew at the base size and swamped a 1.45 in panel. A step smaller than
      # the main axis text, because they are a reference scale rather than the data's own.
      axis.text.x.top   = ggplot2::element_text(size = FIG1_SCATTER_TXT - 1.5,
                                                angle = 90, vjust = 0.5, hjust = 0),
      axis.text.y.right = ggplot2::element_text(size = FIG1_SCATTER_TXT - 1.5))
}

#' Connectivity type -> cell type: drop a trailing `_<single letter>` suffix.
#'
#' The paper uses cell types, not connectivity types: connectivity types are more detailed and
#' end in '_[letter]', so removing '_[letter]' gives the cell type.
#'
#' A CONNECTIVITY type is a finer split of a cell type made on wiring, so grouping on it
#' fragments a type into pieces and reports each piece's median as if it were the type's. On
#' figure 2's known-peptidergic panel that drew LNd twice, as LNd_a and LNd_c.
#'
#' Deliberately conservative: ONE trailing underscore plus ONE letter, anchored at the end. It
#' does not touch `m_NSC_DILP`, `SEZ_NSC_Hugin`, or any name whose final segment is longer than
#' a single character (verified against both).
#'
#' LIVES IN theme.R, NOT functions.R, and that is not arbitrary. `load_light.R` -- the path every
#' panel script uses -- does NOT source functions.R, because functions.R has a top-level
#' `top_nt <- hemibrainr:::top_nt` that would drag a heavy dependency into the light path. A
#' helper placed there is invisible to every panel, which is exactly how the first attempt at
#' this failed. theme.R is sourced by BOTH paths and already carries the general panel helpers
#' (`percentile_layers`, `pt_size`, `anatomy_points`, `dcv_points`), so it is the shared home.
#'
#' @param x character vector of type names
#' @return the same vector with connectivity suffixes removed
cell_type_from_connectivity <- function(x) {
  out <- sub("_[A-Za-z]$", "", x)
  out[is.na(x)] <- NA_character_
  out
}

# ---------------------------------------------------------------------------
# Figure 4(g,h): the axon-dendrite pair, drawn at ONE physical size
# ---------------------------------------------------------------------------
# The physical dimensions of g and h are the same.
#
# Their CANVASES already matched almost exactly (3.42 x 2.33 in against 3.42 x 2.31). What
# differs, and what the eye actually reads, is the PLOT AREA: (h) is `coord_fixed()` with a
# right-hand legend, (g) is free-aspect with a legend underneath, so the two data regions come
# out different shapes and sizes inside identical canvases. Matching the canvas is not the
# same as matching the panel -- the same distinction figure 1(i-l) turned on.
#
# `coord_fixed()` in (h) is load-bearing (x and y are the same quantity, with 1:1 and 2:1
# reference lines), so the shared box must be SQUARE. (g) is a scatter and squares happily.
#
# 2.05 (ASB: "figure_3 i should share spatial dimensions with j. h should also match
# figure_3 j"). The canvases are almost identical (5.48 x 3.90 against 5.48 x 3.70); what
# differs is the PANEL, and this constant is what sets it.
#
# 2.05 is the largest square the page can pay for, not a preference. The square's side is
# (h_main - furniture), the furniture here is 2.05 in of stacked legend and axis titles, and
# rows 4 and 5 of figure 4 are the only rows involved: raising both to h_main 4.1 costs
# (4.1 - 3.9) * 2 * PANEL_SCALE = 0.25 in of page, against 0.36 in of headroom under the 9.0 in
# budget. Anything larger overruns.
#
# IT DOES NOT CLOSE THE GAP, and that is a real trade rather than an oversight. At 2.05 the two
# pinned panels reach about 60% of canvas width against (j)'s 97%, because a square plus its
# y-axis furniture cannot span 5.48 in unless the panel is ~2.5x taller than the page allows.
# The two levers that WOULD close it both contradict a standing instruction, so neither is
# taken here: dropping `coord_fixed()` (loses the 45-degree reading of the 1:1 and 2:1 guides,
# which is the panel's point) or moving these legends back to the right, into the dead width,
# which would free ~0.85 in of height for the square but breaks "legend at the bottom to match
# (j)" from 2026-08-25.
FIG4_PAIR_PANEL_IN <- 2.05

#' theme_paper() plus the fixed square panel box shared by figure 4(g) and 4(h).
theme_fig4_pair <- function() {
  theme_paper() +
    ggplot2::theme(panel.widths  = grid::unit(FIG4_PAIR_PANEL_IN, "in"),
                   panel.heights = grid::unit(FIG4_PAIR_PANEL_IN, "in"))
}

# ---------------------------------------------------------------------------
# DCV-rich cell types are named in BOLD RED, wherever they appear as axis labels
# ---------------------------------------------------------------------------
# Bold red text in all cases when the cell type is DCV-rich. A PAPER-WIDE convention, not a
# one-panel tweak -- hence one helper called everywhere rather than per-panel styling that drifts.
#
# THE CALL IS PER DATASET AND IS A TYPE-LEVEL MEDIAN, both of which matter. FAFB and BANC
# thresholds differ several-fold, so a FAFB panel must use the FAFB cut and a BANC panel the
# BANC one; and DCV-rich means the MEDIAN soma DCV density of the type's neurons exceeds the
# threshold, never a per-neuron test. Reading both from
# data/peptidergic_threshold.rds is what stops this convention drifting from the threshold
# every other DCV-rich claim in the paper uses.
#
# The red comes from the CSV (`paper.cols[["highlight"]]`), never a literal.
#
# Returns a LIST of vectors aligned to `levels`, for
#   theme(axis.text.x = element_text(colour = st$colour, face = st$face))
# element_text() recycles vectors over the breaks in order, so `levels` must be the axis's
# levels in draw order.
# THE METRIC IS SOMA NP-DCV DENSITY since ASB 2026-11-28 (ROADMAP §790): the RDS names the column the cut was fitted on
# (thr$density_col_fafb / thr$density_col_banc). Every DCV-rich call reads the column through dcv_rich_cut(), which
# stops when the RDS predates §790 -- an NP-DCV cut applied to all-DCV density would mark too many types rich.
# The DCV-poor set (all-DCV bottom 5%) does NOT use this.
dcv_rich_cut <- function(dataset = c("fafb", "banc"), thr = NULL) {
  dataset <- match.arg(dataset)
  if (is.null(thr)) thr <- readRDS("data/peptidergic_threshold.rds")
  col <- thr[[paste0("density_col_", dataset)]]
  if (is.null(col) || length(col) != 1L || is.na(col) || !nzchar(col))
    stop("dcv_rich_cut(): data/peptidergic_threshold.rds has no `density_col_", dataset, "` field, so it predates the ",
         "NP-DCV switch (ROADMAP §790). Rerun R/process/compute_threshold.R; never apply the cut to all-DCV density.",
         call. = FALSE)
  cut <- if (dataset == "banc") thr$banc_threshold else thr$threshold
  if (is.null(cut) || !is.finite(cut)) stop("dcv_rich_cut(): no finite ", dataset, " threshold in the RDS.", call. = FALSE)
  list(cut = cut, col = col, dataset = dataset)
}
dcv_rich_density_col <- function(dataset = c("fafb", "banc"), thr = NULL) dcv_rich_cut(dataset, thr)$col

# Type-level DCV-rich call on a neuron table: median of `col` over each type's neurons above the cut.
# Stops if the table lacks the NP-DCV column (load it through the loaders, or attach_np_dcv_density()).
dcv_rich_call_types <- function(d, dataset = c("fafb", "banc"), thr = NULL, type_col = "cell_type", pool_connectivity = TRUE) {
  rc <- dcv_rich_cut(match.arg(dataset), thr)
  if (!rc$col %in% names(d))
    stop("dcv_rich_call_types(): the ", rc$dataset, " table has no `", rc$col, "` column (NP-DCV soma density, ",
         "R/startup/np_dcv_density.R). Load it through the meta loaders.", call. = FALSE)
  ct <- as.character(d[[type_col]])
  if (pool_connectivity) ct <- cell_type_from_connectivity(ct)
  x <- data.frame(ct = ct, v = suppressWarnings(as.numeric(d[[rc$col]])))
  x <- x[!is.na(x$ct) & nzchar(x$ct) & is.finite(x$v) & x$v > 0, , drop = FALSE]
  if (!nrow(x)) {
    warning("dcv_rich_call_types(): no ", rc$dataset, " neuron has a typed, positive `", rc$col, "` -- returning NO ",
            "DCV-rich type. Check the NP-share join (R/startup/np_dcv_density.R) before reading any result.", call. = FALSE)
    return(character(0))
  }
  m <- stats::aggregate(v ~ ct, data = x, FUN = stats::median)
  out <- m$ct[m$v > rc$cut]
  if (!length(out))
    warning(sprintf("dcv_rich_call_types(): none of %d %s types has a median `%s` above the cut %.4g -- returning NO DCV-rich type.",
                    nrow(m), rc$dataset, rc$col, rc$cut), call. = FALSE)
  out
}

dcv_rich_types <- function(dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset)
  if (!file.exists("data/peptidergic_threshold.rds")) {
    warning("dcv_rich_types(): data/peptidergic_threshold.rds absent -- NO type can be marked ",
            "DCV-rich, so the bold-red convention is OFF in this panel. Run ",
            "R/process/compute_threshold.R.", call. = FALSE, immediate. = TRUE)
    return(character(0))
  }
  d   <- if (dataset == "banc") get0("banc.dcv", ifnotfound = NULL) else
                                get0("fafb.meta", ifnotfound = NULL)
  if (is.null(d)) {
    warning("dcv_rich_types(): no ", dataset, " metadata in scope -- convention OFF.",
            call. = FALSE, immediate. = TRUE)
    return(character(0))
  }
  dcv_rich_call_types(d, dataset)
}

#' Bold-red styling for the DCV-rich entries of an axis's labels.
#' @param levels the axis levels, IN DRAW ORDER
#' @param dataset which threshold and metadata to use
dcv_rich_label_style <- function(levels, dataset = c("fafb", "banc")) {
  rich <- dcv_rich_types(dataset)
  lv   <- cell_type_from_connectivity(as.character(levels))
  hit  <- lv %in% rich
  list(colour = ifelse(hit, unname(paper.cols[["highlight"]]), "grey20"),
       face   = ifelse(hit, "bold", "plain"),
       n_rich = sum(hit), n = length(hit))
}

# ---------------------------------------------------------------------------
# The connectivity clusters, named
#
# ASB approved one English name per DCV-rich connectivity cluster on 2026-08-25
# (`manuscript/cluster_names_proposal.md`, then edited: seven "control / command / output /
# premotor" names became "modulation" or "state"). `C7` stays the KEY -- every table, join and
# cached matrix is keyed on it -- and the name is applied at DISPLAY time only, from one file,
# so a rename never has to chase a join.
#
# `data/derived/clusters/cluster_names.csv` is the source; `R/process/cluster_names.R` writes the
# per-neuron root-id tables beside it (ASB: "Store neuron root id to cluster name mappings in
# data/derived/clusters/. This will be most stable"), because BANC renames cell types between releases
# and a type-keyed table loses rows silently when it does.
# ---------------------------------------------------------------------------
CLUSTER_NAMES_CSV <- "data/derived/clusters/cluster_names.csv"
.cluster_name_cache <- new.env(parent = emptyenv())

#' cluster tag -> approved name, as a named character vector.
cluster_names <- function(path = CLUSTER_NAMES_CSV) {
  if (!is.null(.cluster_name_cache$v)) return(.cluster_name_cache$v)
  if (!file.exists(path))
    stop("the approved cluster names are absent: ", path,
         "\nThey are hand-authored from manuscript/cluster_names_proposal.md; a panel must not ",
         "invent its own labels.")
  d <- utils::read.csv(path, stringsAsFactors = FALSE)

  # A NAME IS ONLY VALID FOR THE CLUSTERING IT WAS WRITTEN FOR (added 2026-08-25).
  #
  # The names are hand-authored from cluster membership and approved by ASB, and `C7` is a
  # position in one run of the clustering, not a stable identity. When the DCV-rich set changed
  # -- the FAFB source switch doubled it -- the embedding was rebuilt and the numbering
  # RESHUFFLED COMPLETELY: only 1 of 28 old clusters kept its number, and the best-matching new
  # cluster for an old one held a median of 0.43 of its cell types. Applying the approved names
  # to that would have printed "olfactory-lateral horn relay" over a set of neurons that is less
  # than half the thing so named, on figure 6(f), S10 and S11, and nothing would have looked
  # wrong.
  #
  # So the names carry a FINGERPRINT of the membership they were written for, and this refuses
  # to apply them to a different one. Refusing means bare `C7`, which is honest and legible;
  # a silent wrong name is neither. Re-approve the names and rerun R/process/cluster_names.R,
  # which rewrites the fingerprint, to lift this.
  fp_file <- sub("\\.csv$", ".fingerprint", path)
  live <- .cluster_membership_fingerprint()
  if (!is.na(live)) {
    stored <- if (file.exists(fp_file)) trimws(readLines(fp_file, warn = FALSE))[1] else NA_character_
    if (is.na(stored) || !identical(stored, live)) {
      warning("cluster_names(): the approved names in ", basename(path), " were written for a ",
              "DIFFERENT clustering (fingerprint ",
              if (is.na(stored)) "ABSENT" else paste0(substr(stored, 1, 8), "..."),
              " against the live ", substr(live, 1, 8), "...). Names are NOT applied -- panels ",
              "will show bare cluster identifiers. Re-approve the names against the current ",
              "membership and rerun R/process/cluster_names.R.", call. = FALSE)
      .cluster_name_cache$v <- stats::setNames(character(0), character(0))
      return(.cluster_name_cache$v)
    }
  }
  .cluster_name_cache$v <- stats::setNames(d$cluster_name, d$cluster)
  .cluster_name_cache$v
}

#' md5 of the live cluster -> cell-type membership, or NA when the embedding is not on disk.
#' The embedding is the thing a name describes, so it is what the fingerprint is taken over --
#' not the cluster count, which a reshuffle can preserve while changing every membership.
.cluster_membership_fingerprint <- function(
    rds = "data/banc/banc_dcv_connectivity_umap_joint.rds") {
  if (!file.exists(rds)) return(NA_character_)
  u <- tryCatch(readRDS(rds), error = function(e) { warning("theme.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(u) || is.null(u$df) || !all(c("cluster", "cell_type") %in% names(u$df)))
    return(NA_character_)
  key <- sort(unique(paste0(as.character(u$df$cluster), "\t", as.character(u$df$cell_type))))
  digest::digest(key, algo = "md5")
}

#' md5 of the cluster NAMES actually in force, or NA when none are applied.
#'
#' DELIBERATELY NOT the same thing as `.cluster_membership_fingerprint()`, and the difference is
#' the whole point of this function (added 2026-09-03). That one hashes the EMBEDDING -- the
#' cluster -> cell_type membership read from the joint UMAP rds -- because a name is only valid
#' for the clustering it was written for. It never reads `cluster_names.csv`.
#'
#' So it cannot see a NAME being edited. `build_cluster_anatomy_gallery()` takes ~45 min and reads
#' the names once, at the start; a name corrected WHILE a run is in flight leaves the finished page
#' with a stale name, while membership, the membership fingerprint and every mtime look fine.
#'
#' Hashing the applied names closes that gap. A long build stamps this into its `*_stats.txt`
#' and a later check compares it with the live value; a mismatch means "the names moved under
#' this asset", which is the one thing the mtimes cannot say.
#'
#' Returns NA when `cluster_names()` applies nothing (the membership guard already fired) -- an
#' asset built with bare `C7` tags has no name state to go stale, so there is nothing to stamp.
.cluster_names_digest <- function() {
  nm <- tryCatch(cluster_names(), error = function(e) NULL)
  if (is.null(nm) || !length(nm)) return(NA_character_)
  digest::digest(sort(paste0(names(nm), "\t", unname(nm))), algo = "md5")
}

#' One line naming the cluster-name state an asset was built against, for a `*_stats.txt`.
#'
#' Carries BOTH digests because they fail in different directions and a reader needs to tell
#' them apart: `membership` moving means the clustering was rebuilt and the names may no longer
#' describe these neurons at all; `names` moving means the clustering is the same and someone
#' re-worded a label. The first invalidates the analysis, the second only the lettering.
cluster_name_stamp <- function() {
  sprintf("cluster_names_md5: %s  cluster_membership_md5: %s",
          .cluster_names_digest(), .cluster_membership_fingerprint())
}

#' Display label for a cluster tag: "C7 central complex steering".
#'
#' @param x cluster tags (character or factor); levels are preserved for a factor.
#' @param with_tag keep the C<N> tag in front of the name (default TRUE -- the tag is what the
#'   census tables and the Doc are keyed on, so dropping it makes the figure unjoinable by eye).
#' @param wrap width to wrap the name at, in characters; NULL for no wrapping.
#' @details An UNKNOWN tag is returned unchanged AND warned about, rather than becoming NA: a
#'   silently blank axis label is a degraded branch that must never pass quietly.
cluster_label <- function(x, with_tag = TRUE, wrap = NULL) {
  nm <- cluster_names()
  f <- function(v) {
    hit <- nm[v]
    bad <- is.na(hit) & !is.na(v) & v != "other"
    if (any(bad))
      warning("cluster_label(): no approved name for ", paste(unique(v[bad]), collapse = ", "),
              " -- drawn as the bare tag", call. = FALSE)
    out <- ifelse(is.na(hit), v, if (with_tag) paste(v, hit) else unname(hit))
    if (!is.null(wrap)) out <- vapply(out, function(s)
      paste(strwrap(s, width = wrap), collapse = "\n"), "")
    unname(out)
  }
  if (is.factor(x)) return(factor(f(as.character(x)), levels = f(levels(x))))
  f(as.character(x))
}

source("R/startup/review_io.R")   # read_csv_robust() and the manual-review readers of the somatic DCV detector.
source("R/startup/dcv_colour_scale.R")   # The paper's one DCV colour scale: magma on the within-dataset percentile.
# ---------------------------------------------------------------------------------------------
#' Invisible obstacle rows, so ggrepel treats a REFERENCE LINE as something to avoid.
#'
#' WHY THIS EXISTS. ggrepel repels labels away from the points in its own layer and from other
#' labels. It has no concept of a `geom_hline()`/`geom_vline()`, so a label settles on a dotted
#' threshold as readily as on white space, and the line then strikes through the text. The same
#' defect has been recorded in FOUR figures drawn by four different builders (figure 2(a)'s
#' percentile labels, figure 8(f)'s vignette rules, figure S9(b)'s dotted threshold, figure 4(f)),
#' which is why this is a shared helper and not a per-panel nudge: reference lines and series
#' labels are placed independently everywhere in this repo, so any one-off fix leaves the class
#' standing.
#'
#' HOW. It appends rows carrying an EMPTY label at points along the line. ggrepel keeps labels off
#' those positions and draws nothing for them, because an empty string has no glyphs. Pass the
#' result as the repel layer's `data`.
#'
#' @param data  the data frame the repel layer already uses (the FILTERED one, if you filter).
#' @param x,y   column names, as strings, matching the plot's x/y aesthetics.
#' @param label the label column name, as a string.
#' @param at    intercept of the reference line.
#' @param side  "h" for a horizontal line (`at` is a y value), "v" for vertical (`at` is x).
#' @param n     how many obstacle points to spread along it. More is a stronger barrier and costs
#'              ggrepel iterations; 60 clears a full-width axis without a visible slowdown.
#' @param range c(min, max) along the OTHER axis. Defaults to the data's own range, which is right
#'              whenever the line spans the panel.
repel_line_obstacles <- function(data, x, y, label, at, side = c("h", "v"), n = 60,
                                 range = NULL) {
  side <- match.arg(side)
  for (nm in c(x, y, label))
    if (!nm %in% names(data))
      stop("repel_line_obstacles: column '", nm, "' is not in `data` -- pass the same frame and ",
           "aesthetic names the repel layer uses, or the obstacles land on the wrong scale.",
           call. = FALSE)
  free <- if (side == "h") x else y
  if (is.null(range)) range <- range(data[[free]], na.rm = TRUE)
  if (!all(is.finite(range)))
    stop("repel_line_obstacles: the ", free, " range is not finite, so obstacles cannot be placed.",
         call. = FALSE)
  obs <- data[rep(1L, n), , drop = FALSE]          # inherit every column, then overwrite three
  obs[[free]] <- seq(range[1], range[2], length.out = n)
  obs[[if (side == "h") y else x]] <- at
  obs[[label]] <- ""
  rownames(obs) <- NULL
  rbind(data, obs)
}

#' Draw a neuron MESH as stroked polygons, so it survives at small drawn size.
#'
#' WHY THIS EXISTS. `nat.ggplot::geom_neuron`'s
#' mesh3d method is `geom_polygon(..., color = NA)` plus a Z->fill gradient and a
#' `ggnewscale::new_scale_fill()`. Three consequences:
#'   1. `color = NA` means there is NO stroke, so a `linewidth` argument is silently discarded.
#'   2. A neurite triangle is ~100 nm across. In a tile showing a whole brain (~800,000 nm) that is
#'      far under one pixel, and an unstroked sub-pixel polygon antialiases to almost nothing --
#'      so the neurons render as a faint dust cloud however high the alpha is. Raising alpha cannot
#'      fix it: on figure 5's axis panel the alpha was already 1.0 while the panel read as empty.
#'   3. Every call pushes a new fill scale; a page drawing 91 neurons carried 91 of them.
#' Stroking each polygon in its own fill colour gives every triangle a visible minimum width and
#' the arbour becomes continuous cable. The Z gradient is not lost -- a single colour made it a
#' constant already.
#'
#' DISPATCH, DO NOT NAME THE METHOD. Calling `ggplot2_neuron_path.mesh3d` directly forces the
#' mesh3d method onto whatever the cache returned, and one object in the wild is not a mesh3d: it
#' died with "argument is not a matrix" from `t(x$vb[-4, ])`, an error naming an internal slot
#' rather than a cause. `geom_neuron()` never hit it because S3 sent that object elsewhere.
#'
#' @param m a mesh (or anything `nat.ggplot:::ggplot2_neuron_path` dispatches on)
#' @param rot rotation matrix
#' @param col one colour, used for both fill and stroke
#' @param alpha,lw opacity and stroke width
#' @return a `geom_polygon` layer, or NULL (with a warning) if the object cannot be projected
dcv_stroked_neuron <- function(m, rot, col, alpha = 1.0, lw = 0.30) {
  # A BARE LIST HAS NO METHOD, AND `geom_neuron()` HIDES THAT. `geom_neuron` accepts a list of
  # meshes, so callers pass one; `ggplot2_neuron_path` does not -- it dies with "no applicable
  # method ... applied to an object of class list". The first use of this helper on figure S5(d)
  # passed `by_bin[[b]]`, a list of mesh3d, every layer returned NULL, the guard skipped them all,
  # and the panel came back with its grey surfaces and NO NEURONS AT ALL. Project each element and
  # bind, offsetting `group` per element so two meshes' polygons cannot merge into one.
  .one <- function(x) tryCatch(nat.ggplot:::ggplot2_neuron_path(x, rotation_matrix = rot),
                               error = function(e) NULL)
  d <- if (is.list(m) && !inherits(m, "mesh3d") && is.null(dim(m))) {
    parts <- Filter(Negate(is.null), lapply(m, .one))
    if (!length(parts)) NULL else {
      off <- 0
      for (k in seq_along(parts)) {
        parts[[k]]$group <- as.integer(as.factor(parts[[k]]$group)) + off
        off <- max(parts[[k]]$group)
      }
      do.call(rbind, parts)
    }
  } else .one(m)
  if (is.null(d) || !all(c("X", "Y", "group") %in% names(d))) {
    warning("dcv_stroked_neuron: an object could not be projected (", class(m)[1],
            ") and is NOT drawn.", call. = FALSE)
    return(NULL)
  }
  ggplot2::geom_polygon(data = d,
                        mapping = ggplot2::aes(x = .data$X, y = .data$Y, group = .data$group),
                        fill = col, colour = col, linewidth = lw, alpha = alpha,
                        inherit.aes = FALSE, show.legend = FALSE)
}

source("R/startup/house_style.R")   # House-style helpers (colour roles, keys, stat notes, flattened rasters).
