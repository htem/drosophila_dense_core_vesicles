###########################
#### Set ggplot2 theme ####
###########################

# Publication-quality theme for all figures
#' Axis-label text with underscores turned into spaces.
#'
#' Discrete tick labels come straight from the data (`front_leg_motor_neuron`,
#' `central_brain_intrinsic`). ggplot has no global hook for scale labels, so this is the house
#' labeller to pass to a discrete scale:
#'
#'   scale_x_discrete(labels = axis_label)          # or labels = axis_label for y
#'
#' It is deliberately narrow. It does not touch legend keys or in-panel text, because a legend
#' key is often a data value a reader may want to match against a table, and it leaves a leading
#' or trailing underscore alone rather than producing a stray space.
axis_label <- function(x) {
  x <- as.character(x)
  out <- gsub("_", " ", x, fixed = TRUE)
  out[is.na(x)] <- NA_character_
  out
}

#' The house ggplot theme: Helvetica, black text, no gridlines, legends at the bottom.
#'
#'   * `base_family = "Helvetica"`. cairo_pdf resolves Helvetica to
#'     /System/Library/Fonts/Helvetica.ttc.
#'   * every text element is black: colour in this paper means something (DCV-rich, cluster
#'     identity, dataset), and grey text would read as a weaker class of text.
#'   * no gridlines: the percentile reference lines that panels draw are the reader's guide.
#'   * legends at the bottom: a right-hand legend costs a half-page panel a third of its width.
#'
#' The `rel()` values are set for the drawn size, not the authored one (see the note below);
#' legend and strip text are sized to land at 8 pt.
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
      # Sizes are set for the drawn size, not the authored one.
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
      # No gridlines. Panels draw their own DCV-percentile reference lines, which is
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

      # Facets and titles plain: no bold plot titles or strips.
      strip.text = ggplot2::element_text(
        size = ggplot2::rel(1.15), face = "plain", colour = "black",
        margin = ggplot2::margin(b = 4, t = 4)
      ),
      strip.background = ggplot2::element_blank(),

      # LEGENDS AT THE BOTTOM. A panel that wants them elsewhere overrides this.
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

#' Percentile reference lines, as a layer plus their labels.
#' The reader can read a percentile straight off the panel instead of inferring it from the
#' axis. Defined here, in the always-loaded theme, so every panel can use it.
#'
#' On a log-scaled axis pass the RAW values: quantiles are computed on the data and
#' ggplot maps them through the same transform as the layer they annotate.
PCTS <- c(1, 5, 25, 50, 75, 95, 99)

#' @param size text size for the percentile labels, in ggplot size units. Defaults to the
#'   house 8 pt drawn. Parameterised rather than fixed: these labels are a geom_text at an
#'   ABSOLUTE size, so they do not shrink with the panel and swamp a small panel box. Panels
#'   with a small box pass a smaller value.
#' Percentile reference lines for a panel whose DENSITY IS ON THE Y AXIS.
#'
#' `percentile_layers()` above draws VERTICAL lines with rotated labels, for a panel whose
#' density runs along x. This is the same rule for the other orientation.
#'
#' Each constant below was measured on the known-peptides panel:
#'
#'  * **The collision threshold is 0.25, not the helper's 0.11.** A horizontal label's footprint
#'    in the collision direction is its full text height plus the vjust offset, where a rotated
#'    label's is one line height along x. On BANC the 50th-75th gap is 19.7% of the 50th-99th
#'    log span, so the collision sits between 0.20 and 0.39.
#'  * **Labels are thinned, lines are not**, and the priority is by information rather than by
#'    position: median first, then the extremes, then the quartile.
#'  * **`dark_grey`, not `reference_grey`**: lighter guides wash out against white at drawn size.
#'  * **`x_at` defaults to 1.5, not 0.6 or 1.** On a discrete axis 0.6 is outside the panel's
#'    expansion, so the axis clips the labels into wrong numbers ("9th", "5th"); at exactly 1 the
#'    axis line overprints the leading digit. Pass a numeric for a continuous axis.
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
  # Crowded labels are dropped by priority; their lines stay. Rotated 90 degrees, a label's
  # footprint along x is its line height, so whether two collide depends only on how close their
  # percentiles fall. Staggering into two lanes would push the lower lane into the plot area.
  # Every line is kept and a label that would overprint one already kept is dropped, in order of
  # information: the median first, then the extremes, then the quartiles.
  #
  # The 0.11 threshold: for a normal distribution the 25th and 50th percentiles sit 0.674 sigma
  # apart against a 1st-99th span of 4.66 sigma (14.5%), so a Gaussian-like panel keeps every
  # label; it only bites on heavy-tailed data, where the quartiles bunch (e.g. the ORN V-index:
  # 6.7% and 9.1%).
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
# look entirely pink. The policy lives here so panels that sit side by side match:
#   * alpha is DCV_MARKER_ALPHA for every DCV overlay;
#   * radius is a fixed fraction of the panel's own anatomy marker, not an absolute number,
#     because panels are drawn at very different magnifications.
#
# Alpha alone is not enough. These are per-detection scatters: DNc01 draws 60,000
# points over one arbour. Overplotting composites alpha, so n coincident marks reach
# 1-(1-a)^n opacity -- at a = 0.3 just eight overlapping points are already 94% opaque.
# Cutting the radius is what actually reduces n-per-pixel, so both alpha and radius are set.
#
# Anything drawing DCVs on anatomy must call `dcv_points()`. If a panel needs a different
# look, change these constants rather than passing an override.

#' Alpha for every DCV marker drawn over anatomy.
DCV_MARKER_ALPHA <- 0.30

#' DCV marker radius as a fraction of the panel's own anatomy-marker radius.
#' At 0.33 the vesicle mark is a third of the size of the mesh-vertex mark it sits on, so
#' the grey of the neuron shows between detections instead of being tiled over.
DCV_MARKER_SIZE_FACTOR <- 0.33

#' Alpha for the grey mesh-vertex cloud a DCV overlay sits on.
#'
#' The anatomy must read as an opaque surface for the DCVs to be stippling on something; a
#' faint, sparse vertex cloud under tens of thousands of detections reads as a pink haze.
ANAT_MARKER_ALPHA <- 0.85

#' Detections drawn per panel, above which the overlay is uniformly subsampled.
#'
#' An exemplar panel is saved 4.16 in wide and rasterised at 300 dpi, so `size = 0.06` is a
#' sub-pixel mark and a smaller radius changes nothing. Once the mark is a pixel, the only
#' variable is how many marks land on it: overplotting composites to 1-(1-alpha)^n, so at
#' alpha 0.3 eight coincident detections are already 94% opaque.
#'
#' At 60k the dots tile the arbour solid; 15,000 keeps a pale neuron carrying detections.
#'
#' The subsample is uniform, so relative density across the arbour is preserved and the
#' panel still shows where the vesicles are. Any panel that subsamples must say so in its
#' subtitle.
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
  # `colour`: a render whose tile also carries an EM inset passes paper.cols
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
#' idiom cannot be tuned independently.
#'
#' @param data data frame of projected mesh vertices
#' @param anat_size marker size for this panel's magnification
#' @param colour grey level. Panels differ here: an exemplar sits on a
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
# Figure 1(J-M): the four bottom-row scatters, drawn at one physical size
# ---------------------------------------------------------------------------
# The scatter plots in i-l have the same X and Y axis extents in mm in the PDF, labels run onto
# two lines at most, and their font size is standardised.
#
# `aspect.ratio` is not enough: it fixes the panel's shape, not its size. The panel box is
# whatever is left once the axis furniture has taken what it needs, so a longer y-axis title
# yields a smaller square.
#
# ggplot2 4.0's `panel.widths` / `panel.heights` set the panel box to an absolute size, which
# gives the same extents in mm on the page. Everything else (titles,
# ticks) then arranges itself around a fixed box instead of competing with it.
#
# The saved canvas must therefore be big enough for the fixed panel plus the widest axis
# furniture of the four; if it is not, the content overflows rather than shrinking. Hence the
# panel size is deliberately well inside TRIO_W (2.74 in).
# 1.65: the canvas is 2.45 in tall, and the square plus the rotated x tick labels (~0.6 in)
# plus the x title must fit: 1.65 + 0.6 + 0.15 = 2.40 inside 2.45. A larger box clips an axis
# title. If the axis titles grow, re-run an edge-ink sweep rather than nudging.
FIG1_SCATTER_PANEL_IN <- 1.65   # the data region, identical in all four panels.
# Square, so each scatter has the same x and y extent on the page and the slope-1 identity line
# in (i) and (j) renders at 45 degrees.
FIG1_SCATTER_PANEL_W  <- FIG1_SCATTER_PANEL_IN   # in: the data box is SQUARE
FIG1_SCATTER_TXT      <- 10     # pt, axis text AND axis titles, identical in all four.
# 10 pt authored lands at 6.25 pt drawn, above the 5 pt floor, and panels_manual_review.R applies
# the same constant to (l), so all four panels of the row match.

#' theme_paper() plus the fixed panel box and standard type for Figure 1(J-M).
#'
#' Use in ALL FOUR of `soma_dcv_lr_hemisphere_fafb`, `soma_dcv_lr_hemisphere_banc`,
#' `soma_dcv_fafb_vs_banc_overlay` and `soma_dcv_vs_cell_dcv_fafb` -- one definition, called
#' four times.
#'
#' x tick labels stay at `angle = 90` to avoid overlapping labels. Only the size is standardised.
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
      # The secondary-axis leaves too. `axis.text` is a parent, and theme_paper() sets the
      # leaves explicitly, so setting the parent alone reaches neither the top nor the right
      # axis. Panel (l) carries a percentile sec_axis along its top, set a step smaller than
      # the main axis text because it is a reference scale.
      axis.text.x.top   = ggplot2::element_text(size = FIG1_SCATTER_TXT - 1.5,
                                                angle = 90, vjust = 0.5, hjust = 0),
      axis.text.y.right = ggplot2::element_text(size = FIG1_SCATTER_TXT - 1.5))
}

#' Connectivity type -> cell type: drop a trailing `_<single letter>` suffix.
#'
#' The paper uses cell types, not connectivity types: connectivity types are more detailed and
#' end in '_[letter]', so removing '_[letter]' gives the cell type.
#'
#' A connectivity type is a finer split of a cell type made on wiring, so grouping on it
#' fragments a type into pieces (e.g. LNd_a and LNd_c).
#'
#' Deliberately conservative: one trailing underscore plus one letter, anchored at the end. It
#' does not touch `m_NSC_DILP`, `SEZ_NSC_Hugin`, or any name whose final segment is longer than
#' a single character (verified against both).
#'
#' Lives in theme.R, not functions.R: `load_light.R`, the path every panel script uses, does not
#' source functions.R (its top-level `top_nt <- hemibrainr:::top_nt` pulls in a heavy dependency).
#' theme.R is sourced by both paths and carries the general panel helpers.
#'
#' @param x character vector of type names
#' @return the same vector with connectivity suffixes removed
cell_type_from_connectivity <- function(x) {
  out <- sub("_[A-Za-z]$", "", x)
  out[is.na(x)] <- NA_character_
  out
}

# ---------------------------------------------------------------------------
# Figure 4(g,h): the axon-dendrite pair, drawn at one physical size
# ---------------------------------------------------------------------------
# The physical dimensions of g and h are the same.
#
# Matching canvases do not give matching plot areas: (h) is `coord_fixed()` and (g) is
# free-aspect, so the data regions differ inside identical canvases. This sets the panel box.
#
# `coord_fixed()` in (h) is needed (x and y are the same quantity, with 1:1 and 2:1
# reference lines), so the shared box must be square. (g) is a scatter and squares happily.
#
# 2.05 is the largest square the page can pay for. The square's side is
# (h_main - furniture), the furniture here is 2.05 in of stacked legend and axis titles, and
# rows 4 and 5 of figure 4 are the only rows involved: raising both to h_main 4.1 costs
# (4.1 - 3.9) * 2 * PANEL_SCALE = 0.25 in of page, against 0.36 in of headroom under the 9.0 in
# budget. Anything larger overruns.
#
# At 2.05 the two pinned panels reach about 60% of canvas width against (j)'s 97%: a square
# plus its y-axis furniture cannot span 5.48 in unless the panel is ~2.5x taller than the page
# allows. Dropping `coord_fixed()` would lose the 45-degree reading of the guides, and a
# right-hand legend would break the legends-at-the-bottom rule.
FIG4_PAIR_PANEL_IN <- 2.05

# ---------------------------------------------------------------------------
# DCV-rich cell types are named in bold red, wherever they appear as axis labels
# ---------------------------------------------------------------------------
# Bold red text whenever the cell type is DCV-rich: a paper-wide convention, so one helper is
# called everywhere.
#
# The call is per dataset and is a type-level median. FAFB and BANC
# thresholds differ several-fold, so a FAFB panel must use the FAFB cut and a BANC panel the
# BANC one; and DCV-rich means the MEDIAN soma DCV density of the type's neurons exceeds the
# threshold, never a per-neuron test. Reading both from
# data/thresholds/peptidergic_threshold.rds keeps this convention on the threshold every other
# DCV-rich claim in the paper uses.
#
# The red comes from the CSV (`paper.cols[["highlight"]]`), never a literal.
#
# Returns a LIST of vectors aligned to `levels`, for
#   theme(axis.text.x = element_text(colour = st$colour, face = st$face))
# element_text() recycles vectors over the breaks in order, so `levels` must be the axis's
# levels in draw order.
# The metric is soma NP-DCV density: the RDS names the column the cut was fitted on
# (thr$density_col_fafb / thr$density_col_banc). Every DCV-rich call reads the column through dcv_rich_cut(), which
# stops when the RDS lacks it: an NP-DCV cut applied to all-DCV density would mark too many types rich.
# The DCV-poor set (all-DCV bottom 5%) does not use this.
dcv_rich_cut <- function(dataset = c("fafb", "banc"), thr = NULL) {
  dataset <- match.arg(dataset)
  if (is.null(thr)) thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
  col <- thr[[paste0("density_col_", dataset)]]
  if (is.null(col) || length(col) != 1L || is.na(col) || !nzchar(col))
    stop("dcv_rich_cut(): data/thresholds/peptidergic_threshold.rds has no `density_col_", dataset, "` field, so it predates the ",
         "NP-DCV switch. Rerun R/process/compute_threshold.R; never apply the cut to all-DCV density.",
         call. = FALSE)
  cut <- if (dataset == "banc") thr$banc_threshold else thr$threshold
  if (is.null(cut) || !is.finite(cut)) stop("dcv_rich_cut(): no finite ", dataset, " threshold in the RDS.", call. = FALSE)
  list(cut = cut, col = col, dataset = dataset)
}
dcv_rich_density_col <- function(dataset = c("fafb", "banc"), thr = NULL) dcv_rich_cut(dataset, thr)$col

# Names in a cell_type column that are not cell types, so they get no DCV-rich call and are not counted as types: a cut nerve
# (a nerve name ending "_cut", e.g. ventral_cervical_nerve_cut, the afferent fragments of one nerve) and a provisional FAFB name
# ("auto:"). One rule for Table S1 (R/process/build_supplemental_data.R), its count in R/text/numbers.R and the Data S1 gallery
# (R/figures/si_dcv_rich_gallery.R) (ASB 2026-12-19).
dcv_rich_placeholder_type <- function(ct) {
  ct <- as.character(ct)
  !is.na(ct) & (grepl("_cut$", ct) | grepl("^auto:", ct))
}

# The soma input of a neuron table's DCV-rich call: its cell_type and its soma NP-DCV density (`soma_np_dcv_density`, the
# Supplemental Data column) under the name the cut was fitted on. Table S1's call (R/process/build_supplemental_data.R, call_rich())
# and the facts the Data S1 gallery prints (R/figures/si_dcv_rich_gallery.R, read from Table S1) both go through it, so both rest
# on the same neurons.
dcv_rich_soma_input <- function(x, dataset = c("fafb", "banc"), thr = NULL) {
  out <- data.frame(cell_type = as.character(x$cell_type))
  out[[dcv_rich_density_col(match.arg(dataset), thr)]] <- suppressWarnings(as.numeric(x$soma_np_dcv_density))
  out
}

# The per-type medians a DCV-rich call ranks: median of the cut's column over each type's neurons with a positive value
# (connectivity subtypes pooled), named by type. `rows = TRUE` returns, instead, which rows of `d` enter a median.
# Stops if the table lacks the NP-DCV column (load it through the loaders, or attach_np_dcv_density()).
dcv_rich_type_medians <- function(d, dataset = c("fafb", "banc"), thr = NULL, type_col = "cell_type", pool_connectivity = TRUE, rows = FALSE) {
  rc <- dcv_rich_cut(match.arg(dataset), thr)
  if (!rc$col %in% names(d))
    stop("dcv_rich_type_medians(): the ", rc$dataset, " table has no `", rc$col, "` column (NP-DCV soma density, ",
         "R/startup/np_dcv_density.R). Load it through the meta loaders.", call. = FALSE)
  ct <- as.character(d[[type_col]])
  if (pool_connectivity) ct <- cell_type_from_connectivity(ct)
  v <- suppressWarnings(as.numeric(d[[rc$col]]))
  ok <- !is.na(ct) & nzchar(ct) & is.finite(v) & v > 0
  if (rows) return(ok)
  if (!any(ok)) return(stats::setNames(numeric(0), character(0)))
  m <- stats::aggregate(v ~ ct, data = data.frame(ct = ct[ok], v = v[ok]), FUN = stats::median)
  stats::setNames(m$v, m$ct)
}

# Type-level DCV-rich call on a neuron table: median of `col` over each type's neurons above the cut (dcv_rich_type_medians()).
dcv_rich_call_types <- function(d, dataset = c("fafb", "banc"), thr = NULL, type_col = "cell_type", pool_connectivity = TRUE) {
  rc <- dcv_rich_cut(match.arg(dataset), thr)
  m <- dcv_rich_type_medians(d, rc$dataset, thr, type_col, pool_connectivity)
  if (!length(m)) {
    warning("dcv_rich_call_types(): no ", rc$dataset, " neuron has a typed, positive `", rc$col, "` -- returning NO ",
            "DCV-rich type. Check the NP-share join (R/startup/np_dcv_density.R) before reading any result.", call. = FALSE)
    return(character(0))
  }
  out <- names(m)[m > rc$cut]
  if (!length(out))
    warning(sprintf("dcv_rich_call_types(): none of %d %s types has a median `%s` above the cut %.4g -- returning NO DCV-rich type.",
                    length(m), rc$dataset, rc$col, rc$cut), call. = FALSE)
  out
}

dcv_rich_types <- function(dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset)
  if (!file.exists("data/thresholds/peptidergic_threshold.rds")) {
    warning("dcv_rich_types(): data/thresholds/peptidergic_threshold.rds absent -- NO type can be marked ",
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
# One English name per DCV-rich connectivity cluster. `C7` stays the key (every table, join and
# cached matrix is keyed on it) and the name is applied at display time only, from one file, so
# a rename never has to chase a join.
#
# `data/derived/clusters/cluster_names.csv` is the source; `R/process/cluster_names.R` writes the
# per-neuron root-id tables beside it, because BANC renames cell types between releases and a
# type-keyed table loses rows silently when it does.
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

  # A name is only valid for the clustering it was written for.
  #
  # The names are hand-authored from cluster membership, and `C7` is a position in one run of the
  # clustering, not a stable identity: a change to the DCV-rich set can reshuffle the numbering
  # completely. So the names carry a fingerprint of the membership they were written for, and this
  # refuses to apply them to a different one (bare `C7` instead). Revise the names and rerun
  # R/process/cluster_names.R, which rewrites the fingerprint, to lift this.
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

#' One line naming the cluster-name state an asset was built against, for a `*_stats.txt`.
#'
#' Carries BOTH digests because they fail in different directions and a reader needs to tell
#' them apart: `membership` moving means the clustering was rebuilt and the names may no longer
#' describe these neurons at all; `names` moving means the clustering is the same and someone
#' re-worded a label. The first invalidates the analysis, the second only the lettering.
#'
#' The names hash is the md5 of the file's bytes: it equals `md5 data/derived/clusters/cluster_names.csv`, which is how an
#' audit checks it. It also moves on an evidence-only edit, which errs towards a rebuild. The membership hash equals the
#' content of data/derived/clusters/cluster_names.fingerprint
#' (R/process/cluster_names.R writes the same digest there).
cluster_name_stamp <- function() {
  f <- CLUSTER_NAMES_CSV
  sprintf("cluster_names_csv_md5: %s  cluster_membership_md5: %s",
          if (file.exists(f)) unname(tools::md5sum(f)) else NA_character_, .cluster_membership_fingerprint())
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
#' Why this exists: `nat.ggplot::geom_neuron`'s
#' mesh3d method is `geom_polygon(..., color = NA)` plus a Z->fill gradient and a
#' `ggnewscale::new_scale_fill()`. Three consequences:
#'   1. `color = NA` means there is no stroke, so a `linewidth` argument is silently discarded.
#'   2. A neurite triangle is ~100 nm across. In a tile showing a whole brain (~800,000 nm) that is
#'      far under one pixel, and an unstroked sub-pixel polygon antialiases to almost nothing --
#'      so the neurons render as a faint dust cloud however high the alpha is.
#'   3. Every call pushes a new fill scale.
#' Stroking each polygon in its own fill colour gives every triangle a visible minimum width and
#' the arbour becomes continuous cable. The Z gradient is not lost -- a single colour made it a
#' constant already.
#'
#' Dispatch; do not name the method. Calling `ggplot2_neuron_path.mesh3d` directly forces the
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
  # A bare list has no method, and `geom_neuron()` hides that. `geom_neuron` accepts a list of
  # meshes, so callers pass one; `ggplot2_neuron_path` does not -- it dies with "no applicable
  # method ... applied to an object of class list". The first use of this helper on figure S5(d)
  # passed a list of mesh3d, every layer would return NULL and the panel would show its grey
  # surfaces and no neurons. Project each element and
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
