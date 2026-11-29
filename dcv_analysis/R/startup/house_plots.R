# =============================================================================
# HOUSE CHART FUNCTIONS -- one function per data shape
# =============================================================================
# ASB 2026-10-21: "we need consistency in font, font type, size, alignment, etc ... heatmaps all from the same
# plotting functions, bar plots using the same plotting functions ... ggplot2 unless a reason to use something else",
# and "In general we want legends to be on one, maximum 2 lines".
#
# Sourced by R/startup/load_light.R after theme.R (uses theme_paper, pt_size, pt_theme, house_col, paper_col,
# scale_fill_paper_div, stat_note, log_labels_plain). Every function returns a ggplot that a builder may extend with
# labs(), scales for its own colour roles, facets and annotations -- but NOT with theme text sizes, line widths or
# legend geometry; those are set here once.
#
# SIZES ARE PRINTED POINTS (after PANEL_SCALE 0.625). HOUSE_PT is the ladder; nothing prints below HOUSE_PT$dense.

HOUSE_PT <- list(tag = 8, title = 7, text = 6, dense = 5)
#' The SAVED width for a panel placed in a cell `slot_in` wide: the assembler reserves an 8 pt tag gutter (GUTTER_L_PT) at
#' the cell's left, so a panel saved at slot_in / 0.625 is shrunk on placement and its type prints below the ladder.
#' save_panel(p, name, w = house_w(slot_in), ...). `gutter = FALSE` for cells whose width already excludes the gutter.
house_w <- function(slot_in, gutter = TRUE, scale = 0.625) (slot_in - if (gutter) 8 / 72 else 0) / scale
.pu <- function(printed_pt) printed_pt / 0.625   # a printed length in pt, for units (not type)

# ---- theme layer: the ladder, Helvetica, one-line legends -------------------------------------------------------
#' theme_paper() plus the house ladder, applied in PRINTED points. `dense = TRUE` sets axis text to the dense size
#' (heatmap row/column names, long gene lists). `legend` = "bottom" | "inside" | "none" | "right".
theme_house <- function(dense = FALSE, legend = "bottom", base_family = "Helvetica") {
  tx <- if (dense) HOUSE_PT$dense else HOUSE_PT$text
  theme_paper(base_family = base_family) +
    ggplot2::theme(
      text            = ggplot2::element_text(family = base_family),
      plot.title      = ggplot2::element_text(size = pt_theme(HOUSE_PT$title), face = "plain", hjust = 0),
      plot.subtitle   = ggplot2::element_text(size = pt_theme(HOUSE_PT$text), hjust = 0),
      axis.title      = ggplot2::element_text(size = pt_theme(HOUSE_PT$title)),
      axis.text       = ggplot2::element_text(size = pt_theme(tx), colour = "black"),
      # PLAIN strips and titles (ASB 2026-11-12: no bold plot titles or strips).
      strip.text      = ggplot2::element_text(size = pt_theme(HOUSE_PT$title), face = "plain", hjust = 0,
                                              margin = ggplot2::margin(2, 0, 2, 0)),
      legend.text     = ggplot2::element_text(size = pt_theme(HOUSE_PT$text)),
      legend.title    = ggplot2::element_text(size = pt_theme(HOUSE_PT$text)),
      plot.caption    = ggplot2::element_text(size = pt_theme(HOUSE_PT$text), hjust = 0, colour = "grey35"),
      plot.margin     = ggplot2::margin(4, 4, 4, 4)
    ) + house_legend(legend)
}

#' One-line legends (two at most). Title on the same line as the keys, keys in one row, horizontal colourbars.
#' Add AFTER the scales. `pos` is used when legend = "inside" (npc anchor).
house_legend <- function(where = "bottom", pos = c(0.02, 0.98)) {
  base <- ggplot2::theme(
    legend.direction = "horizontal", legend.box = "horizontal",
    legend.title.position = "left", legend.title = ggplot2::element_text(size = pt_theme(HOUSE_PT$text), vjust = 0.8),
    legend.key.size = grid::unit(.pu(6), "pt"), legend.key.spacing.x = grid::unit(.pu(3), "pt"),
    legend.key.spacing.y = grid::unit(0, "pt"), legend.margin = ggplot2::margin(0, 0, 0, 0),
    legend.box.spacing = grid::unit(.pu(2), "pt"), legend.background = ggplot2::element_blank(),
    legend.key.width = grid::unit(.pu(6), "pt"))
  switch(where,
    bottom = base + ggplot2::theme(legend.position = "bottom", legend.justification = "left"),
    inside = base + ggplot2::theme(legend.position = "inside", legend.position.inside = pos, legend.justification = pos),
    right  = base + ggplot2::theme(legend.position = "right", legend.direction = "vertical"),
    none   = ggplot2::theme(legend.position = "none"),
    stop("house_legend: where must be bottom | inside | right | none"))
}

#' Guides that keep a discrete key on one row (two if `nrow = 2`), and a short horizontal colourbar.
guide_house_keys <- function(nrow = 1, ...) ggplot2::guide_legend(nrow = nrow, byrow = TRUE, ...)
guide_house_bar  <- function(width_in = 0.6, ...)
  ggplot2::guide_colourbar(barwidth = grid::unit(width_in / 0.625, "in"), barheight = grid::unit(.pu(5), "pt"),
                           ticks.colour = "white", frame.colour = NA, ...)

# ---- notation -----------------------------------------------------------------------------------------------------
fmt_fold <- function(x, digits = 2) paste0(vapply(x, function(v) format(signif(v, digits), trim = TRUE, scientific = FALSE,
                                                                            drop0trailing = TRUE), ""), "\u00d7")
fmt_pct  <- function(x, digits = 0, scale = 100) paste0(formatC(x * scale, format = "f", digits = digits), "%")
house_minus <- function(x) gsub("-", "\u2212", format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE))
#' Cap labels for a capped continuous scale: the ends read ">= hi" / "<= lo".
cap_labels <- function(lo, hi, fmt = house_minus) function(b) {
  l <- fmt(b); l[abs(b - hi) < 1e-9] <- paste0("\u2265", fmt(hi)); l[abs(b - lo) < 1e-9] <- paste0("\u2264", fmt(lo)); l }
#' Human log ticks (0.1, 1, 10, 1k): never 2^n or 1e-3.
log_labels_house <- function(x) vapply(x, function(v) {        # element-wise: one tick's magnitude never formats another's
  if (is.na(v)) return(NA_character_)
  if (abs(v) >= 1e6) return(paste0(format(v / 1e6, trim = TRUE, drop0trailing = TRUE, scientific = FALSE), "M"))
  if (abs(v) >= 1e3) return(paste0(format(v / 1e3, trim = TRUE, drop0trailing = TRUE, scientific = FALSE), "k"))
  format(v, trim = TRUE, drop0trailing = TRUE, scientific = FALSE) }, "")
#' P or q values as text with a FULL-SIZE exponent ("P = 3 x 10-12" with the exponent as plotmath textstyle), for stats
#' notes: plotmath superscripts print at 70% of the base size, which takes a 6 pt note below the 5 pt floor. Returns plotmath
#' strings: use with parse = TRUE in house_text()/annotate(). `sym` = "P" or "q".
house_p <- function(p, sym = "P", digits = 1) vapply(p, function(v) {
  if (is.na(v)) return("NA")
  if (v >= 1e-3) return(sprintf('italic(%s)~"="~"%s"', sym, format(signif(v, 2), scientific = FALSE)))
  e <- floor(log10(v)); m <- signif(v / 10^e, digits)
  if (v < 1e-300) return(sprintf('italic(%s)~"<"~10^textstyle("\u2212300")', sym))
  sprintf('italic(%s)~"="~"%s"%%*%%10^textstyle("\u2212%d")', sym, format(m, trim = TRUE), -e) }, "")

# ---- text on the plot ---------------------------------------------------------------------------------------------
#' Text geoms at a ladder size (printed pt). Use for value-on-mark and direct labels.
house_text <- function(..., pt = HOUSE_PT$text, family = "Helvetica")
  ggplot2::geom_text(..., size = pt_size(pt), family = family)
#' Repelled names with house padding and leaders. `dense = TRUE` for > 20 names.
house_labels <- function(..., dense = FALSE, family = "Helvetica") {
  # house defaults; any of them can be overridden by the caller (size cannot: it is the ladder)
  dots <- list(...); nm <- names(dots); if (is.null(nm)) nm <- rep("", length(dots))
  pos <- dots[nm == ""]; named <- dots[nm != ""]          # unnamed = mapping / data given positionally
  args <- utils::modifyList(list(segment.size = 0.25, segment.colour = "grey45", min.segment.length = 0.1, box.padding = 0.25,
                                 point.padding = 0.15, max.overlaps = Inf, seed = 1), named)
  do.call(ggrepel::geom_text_repel, c(pos, args, list(size = pt_size(if (dense) HOUSE_PT$dense else HOUSE_PT$text), family = family)))
}
#' Reference lines: dashed for thresholds / chance, dotted for percentile guides.
ref_hline <- function(yintercept, kind = c("threshold", "guide"), ...) {
  kind <- match.arg(kind)
  ggplot2::geom_hline(yintercept = yintercept, linetype = if (kind == "threshold") "dashed" else "dotted",
                      colour = if (kind == "threshold") "grey40" else "grey60", linewidth = 0.3, ...) }
ref_vline <- function(xintercept, kind = c("threshold", "guide"), label = NULL, ...) {
  kind <- match.arg(kind)
  l <- ggplot2::geom_vline(xintercept = xintercept, linetype = if (kind == "threshold") "dashed" else "dotted",
                           colour = if (kind == "threshold") "grey40" else "grey60", linewidth = 0.3, ...)
  if (is.null(label)) return(l)
  # label horizontal at the top of the line, just right of it
  list(l, ggplot2::annotate("text", x = xintercept, y = I(0.99), label = label, hjust = -0.08, vjust = 1, size = pt_size(HOUSE_PT$text),
                            family = "Helvetica", colour = "grey35")) }

# ---- the chart functions -----------------------------------------------------------------------------------------
#' Label-pitch check for a saved panel: warns when a discrete axis has more labels than fit at the given printed size.
#' `extent_in` is the printed length of that axis (in), `n` the number of labels, `rotated` TRUE when labels stand at 90
#' degrees (then each needs about 1.1 x its point size of pitch). Called by save helpers and usable from builders.
house_check_pitch <- function(n, extent_in, pt = HOUSE_PT$dense, what = "axis", rotated = TRUE) {
  pitch <- extent_in * 72 / n; need <- 1.1 * pt
  if (pitch < need) warning(sprintf("LABEL PITCH: %d %s labels over %.2f in print %.1f pt apart; %.0f pt type needs %.1f pt. %s",
                                    n, what, extent_in, pitch, pt, need,
                                    "Widen the slot, label a subset, or move the names to the caption."),
                            call. = FALSE, immediate. = TRUE)
  invisible(pitch >= need)
}
#' Matrix -> tiles. `fill` is the value column. scale = "seq" (white -> ink) | "div" (midpoint white, symmetric) |
#' "pct" (DCV percentile magma) | "none" (the builder adds its own fill scale). `cap` = c(lo, hi) squishes and labels
#' the ends >= / <=. `cells` prints values in cells (auto when <= 200 cells). Row/column order: give factors, or
#' `cluster = "rows" | "cols" | "both"` (Ward on Euclidean distance of the filled matrix).
house_heatmap <- function(d, x, y, fill, scale = c("seq", "div", "pct", "none"), midpoint = 0, cap = NULL,
                          fill_name = NULL, cells = NULL, cell_fmt = function(v) house_minus(round(v, 1)),
                          cluster = c("none", "rows", "cols", "both"), dense = NULL, tile_border = "white", legend = "bottom") {
  scale <- match.arg(scale); cluster <- match.arg(cluster)
  xs <- rlang::as_name(rlang::enquo(x)); ys <- rlang::as_name(rlang::enquo(y)); fs <- rlang::as_name(rlang::enquo(fill))
  if (cluster != "none") {
    m <- stats::xtabs(stats::as.formula(paste(fs, "~", ys, "+", xs)), d)
    if (cluster %in% c("rows", "both")) d[[ys]] <- factor(d[[ys]], rownames(m)[stats::hclust(stats::dist(m), "ward.D2")$order])
    if (cluster %in% c("cols", "both")) d[[xs]] <- factor(d[[xs]], colnames(m)[stats::hclust(stats::dist(t(m)), "ward.D2")$order])
  }
  nx <- length(unique(d[[xs]])); ny <- length(unique(d[[ys]]))
  if (is.null(dense)) dense <- max(nx, ny) > 20
  if (is.null(cells)) cells <- nx * ny <= 200 && scale != "pct"
  p <- ggplot2::ggplot(d, ggplot2::aes(.data[[xs]], .data[[ys]], fill = .data[[fs]])) +
    ggplot2::geom_tile(colour = tile_border, linewidth = if (is.na(tile_border)) 0 else 0.2) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) + ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::coord_cartesian(clip = "off") + theme_house(dense = dense, legend = legend) +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = if (nx > 6) 90 else 0, hjust = if (nx > 6) 1 else 0.5,
                                                       vjust = if (nx > 6) 0.5 else 1))
  lims <- if (!is.null(cap)) cap else NULL
  labs_ <- if (!is.null(cap)) cap_labels(cap[1], cap[2]) else house_minus
  if (scale == "seq") p <- p + ggplot2::scale_fill_gradient(low = "white", high = house_col("ink"), limits = lims, oob = scales::squish,
                                                            labels = labs_, name = fill_name, guide = guide_house_bar())
  if (scale == "div") p <- p + scale_fill_paper_div(midpoint = midpoint, limits = if (is.null(cap)) .sym_limits(midpoint) else cap,
                                                    labels = labs_, name = fill_name, guide = guide_house_bar())
  if (scale == "pct") p <- p + ggplot2::scale_fill_viridis_c(option = "magma", direction = -1, limits = c(0, 100), name = fill_name,
                                                             guide = guide_house_bar())
  if (cells) {
    v <- d[[fs]]; lo <- if (!is.null(cap)) cap[1] else min(v, na.rm = TRUE); hi <- if (!is.null(cap)) cap[2] else max(v, na.rm = TRUE)
    vv <- pmin(pmax(v, lo), hi)
    dark <- if (scale == "div") abs(vv - midpoint) / max(abs(c(lo, hi) - midpoint)) > 0.55 else (vv - lo) / (hi - lo) > 0.55
    d$.cell_col <- ifelse(dark, "white", "black"); d$.cell_lab <- cell_fmt(v)
    p <- p + house_text(data = d, ggplot2::aes(label = .data$.cell_lab, colour = I(.data$.cell_col)), pt = HOUSE_PT$dense)
  }
  p
}

#' Annotation strip for a heatmap axis: one row (or column) of tiles coloured by a category, drawn as its own plot so
#' patchwork can align it. side = "top" | "left".
house_heatmap_strip <- function(d, at, group, side = c("top", "left"), values = NULL) {
  side <- match.arg(side); as <- rlang::as_name(rlang::enquo(at)); gs <- rlang::as_name(rlang::enquo(group))
  aes_ <- if (side == "top") ggplot2::aes(.data[[as]], 1, fill = .data[[gs]]) else ggplot2::aes(1, .data[[as]], fill = .data[[gs]])
  p <- ggplot2::ggplot(d, aes_) + ggplot2::geom_tile() + ggplot2::theme_void() + house_legend("bottom") +
    ggplot2::theme(legend.text = ggplot2::element_text(size = pt_theme(HOUSE_PT$text)), legend.title = ggplot2::element_blank())
  if (!is.null(values)) p <- p + ggplot2::scale_fill_manual(values = values, guide = guide_house_keys())
  p
}

#' Category x count / share. `fill` optional (stacked unless position = "dodge"). Horizontal by default for named
#' categories; counts print outside the bar end when `values = TRUE`.
house_bar <- function(d, x, y, fill = NULL, position = c("stack", "dodge", "fill"), horizontal = TRUE, values = FALSE,
                      value_fmt = function(v) format(v, big.mark = ",", trim = TRUE), width = 0.7, colour = house_col("mark"),
                      legend = "bottom") {
  position <- match.arg(position); xs <- rlang::as_name(rlang::enquo(x)); ys <- rlang::as_name(rlang::enquo(y))
  fq <- rlang::enquo(fill); has_fill <- !rlang::quo_is_null(fq)
  m <- if (has_fill) ggplot2::aes(.data[[xs]], .data[[ys]], fill = !!fq) else ggplot2::aes(.data[[xs]], .data[[ys]])
  pos <- switch(position, stack = ggplot2::position_stack(), dodge = ggplot2::position_dodge(width = width), fill = ggplot2::position_fill())
  p <- ggplot2::ggplot(d, m) +
    (if (has_fill) ggplot2::geom_col(position = pos, width = width) else ggplot2::geom_col(position = pos, width = width, fill = colour)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, if (values) 0.15 else 0.04)),
                                labels = if (position == "fill") scales::label_percent() else scales::label_comma()) +
    theme_house(legend = legend)
  if (values && position != "fill")
    p <- p + house_text(ggplot2::aes(label = value_fmt(.data[[ys]])), position = if (position == "dodge") ggplot2::position_dodge(width) else "identity",
                        hjust = if (horizontal) -0.15 else 0.5, vjust = if (horizontal) 0.5 else -0.4)
  if (horizontal) p <- p + ggplot2::coord_flip(clip = "off") + ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
  p
}

#' Category x single value: dot + stem to `zero` (the semantic zero: 0, or 1 on a ratio axis); value beside the dot.
house_lollipop <- function(d, x, y, colour = NULL, zero = 0, horizontal = TRUE, values = TRUE,
                           value_fmt = function(v) formatC(v, format = "fg", digits = 2), legend = "none") {
  xs <- rlang::as_name(rlang::enquo(x)); ys <- rlang::as_name(rlang::enquo(y)); cq <- rlang::enquo(colour)
  m <- if (rlang::quo_is_null(cq)) ggplot2::aes(.data[[xs]], .data[[ys]]) else ggplot2::aes(.data[[xs]], .data[[ys]], colour = !!cq)
  p <- ggplot2::ggplot(d, m) +
    do.call(ggplot2::geom_segment, c(list(ggplot2::aes(xend = .data[[xs]], y = zero, yend = .data[[ys]]), linewidth = 0.35),
                                     if (rlang::quo_is_null(cq)) list(colour = house_col("mark")))) +
    do.call(ggplot2::geom_point, c(list(size = 1.4), if (rlang::quo_is_null(cq)) list(colour = house_col("ink")))) +
    ref_hline(zero, "guide") + ggplot2::scale_y_continuous(labels = house_minus, expand = ggplot2::expansion(mult = 0.18)) +
    theme_house(legend = legend)
  # value on the far side of the dot from the zero line, so it never sits on the stem
  if (values) p <- p + house_text(ggplot2::aes(label = value_fmt(.data[[ys]]),
                                               hjust = if (horizontal) ifelse(.data[[ys]] >= zero, -0.35, 1.35) else 0.5,
                                               vjust = if (horizontal) 0.5 else ifelse(.data[[ys]] >= zero, -0.8, 1.8)))
  if (horizontal) p <- p + ggplot2::coord_flip(clip = "off") + ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
  p
}

#' Category x distribution. Box with median tick; raw points (jittered) when a group has < `points_below` values.
house_box <- function(d, x, y, fill = NULL, violin = FALSE, points_below = 30, horizontal = FALSE, legend = "none") {
  xs <- rlang::as_name(rlang::enquo(x)); ys <- rlang::as_name(rlang::enquo(y)); fq <- rlang::enquo(fill)
  m <- if (rlang::quo_is_null(fq)) ggplot2::aes(.data[[xs]], .data[[ys]]) else ggplot2::aes(.data[[xs]], .data[[ys]], fill = !!fq)
  n <- table(d[[xs]]); small <- d[d[[xs]] %in% names(n)[n < points_below], , drop = FALSE]
  p <- ggplot2::ggplot(d, m) +
    (if (violin) do.call(ggplot2::geom_violin, c(list(colour = "grey25", linewidth = 0.3, scale = "width", width = 0.8),
                                                 if (rlang::quo_is_null(fq)) list(fill = "grey88"))) else NULL) +
    do.call(ggplot2::geom_boxplot, c(list(width = if (violin) 0.18 else 0.6, outlier.shape = NA, linewidth = 0.3, colour = "grey20"),
                                     if (violin) list(fill = "white") else if (rlang::quo_is_null(fq)) list(fill = "grey88"))) +
    (if (nrow(small)) ggplot2::geom_point(data = small, position = ggplot2::position_jitter(width = 0.15, height = 0, seed = 1),
                                          size = 0.5, colour = house_col("ink"), alpha = 0.7, inherit.aes = FALSE,
                                          ggplot2::aes(.data[[xs]], .data[[ys]])) else NULL) +
    ggplot2::scale_y_continuous(labels = house_minus) + theme_house(legend = legend)
  # y range: whiskers (and violins / shown points), not the outliers the box hides
  wk <- unlist(lapply(split(d[[ys]], d[[xs]]), function(v) { v <- v[is.finite(v)]; q <- stats::quantile(v, c(.25, .75)); i <- diff(q) * 1.5
                                                            if (violin) range(v) else range(v[v >= q[1] - i & v <= q[2] + i]) }))
  if (nrow(small)) wk <- c(wk, small[[ys]])
  lim <- range(wk, na.rm = TRUE); lim <- lim + c(-1, 1) * 0.04 * diff(lim)
  p <- p + (if (horizontal) ggplot2::coord_flip(ylim = lim) else ggplot2::coord_cartesian(ylim = lim))
  p
}
house_violin <- function(...) house_box(..., violin = TRUE)

#' One variable's distribution. `group` gives one curve per level, labelled directly at its peak (no key).
house_density <- function(d, x, group = NULL, colours = NULL, log_x = FALSE, adjust = 1, label_peaks = TRUE) {
  xs <- rlang::as_name(rlang::enquo(x)); gq <- rlang::enquo(group); has_g <- !rlang::quo_is_null(gq)
  m <- if (has_g) ggplot2::aes(.data[[xs]], colour = !!gq) else ggplot2::aes(.data[[xs]])
  p <- ggplot2::ggplot(d, m) + do.call(ggplot2::geom_density, c(list(adjust = adjust, linewidth = 0.45), if (!has_g) list(colour = house_col("ink")))) +
    (if (!(has_g && label_peaks)) ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.08)))) +
    theme_house(legend = if (has_g && !label_peaks) "bottom" else "none")
  if (log_x) p <- p + ggplot2::scale_x_log10(labels = log_labels_house)
  if (!is.null(colours)) p <- p + ggplot2::scale_colour_manual(values = colours, guide = guide_house_keys())
  if (has_g && label_peaks) {
    gs <- rlang::as_name(gq)
    pk <- do.call(rbind, lapply(split(d, d[[gs]]), function(s) {
      v <- s[[xs]][is.finite(s[[xs]])]; if (log_x) v <- log10(v[v > 0]); if (length(v) < 3) return(NULL)
      k <- stats::density(v, adjust = adjust); i <- which.max(k$y)
      data.frame(.x = if (log_x) 10^k$x[i] else k$x[i], .y = k$y[i], .g = s[[gs]][1]) }))
    names(pk)[3] <- gs
    # at each peak, pushed sideways only (no leaders) when two peaks are close
    p <- p + ggrepel::geom_text_repel(data = pk, ggplot2::aes(.x, .y, label = .data[[gs]], colour = .data[[gs]]), inherit.aes = FALSE,
                                      size = pt_size(HOUSE_PT$text), family = "Helvetica", direction = "x", nudge_y = 0.06 * max(pk$.y),
                                      min.segment.length = Inf, box.padding = 0.3, seed = 1, show.legend = FALSE) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.15)))
  }
  p
}
house_hist <- function(d, x, bins = 40, fill = house_col("mark"), log_x = FALSE) {
  xs <- rlang::as_name(rlang::enquo(x))
  p <- ggplot2::ggplot(d, ggplot2::aes(.data[[xs]])) + ggplot2::geom_histogram(bins = bins, fill = fill, colour = "white", linewidth = 0.15) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) + theme_house(legend = "none")
  if (log_x) p <- p + ggplot2::scale_x_log10(labels = log_labels_house)
  p
}

#' Two continuous variables. `fit` = "none" | "lm" | "loess"; `stats` is a one-line string placed by stat_note()
#' in the emptiest corner of the data (chosen here, so it never sits on points or reference lines).
house_scatter <- function(d, x, y, colour = NULL, fit = c("none", "lm", "loess"), stats = NULL, log_x = FALSE, log_y = FALSE,
                          point_size = 0.6, alpha = 0.6, legend = "bottom") {
  fit <- match.arg(fit); xs <- rlang::as_name(rlang::enquo(x)); ys <- rlang::as_name(rlang::enquo(y)); cq <- rlang::enquo(colour)
  m <- if (rlang::quo_is_null(cq)) ggplot2::aes(.data[[xs]], .data[[ys]]) else ggplot2::aes(.data[[xs]], .data[[ys]], colour = !!cq)
  p <- ggplot2::ggplot(d, m) + do.call(ggplot2::geom_point, c(list(size = point_size, alpha = alpha, stroke = 0),
                                                                if (rlang::quo_is_null(cq)) list(colour = house_col("mark")))) +
    theme_house(legend = if (rlang::quo_is_null(cq)) "none" else legend)
  if (fit != "none") p <- p + ggplot2::geom_smooth(method = fit, formula = y ~ x, se = FALSE, colour = house_col("ink"), linewidth = 0.5,
                                                   ggplot2::aes(group = 1))
  p <- p + (if (log_x) ggplot2::scale_x_log10(labels = log_labels_house) else ggplot2::scale_x_continuous(labels = house_minus)) +
           (if (log_y) ggplot2::scale_y_log10(labels = log_labels_house) else ggplot2::scale_y_continuous(labels = house_minus))
  if (!is.null(stats)) {
    tx <- d[[xs]]; ty <- d[[ys]]; ok <- is.finite(tx) & is.finite(ty); if (log_x) ok <- ok & tx > 0; if (log_y) ok <- ok & ty > 0
    u <- scales::rescale(if (log_x) log10(tx[ok]) else tx[ok]); v <- scales::rescale(if (log_y) log10(ty[ok]) else ty[ok])
    corners <- list(c(0.03, 0.97, 0, 1), c(0.97, 0.97, 1, 1), c(0.03, 0.03, 0, 0), c(0.97, 0.03, 1, 0))
    occ <- vapply(corners, function(cc) sum(abs(u - cc[1]) < 0.35 & abs(v - cc[2]) < 0.2), 0)
    cc <- corners[[which.min(occ)]]
    p <- p + stat_note(stats, x = cc[1], y = cc[2], hjust = cc[3], vjust = cc[4], colour = "grey30", drawn_pt = HOUSE_PT$text)
  }
  p
}
