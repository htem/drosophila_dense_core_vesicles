# R/startup/house_style.R -- House-style helpers (colour roles, keys, stat notes, flattened rasters).
# theme.R sources this file, so source theme.R, not this.

# =============================================================================
# HOUSE STYLE HELPERS (ASB, 2026-10-16; figure-aesthetic-review SKILL.md "House style")
# -----------------------------------------------------------------------------
# All OPT-IN: nothing above changes when these exist, so a page restyles only when its panels
# call them and it is rebuilt. Figure 1 was the pilot (2026-10-16); later pages follow the recipe
# in the skill. Every colour is a ROLE read from settings/paper_colours.csv, never a hex here.
#
#   house_col("mark")        grey for every ordinary mark (points, curves, bars)
#   house_col("context")     paler grey for the background population a highlight sits on
#   house_col("mark_dark")   dark grey: a second, non-DCV highlight (e.g. a named control)
#   house_col("ink")         near-black: fits, medians, labels
#   house_col("ref")         reference lines (percentiles, y = x)
#   house_col("accent")      gold-brown `dcv`: DCV identity -- DCV-rich, the threshold, the
#                            highlighted series. ONE accent per panel, two at most.
# =============================================================================
.HOUSE_ROLES <- c(mark = "mid_grey", context = "pale_grey", mark_dark = "dark_grey",
                  ink = "near_black", ref = "reference_grey", accent = "dcv",
                  seq_low = "house_seq_low", seq_high = "house_seq_high",
                  div_low = "house_div_low", div_mid = "house_div_mid",
                  div_high = "house_div_high")

#' A house-style colour by ROLE (see the block above). Stops on an unknown role or a missing key.
house_col <- function(role) {
  key <- .HOUSE_ROLES[role]
  if (anyNA(key)) stop("house_col(): unknown role '", role[is.na(key)][1], "'. Roles: ",
                       paste(names(.HOUSE_ROLES), collapse = ", "))
  unname(vapply(key, paper_col, character(1)))
}

#' Grey everything, accent a few: a named colour vector for a categorical variable where only
#' the categories the text discusses deserve colour. `highlight` is a named vector
#' (level -> colour) or a bare character vector of levels, which all take the accent.
house_highlight <- function(levels, highlight, other = house_col("context")) {
  if (is.null(names(highlight)))
    highlight <- stats::setNames(rep(house_col("accent"), length(highlight)), highlight)
  out <- stats::setNames(rep(other, length(levels)), levels)
  miss <- setdiff(names(highlight), levels)
  if (length(miss))
    warning("house_highlight(): highlighted level(s) not present, drawn nowhere: ",
            paste(miss, collapse = ", "), call. = FALSE)
  hit <- intersect(names(highlight), levels)
  out[hit] <- highlight[hit]
  out
}

#' The ONE sequential ramp for any non-DCV quantity: white to near-black grey.
#' (DCV percentile keeps `dcv_pct_fill()` / `dcv_pct_colour()`.)
scale_fill_paper_seq <- function(...)
  ggplot2::scale_fill_gradient(low = house_col("seq_low"), high = house_col("seq_high"), ...)
scale_colour_paper_seq <- function(...)
  ggplot2::scale_colour_gradient(low = house_col("seq_low"), high = house_col("seq_high"), ...)

#' The ONE diverging ramp (signed change, log2 enrichment, rank change): blue-white-red,
#' symmetric about `midpoint`. Limits default to +/- the largest |value|, so 0 is always white
#' and equal magnitudes are equal colours.
.sym_limits <- function(mid) function(r) mid + c(-1, 1) * max(abs(r - mid), na.rm = TRUE)
scale_fill_paper_div <- function(..., midpoint = 0, limits = .sym_limits(midpoint))
  ggplot2::scale_fill_gradient2(low = house_col("div_low"), mid = house_col("div_mid"),
                                high = house_col("div_high"), midpoint = midpoint,
                                limits = limits, oob = scales::squish, ...)
scale_colour_paper_div <- function(..., midpoint = 0, limits = .sym_limits(midpoint))
  ggplot2::scale_colour_gradient2(low = house_col("div_low"), mid = house_col("div_mid"),
                                  high = house_col("div_high"), midpoint = midpoint,
                                  limits = limits, oob = scales::squish, ...)

#' The house key: INSIDE the plot, top-left, horizontal, no title. Add to a panel AFTER
#' theme_paper(). `pos` is the inside anchor in npc. Prefer direct labels; use this only when a
#' key is unavoidable.
key_inside <- function(pos = c(0.02, 0.98), direction = "horizontal") {
  ggplot2::theme(legend.position = "inside", legend.position.inside = pos,
                 legend.justification = pos, legend.direction = direction,
                 legend.title = ggplot2::element_blank(),
                 legend.background = ggplot2::element_blank(),
                 legend.margin = ggplot2::margin(0, 0, 0, 0),
                 legend.key.size = grid::unit(7, "pt"),
                 legend.key.spacing.x = grid::unit(3, "pt"),
                 legend.key.spacing.y = grid::unit(0, "pt"))
}

#' The house statistics note: ONE line (or a few), top-left INSIDE the plot, at the house text
#' size, in npc so it lands in the same place on every panel whatever the scales (log axes
#' included -- AsIs positions bypass the scale). Not for facetted panels (annotate()).
#' `drawn_pt` is the size a reader sees after PANEL_SCALE.
stat_note <- function(label, x = 0.03, y = 0.97, colour = house_col("ink"), drawn_pt = 6,
                      hjust = 0, vjust = 1, lineheight = 0.95, ...)
  ggplot2::annotate("text", x = I(x), y = I(y), label = label, hjust = hjust, vjust = vjust,
                    size = pt_size(drawn_pt), colour = colour, lineheight = lineheight, ...)

#' The DCV-rich threshold, drawn the same way on every panel: dashed, gold-brown.
threshold_hline <- function(yintercept, ...)
  ggplot2::geom_hline(yintercept = yintercept, linetype = "dashed",
                      colour = house_col("accent"), linewidth = 0.5, ...)
threshold_vline <- function(xintercept, ...)
  ggplot2::geom_vline(xintercept = xintercept, linetype = "dashed",
                      colour = house_col("accent"), linewidth = 0.5, ...)

#' Plain decimal labels for a log axis (0.001, 0.01, 1000), the house form -- not 1e-03.
log_labels_plain <- function(x)
  format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)

#' Flatten a colour raster to the house schematic style: every pixel to grey (luminance,
#' lifted by `lift` so fills read pale), except pixels whose hue falls in `accent_hues` (degrees,
#' a list of c(lo, hi) ranges) with saturation >= `min_sat`, which take the gold-brown accent.
#' `accent_mask` (logical W x H, optional) forces extra pixels to the accent, e.g. DCV dots that
#' are drawn in grey in the source art. Alpha is kept. For artwork and renders we did not draw,
#' so they can join a flat grey + gold-brown page without being redrawn.
house_flatten_raster <- function(im, accent_hues = list(), min_sat = 0.35, lift = 0.30,
                                 accent_mask = NULL, keep_dark = 0.18, accent_col = house_col("accent")) {
  if (!requireNamespace("magick", quietly = TRUE)) stop("house_flatten_raster() needs magick")
  a <- magick::image_data(im, "rgba")
  W <- dim(a)[2]; H <- dim(a)[3]
  ch <- function(k) matrix(as.integer(a[k, , ]), W, H) / 255
  r <- ch(1); g <- ch(2); b <- ch(3)
  mx <- pmax(r, g, b); mn <- pmin(r, g, b); dl <- mx - mn
  sat <- ifelse(mx > 0, dl / mx, 0)
  hue <- ifelse(dl == 0, 0, ifelse(mx == r, ((g - b) / dl) %% 6,
                                   ifelse(mx == g, (b - r) / dl + 2, (r - g) / dl + 4))) * 60
  lum <- 0.2126 * r + 0.7152 * g + 0.0722 * b
  # near-black linework stays black; everything else is lifted toward white
  grey <- ifelse(lum < keep_dark, lum, lift + (1 - lift) * lum)
  acc <- matrix(FALSE, W, H)
  for (hr in accent_hues)
    acc <- acc | (sat >= min_sat & (if (hr[1] <= hr[2]) hue >= hr[1] & hue <= hr[2]
                                    else hue >= hr[1] | hue <= hr[2]))
  if (!is.null(accent_mask)) acc <- acc | accent_mask
  ac <- grDevices::col2rgb(accent_col)[, 1] / 255
  # blend toward the accent by how strongly the pixel carried its colour, so anti-aliased
  # edges fade into white rather than ringing
  wgt <- pmin(1, pmax(sat, 1 - lum) / max(min_sat, 1e-6))
  out <- lapply(1:3, function(k) {
    v <- grey
    v[acc] <- (wgt * ac[k] + (1 - wgt) * 1)[acc]
    v
  })
  for (k in 1:3) a[k, , ] <- as.raw(round(255 * pmin(1, pmax(0, out[[k]]))))
  magick::image_read(a)
}

#' The house log ticks: short black ticks OUTSIDE the data, one size everywhere (every log axis
#' carries them).
logticks_paper <- function(sides = "bl")
  ggplot2::annotation_logticks(sides = sides, colour = "black", linewidth = 0.3,
                               short = grid::unit(1, "pt"), mid = grid::unit(1.8, "pt"),
                               long = grid::unit(2.6, "pt"))

# House chart functions load with the theme, so every builder that sources theme.R -- directly or
# through load_light.R -- has them.
if (file.exists("R/startup/house_plots.R")) source("R/startup/house_plots.R")
