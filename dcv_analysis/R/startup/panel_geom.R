# PANEL GEOMETRY: where a saved panel's plotting area sits, so row-mates' x axes can be aligned.
# Row-mates' x axes align across the paper.
#
# WHY THIS EXISTS. Pages are composed from pre-rendered, trimmed panel images (assemble_manuscript.R
# panel()), each drawn top-left in its cell, so ggplot/patchwork axis alignment never happens: two
# row-mates with different amounts of material ABOVE their x axis (a taller plot, a key on top, a
# two-line title) put their axes at different heights. The fix needs each image's plot-area box:
#   1. save_panel() records it, measured on the built plot at the saved w x h, in a sidecar
#      `<asset stem>_geom.json` beside each asset it writes (draft and `_main`).
#   2. panel() maps the box into its trimmed image (it measures its own trim offsets).
#   3. row_h() pads row-mates with white canvas ABOVE the ink (never a rescale) so their plot-area
#      bottoms coincide.
# An asset with no sidecar falls back to
# .detect_x_axis(), which finds the house axis line (grey20, thin, long) in the raster.
# Sourced by theme.R (save side) and used by assemble_manuscript.R (read side).

# Every viewport path in the current vpTree, as character vectors from ROOT.
.vp_paths <- function(t, path = character()) {
  if (inherits(t, "vpTree")) {
    here <- c(path, t$parent$name)
    c(list(here), unlist(lapply(t$children, .vp_paths, path = here), recursive = FALSE))
  } else if (inherits(t, "vpList") || inherits(t, "vpStack")) {
    unlist(lapply(t, .vp_paths, path = path), recursive = FALSE)
  } else if (inherits(t, "viewport")) list(c(path, t$name)) else list()
}

#' The plotting-area box of a ggplot / patchwork drawn at w x h inches: the union of its panel
#' viewports (the outer box, for facets), in inches from the image's TOP-LEFT corner, plus whether
#' a bottom axis is drawn (an axis-b viewport taller than 0.5 pt; theme_void renders have none).
#' Measured by drawing on a null PDF device, so it is the built gtable, not an estimate. NULL if
#' the object cannot be drawn or has no panel.
.plot_area_geom <- function(p, w, h) {
  if (!inherits(p, c("ggplot", "patchwork", "gg"))) return(NULL)
  dev0 <- grDevices::dev.cur()
  grDevices::pdf(NULL, width = w, height = h)
  on.exit({ grDevices::dev.off(); if (dev0 > 1) grDevices::dev.set(dev0) }, add = TRUE)
  ok <- tryCatch({ grid::grid.newpage(); print(p, newpage = FALSE); TRUE }, error = function(e) FALSE)
  if (!ok) return(NULL)
  paths <- .vp_paths(grid::current.vpTree())
  leaf <- vapply(paths, function(x) x[length(x)], "")
  box <- function(pp) {
    grid::upViewport(0)
    grid::downViewport(do.call(grid::vpPath, as.list(pp[-1])))
    ll <- grid::deviceLoc(grid::unit(0, "npc"), grid::unit(0, "npc"), valueOnly = TRUE)
    ur <- grid::deviceLoc(grid::unit(1, "npc"), grid::unit(1, "npc"), valueOnly = TRUE)
    c(ll$x, ll$y, ur$x, ur$y)
  }
  pan <- grepl("^panel(-[0-9]+-[0-9]+)?\\.[0-9]", leaf)
  if (!any(pan)) return(NULL)
  b <- do.call(rbind, lapply(paths[pan], box))
  axb <- grepl("^axis-b", leaf)
  ah <- if (any(axb)) vapply(paths[axb], function(pp) { x <- box(pp); x[4] - x[2] }, 0) else 0
  list(w_in = w, h_in = h,
       left = min(b[, 1]), right = max(b[, 3]),        # from the LEFT edge
       top = h - max(b[, 4]), bottom = h - min(b[, 2]),  # from the TOP edge
       n_panels = nrow(unique(round(b, 4))), x_axis = any(ah > 0.5 / 72))
}

#' Write `<stem>_geom.json` for the asset `<stem>.png/pdf`. Never fails a save: a plot that cannot
#' be measured writes no sidecar and says so (the assembler then falls back to the raster detector).
.write_panel_geom <- function(p, stem, w, h) {
  g <- tryCatch(.plot_area_geom(p, w, h), error = function(e) NULL)
  f <- paste0(stem, "_geom.json")
  if (is.null(g)) { message("  NOTE: no plot-area geometry for ", basename(stem), " (not a drawable ggplot)"); return(invisible(NULL)) }
  g$asset <- basename(stem)
  g$units <- "inches; left/right from the left edge, top/bottom from the top edge, at the saved w x h"
  num <- vapply(g, is.numeric, TRUE)
  g[num] <- lapply(g[num], function(v) round(v, 4))
  writeLines(jsonlite::toJSON(g, auto_unbox = TRUE, pretty = TRUE), f)
  invisible(g)
}

#' The sidecar for an asset path, or NULL. `<x>_main.pdf` -> `<x>_main_geom.json`.
.read_panel_geom <- function(asset) {
  f <- paste0(tools::file_path_sans_ext(asset), "_geom.json")
  if (!file.exists(f)) return(NULL)
  tryCatch(jsonlite::fromJSON(f), error = function(e) { warning("panel_geom.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
}

#' Row and column counts of a logical (or 0/1) matrix as doubles, equal to rowSums()/colSums() (the
#' sums are small integers, so the BLAS product is exact). rowSums() on a logical matrix of a 600 dpi
#' panel takes ~0.8 s; this takes ~0.05 s, and the assembler calls it several times per panel.
.row_counts <- function(m) drop(m %*% rep(1, ncol(m)))
.col_counts <- function(m) drop(rep(1, nrow(m)) %*% m)

#' Bounding box of the ink (pixels that differ from the top-left corner, as image_trim() does), in
#' 0-based pixel offsets of the untrimmed image.
.ink_bbox <- function(a) {
  ref <- a[1, 1, ]
  diff <- (a[, , 1] != ref[1]) | (a[, , 2] != ref[2]) | (a[, , 3] != ref[3])
  if (dim(a)[3] >= 4) diff <- diff | (a[, , 4] != ref[4])
  rr <- which(.row_counts(diff) > 0); cc <- which(.col_counts(diff) > 0)
  if (!length(rr)) return(NULL)
  c(top = rr[1] - 1, bottom = rr[length(rr)], left = cc[1] - 1, right = cc[length(cc)])
}

#' The house x-axis line in a raster: the LOWEST horizontal band of grey20 pixels (the axis colour)
#' that is thin (<= 0.02 in), long (>= 12% of the image width -- one facet of several -- and >= 0.35 in) and carries at least one
#' interior TICK hanging below it (house ticks are 3 pt, outside) -- the ticks are what tell an axis from the
#' bottom edge of an inset box or a frame. Returns the band's centre (pixels from the image top,
#' continuous coordinate), or NA. `a` is an H x W x C integer array.
.detect_x_axis <- function(a, dpi) {
  H <- dim(a)[1]; W <- dim(a)[2]
  tol <- 30L
  ax <- abs(a[, , 1] - 51L) <= tol & abs(a[, , 2] - 51L) <= tol & abs(a[, , 3] - 51L) <= tol
  if (dim(a)[3] >= 4) ax <- ax & a[, , 4] > 200L
  need <- max(0.12 * W, 0.35 * dpi)
  cand <- which(.row_counts(ax) >= need)
  if (!length(cand)) return(NA_real_)
  longest <- function(y) {          # start, end of the longest axis-grey run in row y
    r <- rle(ax[y, ]); e <- cumsum(r$lengths); k <- which(r$values)
    if (!length(k)) return(c(0, 0))
    k <- k[which.max(r$lengths[k])]; c(e[k] - r$lengths[k] + 1, e[k])
  }
  runs <- t(vapply(cand, longest, c(0, 0)))
  keep <- (runs[, 2] - runs[, 1] + 1) >= need
  rows <- cand[keep]; runs <- runs[keep, , drop = FALSE]
  if (!length(rows)) return(NA_real_)
  band <- cumsum(c(1, diff(rows) > 1))
  tick_px <- max(2, floor(2 * dpi / 72))         # look 2 pt below the band for tick marks
  for (bi in rev(unique(band))) {                 # lowest band first
    b <- rows[band == bi]
    if (length(b) > max(2, ceiling(0.02 * dpi))) next   # too thick for an axis line
    # the run in the band's middle row (facets put several equal runs in one row; intersecting the
    # rows' longest runs could pick different facets and leave nothing)
    sp <- runs[band == bi, , drop = FALSE]; mid <- ceiling(nrow(sp) / 2); x0 <- sp[mid, 1]; x1 <- sp[mid, 2]
    yb <- max(b); if (yb + tick_px > H || x1 <= x0) next
    below <- ax[(yb + 1):(yb + tick_px), x0:x1, drop = FALSE]
    col_on <- colMeans(below) >= 0.6
    # a tick is SHORT: off again 3-4 pt below the band (a house tick ends ~2.4 pt below it, the tick labels
    # start ~4.6 pt below it; a box's or frame's side runs on through the window)
    y2 <- min(H, yb + floor(3 * dpi / 72)); y3 <- min(H, yb + ceiling(4 * dpi / 72))
    if (y3 > y2) col_on <- col_on & colMeans(ax[y2:y3, x0:x1, drop = FALSE]) < 0.2
    # and INTERIOR: not within 0.02 in of the line's ends, where a frame's corners are
    edge <- ceiling(0.02 * dpi); col_on[c(seq_len(min(edge, length(col_on))),
                                         seq.int(max(1, length(col_on) - edge + 1), length(col_on)))] <- FALSE
    n_ticks <- sum(diff(c(FALSE, col_on)) == 1)
    if (n_ticks >= 1) return(mean(b) - 0.5)
  }
  NA_real_
}
