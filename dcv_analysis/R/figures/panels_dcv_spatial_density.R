########################################################################
#### Spatial DCV maps + per-synapse DCV imputation                   ####
########################################################################
# Detection-resolution DCV maps for both datasets (build_banc_vesicle_maps,
# build_fafb_vesicle_maps) plus the FAFB-only per-synapse imputation:
#   1. Per-synapse DCV imputation: give every synapse its parent neuron's soma DCV density,
#      i.e. infer which synapses sit on DCV-rich neurons. Aggregate to neuropil.
#   2. Direct vs inferred neuropil comparison: direct cell-DCV density per neuropil (from the
#      per-vesicle cell-DCV detections) vs the soma-DCV-imputed-onto-synapses estimate. If the
#      soma model is informative, the two neuropil profiles agree.
# The per-neuron binned soma maps (soma_dcv_map_fafb, banc_soma_dcv_map) that the vesicle maps
# replaced are not built.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_dcv_spatial_density.R")
#   build_dcv_spatial_density_panels()

suppressMessages({ library(dplyr); library(ggplot2); library(arrow); library(scales)
                   library(patchwork); library(cowplot) })
if (!exists(".hx_scatter_box")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers

SYN_PATH <- "data/fafb/fafb_783_synapses.parquet"
if (!exists("cell_dcv_path")) source("R/startup/cell_dcv_source.R")
DCV_PATH <- cell_dcv_path()   # the cell DCV detections (R/startup/cell_dcv_source.R)
NP_CACHE <- "data/fafb/fafb_783_neuropil_direct_vs_inferred.csv"


# Absolute row and column sizes are only honoured if every patch has a zero plot margin.
# patchwork gives each patch the default 5.5 pt margin, and a margin is fixed furniture
# that is taken out of the absolute size asked for -- measured, the FAFB map came back
# 0.28 in shorter than the height it is given, which is the same 65%-of-true-height
# squash by another route. Applied with `&` so it reaches wrap_elements and plot_spacer,
# which are not ggplots and cannot be given a theme any other way.
.ZERO_MARGIN <- ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))

# A scale bar, bottom right by default, inside the map. The axes carry no text (raw
# coordinates mean nothing to a reader of an anatomical map), so the bar is the only
# statement of scale -- and it is also the check that the panel has not been warped: if x
# and y ever stop sharing a scale the bar stops matching the anatomy, which is visible
# without measuring anything.
#
# Which bottom corner is free is a property of the view, not of the drawing code -- turning
# the BANC sagittal map through 180 degrees put the brain in the bottom right, and the bar and
# its label would then sit on top of the anatomy. `at` names the corner by hand, and
# naming it by hand is exactly what failed: a rotation changes the answer and nothing forces
# the caller to revisit it, so six panels drew the bar over their own ink. So measure it.
# `at = "auto"` boxes the footprint the bar and label actually occupy in each bottom corner,
# counts occupied bins in each, and takes the emptier. `at = "left"`/`"right"` still override.
# Callers spell the COORDINATE columns differently. `.bin_dcv()` emits `x`/`y`; the vesicle-map
# builders bin separately and their frames carry `mx`/`my` -- bin centres in micrometres -- plus
# `bx`/`by`, and never `x`/`y`. A guard that looked only for `x`/`y` would measure nothing for the
# vesicle maps and fall through to the loud warning on every call, so resolve the pair instead of
# demanding one spelling.
.occ_xy <- function(occ) {
  for (pair in list(c("x", "y"), c("mx", "my"), c("bx", "by"))) {
    if (all(pair %in% names(occ))) return(pair)
  }
  NULL
}

# What `occ` contains is the limit of this whole approach, and it is not obvious from here.
# The frame passed in holds binned detections. The grey neuropil mesh is drawn by a separate
# layer (`.neuropil_layer()`) and is not in it. So "is this corner free?" is answered about
# DCV bins, not about ink -- and on the BANC sagittal view the nerve cord's left tip is mesh
# with almost no detections, so the left corner measures empty and the bar lands on the
# anatomy anyway (checked by opening the rebuilt panel: the label moves from over
# the middle of the cord to over its left tip, clipped at the panel edge -- a different wrong
# place, not a right one). The measurement is now honest about its input; it is still the wrong
# quantity for this view. Placing the bar outside the data range is the fix, with the hazard
# that two views drawn to one scale must keep the same bar.
.free_bottom_corner <- function(occ, xlim, ylim, um) {
  xy <- if (is.null(occ)) NULL else .occ_xy(occ)
  if (is.null(occ) || is.null(xy) || !nrow(occ)) {
    warning(".scale_bar(at = \"auto\") was given no binned data it could read (looked for x/y, ",
            "mx/my, bx/by; got: ", if (is.null(occ)) "NULL" else paste(names(occ), collapse = ", "),
            "), so it FELL BACK to the bottom RIGHT corner -- which is a guess, and may sit on ",
            "top of the anatomy. Pass occupancy = the binned frame, or name the corner with at =.")
    return("right")
  }
  occ <- data.frame(x = occ[[xy[1]]], y = occ[[xy[2]]])
  bw <- um + diff(xlim) * 0.04          # the bar's own run, plus the inset it is drawn at
  # The band must be as tall as the thing being placed (0.14 is too short: the
  # bar assembly reaches higher than that: `.scale_bar()` puts the bar at
  # `y0 = ylim[1] + 0.07 * diff(ylim)` and the plaque on top of it spans to
  # `y0 + 0.115 * diff(ylim)`, i.e. **0.185** above the floor. So the corner test cleared a
  # 14% band while the label and plaque occupied 18.5%, and the anatomy in the 4.5% strip
  # between the two is invisible to it -- which is exactly where the sagittal view's brain
  # sits. Derived from the same constants `.scale_bar()` draws with, so the two cannot drift.
  bh <- diff(ylim) * (0.07 + 0.115)     # floor -> top of the plaque, matching .scale_bar()
  band <- !is.na(occ$y) & occ$y <= ylim[1] + bh
  n_r <- sum(band & !is.na(occ$x) & occ$x >= xlim[2] - bw)
  n_l <- sum(band & !is.na(occ$x) & occ$x <= xlim[1] + bw)
  # A corner is the wrong unit when the anatomy spans the width. In the BANC sagittal view the brain reaches both bottom corners, so "the
  # emptier corner" is still occupied and the bar lands on ink either way -- the helper had
  # no way to say "neither corner will do". It does not have to: the bar only needs a window
  # of its own width somewhere along the bottom band, and the corners are two of the windows,
  # not the only two. Slide a bar-wide window across the band and take the emptiest position.
  # Returns the window's right edge as an x coordinate, or the historical "left"/"right" when
  # a corner really is free, so existing callers and the `at =` override are unaffected.
  if (min(n_l, n_r) == 0) return(if (n_l < n_r) "left" else "right")
  xs <- seq(xlim[1] + bw, xlim[2], length.out = 41)
  occx <- occ$x[band & !is.na(occ$x)]
  counts <- vapply(xs, function(x1) sum(occx > x1 - bw & occx <= x1), numeric(1))
  best <- which.min(counts)
  # If the emptiest window is no better than the emptier corner, keep the corner: the plaque
  # already makes the bar legible there, and a mid-bottom bar reads worse than a corner one
  # when neither is clear. Only move when the window is a real improvement.
  if (counts[best] >= min(n_l, n_r)) return(if (n_l < n_r) "left" else "right")
  # And the bottom may have nothing free anywhere along it. On the BANC frontal view
  # the brain fills the frame corner to corner, so the emptiest bar-wide window along the whole
  # bottom still holds 1832 occupied bins: no x rescues the bar, and the only way off the ink is
  # to leave the bottom. The free space there is above the brain. So measure the top band on
  # identical terms and take it only when it is a real improvement (under half the ink) -- a top
  # bar is unconventional, and swapping convention for a tie is not worth it.
  tband   <- !is.na(occ$y) & occ$y >= ylim[2] - bh
  toccx   <- occ$x[tband & !is.na(occ$x)]
  tcounts <- vapply(xs, function(x1) sum(toccx > x1 - bw & toccx <= x1), numeric(1))
  tbest   <- which.min(tcounts)
  if (tcounts[tbest] < counts[best] / 2) {
    message(sprintf(paste(".scale_bar(at = \"auto\"): the whole bottom band is occupied",
                          "(emptiest window %d bins); placing the bar in the TOP band",
                          "instead (%d bins)."), counts[best], tcounts[tbest]))
    return(structure(xs[tbest], top = TRUE))
  }
  message(sprintf(paste(".scale_bar(at = \"auto\"): both bottom corners occupied (%d left,",
                        "%d right); using the emptiest bar-wide window along the bottom",
                        "instead (%d occupied bins)."), n_l, n_r, counts[best]))
  xs[best]
}

# The mesh is ink too -- the gap `.free_bottom_corner`'s own comment describes.
# `occupancy` carrying only the binned detections would let `at = "auto"` place the bar clear of
# detections and straight onto the grey neuropil outline drawn by `.neuropil_layer()`. To a reader
# that IS "the bar is over the brain": the outline is the anatomy. Three separate attempts to
# measure the overlap from outside the builder all failed on frame -- the detections' own extent
# is not the panel's, and the surface has to be rotated the same way the panel rotates it -- so
# the union is built here, from the very surface and rotation the layer draws, in the panel's own
# coordinates. Vertex counts are tiny beside the bin count, so this costs nothing.
.occ_with_mesh <- function(d, surf, rot) {
  if (is.null(surf)) return(d)
  sv <- t(rot[1:3, 1:3] %*% t(nat::xyzmatrix(surf)))
  rbind(data.frame(mx = d$mx, my = d$my),
        data.frame(mx = sv[, 1], my = sv[, 2]))
}

.scale_bar <- function(xlim, ylim, um, colour = "grey15", at = c("auto", "right", "left"),
                       occupancy = NULL) {
  # NB match.arg recovers its choices from the formal, so `at` must reach it as the bare
  # symbol -- wrapping it in a null-default expression makes match.arg fail to find them.
  if (is.null(at)) at <- "auto"
  if (!is.numeric(at)) at <- match.arg(at)
  if (at == "auto") at <- .free_bottom_corner(occupancy, xlim, ylim, um)
  # `.free_bottom_corner()` may now answer with an x COORDINATE (the right edge of the emptiest
  # bar-wide window) rather than a corner name, for views whose anatomy occupies both corners.
  x1 <- if (is.numeric(at)) at
        else if (at == "right") xlim[2] - diff(xlim) * 0.04
        else xlim[1] + diff(xlim) * 0.04 + um
  # `.free_bottom_corner()` may flag a top-band placement (see there). The plaque runs from
  # y0 - 0.035 to y0 + 0.115, so anchoring on the ceiling at 0.155 down leaves the plaque's top
  # 0.04 inside the frame -- the same clearance the floor placement gets.
  y0 <- if (isTRUE(attr(at, "top"))) ylim[2] - diff(ylim) * 0.155
        else ylim[1] + diff(ylim) * 0.07
  # Which half of the frame the bar sits in decides which end the label hangs from (see the
  # annotate() below). Measured on the bar's centre, not its right edge, so a bar straddling
  # the midline is judged by where it actually is.
  lab_left <- (x1 - um / 2) < mean(xlim)
  # A plaque, because on most of these maps neither bottom corner is free. Choosing the emptier
  # corner (above) helps the sagittal views, where the anatomy really does sit to one side, but
  # the brain maps fill their whole frame: there is no empty corner to move to, and the grey15
  # bar would be drawn over dark magma tiles it could not be told apart from. So the bar and its
  # label sit on a semi-opaque white patch. White works over both ends of the ramp -- magma
  # runs dark-to-bright, so a light bar would vanish at the bright end exactly as a dark one
  # vanishes at the dark end, and only a plaque is safe at both. It is drawn first so it lies
  # under the bar; alpha keeps the tiles it covers legible as context.
  padx <- diff(xlim) * 0.015
  list(
    ggplot2::annotate("rect",
                      xmin = x1 - um - padx, xmax = x1 + padx,
                      ymin = y0 - diff(ylim) * 0.035, ymax = y0 + diff(ylim) * 0.115,
                      fill = "white", alpha = 0.72, colour = NA),
    ggplot2::annotate("segment", x = x1 - um, xend = x1, y = y0, yend = y0,
                      colour = colour, linewidth = 0.6, lineend = "butt"),
    # Anchor the label to the bar end that faces the panel interior, rather than centring it
    # . Centred on the bar, the text overflows both ends whenever "200 µm" is wider
    # than `um` in data units -- which it is on any map zoomed out far enough -- and against the
    # left edge that overflow is clipped, because `coord_equal(expand = FALSE)` clips by default.
    # `soma_dcv_vesicle_map_banc_side_counts_main` read ")0 µm", the 2 cut off at x = 0, while
    # its draft asset looked fine: the `_main` render strips the subtitle, so the canvas is a
    # quarter the height and the same label sits in a different place. Growing the text inward
    # cannot push a label off an edge it is not already crossing, so this is safe for the other
    # maps that draw through here; it only ever moves the text by um/2, always away from the edge.
    ggplot2::annotate("text", x = if (lab_left) x1 - um else x1, hjust = if (lab_left) 0 else 1,
                      # Scale-bar label: journal floor is 7 pt drawn. size= is mm and the
                      # panel is placed at 0.625, so 2.3 would draw at 4.1 pt.
                      # label above the bar with a clear gap, at the 6 pt text step (at
                      # 8 pt the bar ran through the "0 µm" of its own label)
                      y = y0 + diff(ylim) * 0.03,
                      label = paste0(um, "\u00a0\u00b5m"), vjust = -0.35,
                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = colour))
}


# ---- Neuropil silhouette -------------------------------------------------------------
# Drawn with nat.ggplot::geom_neuron(), the same call the anatomy renderings use, so the
# neuropil in a map and the neuropil in a mesh figure are the same object drawn the same
# way rather than two independent approximations. Returns a layer list (polygons, their
# own fill scale, and a ggnewscale reset) to be added before the tiles.
#
# `rot` must be 4x4 or 4x3: ggplot2_neuron_path.mesh3d() takes `rotation_matrix[, 1:3]`
# and then drops a fourth column from the result, so a 3x3 matrix errors.
.neuropil_layer <- function(surf, rot = NULL, colour = "grey72", alpha = 0.8) {
  if (is.null(surf) || !requireNamespace("nat.ggplot", quietly = TRUE)) return(NULL)
  lay <- nat.ggplot::geom_neuron(x = surf, rotation_matrix = rot, cols = colour, alpha = alpha)
  # Rasterise the surface. banc.surf is 249,933 vertices / 499,992 faces, and every map panel
  # drawing all of them as vector polygons is what makes these renders take tens
  # of minutes to hours each and bloated the PDFs. It is a flat grey silhouette behind the
  # data; there is nothing in it an illustrator would edit face-by-face. Same fix, and the
  # same reasoning, as the cluster-mesh panels, where it took a PDF from 387 MB to 3 MB.
  # Only the GEOM is rasterised; the fill scale below stays a scale.
  if (requireNamespace("ggrastr", quietly = TRUE)) lay[[1]] <- ggrastr::rasterise(lay[[1]], dpi = 300)
  # geom_neuron colours its polygons by depth through a fill scale, which lands a stray
  # "Z" colour bar in nanometres beside the panel. The surface here is one flat grey, so
  # the scale carries no information -- keep the scale, drop its guide.
  lay[[2]] <- ggplot2::scale_fill_gradient(low = colour, high = colour, guide = "none")
  lay
}

# ---- Map views: one parameterised position source per anatomical view ----------------
# FAFB is brain-only, so its single view is the brain. BANC covers the whole CNS and has
# NO cell-DCV model, so its two views are brain and nerve cord -- which is what the BANC
# supplement contrasts, in place of supplement-1's cell-model vs soma-model pair.
#
# BANC positions come from `banc.dcv.all`, every DCV-scored neuron, not the annotated
# subset `banc.dcv`: a map needs a position and a score and nothing else, and restricting
# to annotated neurons puts a false hole in the left optic lobe (see banc_load_meta.R).
#
# Every view returns microns -- positions, neuropil surface and framing alike. The two
# datasets arrive in different units (BANC `pos_*_nm` in nanometres, FAFB `soma_x/soma_y`
# in 4 nm VOXELS) and both surfaces in nanometres, so the conversion has to happen here,
# once, or the map's only statement of scale would be in whichever unit came last.
.um <- function(s) { nat::xyzmatrix(s) <- nat::xyzmatrix(s) / 1000; s }


# ---- Panel 2: BANC whole-CNS soma DCV map, brain + nerve cord to scale (Fig 2E) -------
# The BANC counterpart of the FAFB map above, and built from the same `dcv_binned_map()`
# machinery so the two read as one kind of plot; binning also removes the overplotting of
# ~117k translucent dots.
#
# To scale means one micron is the same number of inches in both halves and in both axes.
# Relative patchwork widths do not give it (measured: the brain came out squashed to 65% of
# its true height). Both halves are sized in absolute inches from a single um-per-inch
# scale, in one flat patchwork -- no nesting, so nothing between the sizes asked for and the
# sizes drawn. Bin width and colour limits are shared for the same reason.
# The shared colour bar, drawn by hand rather than harvested from a ggplot guide box.
#
# Harvesting `cowplot::get_plot_component(g, "guide-box-bottom")` into a
# `wrap_elements(full = )` goes wrong in two silent ways:
#   * the guide box measured 4.26 in wide whatever `legend.key.width` said -- it carries
#     null-width columns that expand to whatever cell they land in -- so on the 4 in FAFB
#     panel the title is pushed off the left edge and reads "ma DCV density".
#   * `get_legend()` had already returned the empty top-position zeroGrob once under
#     ggplot2 4.0, which is how the bar went missing from this panel altogether.
# Drawing the bar as an ordinary ggplot removes both failure modes: nothing can expand, the
# title sits above the bar where its length cannot collide with anything, and being a real
# ggplot it takes the zero plot margin from `& .ZERO_MARGIN` like every other patch.
#
# `frac` is the bar's share of the panel width, capped so a wide panel does not get a
# comically long bar and a narrow one still gets a readable stretch of colour.
# This is the same construction as `colour_bar()` in assemble_manuscript.R.
#' `text_scale` exists because this plot is used two ways. On supplement-2 it is composed into a
#' strip and shrunk again by PANEL_SCALE, which is what the sizes below are tuned for. On S14 the
#' assembler drops it into the patchwork raw -- not through panel() -- so it is never scaled, and
#' its title drew at ~12 pt beside tile labels at ~5 pt: the largest text on the page belonged to
#' a colour key. That caller passes
#' text_scale = PANEL_SCALE so both uses land at the same drawn size.
# ---------------------------------------------------------------------------
# Two colour domains for the same map
# ---------------------------------------------------------------------------
# "spatial density maps should move to the percentile domain. But let's also keep count based
# versions in case we prefer those."
#
# Percentile is the primary asset and count is written beside it with a `_counts` suffix, so the
# choice stays editorial and neither has to be rebuilt to compare them.
#
# The percentile is taken over occupied bins of this map only. That is the whole point: a bin at
# the 90th percentile is then the same colour in FAFB and in BANC, whose detection counts per bin
# are not on the same scale (different volumes, different detectors, different neuron sets). The
# count version keeps log10 detections per bin, which is the quantity a reader who wants absolute
# numbers actually needs -- and which the percentile deliberately throws away.
# geom_raster, not geom_tile: one anti-aliased rectangle per bin leaves thin white seams between
# tiles. The
# bins are a regular grid of side bw_um, so one raster draws them with no seams. `bw_um` stays in
# the signature for callers; the raster infers the cell size from the grid.
.map_fill_layers <- function(d, mode, bw_um, lims) {
  if (mode == "pct")
    list(ggplot2::geom_raster(data = d, ggplot2::aes(mx, my, fill = pct), interpolate = FALSE),
         dcv_pct_fill(name = "detections per bin (percentile)", na.value = NA,
                      guide = ggplot2::guide_colourbar(
                        theme = ggplot2::theme(
                          legend.key.width  = grid::unit(DCV_MAP_KEY_W, "in"),
                          legend.key.height = grid::unit(DCV_MAP_KEY_H, "in")))))
  else
    list(ggplot2::geom_raster(data = d, ggplot2::aes(mx, my, fill = log10(n)), interpolate = FALSE),
         ggplot2::scale_fill_viridis_c(option = "magma", direction = 1,
                                       begin = DCV_MAP_PAL_BEGIN, end = DCV_MAP_PAL_END,
                                       limits = lims, oob = scales::squish,
                                       n.breaks = DCV_MAP_KEY_BREAKS,
                                       guide = ggplot2::guide_colourbar(
                                         theme = ggplot2::theme(
                                           legend.key.width  = grid::unit(DCV_MAP_KEY_W, "in"),
                                           legend.key.height = grid::unit(DCV_MAP_KEY_H, "in"))),
                                       name = expression(log[10] * " detections per bin")))
}

#' @param pct_ref optional numeric vector of the DATASET's own densities. When supplied the bar
#'   is ticked in percentile rather than in raw density: the domain of every DCV colour key is
#'   the within-dataset percentile, not raw density.
#'   The ramp is untouched: the tiles it decodes are rendered against log10 density and
#'   relabelling could not change them -- so the ticks are placed at each round percentile's
#'   TRUE position on that ramp. That keeps the key faithful to a non-linear mapping instead of
#'   pretending the bar is linear in percentile, and it is why this takes the dataset's values
#'   rather than just a pair of limits. Without it the key is in raw density, and the visible
#'   cost is real: on figure S14 the fourteen drawn cell types all sit in one decade near the
#'   bright end, so a raw-density bar spends half its length on a range containing no data and
#'   every tile reads the same colour.
#' @param begin,end magma window, so the bar stops where the renders it decodes stop (DCV_TILE_RAMP).
.dcv_legend_plot <- function(limits, width_in = 4, title = "cell body DCV density", text_scale = 1,
                             pct_ref = NULL, begin = 0, end = 1) {
  lo <- log10(limits[[1]]); hi <- log10(limits[[2]])
  frac <- min(0.55, 2.4 / width_in)
  x0 <- 0.5 - frac / 2
  n <- 256
  bar <- data.frame(x = seq(x0, x0 + frac, length.out = n), y = 0.50,
                    v = seq(lo, hi, length.out = n))
  if (!is.null(pct_ref)) {
    v <- pct_ref[is.finite(pct_ref) & pct_ref > 0]
    if (length(v) < 50) {
      warning(".dcv_legend_plot: only ", length(v), " usable values in `pct_ref` -- the bar ",
              "falls back to RAW DENSITY ticks, which a DCV key must not use (its domain is the within-dataset percentile). Say so ",
              "in the legend or supply the dataset's densities.", call. = FALSE)
      pct_ref <- NULL
    } else {
      pcts <- c(1, 5, 25, 50, 75, 95, 99)
      # quantile(log10()), as the limits are taken: log10(quantile()) interpolates differently and
      # lands just past a limit, which dropped the end tick. The tolerance is the sidecar's rounding.
      at   <- stats::quantile(log10(v), pcts / 100, names = FALSE)
      keep <- is.finite(at) & at >= lo - 1e-6 & at <= hi + 1e-6
      if (!all(keep)) warning(".dcv_legend_plot: percentile tick(s) ", paste(pcts[!keep], collapse = ", "),
                              " fall outside the color limits and are DROPPED, so `pct_ref` is not ",
                              "the population the limits were taken from.", call. = FALSE)
      pcts <- pcts[keep]; at <- at[keep]
      tick <- data.frame(x = x0 + (at - lo) / (hi - lo) * frac, y = 0.32,
                         lab = paste0(pcts, if (length(pcts)) "" else ""))
    }
  }
  if (is.null(pct_ref)) {
    br <- scales::breaks_log(n = 4)(unname(limits))
    br <- br[br >= limits[[1]] & br <= limits[[2]]]
    tick <- data.frame(x = x0 + (log10(br) - lo) / (hi - lo) * frac, y = 0.32,
                       lab = .hx_log_labels(br))   # plain decimals, never 1e-3 (house notation)
  }
  # constants belong in geom params, never inside aes() (ggplot2 4.0 rejects them)
  ggplot() +
    geom_tile(data = bar, aes(x = x, y = y, fill = v), height = 0.22, width = frac / n * 1.05) +
    viridis::scale_fill_viridis(option = "magma", direction = 1, begin = begin, end = end,
                                limits = c(lo, hi), guide = "none") +
    annotate("rect", xmin = x0, xmax = x0 + frac, ymin = 0.39, ymax = 0.61,
             fill = NA, colour = "grey45", linewidth = 0.25) +
    # Sized to survive composition. This legend is a hand-built sub-plot dropped into a narrow
    # strip beneath the map, so its text is shrunk twice -- once by the strip's height and
    # again by PANEL_SCALE. At 2.5/3.0 the tick labels came out illegible on supplement-2,
    # beside panel (a)'s native ggplot colourbar on the same page, which is drawn at full
    # size. Two colourbars on one page should be readable at the same distance.
    # house ladder: ticks and title at the 6 pt text step; text_scale as before for composed use
    geom_text(data = tick, aes(x = x, y = y, label = lab), size = pt_size(HOUSE_PT$text) * text_scale, vjust = 1,
              family = "Helvetica", colour = "black") +
    annotate("text", x = 0.5, y = 0.72, label = title, size = pt_size(HOUSE_PT$text) * text_scale, vjust = 0,
             family = "Helvetica", colour = "black") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void()
}


# ---- FAFB per-vesicle detection maps (figure 1, supplement 1) ------------------------
# The supplement-1 contrast: where the cell-model detector places its 142.5M vesicles
# against where the soma-model detector places its 21.1M, each from the per-detection
# feather, binned exactly (arrow aggregation, floor-division bins -- no sampling) and
# coloured by log10 detections per bin, magma so dark is high. These are maps of
# detector output, not of annotated neurons: every detection counts, which is the point --
# the cell model fills the neuropil, the soma model draws the soma rind, and that
# difference is the two models' definitions made visible.
#
# Views mirror supplement-2's pairs: frontal (x against dorsal-up -y) and dorsal
# (x against -z, anterior up). FAFB feather coordinates are FAFB14 nanometres; the cell
# feather stores x/y/z as strings and is cast in-query.
#' Detection-resolution vesicle maps for BANC.
#'
#' BANC has per-vesicle coordinates:
#' data/derived/dcv_appearance/banc_dcv_vesicle_features.parquet, 51,456,929 detections with x/y/z in
#' BANC-space nanometres (the same frame as bancr::banc.surf). So the BANC map is drawn from
#' the vesicles themselves, like FAFB's, not from a per-neuron aggregate.
#'
#' Maximal projection, not a sum: each 2D bin takes the maximum count over slabs
#' along the viewing axis rather than the total. A sum projection makes the map a
#' thickness map -- the middle of the volume is deepest, so it always wins -- whereas the
#' max reports the densest slab actually encountered, which is what a reader takes a
#' projection to mean.
# The maps read every vesicle of the pinned soma export (no NP carve-out):
# O2 script build_soma_map_tables_v2.py, one row per vesicle, x/y/z BANC-space nm. Counts in
# data/derived/dcv_appearance/soma_dcv_map.json.
BANC_VES_PARQ <- "data/derived/dcv_appearance/banc_soma_dcv_map_v2.parquet"

#' Bin 51M detections into a 2D projection under an arbitrary rotation.
#'
#' The BANC view matrices are not axis permutations (front is
#' [0.999,-0.032,-0.018; 0.014,-0.132,0.991; -0.034,-0.991,-0.132]), so binning on raw
#' x/y/z -- which is valid for FAFB's sign-flip views -- projects the volume onto the
#' wrong plane and draws a sliver. The rotated coordinates are computed as explicit
#' linear combinations inside the arrow query, which keeps the work out of R memory.
#' @param clip_nm optional bounding box in rotated nanometre coordinates -- a list with any
#'   of `h`, `v`, `d`, each a length-2 range -- applied before binning. The nerve-cord view
#'   needs it: that panel is framed on the VNC surface, and a frame applied after projection
#'   cannot exclude brain detections that project into the cord's frame, nor say how many
#'   detections the panel actually shows. The box is the VNC surface's own projected extent,
#'   so the selection is a property of the anatomy, stated in the panel's subtitle. NULL
#'   (the default, used by the whole-CNS views) filters nothing.
#'
#' The result carries `attr(, "n_kept")`: the number of detections that survived the clip --
#' summed over the 3D bins before the projection collapses them, so it is a true detection
#' count, not a sum of per-bin maxima.
#' Binned detection counts, cached under data/derived/dcv_appearance/vesicle_map_bins_<key>.rds.
#'
#' `expr` is evaluated only on a miss (lazy argument), so a hit skips the arrow scan entirely.
#' The cache carries the `n_kept` attribute the BANC builder reads. A hit is announced, because
#' a rebuilt map that silently reused outdated bins would be a quiet fallback -- the key includes model, view and bin width, so staleness can only come from the
#' detection export itself changing, in which case pass `force = TRUE`.
# =============================================================================
# The detection-map palette window -- and its direction trap.
# -----------------------------------------------------------------------------
# House convention: DCV density is magma, bright = high. With
# `direction = -1`, viridis takes the sub-range [begin, end] of magma and reverses it, so
#
#     low data  -> magma(end)      <- the light end of the colormap
#     high data -> magma(begin)    <- the dark end
#
# magma(1) is near-white cream; magma(0) is near-black. So lowering `end` does not desaturate
# anything -- it deletes the pale values and drags the low end of the data up into the purples,
# making the map darker, not less saturated.
#
# So: the lever for "less saturated" is a wide window with a high `end`, not a low one. Low-
# density bins draw pale, hotspots draw near-black, and the gradation between them is visible.
#
# One window for every detection map, FAFB and BANC alike, so the two datasets cannot drift
# apart: they agree by construction.
DCV_MAP_PAL_BEGIN <- 0.04
DCV_MAP_PAL_END   <- 0.92
# Colour-bar geometry, shared for the same reason: the colour bars are small relative to the
# neuroanatomy. 0.78 in is the narrowest width at which the three tick labels at the house text
# size do not collide, and a sixth of the narrowest panel (2.7-4.6 in) it sits in.
DCV_MAP_KEY_W   <- 0.78
DCV_MAP_KEY_H   <- 0.075
# 11 pt. 6 pt was authored against the house
# 11 pt base and then multiplied by PANEL_SCALE 0.625, so the key drew at ~3.4 pt on the page --
# measured, and undecodable -- across seven panels (figure 1 c/d/e and S1 e-h) while every other
# panel on those pages authors at 8-11. The bar's size is unchanged, so the "key much smaller
# relative to the neuroanatomy" still holds; only its text is legible now.
# 11 -> the house text step: 11 authored printed at 6.9 pt, off the ladder.
DCV_MAP_KEY_TXT <- pt_theme(HOUSE_PT$text)
# At 0.42 in the four default breaks ran into each other ("2.53.03.54.0"). The answer is fewer
# Breaks, not a wider bar: the bar is small relative to the anatomy, so
# spending width back on tick labels would undo the item. Three breaks read cleanly at 0.42 in.
DCV_MAP_KEY_BREAKS <- 3
# Frame padding around the neuropil outline, as a fraction of each axis range.
DCV_MAP_FRAME_PAD <- 0.01
# =============================================================================

#' Colour limits that put half the occupied bins on each side of the palette midpoint.
#'
#' Why a rule and not a number: a hand-tuned clip per map (2nd-to-max for the cell model, 10th-to-99.9th for the
#' soma maps, 10th-to-99.5th for BANC) is arbitrary and the numbers were
#' picked by eye, one report at a time. That is how the light end kept being deleted while the
#' real cause sat in the limits: the FAFB cell map runs from the 2nd percentile (0.95, which is
#' empty rind) to the maximum (4.50, a single hot bin), while the neuropil itself lives at
#' 3.4-4.3. The palette would be spent almost entirely on ground the data does not occupy, so
#' 87% of bins landed in the top half of the scale and the brain drew as a flat dark mass.
#'
#' The rule: take the high end at `hi_q` (a hot outlier must not set the top), then place the
#' low end so the median bin sits exactly at the palette midpoint. Colour then varies across
#' the bulk of the neuropil, which is the structure the map exists to show. Floored at the 1st
#' percentile so a very tight distribution cannot invert the limits.
#'
#' Applied to all seven detection maps this lands every one of them at 50/50, and it corrects
#' maps that are too pale (e.g. 11% of bins above the midpoint) as well as ones that are too saturated.
#' One rule, seven maps, no per-map magic numbers.
.map_limits <- function(x, hi_q = 0.999) {
  hi <- stats::quantile(x, hi_q, na.rm = TRUE)
  md <- stats::median(x, na.rm = TRUE)
  lo <- max(2 * md - hi, stats::quantile(x, 0.01, na.rm = TRUE))
  if (!is.finite(lo) || lo >= hi) lo <- stats::quantile(x, 0.01, na.rm = TRUE)
  unname(c(lo, hi))
}

.vesicle_map_bin_file <- function(key) file.path("data", "derived", "dcv_appearance", paste0("vesicle_map_bins_", key, ".rds"))
.vesicle_map_bins <- function(key, force, expr) {
  f <- .vesicle_map_bin_file(key)
  if (!force && file.exists(f)) {
    message("  bins from cache ", f, " (force = TRUE rebins)")
    return(readRDS(f))
  }
  d <- expr
  dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
  saveRDS(d, f)
  message("  wrote ", f)
  d
}

.proj_bins <- function(src, rot, bw_nm, projection = "max", clip_nm = NULL) {
  r <- rot[1:3, 1:3]
  d <- src %>%
    dplyr::mutate(xn = as.numeric(x), yn = as.numeric(y), zn = as.numeric(z)) %>%
    dplyr::mutate(hh = xn * !!r[1, 1] + yn * !!r[1, 2] + zn * !!r[1, 3],
                  vv = xn * !!r[2, 1] + yn * !!r[2, 2] + zn * !!r[2, 3],
                  dd = xn * !!r[3, 1] + yn * !!r[3, 2] + zn * !!r[3, 3])
  if (!is.null(clip_nm$h)) d <- d %>% dplyr::filter(hh >= !!clip_nm$h[1], hh <= !!clip_nm$h[2])
  if (!is.null(clip_nm$v)) d <- d %>% dplyr::filter(vv >= !!clip_nm$v[1], vv <= !!clip_nm$v[2])
  if (!is.null(clip_nm$d)) d <- d %>% dplyr::filter(dd >= !!clip_nm$d[1], dd <= !!clip_nm$d[2])
  d <- d %>%
    dplyr::mutate(bx = floor(hh / !!bw_nm), by = floor(vv / !!bw_nm),
                  bz = floor(dd / !!bw_nm)) %>%
    dplyr::count(bx, by, bz) %>% dplyr::collect()
  agg <- if (projection == "max") max else sum
  out <- d %>% dplyr::group_by(bx, by) %>%
    dplyr::summarise(n = agg(n), .groups = "drop")
  attr(out, "n_kept") <- sum(d$n)
  out
}

# legend_in 0.40, not 0.52. Figure 1 now carries three of these maps and came to
# 9.27 in of a 9 in page. The bar itself is 0.14 in; the rest was padding around it.
#
# NB one shared bar is not available here, and that is a correctness limit rather than a
# layout one: `.map_parts()` defaults `limits` to `quantile(agg$med, c(0.02, 0.995))` computed
# per map, so the FAFB cell-model, FAFB soma-model and BANC soma-model maps are each on their
# own colour scale. A single shared bar holds only for maps coloured by percentile within
# DATASET, a genuinely common scale; forcing one onto these three would state a correspondence
# between colours that does not hold.
# Save widths follow the slots: each view is saved at its own slot / PANEL_SCALE, since one `w`
# for all would draw the narrow-slot map at a fraction of the house scale.
#
# The binned counts are cached (`.vesicle_map_bins()`): binning 51M (BANC) or 142M (FAFB)
# detections is the whole cost of these builders, and every palette or width change would be
# re-paying it (45 min for the FAFB pair). The cache is keyed on dataset, model, view and bin
# width, so a change to any of those misses it; `force = TRUE` rebins regardless.
# The default w_side must match the slot the assembler gives the side view: a default narrower
# than the slot draws the anatomy small inside white. The sagittal map is a 3.3:1 landscape
# strip, so a narrow slot gives it a sliver of ink in a square of white. NB w_side is shared with the `vnc_side` view, which is built and
# placed on no page, so that asset widens too -- harmless, and it keeps the two sagittal
# views on one geometry if vnc_side is ever placed.
if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
# The `cns` view below (the BANC twin of figure 1(d), on no page). save_panel() keeps an 11 pt margin round the plot, which the assembler trims off, so
# the view is saved that much wider than its cell (CNS_MAP_W) for its ink to fill the cell. KEY_IN is what h_main needs beyond
# w x aspect for the key (55 pt) once the wider w has paid the margins.
CNS_MAP_MARGIN <- 0.02; CNS_MAP_KEY_IN <- 0.67; CNS_MAP_W <- function() .hx_w(5 / 24 * PAGE_W) + 22 / 72
build_banc_vesicle_maps <- function(bins = 320, w = 3.425 / 0.625, w_side = .hx_w(PAGE_W),
                                    w_cns = CNS_MAP_W(),
                                    legend_in = 0.40, legend = TRUE,
                                    projection = "max", force = FALSE,
                                    views_only = NULL, bar_um_side = 100) {
  # `views_only`: NULL builds every view; S1's redesign rebuilds only "side".
  # `bar_um_side` 100 um for the sagittal map only.
  # w_side full width: the sagittal strip has a row to itself on S1; at 3.3:1 a full-width row
  # draws it 6.85 x ~2.1 in. `w_cns` is the tall whole-CNS view on figure 1's
  # first row (4 columns, 5/24 each; see figure_1() in assemble_manuscript.R).
  # The parquet (830 MB) is O2-only. A view whose bin cache is here does not need it, so the absence is decided per view below.
  parq_here <- file.exists(BANC_VES_PARQ)
  if (!requireNamespace("bancr", quietly = TRUE)) {
    warning("bancr unavailable -- BANC vesicle maps SKIPPED."); return(invisible(NULL))
  }
  surf <- .um(bancr::banc.surf)     # the tiles are in um; the surface must be too
  # The sagittal view is spun 90 degrees into landscape, and this is what makes it placeable.
  # bancr's `side` matrix puts the animal's anterior-posterior axis vertical, so the panel came
  # out 1:3.32 tall -- 11.6 in in a 3.5 in slot, taller than the whole page.
  # The orientation is not fixed: it is set by the rotation matrix,
  # not by the anatomy. The fly CNS's long axis is A-P, so turning it to run left-to-right
  # gives a 3.3:1 wide strip that fits a full-width row at 7.5 x ~2.3 in. The spin is a
  # rotation about the viewing axis, so it changes nothing about which detections are visible
  # or how they project -- only how the result sits on the page.
  #
  # The spin is 270 degrees, not 90:
  # a 90 degree version draws ventral side up:
  # projecting the frontal view's up-vector (the dorsal direction) through the spun side
  # matrix gives screen-up . dorsal = -0.98, i.e. dorsal pointing down the page. A further
  # 180 degrees about the viewing axis puts dorsal up (+0.98). It also reverses the
  # anterior-posterior reading direction, so the brain now sits on the right and the nerve
  # cord on the left; that is inherent to an in-plane rotation of this projection. Anterior
  # left and dorsal up together is a different view -- the animal's other flank -- not a
  # rotation of this one.
  .spin <- function(R, deg) {
    th <- deg * pi / 180
    S <- diag(4); S[1:2, 1:2] <- matrix(c(cos(th), sin(th), -sin(th), cos(th)), 2, 2)
    S %*% R
  }
  # The nerve cord is drawn like the brain -- detection counts per bin. A per-neuron-density
  # map of the cord beside a detection-count map would use one palette for two quantities.
  # The cord view runs through this builder, so the pair shares one grammar -- one quantity, one bin width, one palette rule.
  #
  # Each view carries its own framing surface: the whole-CNS views frame on banc.surf, the
  # nerve-cord view on the VNC neuropil surface. The cord view also passes that surface's
  # projected depth range to .proj_bins as a slab filter, because its in-plane frame alone
  # cannot exclude brain detections that project into the cord's frame near the neck.
  surf_vnc <- .um(bancr::banc_vnc_neuropil.surf)
  views <- list(
    front = list(rot = bancr:::banc_rotation_matrices[["front"]], surf = surf,
                 # full page width for the side view, half-row (`w`) for the others: a
                 # panel's saved width must be its slot / PANEL_SCALE, and the
                 # views occupy different slots.
                 w = w, bar_at = "auto", clip = FALSE,
                 view_line = "Frontal view."),
    side  = list(rot = .spin(bancr:::banc_rotation_matrices[["side"]], 270), surf = surf,
                 # S1(i): see the note above build_fafb_vesicle_maps.
                 w = w_side, bar_at = "auto", clip = FALSE,
                 view_line = "Sagittal view, dorsal up, anterior to the right."),
    # The whole-CNS 'main' view (banc_view 'main'):
    # it is now tall not wide"). bancr's `main` matrix is the standard BANC presentation: brain
    # above, nerve cord below, about 0.74 wide per 1 tall (panels_visceral_control_axis.R:162
    # measured it on the same surface). The stem suffix is `_cns`, not `_main` -- a bare `_main`
    # would collide with the `<stem>_main` asset convention and the assembler would read the
    # draft asset as the stripped one. Same bin width, same palette rule, same scale bar as the
    # other whole-CNS views; `bar_at = "auto"` for the reason the vnc_side note gives.
    # margin + legend_in, so the BANC neuroanatomy is scaled as large as the slot allows: the frame hugs the surface
    # and h_main holds the key's real height, so the anatomy fills the slot's width.
    # the 0.40 in key height took its shortfall out of the map, which then drew at 0.76 of the slot.
    cns   = list(rot = bancr:::banc_rotation_matrices[["main"]], surf = surf,
                 w = w_cns, bar_at = "auto", clip = FALSE, margin = CNS_MAP_MARGIN, legend_in = CNS_MAP_KEY_IN,
                 view_line = "Whole central nervous system, brain above the nerve cord."),
    vnc   = list(rot = bancr:::banc_rotation_matrices[["vnc"]], surf = surf_vnc,
                 w = w, bar_at = "auto", clip = TRUE,
                 view_line = "Nerve cord, ventral view."),
    # The second cord view: "VNC: its current view plus one down its longest axis". It is selected by name, so the
    # view is reachable from every caller.
    # Built, deliberately not placed. figure_S1 is at 8.60 in of 9.00, leaving 0.40 in -- less
    # than a map panel needs, so which panel gives way is a layout decision. Building it makes that a
    # choice between two images instead of between an image and a description of one.
    # `w_side` follows the brain's sagittal view, which occupies the same slot shape; `clip = TRUE`
    # follows the ventral cord view, which frames on the cord surface. The scale-bar corner is not
    # inherited from either -- see below.
    # All four views now use `bar_at = "auto"`. The other three hand-set theirs
    # ("right", "left", "right") and are left alone on the assumption they still render
    # correctly. They did not: on the reassembled figure_S1.png, panels (f) and (h) each drew their
    # 200 um bar over the map in a pale halo box. The six-panel incident at :128-132 never fully
    # cleared, for the same reason it happened -- a corner named once answers a question that the
    # next rotation or reframing changes, and nothing forces the caller back.
    # `bar_at = "auto"`, not "left". I set it to "left" by hand when adding this view and the bar
    # landed on the anatomy -- which is precisely the failure documented at :128-132 above, three
    # Naming the corner by hand fails when a rotation changes the panel's own ink, and a new view is a new rotation,
    # so the corner is chosen from the ink. Let
    # .free_bottom_corner() measure it, which is what it exists for.
    vnc_side = list(rot = bancr:::banc_rotation_matrices[["vnc_side"]], surf = surf_vnc,
                 w = w_side, bar_at = "auto", clip = TRUE,
                 view_line = "Nerve cord, sagittal view, down the long axis."))
  if (parq_here) src <- arrow::open_dataset(BANC_VES_PARQ)
  # One bin width for every view, computed from the volume's own largest axis extent before
  # any rotation. Deriving it per view -- from the x-extent, or even from the larger of the
  # two projected extents -- makes bin size depend on the viewing angle, and both panels are
  # labelled "detections per bin" as though the bins were the same thing. They are not: the
  # frontal map binned at 4.90 um and the sagittal at 1.99, so a side bin held 1/15th the
  # volume and identical biology drew a different colour in each. A physical scale must come
  # from the specimen, not from how it is turned.
  .ext <- apply(nat::xyzmatrix(surf), 2, function(z) diff(range(z)))
  bw_um_fixed <- max(.ext) * 1.1 / bins    # 1.1 matches the 5% margin lim() adds each side
  message(sprintf("  bin width %.2f um, identical across projections (largest volume extent %.0f um / %d bins)",
                  bw_um_fixed, max(.ext), bins))
  for (v in if (is.null(views_only)) names(views) else views_only) {
    cfg <- views[[v]]
    bar_um <- if (v == "side") bar_um_side else 200
    rot <- cfg$rot
    sv <- t(rot[1:3, 1:3] %*% t(nat::xyzmatrix(cfg$surf)))      # already um
    margin_v <- if (is.null(cfg$margin)) 0.05 else cfg$margin
    lim <- function(z) range(z) + c(-1, 1) * diff(range(z)) * margin_v
    fr <- list(xr = lim(sv[, 1]), yr = lim(sv[, 2]))
    # Bin width from the LARGER extent, not from X. Taking it from the x-extent alone made
    # the bin size depend on which way the volume happens to be turned: the BANC surface is
    # 979 um wide in the frontal view but only 397 um in the sagittal one, so the two panels
    # are binned at 4.90 um and 1.99 um. That is wrong twice over.
    #  * comparability: both panels are labelled "detections per bin" on a shared reading,
    #    but a side bin is 1/15th the volume of a frontal bin, so identical biology would draw a
    #    different colour in each. The panels could not honestly be read against each other.
    #  * cost: 3D bin count scales as (1/bw)^3, so a 2.46x finer bin is ~15x more groups to
    #    aggregate and collect -- which is why the sagittal map ran for hours while the
    #    frontal one took minutes.
    # Using the larger of the two extents makes bin width a property of the data rather than
    # of the viewing angle, so every projection is binned at the same physical scale.
    bw_um <- bw_um_fixed; bw_nm <- bw_um * 1000
    # The nerve-cord view clips to its own surface's projected bounding box (in nm) before
    # binning; the whole-CNS views bin everything and frame after. See .proj_bins.
    clip_nm <- if (isTRUE(cfg$clip))
      list(h = fr$xr * 1000, v = fr$yr * 1000, d = lim(sv[, 3]) * 1000) else NULL
    bin_key <- sprintf("banc_soma_v2all1027_%s_bw%.3f_%s", v, bw_um, projection)
    # A clipped view also quotes the whole-CNS total, which only the parquet has.
    if (!parq_here && (force || isTRUE(cfg$clip) || !file.exists(.vesicle_map_bin_file(bin_key)))) {
      warning("build_banc_vesicle_maps: ", BANC_VES_PARQ, " ABSENT and view '", v, "' cannot be drawn from the cache ",
              .vesicle_map_bin_file(bin_key), " alone -- view SKIPPED, not substituted with the per-neuron aggregate.", call. = FALSE)
      next
    }
    d <- .vesicle_map_bins(bin_key, force, .proj_bins(src, rot, bw_nm, projection, clip_nm = clip_nm))
    n_kept <- attr(d, "n_kept")
    # An unclipped view keeps every detection, so its own cache carries the total.
    n_total <- if (isTRUE(cfg$clip)) nrow(src) else n_kept
    d <- d %>%
      dplyr::mutate(mx = (bx + 0.5) * bw_um, my = (by + 0.5) * bw_um) %>%
      dplyr::filter(mx >= fr$xr[1], mx <= fr$xr[2], my >= fr$yr[1], my <= fr$yr[2])
    w_v <- cfg$w
    map_h <- w_v * diff(fr$yr) / diff(fr$xr)
    lims <- .map_limits(log10(d$n), hi_q = 0.995)
    # Percentile of occupied bins, computed once and used by the "pct" mode below.
    d$pct <- dcv_pct(d$n)
    for (.mode in c("pct", "count")) {
    p <- ggplot2::ggplot() +
      .neuropil_layer(cfg$surf, rot) +
      .map_fill_layers(d, .mode, bw_um, lims) +
      # The sagittal view's 270 degree spin puts the brain in the bottom right, so the
      # corner is chosen from the binned data rather than assumed; cfg$bar_at still overrides.
      .scale_bar(fr$xr, fr$yr, bar_um, at = cfg$bar_at,
                 occupancy = .occ_with_mesh(d, cfg$surf, rot)) +
      ggplot2::coord_equal(xlim = fr$xr, ylim = fr$yr, expand = FALSE) +
      ggplot2::theme_void() +
      # `legend` gated (only one scale bar needed between them). Figure 1's
      # map row draws three of these side by side and each carried its own identical bar --
      # the same scale restated three times, and 0.27 in of a page that has none to spare.
      ggplot2::theme(legend.position = if (legend) "bottom" else "none",
                     legend.title.position = "top",
                     # Same shared key geometry as the FAFB maps. Sharing it through the
                     # constants keeps the two builders from drifting apart on palette range.
                     # Dead strip between the anatomy and the key reclaimed for the CNS. Shrinking the colour bar made the anatomy relatively
                     # larger; this makes it absolutely larger, by giving the map the space the
                     # default legend gutter and plot margin hold onto.
                     legend.box.spacing = grid::unit(2, "pt"),
                     legend.margin = ggplot2::margin(0, 0, 0, 0),
                     plot.margin = ggplot2::margin(1, 1, 1, 1),
                     legend.key.height = grid::unit(DCV_MAP_KEY_H, "in"),
                     legend.key.width = grid::unit(DCV_MAP_KEY_W, "in"),
                     legend.title = ggplot2::element_text(size = DCV_MAP_KEY_TXT, hjust = 0.5),
                     legend.text = ggplot2::element_text(size = DCV_MAP_KEY_TXT)) +
      patchwork::plot_annotation(
        title = if (v %in% c("vnc", "vnc_side"))
          "Where BANC cell body dense core vesicle detections lie: the nerve cord"
        else "Where BANC cell body dense core vesicle detections lie",
        subtitle = paste(
          # State the orientation. It is not recoverable from the picture, and the panel
          # would otherwise be drawn ventral side up.
          cfg$view_line,
          if (v %in% c("vnc", "vnc_side"))
            sprintf(paste("The %s detections inside the nerve-cord surface's bounding box",
                          "(of %s CNS-wide), binned at %.1f um and shown as a MAXIMAL projection:"),
                    format(n_kept, big.mark = ","), format(n_total, big.mark = ","), bw_um)
          else
            # Name the export. The per-neuron aggregate totals 61,808,406 against this 51,456,929, and the two do not reconcile
            # per neuron -- they are separate exports, exactly as in FAFB.
            sprintf("All %s BANC cell body detections (v2 export), binned at %.1f um and shown as a MAXIMAL projection:",
                    format(n_total, big.mark = ","), bw_um),
          "each bin takes the densest slab along the viewing axis, not the total, so the map",
          # "Reversed magma" would contradict the
          # clause after it: every fill scale in this file is `direction = 1`, which is standard
          # magma -- dark low, bright high. The palette-window note at :705 has the same
          # half-updated defect (it states "bright = high" and then describes direction = -1
          # behaviour) and is left alone here because it is a historical record of a trap, not a
          # description of the current code.
          "is not simply a thickness map. Magma, bright = high; color range set so the",
          sprintf("10th-99.5th percentile of occupied bins. Scale bar %d um.", bar_um),
          if (v %in% c("vnc", "vnc_side"))
            paste("Same quantity, bin width and palette rule as the frontal brain map, but",
                  "scaled to its own range -- compare structure within a panel, not hue",
                  "between them.")
          else
            paste("BANC per-vesicle coordinates landed in 2026-08; this map is drawn from the",
                  "vesicles themselves rather than from per-neuron aggregates.")))
    h_main <- map_h + (if (legend) (if (is.null(cfg$legend_in)) legend_in else cfg$legend_in) else 0)
    nm <- paste0("soma_dcv_vesicle_map_banc",
                 switch(v, front = "", side = "_side", vnc = "_vnc", vnc_side = "_vnc_side",
                        cns = "_cns"),
                 if (.mode == "count") "_counts" else "")
    save_panel(p, nm, w = w_v, h = h_main + label_block_height(plot_label_text(p), w_v),
               fig = "figure_1", h_main = h_main)
    }
  }
  invisible(NULL)
}

# bins 320 on both map builders (higher resolution);
# the bin cache self-invalidates (key carries the bin width).
# w (frontal maps) is the 4/12 figure-1 slot; w_side (dorsal maps) the half-page S2 slot. See
# the note on build_banc_vesicle_maps.
# w = 7/24 slot: `assemble_manuscript.R` places both front maps -- `cell_dcv_vesicle_map_fafb`
# and `soma_dcv_vesicle_map_fafb` -- at `slot_in = 7/24 * PAGE_W` = 2.00 in, so the contract wants
# 2.00 / 0.625 = 3.20. Saved oversize, a panel does not waste page -- it shrinks text, because
# apparent size is slot/saved, which nothing on the page announces.
#   `w_side` is separate: the side views are placed differently.
# w_side is separate -- the side views are S1's.
# The save width is the lever, not the slot. panel() draws a panel at its saved size times
# PANEL_SCALE and pads the remainder, so a panel saved for a 5/24 slot and dropped into a 6/24
# one draws at 5/24 and leaves 17% of its space white -- which is exactly what "does not fit
# the space it is already in" describes. Saved at the slot's own width it fills it, and
# the anatomy grows without the row changing at all. A panel saved wider than its slot
# overflows it -- the same contract broken from the other side.
build_fafb_vesicle_maps <- function(bins = 320, w = .hx_w(4 / 24 * PAGE_W), w_side = .hx_w(PAGE_W / 2),
                                   legend_in = 0.40, legend = FALSE, legend_front = legend,
                                   bar_below_front = !legend_front, force = FALSE,
                                   views = "side", bar_um_side = 100,
                                   arms = c("cell", "soma")) {
  # `arms` rebuilds one detector model only: O2 holds an older FAFB cell table, so the
  # soma maps are rebuilt there with arms = "soma" and the cell maps are left untouched.
  # `w` = 4/24, figure 1's slot for (d, e) (assemble_manuscript.R `figure_1()`).
  # `legend = FALSE` is the default: neither page draws a FAFB map key (figure 1
  # takes its key from the BANC map (c), S1 from the BANC side map (k)), and build_paper.sh
  # calls this builder bare; a key would push S1 over the page budget.
  # `views` lets a page rebuild only the maps it draws: S1 draws the side views and
  # figure 1 the front ones, and a whole-builder run rewrites both pages' assets.
  # `bar_um_side` 100 um: the side maps are S1's, whose scale bars are 100 um; the frontal ones keep 200 um, which is what figure 1's legend states.
  # `bar_below_front`: at 4/24 the "200 um" label is a quarter of the brain's width
  # and the auto-placed bar lands on the suboesophageal zone -- no bottom corner is free on a
  # frontal brain. With the key gone there is room to extend the frame below the anatomy by a
  # quarter and let `.free_bottom_corner()` find the empty band, so the bar hangs under the brain.
  # `legend_front`: figure 1 now draws the two FAFB frontal maps at 4/24, under the
  # EM strip, where a 1.14 in slot cannot hold the colour-bar title (it would be clipped to
  # "etections per bin (percentile" on both sides. The BANC whole-CNS map beside them carries the
  # one shared key (only one scale bar needed between them), so the frontal
  # maps can drop theirs. The side maps drop theirs too (S1 would draw the same key three
  # times; 2b42258ac).
  surf <- if (requireNamespace("elmr", quietly = TRUE)) .um(elmr::FAFB14.surf) else NULL
  if (is.null(surf)) stop("elmr::FAFB14.surf unavailable -- the maps need the surface frame.")
  rots <- list(front = diag(c(1, -1, 1, 1)),
               side  = rbind(c(1, 0, 0, 0), c(0, 0, -1, 0), c(0, 1, 0, 0), c(0, 0, 0, 1)))
  frame <- function(rot) {
    sv <- t(rot[1:3, 1:3] %*% t(nat::xyzmatrix(surf)))
    lim <- function(v) range(v) + c(-1, 1) * diff(range(v)) * DCV_MAP_FRAME_PAD
    list(xr = lim(sv[, 1]), yr = lim(sv[, 2]))
  }
  models <- c(cell = DCV_PATH,
              # Every vesicle of the pinned soma export (O2 script build_soma_map_tables_v2.py).
              # x/y/z FlyWire nm.
              soma = file.path("data", "fafb", "fafb_783_soma_dcv_map_v2.parquet"))
  for (m in intersect(names(models), arms)) {
    if (!file.exists(models[[m]])) {
      warning("build_fafb_vesicle_maps: ", models[[m]], " ABSENT -- ", m,
              "-model maps SKIPPED, not substituted.")
      next
    }
    # the cell arm follows whichever model is in force; the soma arm is a separate table and
    # is unaffected by the cell detection version.
    src <- if (identical(models[[m]], DCV_PATH)) cell_dcv_open() else
             arrow::open_dataset(models[[m]], format = if (grepl("\\.parquet$", models[[m]])) "parquet" else "feather")
    n_total <- nrow(src)
    for (v in views) {
      fr <- frame(rots[[v]])
      bar_um <- if (v == "side") bar_um_side else 200
      # 0.36: at 0.28 the "2" of "200 um" still sits on the lobe.
      if (v == "front" && bar_below_front) fr$yr[1] <- fr$yr[1] - diff(fr$yr) * 0.36
      bw_um <- diff(fr$xr) / bins            # square bins sized on the x extent
      bw_nm <- bw_um * 1000
      vert <- if (v == "front") "y" else "z"    # arrow cannot branch in-expression
      w_v <- if (v == "front") w else w_side
      leg_v <- if (v == "front") legend_front else legend
      # The model and version go in the cache key: a key of model-name/view/bin-width alone would let a cached
      # `fafb_cell_front_bw3.200.rds` from another detection version answer a call, so the builder would print "bins
      # from cache", draw the wrong bins and write a caption with the wrong detection count. Silent, and
      # the page looks finished. The soma arm is unaffected but is keyed the same way for
      # consistency, so nothing here depends on remembering which arm moved.
      d <- .vesicle_map_bins(sprintf("fafb_%s_%s_bw%.3f_%s", m, v, bw_um,
                                     if (identical(models[[m]], DCV_PATH)) paste0(cell_dcv_version(), "_all1027") else "soma_v2all1027"),
                             force,
                             src %>%
        dplyr::mutate(xn = as.numeric(x), vn = as.numeric(.data[[vert]])) %>%
        dplyr::mutate(bx = floor(xn / !!bw_nm),
                      by = floor(-vn / !!bw_nm)) %>%
        dplyr::count(bx, by) %>% dplyr::collect()) %>%
        dplyr::mutate(mx = (bx + 0.5) * bw_um, my = (by + 0.5) * bw_um) %>%
        dplyr::filter(mx >= fr$xr[1], mx <= fr$xr[2], my >= fr$yr[1], my <= fr$yr[2])
      map_h <- w_v * diff(fr$yr) / diff(fr$xr)
      # One rule for both models (see .map_limits). A per-model clip was the other half
      # of the "too saturated" problem: the cell model ran 2nd-percentile-to-maximum, so an
      # outlier bin set the top and 87% of the neuropil compressed into the upper half of the
      # scale. Widening the palette window alone does not fix that, because the fault is in
      # where the limits sit, not in which colours are available.
      lims <- .map_limits(log10(d$n))
      d$pct <- dcv_pct(d$n)
      for (.mode in c("pct", "count")) {
      p <- ggplot2::ggplot() +
        .neuropil_layer(surf, rots[[v]]) +
        .map_fill_layers(d, .mode, bw_um, lims) +
        .scale_bar(fr$xr, fr$yr, bar_um,
                   occupancy = .occ_with_mesh(d, surf, rots[[v]])) +
        ggplot2::coord_equal(xlim = fr$xr, ylim = fr$yr, expand = FALSE) +
        ggplot2::theme_void() +
        # title above the key: beside it, the fixed panel width clipped it to "g10 ..."
        # `legend` gated -- see the note in build_banc_vesicle_maps; `leg_v` is per view.
        ggplot2::theme(legend.position = if (leg_v) "bottom" else "none",
                       legend.title.position = "top",
                       # Colour bars small relative to the anatomy: it is the anatomy the
                       # reader is meant to look at. Shared between the FAFB and BANC builders through the two
                       # constants so the maps cannot drift apart.
                       # Dead strip between the anatomy and the key reclaimed for the CNS. Shrinking the colour bar made the anatomy relatively
                       # larger; this makes it absolutely larger, by giving the map the space the
                       # default legend gutter and plot margin hold onto.
                       legend.box.spacing = grid::unit(2, "pt"),
                       legend.margin = ggplot2::margin(0, 0, 0, 0),
                       plot.margin = ggplot2::margin(1, 1, 1, 1),
                       legend.key.height = grid::unit(DCV_MAP_KEY_H, "in"),
                       legend.key.width = grid::unit(DCV_MAP_KEY_W, "in"),
                       legend.title = ggplot2::element_text(size = DCV_MAP_KEY_TXT, hjust = 0.5),
                       legend.text = ggplot2::element_text(size = DCV_MAP_KEY_TXT)) +
        patchwork::plot_annotation(
          title = sprintf("Where the FAFB %s-model detector places dense core vesicles", m),
          subtitle = paste(
            if (v == "front") "Frontal (anterior) view." else "Dorsal view, anterior up.",
            # Say which file. The per-neuron aggregate gives a different total
            # for the same quantity (23,515,574 against this 21,139,909) and the two do not
            # reconcile per neuron -- they are separate exports. Naming the source here is what
            # stops a reader taking this number and the Results sentence as one figure.
            # The FILENAME, not just "the per-detection export": there are two FAFB exports with
            # different totals for the same quantity, and a reader must be able to tell which
            # produced this map.
            sprintf("Every one of the %s detections in %s, binned exactly (%.1f um bins) and",
                    format(n_total, big.mark = ","), basename(models[[m]]), bw_um),
            "colored by log10 detections per bin (magma, bright = high; color range",
            # the caption must state the clip the code applies -- the two models differ
            if (m == "cell") paste("from the 2nd percentile of occupied bins to the MAXIMUM, with the",
                                   "palette stopped at magma 0.60 so the bright end is not used)")
            else paste("set so the median occupied bin sits at the palette midpoint, so structure inside the",
                       "neuropil stays visible)"),
            sprintf("over the FAFB neuropil surface. Scale bar %d um.", bar_um),
            if (m == "cell") "The cell model detects across the whole arbor, so it fills the neuropil."
            else "Cell body detections lie inside cell bodies, so they draw the cell body rind."))
      h_main <- map_h + (if (leg_v) legend_in else 0)
      # figure 1's frontal FAFB maps are build_detection_map(), which shares one window; this view has no page.
      if (v == "front") next
      nm <- paste0(m, "_dcv_vesicle_map_fafb", if (v == "side") "_side" else "",
                   if (.mode == "count") "_counts" else "")
      save_panel(p, nm, w = w_v, h = h_main + label_block_height(plot_label_text(p), w_v),
                 fig = "figure_1", h_main = h_main)
      }
    }
  }
  invisible(NULL)
}

#' Figure 1's three maps, one function: (c) BANC whole cell, (d) FAFB soma, (e) FAFB whole cell.
#'
#' Ported from panels_fig1_cell.py, whose whole-cell maps take the maximum over slabs (one
#' bin thick), where a sum over the column would be a thickness map. Whole-cell bins from data/derived/maps/cell_dcv_map_bins.csv
#' (python/process/import_kmd_cell_map_bins.py). The FAFB soma map keeps its own quantity, every vesicle in 2 um columns through
#' the brain, from data/derived/maps/fafb_soma_map_front_bins.csv (python/process/import_fafb_soma_map_bins.py). All three: percentile
#' among that map's own occupied bins through dcv_pct_fill (not the original ramp), no neuropil underlay, the dataset and model
#' named in the dataset's color. `window` gives two maps one frame, so at one saved width they share a scale. The name
#' sits at the frame's left and the bar at its top right, so the page's trim keeps the frame's left and top on both.
#' The original label "detections (percentile)" and its subtitle's count are not carried: see import_kmd_cell_map_bins.py.
.detection_map_bins <- function(dataset, model) {
  if (model == "soma") {
    if (dataset != "fafb") stop("build_detection_map: soma bins are FAFB only; BANC's are build_banc_vesicle_maps()")
    d <- read_csv_robust("data/derived/maps/fafb_soma_map_front_bins.csv")
    return(list(d = d, bin_um = 2, n_detections = sum(d$n), n_bins = nrow(d)))
  }
  bins <- read_csv_robust("data/derived/maps/cell_dcv_map_bins.csv")
  totals <- read_csv_robust("data/derived/maps/cell_dcv_map_totals.csv")
  d <- bins[bins$dataset == dataset, ]
  tot <- totals[totals$dataset == dataset, ]
  if (!nrow(d) || nrow(tot) != 1) stop("build_detection_map: no bins for ", dataset)
  list(d = d, bin_um = tot$bin_um, n_detections = tot$n_detections, n_bins = tot$n_bins_occupied)
}

build_detection_map <- function(dataset = c("fafb", "banc"), model = c("cell", "soma"), slot_in = 4 / 24 * PAGE_W,
                                bar_um = 200, head_um = 75, foot_um = 0, window = NULL, key = FALSE) {
  dataset <- match.arg(dataset); model <- match.arg(model)
  src <- .detection_map_bins(dataset, model)
  d <- src$d
  d$mx <- d$x_um; d$my <- -d$y_um                  # the volume's y runs ventrally; dorsal up
  d$pct <- dcv_pct(d$n)
  b <- src$bin_um
  xr <- if (is.null(window)) range(d$mx) + c(-1, 1) * b else window$xr
  yr <- if (is.null(window)) range(d$my) + c(-1, 1) * b else window$yr
  # A band above the anatomy for the name; the top corners of a frontal view are free.
  yr[2] <- yr[2] + head_um
  # A band below the anatomy, under the nerve cord's tip, for the key's bar.
  yr[1] <- yr[1] - foot_um
  # save_panel() keeps an 11 pt margin round the plot, which the page trims off, so the view is saved that much larger
  # for its ink to fill the slot (as CNS_MAP_W does for build_banc_vesicle_maps()).
  margin_in <- 22 / 72
  w <- .hx_w(slot_in) + margin_in
  h_main <- (w - margin_in) * diff(yr) / diff(xr) + margin_in + if (key) 0.5 else 0   # the key band sits below the frame
  lab <- data.frame(x = xr[1], y = yr[2], label = paste(toupper(dataset), if (model == "soma") "cell body" else model))
  # All three bars sit under the name band at the top right, where a frontal view is free: a brain's optic lobes reach the
  # bottom corners, and BANC's key takes the free corner beside the nerve cord's tip. 25 um in from the frame, clear of the
  # next panel's letter.
  bar_x <- xr[2] - 25
  bar_y <- yr[2] - head_um - 19 + (if (dataset == "banc") 29 else 0)
  bar <- list(
    ggplot2::annotate("segment", x = bar_x - bar_um, xend = bar_x, y = bar_y, yend = bar_y, colour = "grey15", linewidth = 0.5),
    house_text(data = data.frame(x = bar_x, y = bar_y + 18), ggplot2::aes(x, y), label = paste(bar_um, "\u00b5m"),
               hjust = 1, vjust = 0, colour = "grey15"))
  key_guide <- if (key) ggplot2::guide_colourbar(direction = "horizontal", title.position = "top") else "none"
  p <- ggplot2::ggplot() +
    ggplot2::geom_raster(data = d, ggplot2::aes(mx, my, fill = pct), interpolate = FALSE) +
    dcv_pct_fill(name = "detections per bin\n(percentile)", na.value = NA, guide = key_guide) +
    bar +
    # the dataset's own colour, from paper_colours.csv; the name also says it, so colour is not the only channel
    house_text(data = lab, ggplot2::aes(x, y, label = label), hjust = 0, vjust = 1, pt = HOUSE_PT$title,
               fontface = "bold", colour = unname(paper.cols[[dataset]])) +
    ggplot2::coord_equal(xlim = xr, ylim = yr, expand = FALSE) +
    ggplot2::theme_void() +
    # The key sits below the anatomy: at the 5/24 slot a 0.75 in key inside the frame lands on the cord tip.
    ggplot2::theme(legend.position = if (key) "bottom" else "none", legend.justification = "right",
                   legend.direction = "horizontal", legend.margin = ggplot2::margin(0, 0, 0, 0),
                   # a horizontal colorbar is 5 key widths long, so this is a bar of 1.2 in saved, 0.75 in drawn
                   legend.key.height = grid::unit(DCV_MAP_KEY_H, "in"), legend.key.width = grid::unit(1.2 / 5, "in"),
                   legend.title = ggplot2::element_text(size = DCV_MAP_KEY_TXT, hjust = 0),
                   legend.text = ggplot2::element_text(size = DCV_MAP_KEY_TXT),
                   plot.margin = ggplot2::margin(1, 1, 1, 1)) +
    patchwork::plot_annotation(
      title = sprintf("%s DCV detections, %s", if (model == "cell") "Whole-cell" else "Soma", toupper(dataset)),
      subtitle = if (model == "cell")
        sprintf(paste("Frontal view, maximal projection. %s detections (v2 export), each counted once at its widest",
                      "section, in %.2f um cubes; each pixel takes the densest cube along the viewing axis. %s occupied",
                      "bins, colored by their percentile among this map's own occupied bins. Scale bar %d um."),
                format(src$n_detections, big.mark = ","), b, format(src$n_bins, big.mark = ","), bar_um)
      else
        sprintf(paste("Frontal view. %s detections (v2 export), each counted once at its largest section, in %.1f um",
                      "columns through the whole brain. %s occupied bins, colored by their percentile among this map's own",
                      "occupied bins. Scale bar %d um. Cell body detections lie inside cell bodies, so they draw the cell body rind."),
                format(src$n_detections, big.mark = ","), b, format(src$n_bins, big.mark = ","), bar_um))
  save_panel(p, paste0(model, "_dcv_vesicle_map_", dataset), w = w, h = h_main + label_block_height(plot_label_text(p), w),
             fig = "figure_1", h_main = h_main)
  invisible(p)
}

#' Figure 1's three maps, then the BANC/FAFB parity table any analysis drawn for both datasets writes.
build_figure1_maps <- function() {
  # (d, e): one window, the union of both models' bins, one slot, so one scale.
  fafb <- lapply(c("soma", "cell"), function(m) .detection_map_bins("fafb", m))
  win <- list(xr = range(unlist(lapply(fafb, function(s) s$d$x_um))) + c(-2.6, 2.6),
              yr = range(-unlist(lapply(fafb, function(s) s$d$y_um))) + c(-2.6, 2.6))
  build_detection_map("fafb", "soma", slot_in = FIG1_FAFB_MAP_SLOT, window = win)
  build_detection_map("fafb", "cell", slot_in = FIG1_FAFB_MAP_SLOT, window = win)
  # (c): as large as the band's height allows, with its own key.
  build_detection_map("banc", "cell", slot_in = FIG1_BANC_MAP_SLOT, head_um = 90, foot_um = 0, key = TRUE)   # key below the frame now, so no foot band
  totals <- read_csv_robust("data/derived/maps/cell_dcv_map_totals.csv")
  parity <- rbind(
    data.frame(item = "detections counted", fafb = totals$n_detections[totals$dataset == "fafb"],
               banc = totals$n_detections[totals$dataset == "banc"], difference = "dataset size"),
    data.frame(item = "bin (um)", fafb = totals$bin_um[totals$dataset == "fafb"], banc = totals$bin_um[totals$dataset == "banc"],
               difference = "320 bins over each dataset's x extent, so 6% apart; a common bin needs a new pass over the exports on O2"),
    data.frame(item = "projection", fafb = "max over one-bin slabs", banc = "max over one-bin slabs", difference = "none"),
    data.frame(item = "per detection", fafb = "is_rep (widest section)", banc = "is_rep (widest section)", difference = "none"),
    data.frame(item = "color", fafb = "dcv_pct, this map's occupied bins", banc = "dcv_pct, this map's occupied bins", difference = "none"),
    data.frame(item = "population", fafb = "whole export, brain", banc = "whole export, brain + cord",
               difference = "brain-only volume; maps show where detections fall, not a matched-type comparison"))
  utils::write.table(parity, "figures/figure_1/links/cell_dcv_vesicle_map_parity.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
  invisible(parity)
}
# (d, e) as large as feasible, closing the white space between b and d: 5/24 each
# each, paid for by (c) 6/24 -> 5/24 (30 of the page's 144 columns), so the top band is set by the schematic (a).
FIG1_FAFB_MAP_SLOT <- 5 / 24 * PAGE_W
# (c) fills its whole 30/144 cell.
# At 1.30 it drew 1.16 x 1.88 in; at the full cell it draws 1.29 x 2.05 in, inside the band the schematic (a) sets (2.06 in)
# and the cell's width less the letter gutter (1.32 in), so no other panel and no row height changes.
# The key's "100" must end inside the page margin:
# 0.04 in from the page's right edge. Saved 6 pt short of the cell, so the ink stops 6 pt inside the page edge.
FIG1_BANC_MAP_SLOT <- 30 / 144 * PAGE_W - 6 / 72

# ---- direct vs inferred neuropil aggregation ----------------------------------------
compute_neuropil_direct_vs_inferred <- function(force = FALSE) {
  if (!force && file.exists(NP_CACHE))
    return(readr::read_csv(NP_CACHE, show_col_types = FALSE))
  # Direct: cell-DCV detections per neuropil (per-vesicle). The cell-DCV feather uses
  # side-suffixed names (ME_R, SMP_L) while the synapse table uses unsided (ME, SMP), so
  # strip the trailing _L/_R to make the vocabularies match; drop non-neuropil space.
  message("Aggregating cell-DCV detections per neuropil ...")
  # Detections carry no `neuropil` column: the per-detection label lives in the group_id -> neuropil map
  # (python/process/assign_cell_dcv_v2_neuropil.py), one row per detection, so counting it IS the per-neuropil count.
  .src_np <- if ("neuropil" %in% names(cell_dcv_open()$schema)) cell_dcv_open() else {
    message("  v2: per-neuropil counts from the group_id -> neuropil map (", CELL_DCV_V2_NEUROPIL, ")")
    cell_dcv_neuropil() }
  direct <- .src_np %>%
    dplyr::filter(!is.na(neuropil)) %>%
    dplyr::group_by(neuropil) %>% dplyr::summarise(n_dcv = dplyr::n()) %>% dplyr::collect() %>%
    dplyr::mutate(neuropil = sub("_(L|R)$", "", neuropil)) %>%
    dplyr::filter(neuropil != "outside_neuropil") %>%
    dplyr::group_by(neuropil) %>% dplyr::summarise(n_dcv = sum(n_dcv), .groups = "drop")

  # Inferred: every synapse gets its PRE neuron's soma DCV density; sum + count per neuropil.
  message("Imputing soma DCV density onto synapses and aggregating per neuropil ...")
  dens_lu <- fafb.meta %>% dplyr::mutate(pre = as.character(root_783)) %>%
    dplyr::filter(!is.na(soma_dcv_density)) %>% dplyr::select(pre, soma_dcv_density)
  syn <- arrow::open_dataset(pinned_input(SYN_PATH)) %>%
    dplyr::filter(!is.na(neuropil), prepost == 0L) %>%          # presynapses (release sites)
    dplyr::select(neuropil, pre) %>% dplyr::collect() %>%
    dplyr::mutate(pre = as.character(pre), neuropil = sub("_(L|R)$", "", neuropil)) %>%
    dplyr::filter(neuropil != "outside_neuropil") %>%
    dplyr::left_join(dens_lu, by = "pre")
  inferred <- syn %>% dplyr::group_by(neuropil) %>%
    dplyr::summarise(n_pre = dplyr::n(),
                     imputed_dcv = sum(soma_dcv_density, na.rm = TRUE),
                     mean_soma_dcv = mean(soma_dcv_density, na.rm = TRUE), .groups = "drop")

  np <- direct %>% dplyr::full_join(inferred, by = "neuropil") %>%
    dplyr::filter(!is.na(neuropil), neuropil != "") %>%
    # direct density = cell-DCV per presynapse (both localise to the same neuropil tissue);
    # inferred density = mean parent soma DCV density of the neuropil's presynapses.
    dplyr::mutate(direct_density = ifelse(n_pre > 0, n_dcv / n_pre, NA_real_),
                  inferred_density = mean_soma_dcv) %>%
    dplyr::filter(!is.na(direct_density), !is.na(inferred_density), n_pre >= 200, n_dcv >= 50)
  readr::write_csv(np, NP_CACHE)
  message("wrote ", NP_CACHE, " (", nrow(np), " neuropils)")
  np
}

#' The BANC table (Figure 1M includes VNC neuropils, on BANC data). Built on O2 by
#' O2 script banc_neuropil_direct_vs_inferred.py, because both inputs live there (the pinned whole-cell export,
#' the BANC synapse table). Same quantities as compute_neuropil_direct_vs_inferred(), same filter, plus `region`
#' (the majority synapse region of each neuropil), which is how nerve-cord neuropils are picked out.
NP_CACHE_BANC <- "data/banc/banc_888_neuropil_direct_vs_inferred.csv"
load_neuropil_direct_vs_inferred_banc <- function() {
  if (!file.exists(NP_CACHE_BANC)) {
    warning("load_neuropil_direct_vs_inferred_banc: ", NP_CACHE_BANC, " ABSENT -- the BANC Figure 1(M) panel is ",
            "NOT built. Run O2 script banc_neuropil_direct_vs_inferred.py on O2.", call. = FALSE)
    return(NULL)
  }
  np <- readr::read_csv(NP_CACHE_BANC, show_col_types = FALSE)
  np %>% dplyr::filter(is.finite(direct_density), is.finite(inferred_density), direct_density > 0,
                       n_pre >= NP_MIN_PRE_BANC, n_dcv >= 50)
}
# Presynapse floor: six small cord subdivisions (AMNp, LNp_T1-T3, ANm,
# NTct_UTct_T1; 917-41,718 presynaptic sites, many detections labelled by the nearest-mesh fallback) sat 13-56x
# above the fit, cause unresolved. One rule for every BANC neuropil: >= 50,000 sites. The
# next smallest is ame (52,288). Not applied to FAFB, which counts presynapses differently (10x smaller numbers).
NP_MIN_PRE_BANC <- 50000L

#' Groups the reader is asked to pick out: the SEZ and the optic neuropils, each in its own colour. Showing
#' them in colour
#' them here in another colour is sufficient"*, so this is a highlight and deliberately not an
#' enrichment test -- no statistic is computed per group and none should be quoted from it.
#'
#' the SEZ, not GNG alone:
#' colour the SEZ neuropils which include the GNG"*).
#'
#' Membership is a deliberate choice and it differs from the ontology; do not "correct" it back.
#' VFB's subesophageal zone (FBbt_00051068) lists as parts only the gnathal ganglion (GNG), saddle
#' (sad), prow (PRW) and antennal mechanosensory and motor centre (AMMC); the flange (FLA) and
#' cantle (can) are periesophageal and sit outside the SEZ there; the panel follows the
#' *"I assert that FLA and CAN go into SEZ"*. That is the grouping used here, and it is a
#' deliberate departure from FBbt, recorded so a future reader checking against the ontology does
#' not quietly drop two neuropils.
#'
#' It is not a cosmetic difference. FLA is the second-highest neuropil on this panel by direct
#' density and PRW the fifth, while GNG is 21st of 41, sad 25th and AMMC 27th. So the six-member
#' group reaches the high end and the four-member one does not, which is the point: "they are
#' enriched on the high end" is about. The group is still split rather than uniformly high, and the
#' panel shows that directly: no statistic is computed per group, because only the colouring is asked for, so they
#' be visible ("just showing them here in another color is sufficient").
NP_OPTIC <- c("ME", "LO", "LOP", "AME")
NP_SEZ   <- c("GNG", "SAD", "PRW", "AMMC", "FLA", "CAN")

#' The neuropils panel (i) names: the six with the largest |residual| from the
#' log-log fit, every optic and MB neuropil, and the lowest / highest imputed density. Plotting only.
.hx_np_named <- function(np, fit, n_resid = 6) {
  r <- abs(stats::resid(fit)); keep <- order(r, decreasing = TRUE)[seq_len(min(n_resid, length(r)))]
  keep <- union(keep, which(np$neuropil %in% NP_OPTIC | grepl("^MB_", np$neuropil)))
  keep <- union(keep, c(which.min(np$inferred_density), which.max(np$inferred_density)))
  np[sort(keep), , drop = FALSE]
}

panel_neuropil_direct_vs_inferred <- function(np, dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset); DS <- toupper(dataset)
  reg <- if ("region" %in% names(np)) np$region else rep("", nrow(np))
  # Nerve cord (BANC): a neuropil whose synapses are mostly in the ventral nerve cord.
  is_vnc <- grepl("nerve_cord|^vnc$", reg, ignore.case = TRUE)
  # House region names, written out ("optic lobe", "nerve cord"), in a stacked key in the empty
  # bottom-right corner (a one-line key across the ~1.5 in panel had clipped "nerve cord"). "SEZ" stays (asked: "GNG"): the group
  # is six SEZ neuropils of which GNG is one. The olive/green pair is the house region palette (paper_colours.csv),
  # shared paper-wide, so it is not re-coloured here.
  other <- if (dataset == "banc") "central brain" else "other"
  np$np_grp <- ifelse(np$neuropil %in% NP_OPTIC | grepl("optic", reg), "optic lobe",
                      ifelse(np$neuropil %in% NP_SEZ, "SEZ", ifelse(is_vnc, "nerve cord", other)))
  np$np_grp <- factor(np$np_grp, levels = c(other, "SEZ", "optic lobe", "nerve cord"))
  # BANC: the central-brain red of the region palette, not the dataset colour.
  grp_cols <- stats::setNames(c(unname(paper.cols[[if (dataset == "banc") "central_brain" else dataset]]), unname(paper.cols[["SEZ"]]),
                                unname(paper.cols[["optic_lobe"]]), unname(paper.cols[["vnc"]])),
                              c(other, "SEZ", "optic lobe", "nerve cord"))
  grp_cols <- grp_cols[names(grp_cols) %in% as.character(unique(np$np_grp))]
  fit <- lm(log10(direct_density) ~ log10(inferred_density), data = np)
  r2 <- summary(fit)$r.squared
  rho <- cor(np$direct_density, np$inferred_density, method = "spearman")
  # Label every point. Labelling only the top 10 by inferred density made the
  # panel unreadable in the way that matters: the reader can see that the relationship holds but
  # not which neuropils sit off it, and the off-diagonal ones are the whole interest. With ~%d
  # neuropils this is a legible number of labels provided repel is given room and overlaps are
  # not silently dropped -- hence max.overlaps = Inf, which is the setting that actually
  # guarantees every label is drawn.
  # Invisible repel obstacles along the fit line (so no name, e.g. "WTct_UTct_T2", sits on it): ggrepel keeps
  # labels off every point in its data, and a point with an empty label draws nothing.
  .xs <- 10 ^ seq(min(log10(np$inferred_density)), max(log10(np$inferred_density)), length.out = 40)
  .line_obst <- data.frame(neuropil = "", inferred_density = .xs,
                           direct_density = 10 ^ stats::predict(fit, data.frame(inferred_density = .xs)))
  .lab_dat <- dplyr::filter(.hx_np_named(np, fit), !(dataset == "banc" & neuropil %in% c("MB_CA", "MB_VL")))
  .lab_dat <- dplyr::bind_rows(dplyr::select(.lab_dat, neuropil, inferred_density, direct_density),
                               dplyr::select(dplyr::filter(np, !neuropil %in% .lab_dat$neuropil), inferred_density, direct_density) |>
                                 dplyr::mutate(neuropil = ""),
                               .line_obst)
  .xr <- range(np$inferred_density)
  # ...and a block of them over the statistics note in the top-left corner (npc 0-0.62 x 0.82-1), placed in data units
  # from the view this panel sets: x the coord limits plus their 5% expansion, y 0.22 below (the key) and 0.45 above (the note,
  # clear of the highest points -- at 0.3 its white ground hid ame's and HTct's points).
  .xl <- log10(c(.xr[1] / 1.12, .xr[2] * 1.35)); .xl <- .xl + c(-0.05, 0.05) * diff(.xl)   # right: room for PRW / ame
  .yl <- log10(range(np$direct_density)); .yl <- .yl + c(-0.22, 0.45) * diff(.yl)
  # the obstacle block covers the note's full width and reaches below its second line (the note's first line runs
  # to ~0.7 npc), so no name sits on the "n = 54" line
  .note_obst <- expand.grid(fx = seq(0, 0.72, length.out = 16), fy = seq(0.8, 1, length.out = 6))
  .lab_dat <- dplyr::bind_rows(.lab_dat, data.frame(neuropil = "",
                                                    inferred_density = 10 ^ (.xl[1] + .note_obst$fx * diff(.xl)),
                                                    direct_density = 10 ^ (.yl[1] + .note_obst$fy * diff(.yl))))
  # Hand offsets for the crowded top cluster (BANC). ggrepel alone, at any force, seed or
  # headroom tried (six variants rendered), left HTct_UTct_T3 on MB_ML, MB_PED on PB and WTct_UTct_T2 on PRW: ten names
  # share the top third of a 1.65 in box with the statistics note. Each name starts at its point plus this offset (log10
  # decades, x then y) and repel then separates what remains; a name not listed starts on its point.
  # Lop pushed right off the y axis line
  .np_off <- if (dataset == "banc") list(LOP = c(0.12, 0.03), AME = c(0.15, 0.07), HTct_UTct_T3 = c(0.15, 0.21), MB_ML = c(-0.08, 0.13),
                                         MB_PED = c(-0.02, -0.16), WTct_UTct_T2 = c(0.17, 0.06), PRW = c(0.09, -0.02),
                                         PB = c(0.07, -0.08)) else list()
  .lab_dat$nx <- vapply(.lab_dat$neuropil, function(n) if (n %in% names(.np_off)) .np_off[[n]][1] else 0, 0)
  .lab_dat$ny <- vapply(.lab_dat$neuropil, function(n) if (n %in% names(.np_off)) .np_off[[n]][2] else 0, 0)
  p <- ggplot(np, aes(inferred_density, direct_density)) +
    # soma-DCV references on x: the BANC DCV-rich threshold and the 50th / 99th percentiles of
    # scored neurons; coord_cartesian below keeps a line outside the neuropil range from stretching the axis
    { if (dataset == "banc") .hx_soma_refs(x = "banc") else .hx_soma_refs(x = "fafb") } +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = house_col("ink"), fill = house_col("context"), alpha = 0.35, linewidth = 0.6) +
    # Colour from `paper_colours.csv` only -- `optic_lobe` and `GNG` are both already region keys,
    # so no hex is typed here and nothing new had to be added to the palette.
    # Region colours from the palette:
    # the settings/ colour specs, inc. region ..."): SEZ and optic neuropils in their region keys,
    # every other neuropil in the FAFB colour -- this is a FAFB-only panel.
    geom_point(aes(colour = np_grp), alpha = 0.8, size = 1.6, stroke = 0) +
    scale_colour_manual(values = grp_cols, guide = "none") +
    # Region colours keyed as coloured words:
    # the panel). Words, not swatches: a legend row has no height to take here (see the note below).
    # BANC: "central brain" is too long for one line beside the other three words, so the key takes two rows.
    # Stacked, right-aligned, in the empty bottom-right corner below the fit (a two-row key at the top would be
    # clipped and crowded: "central brain" above the plot top, "SEZ" on the y axis line).
    lapply(seq_along(grp_cols), function(k)
      # 0.085 npc per line so the stacked words do not touch; widest word ("central brain")
      # at the bottom, where the corner below the fit is emptiest
      # on a white ground: the dashed threshold runs down through this corner and broke the words
      ggplot2::annotate("label", x = I(0.97), y = I(0.02 + 0.085 * (k - 1)), label = names(grp_cols)[k],
                        fill = "white", border.colour = NA, label.padding = grid::unit(0.4, "pt"), label.r = grid::unit(0, "pt"),
                        hjust = 1, vjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                        colour = unname(grp_cols[k]))) +
    # Top-left on two lines, as the rest of the row, in the headroom the y expansion leaves.
    # No statistics on the panel: rho, R-squared and n are in the stats sidecar.
    # No on-panel key, for a measured reason: a bottom legend is clipped:
    # `h_main` is 2.45 in to match the other three panels of this row, the row is sized to its
    # tallest member, and figure 1 already sits at the page cap -- so the legend had nowhere to go
    # and "SEZ"/"optic" are cut by the canvas edge. Visible only by opening the PNG; nothing errors.
    # Height cannot be bought here, so the key goes to the caption instead, which save_panel()
    # strips to the .labs.tsv and which therefore reaches the figure legend. That is the same move
    # the statistics on this panel already make, and it costs no page height. Every point is
    # labelled with its neuropil name, so a reader can see which points carry the colour.
    # ggrepel resolves collisions itself and max.overlaps = Inf guarantees every label is
    # drawn, so raising this is safe; 1.9 drew at 3.4 pt, half the legible floor.
    # 5 pt drawn (the floor): ~50 labels at 8 pt drown the data.
    # max.overlaps finite, 12 rather than Inf. `Inf` guarantees
    # every label is drawn, which is what the note above wanted -- and at this panel's current
    # width that guarantee is the defect: the panel moved into the four-across scatter row, and
    # 41 labels at 5 pt in 1.71 in cannot be placed without collision, so ggrepel drew them on
    # top of each other. Criterion 5 (no overlapping labels) beats "no label is silently
    # dropped" when the two conflict, and the repo already takes that side elsewhere:
    # percentile_layers_h() keeps every line and drops a crowded label, for the same reason.
    # The dropped names are still points, and the subtitle now says so.
    # A named subset (SLP/FLA would fuse, SMP sit on PRW, LH on the
    # band). 41 names at 5 pt do not fit 1.03 in of print, so only the neuropils that carry the reading are
    # named: the six furthest off the fit, the optic and MB neuropils, and the two x extremes. The others stay
    # points; the caption says so.
    # BANC: MB_CA and MB_VL lie on the fit in the cloud and their names ran through it and the statistics; PRW is lifted off the
    # statistics block (read from the PNG).
    # PRW's anchor is its own point: a y * 1.8 lift would move the anchor too, so the
    # name floated with no leader to the point it names. White halo (bg.colour) so a reference line under a name breaks.
    # neuropil names with spaces, not underscores (criterion 13)
    house_labels(data = .lab_dat,
                 aes(label = gsub("_", " ", neuropil), y = direct_density),
                 dense = TRUE, colour = "black", bg.colour = "white", bg.r = 0.12,
                 nudge_x = .lab_dat$nx, nudge_y = .lab_dat$ny,
                 min.segment.length = 0, force = 1, force_pull = 1, box.padding = 0.12, point.padding = 0.1, max.time = 5, max.iter = 1e6, seed = 7,
                 xlim = .xl) +   # log10 units: the whole view (the right-hand names need it)
    # The statistics are off the panel (in the sidecar), not annotated in-plot at the bottom right, and
    # at this width that corner holds data: the render showed "R^2 = 0.45", "Spearman rho =
    # 0.64" and "n = 41 neuropils" printed through the points and through the LOP/LO labels.
    # They go to the caption instead, which save_panel() strips to the .labs.tsv and which
    # therefore reaches the legend -- the same move panel (k) made for its own stats block.
    scale_x_log10(breaks = if (dataset == "fafb") c(0.001, 0.003) else c(0.001, 0.003, 0.01, 0.03, 0.1), labels = .hx_log_labels) +
    # the view is the neuropils' own x range (the reference lines must not widen it), with room each side so the
    # extreme names clear the y axis (e.g. "LOP")
    # the exact view the repel obstacles are placed in (expand = FALSE: .xl/.yl already carry the margins)
    coord_cartesian(xlim = 10 ^ .xl, ylim = 10 ^ .yl, expand = FALSE) +
    scale_y_log10(labels = .hx_log_labels,
                                                              expand = ggplot2::expansion(mult = c(0.22, 0.45))) +   # inert under coord_cartesian(expand = FALSE); the view is .yl
    .hx_logticks() +
    labs(title = paste("Per neuropil, measured whole-cell DCVs per presynapse track parent cell body", if (dataset == "banc") "NP-DCV density" else "DCV density"),
         caption = sprintf("SEZ neuropils (GNG, SAD, PRW, AMMC, FLA, CAN), optic neuropils%s are drawn in their region colors, the rest in the %s color. R² = %.2f; Spearman ρ = %.2f; n = %d neuropils%s. Named: the six neuropils furthest from the fit, the optic and mushroom-body neuropils and the two x extremes; every other neuropil is an unlabeled point. Dashed: the %s; dotted: the 50th and 99th percentiles of scored neurons' cell body %s density.",
                           if (dataset == "banc") " and nerve-cord neuropils" else " (ME, LO, LOP, AME)", DS, r2, rho, nrow(np),
                           if (dataset == "banc") sprintf(" (%d in the nerve cord), each with at least %s presynaptic sites", sum(np$np_grp == "nerve cord"),
                                                          format(NP_MIN_PRE_BANC, big.mark = ",")) else "",
                           if (dataset == "banc") "NP-DCV threshold" else "DCV-rich threshold", if (dataset == "banc") "NP-DCV" else "DCV"),
         subtitle = paste0("Each neuropil: MEASURED whole-cell DCVs per presynapse vs ",
                           if (dataset == "banc") "PARENT CELL BODY NP-DCV density\n(the presynapse-weighted mean cell body NP-DCV density of the neurons " else "PARENT CELL BODY DCV density\n(the presynapse-weighted mean cell body DCV density of the neurons ",
                           "presynaptic there). ",
                           "log-log R² = ", sprintf("%.2f", r2), ", Spearman ρ = ", sprintf("%.2f", rho),
                           "; ", nrow(np), " neuropils. ", DS, "."),
         # The axes are the two models, three orders of magnitude apart in scale, so bare
         # "direct"/"inferred DCV density" read as one broken measurement -- each title names its
         # model. Units stay in the subtitle,
         # which save_panel() strips to the .labs.tsv and so reaches the legend.
         # One line each:
         # two; the words they lose are already in the subtitle, which reaches the legend.
         # "... DCV DENSITY": both axes are densities.
         # "estimated", not "imputed": the x value is an estimate of the
         # neuropil's DCV density from its parent somata, set against the measured value on y.
         # "estimated" -> "parent cell body": beside the y title, "estimated" read as an estimate OF
         # y, which it is not -- the two axes have different units. x is the presynapse-weighted mean of the parent
         # neurons' soma DCV density; the legend says so. (The asset stem keeps "imputed" as an identifier.)
         # the paper-wide unit on line 2 (the asset is 2.56 in wide); y one line, worded as j
         # BANC x is soma NP-DCV density; O2 script banc_neuropil_direct_vs_inferred.py): the threshold is fitted on it
         x = if (dataset == "banc") axis_soma_np_dcv("parent", soma = FALSE) else paste0("parent cell body DCV density\n", UNIT_SOMA_DCV),
         y = "DCVs\u00a0per\u00a0presynapse") +   # no-break spaces: see panels_soma_vs_presyn_dcv.R
    # The shared figure-1 scatter BOX. This panel is the fourth of the
    # g-j row, so it takes this theme as the others do
    # drew at a different size, a different text size and a different shape from its
    # neighbours. theme_fig1_scatter() pins the data region square and identical.
    theme_house(legend = "none") + .hx_scatter_box() + .hx_unit_titles() +
    ggplot2::theme(axis.title.y = ggplot2::element_text(hjust = 0.5))
  attr(p, "stats") <- list(
    title = sprintf("Neuropil direct (cell-DCV) vs inferred (cell-body-imputed) DCV density (%s)", DS),
    lines = c(sprintf("Neuropils: %d", nrow(np)),
              if (dataset == "banc") sprintf("Nerve-cord neuropils: %d", sum(np$np_grp == "nerve cord")),
              cor_ci_lines(log10(np$inferred_density), log10(np$direct_density), "pearson", "log10 direct vs inferred"),
              cor_ci_lines(np$inferred_density, np$direct_density, "spearman", "direct vs inferred"),
              sprintf("log-log lm R^2 = %.3f", r2)),
    table = np %>% dplyr::arrange(dplyr::desc(inferred_density)) %>%
            dplyr::select(neuropil, direct_density, inferred_density, n_dcv, n_pre) %>% head(25))
  p
}

build_dcv_spatial_density_panels <- function() {
  # Everything here goes through save_panel() (theme.R), never a local ggsave wrapper.
  # A local wrapper writes `<name>.png` only, so an old `<name>_main.png` left by an
  # build survives, and `.find_panel()` in assemble_manuscript.R prefers the
  # `_main` file, so an outdated `_main` would keep the assembled figure showing an old
  # map after this panel is rewritten as a
  # binned map. Draft and `_main` must be written together so they cannot diverge.
  save <- function(p, name, w, h, fig = "figure_2", h_main = NULL) {
    save_panel(p, name, w = w, h = h, fig = fig, h_main = h_main)
    st <- attr(p, "stats")   # save_panel does not carry the stats sidecar
    if (!is.null(st))
      write_stat_sidecar(file.path("figures", fig, "links", name), st$title, st$lines, st$table)
  }
  build_figure1_maps()
  # The FAFB and BANC per-neuron soma DCV maps (soma_dcv_map_fafb, banc_soma_dcv_map) are not built: the
  # detection-resolution vesicle maps replace them.
  np <- compute_neuropil_direct_vs_inferred()
  # Name spells out the two metrics compared: direct cell-DCV vs soma-DCV imputed onto synapses.
  # Every point is labelled with its neuropil name, not just the outliers.
  # Saved at the assembler's f1_row4 slot / PANEL_SCALE: (6/24 * PAGE_W - 16/72) / 0.625 = 2.384 in,
  # so the panel draws at the house scale. The panel keeps its 5 pt labels and one-line x-axis.
  # Draft height 8.0: the draft asset is the plot plus its title block, and at this width that block
  # wraps to ~6 in, so a shorter draft leaves the plot a zero-height viewport ("Viewport has zero
  # dimension(s)"). The `_main` asset is h_main and is unaffected; only the draft grows.
  save(panel_neuropil_direct_vs_inferred(np, "fafb"), "cell_dcv_neuropil_direct_vs_soma_imputed_fafb",
       (6 / 24 * PAGE_W - 16 / 72) / 0.625, 8.0, "figure_1",
       h_main = 2.45)   # matches the other three of the g-j row
  # BANC, brain and nerve cord: what Figure 1(M) draws; the FAFB twin above is kept
  # Unplaced by decision: not an orphan, do not delete or place it.
  # Same slot and size as the FAFB panel it replaces.
  npb <- load_neuropil_direct_vs_inferred_banc()
  if (!is.null(npb))
    # (6/24 * PAGE_W - 8/72) / 0.625 = 2.562 in (the f1_row4 slot is wide enough for two-line
    # unit titles); the unplaced FAFB twin above keeps 2.384.
    save(panel_neuropil_direct_vs_inferred(npb, "banc"), "cell_dcv_neuropil_direct_vs_soma_imputed_banc",
         (17 / 72 * PAGE_W - 8 / 72) / 0.625, 8.0, "figure_1", h_main = 2.45)   # 17/72 (h is wider)
  message("Spatial density panels done.")
}
