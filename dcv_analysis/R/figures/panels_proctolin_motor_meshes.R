#!/usr/bin/env Rscript
########################################################################
#### Figure 4d companion: BANC meshes of pharyngeal, neck and wing  ####
#### motor neurons, to set beside the Proctolin-T2A-LexA image      ####
########################################################################
# Meet Zandawala, comment on Figure 4d (2026-11-03): "include EM meshes for these motor neurons next
# to proctolin labelling to show the similarity".
#
# WHICH TYPES, AND WHAT THAT CHOICE CAN CLAIM. No table in this repo says which BANC motor TYPES are
# proctolin-positive (checked 2026-11-03: no `Proc` in `known_peptides` for any motor neuron; the
# transcriptome gives a motor-neuron-wide enrichment, Figure 4c, not types). So the types drawn are the
# DCV-RICH motor cell types (the paper's own cell-type median rule, via .mn_select()) whose
# body_part_effector is pharynx, neck or wing -- the three the driver labels. The panel shows what
# neurons of those body parts look like in EM; it does not assert that each drawn type expresses
# proctolin. Types are CELL types, resolved from the meta, never typed here.
#
# Drawing reuses panels_motor_dcv_anatomy.R (meshes, mesh cache, rotations, stroked rasterised layers).
# Pharynx and wing are cut at the decapitation plane as there; neck motor neurons straddle the neck
# (brain and cord somata) so they are drawn UNCUT in the front view, with brain neuropils and the VNC
# surface as grey context.
#   source("R/startup/load_light.R"); source("R/figures/panels_proctolin_motor_meshes.R")
#   build_proctolin_motor_meshes()
suppressMessages({ library(dplyr); library(ggplot2); library(patchwork) })
if (!exists("save_panel")) source("R/startup/load_light.R")

.PM <- new.env()   # the sibling file's helpers; sys.source so its stand-alone run line stays off
sys.source("R/figures/panels_motor_dcv_anatomy.R", .PM)

PM_PARTS <- c("pharynx", "neck", "wing")
# ONE SCALE FOR THE THREE TILES (S16 review 2026-11-04): each tile was fitted to its own neurons plus its own context
# surface, so pharynx was drawn ~2.8x larger than neck and the neck neurons were a small patch in a whole-brain outline.
# Now every tile has the same window size in nm -- the largest neuron extent over the three in x, and in y as below --
# on that tile's own neurons; the context surfaces are clipped to it. One 100 um bar, on the first tile.
PM_BAR_NM <- 100000
PM_PAD    <- 1.06      # window = neuron extent x this
# THE WINDOW HEIGHT IS NOT SET BY THE WING TAIL (S16 review 2026-11-04). Thin wing processes run ~130 um further
# LATERALLY than the wing arbour, out of the neuropil (bancr's "vnc" view lays the cord on its side: page y is about
# -BANC x, the left-right axis; page x is about -BANC y, so posterior is LEFT, not down); sized to them, the window left the lower ~40% of the pharynx and neck tiles empty.
# The height is now the tallest of the pharynx extent, the neck extent and the wing ARBOUR, where the arbour is
# the wing vertices above their PM_WING_Q quantile in y (the tail is a small share of the vertices).
# The wing window is top-aligned on its neurons, so the tail leaves the frame at the bottom; the lead says so.
PM_WING_Q <- 0.05
# NEURONS DRAWN AS CABLE, NOT DOTS (S16 review 2026-11-04): at the sibling's 9,000 faces, lw 0.06 and 300 dpi, the
# thin neurites broke into separate specks -- decimation leaves a long thin neurite a few far-apart triangles. A
# stroke alone (lw 0.13 tried) still left them dotted, so these tiles decimate less (PM_FACES), stroke a little
# heavier and rasterise at 600 dpi.
PM_FACES <- 30000L
PM_LW    <- 0.10
PM_DPI   <- 600

build_proctolin_motor_meshes <- function(slot_in = PAGE_W) {
  .PM$MN_FACES <- PM_FACES   # read by .PM$.mn_meshes for its decimation target (meshes are streamed, not cached)
  d <- .PM$.mn_select()
  d <- d[d$body_part_effector %in% PM_PARTS, , drop = FALSE]
  if (!nrow(d)) stop("proctolin meshes: no DCV-rich pharynx/neck/wing motor neurons in the meta")
  ms <- .PM$.mn_meshes(as.character(d$banc_root_id))
  ok <- !vapply(ms, is.null, logical(1))
  if (!all(ok)) warning("proctolin meshes: ", sum(!ok), " mesh(es) not fetched, not drawn", call. = FALSE)

  rot_front <- bancr:::banc_rotation_matrices[["front"]]
  rot_vnc   <- bancr:::banc_rotation_matrices[["vnc"]]
  nps  <- bancr::banc_brain_neuropils.surf
  sez  <- subset(nps, intersect(.PM$MN_BRAIN_REGIONS, nps$RegionList))
  vncs <- bancr::banc_vnc_neuropil.surf
  # context and rotation per tile
  spec <- list(pharynx = list(rot = rot_front, surf = list(sez),       cut = "brain"),
               neck    = list(rot = rot_front, surf = list(nps, vncs), cut = "none"),
               wing    = list(rot = rot_vnc,   surf = list(vncs),      cut = "cord"))
  bb <- function(pts) if (is.null(pts) || !nrow(pts)) NULL else
    list(x = range(pts[, 1]), y = range(pts[, 2]), ys = pts[, 2])
  un <- function(a, b) if (is.null(a)) b else if (is.null(b)) a else list(x = range(c(a$x, b$x)), y = range(c(a$y, b$y)))

  tiles <- list(); wins <- list(); info <- list()
  for (p in PM_PARTS) {
    sp <- spec[[p]]
    sel <- which(d$body_part_effector == p & ok)
    cm <- lapply(sel, function(i) {
      z <- ms[[i]]
      if (sp$cut == "none") return(z)
      tryCatch(bancr::banc_decapitate(z, invert = sp$cut == "brain"), error = function(e) NULL)
    })
    keep <- !vapply(cm, is.null, logical(1)); cm <- cm[keep]; sel <- sel[keep]
    # the soma decides the block for pharynx/wing, as in the sibling panel
    if (sp$cut != "none") {
      inblk <- (d$banc_region[sel] %in% "ventral_nerve_cord") == (sp$cut == "cord")
      cm <- cm[inblk]; sel <- sel[inblk]
    }
    # THE WINDOW: this tile's NEURONS only (the common size is set below, after all three are known)
    w <- NULL; ys <- numeric(0)
    for (z in cm) { b <- bb(.PM$.mn_proj(z, sp$rot)); w <- un(w, b); ys <- c(ys, b$ys) }
    # the height this tile needs: its whole extent, except the wing, whose lateral tail is let out of frame
    w$need <- if (p == "wing") c(stats::quantile(ys, PM_WING_Q, names = FALSE), w$y[2]) else w$y
    wins[[p]] <- w
    info[[p]] <- list(cm = cm, sel = sel)
  }
  # one window SIZE (nm) for the three tiles: the largest neuron extent in x and in y, so one nm-per-inch scale
  hx <- max(vapply(wins, function(v) diff(v$x), numeric(1))) * PM_PAD / 2
  hy <- max(vapply(wins, function(v) diff(v$need), numeric(1))) * PM_PAD / 2
  col_of <- function(p) paper_col(paste0(p, "_motor_neuron"), type = "cell_class")
  w_in    <- (slot_in - 8 / 72) / 0.625
  # each tile's drawn width (saved inches): plot.margin 2 pt top/bottom, PM_SIDE_PT a side -- the context surfaces are
  # clipped at the common window, so without a gutter the neck brain and the wing cord touched (review 2026-11-04)
  PM_SIDE_PT <- 9
  tile_w  <- (w_in - 3 * 2 * PM_SIDE_PT / 72) / 3
  nm_per_in <- 2 * hx / tile_w
  lab_lh  <- HOUSE_PT$text * 1.25 / 72 / 0.625      # one label line, saved inches (drawn at 0.625)
  sy_lab  <- 2.4 * lab_lh * nm_per_in               # band for two lines: body part (n), then the DCV-rich types in bold
  for (p in PM_PARTS) {
    v <- wins[[p]]; cx <- mean(v$x); cy <- mean(v$need)
    # pharynx, neck: centred on the neurons. Wing: top-aligned, so only its lateral tail leaves the frame
    win <- list(x = cx + c(-1, 1) * hx,
                y = if (p == "wing") v$y[2] + (PM_PAD - 1) / 2 * diff(v$need) - c(2 * hy, 0) else cy + c(-hy, hy))
    s_  <- info[[p]]$sel
    n <- length(s_)
    types <- sort(unique(as.character(d$cell_type[s_])))
    surf0 <- spec[[p]]$surf[[1]]
    # bar: on the first tile only
    first <- p == PM_PARTS[1]
    # BOTTOM RIGHT since the 2026-11-09 style pass (house scale-bar position; was bottom left)
    bar <- list(x0 = win$x[2] - 0.04 * diff(win$x) - PM_BAR_NM, y = win$y[1] + 0.05 * diff(win$y), label = first, gap = 0.02 * diff(win$y))
    # THE TILE IS DRAWN HERE, NOT BY .mn_tile (S16 review 2026-11-04): that helper takes one context surface and
    # the neck's second (the VNC) was added after it returned, so it sat OVER the orange neurons and washed them
    # out. Every context surface goes down first, then the neurons, then the bar.
    t <- ggplot()
    for (s in spec[[p]]$surf)
      t <- t + ggrastr::rasterise(nat.ggplot::geom_neuron(x = s, cols = c("grey90", "grey78"),
                                  rotation_matrix = spec[[p]]$rot, alpha = 0.12), dpi = 300)
    # the header band is the page's, not the anatomy's: the neck's brain neuropils ran up behind its two label lines
    t <- t + annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[2], ymax = win$y[2] + sy_lab,
                      fill = "white", colour = NA)
    lay <- dcv_stroked_neuron(info[[p]]$cm, spec[[p]]$rot, col_of(p), alpha = 0.95, lw = PM_LW)
    if (is.null(lay)) warning("proctolin meshes: the ", p, " neurons could not be drawn", call. = FALSE)
    else t <- t + ggrastr::rasterise(lay, dpi = PM_DPI)
    if (first)
      t <- t + annotate("segment", x = bar$x0, xend = bar$x0 + PM_BAR_NM, y = bar$y, yend = bar$y,
                        linewidth = 0.4, colour = "grey20") +
        annotate("text", x = bar$x0 + PM_BAR_NM / 2, y = bar$y + bar$gap, label = "100 \u03bcm",   # upright mu
                 size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black", hjust = 0.5, vjust = 0)
    t <- t + coord_equal(clip = "on", xlim = win$x, ylim = c(win$y[1], win$y[2] + sy_lab), expand = FALSE) +
      theme_void() + theme(legend.position = "none")
    # the two-line header: body part, then its types, all DCV-rich, so all in bold black (house marking). LEFT-ALIGNED at
    # the tile's top-left and with no neuron count since the 2026-11-09 style pass (house tile titles; ASB panel rule:
    # no n on panels -- the counts are in the stats sidecar)
    y1 <- win$y[2] + sy_lab; xl <- win$x[1] + 0.02 * diff(win$x)
    t <- t + annotate("text", x = xl, y = y1 - 0.30 * sy_lab, label = p, hjust = 0,
                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black") +
      annotate("text", x = xl, y = y1 - 0.72 * sy_lab, label = paste(types, collapse = ", "), fontface = "bold", hjust = 0,
               size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black")
    tiles[[p]] <- t + theme(plot.margin = margin(2, PM_SIDE_PT, 2, PM_SIDE_PT))
    info[[p]]$win <- win; info[[p]]$types <- types
  }
  message(sprintf("proctolin meshes: one window %.0f x %.0f nm (+ %.0f nm label band); %.0f nm per printed inch",
                  2 * hx, 2 * hy, sy_lab, nm_per_in / 0.625))
  fig <- patchwork::wrap_plots(tiles, nrow = 1)
  h_main <- tile_w * (2 * hy + sy_lab) / (2 * hx) + 2 * 2 / 72
  fig <- fig + patchwork::plot_annotation(
    title = "Motor neurons of the body parts the Proctolin-T2A-LexA driver labels, in BANC EM",
    subtitle = paste("DCV-rich BANC motor cell types whose effector is the pharynx, neck or wing",
                     "(meshes; neurons colored by body part; types named in bold). One scale for the three tiles",
                     "(scale bar, 100 um), each centered on its neurons; in the wing tile, processes that run further laterally leave the frame. Pharynx and wing are cut at y = 325,000 nm so each",
                     "neuron is drawn in the block of its soma; pharynx and neck, front view; wing, nerve-cord view; neck motor neurons",
                     "are uncut, with brain and nerve-cord neuropils in grey. Types are DCV-rich, not shown to express proctolin."),
    theme = theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold"),
                  plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text))))
  save_panel(fig, "cell_dcv_proctolin_motor_meshes_banc", w = w_in, h = h_main + 0.9, fig = "figure_4",
             h_main = h_main)

  st <- "figures/figure_4/links/cell_dcv_proctolin_motor_meshes_banc_stats.txt"
  writeLines(c("BANC meshes of DCV-rich pharynx / neck / wing motor neurons (Figure 4d companion)",
               paste("Date:", format(Sys.time())),
               sprintf("threshold (median banc_soma_dcv_density): %.5g", attr(d, "threshold")),
               unlist(lapply(PM_PARTS, function(p) {
                 s <- info[[p]]$sel
                 c(sprintf("%s: %d neurons drawn, %d types (frame %s nm wide; one frame size for all tiles)", p, length(s),
                           dplyr::n_distinct(d$cell_type[s]), format(round(diff(info[[p]]$win$x)), big.mark = ",")),
                   paste0("  ", sprintf("%s x%d", names(table(d$cell_type[s])), as.integer(table(d$cell_type[s]))), collapse = "; "))
               })),
               "types are DCV-rich (cell-type median rule), NOT shown to express proctolin: no per-type proctolin call exists."), st)
  invisible(fig)
}
if (identical(environment(), globalenv()) && !interactive() && sys.nframe() == 0) invisible(build_proctolin_motor_meshes())
