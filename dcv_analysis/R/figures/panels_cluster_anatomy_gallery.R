########################################################################
#### Supplement-12: every connectivity cluster's anatomy, both datasets ####
########################################################################
# ASB (2026-08-11): "a separate supplement showing the full neuroanatomies for each
# cluster (neurons coloured by cell_type) in both FAFB and BANC."
#
# REBUILT 2026-08-12 (ASB): "supplement-15 is poorly created, poorly laid out. Use
# nat.ggplt, brain mesh should be a mesh object rendered. Only cell types with left and
# right side copies should be shown. Just use FAFB for the brain, and BANC for the VNC."
# And: "Panel a in supplement-7 is good, but that's the sort of image we need in
# supplement-13" -- so this now follows panels_cluster_meshes.R exactly.
#
# What changed, and why each mattered:
#  * MESH OBJECTS, RENDERED. It drew `nat::xyzmatrix()` VERTEX CLOUDS as geom_point -- a
#    scatter of surface points, which reads as noise at panel size and is not a neuron
#    render at all. Now `nat.ggplot::geom_neuron()` on the mesh itself, as supplement-7a does.
#  * L/R-PAIRED TYPES ONLY. A cell type present on one side only cannot show the bilateral
#    symmetry these panels exist to display, and the paper treats between-hemisphere agreement
#    as a filter for reproducibility, so an unpaired type does not belong in a gallery whose
#    point is anatomy.
#  * ONE DATASET PER REGION. Drawing every cluster in both FAFB and BANC doubled the page to
#    say the same thing twice. FAFB is a brain volume and BANC covers the cord, so each
#    region is drawn in the dataset that actually reconstructs it.
#  * RASTERISED mesh layers. Vector meshes produced a 387 MB PDF on the sibling panel; the
#    geometry is rasterised at print resolution and the text stays vector.
#
# Meshes are cached per neuron under data/<ds>/cluster_meshes/ with a file.exists() skip,
# so the first run is slow (hundreds of fetches) and re-runs are minutes.
#
#   source("R/startup/startup.R"); source("R/startup/load_meta.R")
#   source("R/figures/panels_cluster_anatomy_gallery.R")
#   build_cluster_anatomy_gallery()

suppressMessages({ library(dplyr); library(ggplot2); library(patchwork) })

CAG_UMAP <- "data/banc/banc_dcv_connectivity_umap_joint.rds"
# THE TWO CAPS. Showing all members of each cell type and all cell types for the cluster was
# MEASURED, and the caps must STAY -- the constraint is real and it is not mainly compute:
#
#  * SCALE. Uncapped is 1,298 paired cell types and 5,389 member neurons across the 28
#    clusters, against 84 types / 168 neurons now. The largest cluster (C14) alone has 108
#    paired types and 505 members; the SMALLEST (C19) has 9 types.
#  * THE PANEL CANNOT KEY THEM. Member identity is carried by COLOUR ALONE, against a
#    6-colour palette, with the names listed inside the panel one line each. Rendered
#    uncapped, C7 (24 types) clips its own list mid-word at the 13th name and reuses each
#    colour four times, so two neurons drawn identical red are different cell types and the
#    reader has no way to know. C14 would show 16 of 108 names. That is a panel that LIES,
#    and no page budget or render time buys the way out of it.
#  * COMPUTE, secondarily. Measured ~2 s per mesh fetch warm and ~2.7 s per neuron to
#    rasterise: uncapped is ~2.8 h of one-off downloads (+~4.5 GB of cache) and ~4.1 h of
#    RENDER ON EVERY REBUILD, against ~8 min now. A 4-hour panel leaves build_figures().
#
# So do not raise these without changing the DISPLAY first -- see the note above
# build_cluster_anatomy_gallery() for what it would have to become.
# ASB: "show all members of each cell type not one, and all cell types for the
# cluster not just three"). Taken as far as the panel's own encoding allows, and no further.
#
# WHY NOT LITERALLY ALL. Members are keyed by COLOUR, and a cluster can hold 108 paired cell
# types; there is no categorical palette that separates 108 hues, so drawing them all would
# produce a picture in which no member can be identified -- the panel would still render and
# would no longer mean anything. That is the constraint the caps were protecting, and it is an
# encoding limit rather than a fetch budget, so raising the budget does not answer it.
#
# THE HONEST MIDDLE, which is what these values now express: ALL members of the six commonest
# PAIRED types per cluster (1,787 neurons across the gallery), rather than one member of three
# types. Both halves of ASB's ask move in the direction he wanted, and the panel states what it
# drew and what it left out.
# 5 names: row height on this page is set by the LABEL BLOCK, not by the meshes, and at 6
# the page overran the 9.0 in cap. Of the two levers the code allows -- fewer names or a wider grid -- fewer
# names is the one that does not shrink every neuron on the page, and the fifth-commonest type of a
# cluster is the least informative thing on it.
# 30 CLUSTERS, NOT 28 (2026-08-25). The FAFB source switch doubled the DCV-rich set, the
# embedding was rebuilt, and it now finds 30 clusters -- which took this page to 10.05 in
# against the 9.0 in budget at 4 columns and 5 names a tile. Both levers are pulled: a fifth
# column takes the grid from 8 rows to 6, and one fewer name a tile shortens every row's label
# block. `.cag_window()` measures the result and ERRORS rather than clipping, so if the
# narrower cell cannot hold four names the build says so instead of drawing a truncated list.
# (It was `.cag_label_geometry()`, which did the same measurement PER TILE; see the note above
# CAG_WIN_PAD for why per-tile was the defect and what replaced it.)
# NO TYPE CAP (ASB, 2026-08-28: "S11 should show ALL neurons from the clustering analysis of
# figure 6 ... one neuron per side per type"). Every paired cell type in the cluster is drawn.
# What was traded for it is the per-type colour key, which could never have survived ~90 types
# a tile; colour now carries DCV load instead. The commentary above records why the caps existed
# and is kept because the reasoning was sound -- it was the ENCODING that had to change, and it
# has. The ANATOMY_TYPES_PER / ANATOMY_MEMBERS_PER constants are gone rather than set to Inf, so
# nothing can quietly reintroduce a cap by editing a number.
# DCV COUNT, NOT THE PAPER-WIDE PERCENTILE, and this is a DELIBERATE LOCAL EXCEPTION to the house
# colour rule (same colour = same within-dataset percentile everywhere): the colour bar is
# calibrated on the DCV-rich pool, not the whole-paper scale, under which everything looks
# bright, and it shows DCV count rather than density.
#
# WHY IT IS RIGHT HERE, measured rather than asserted. Every neuron on this page is DCV-rich, so
# on a paper-wide percentile they all sit in the top few per cent and the whole gallery comes out
# one bright band -- the scale spends its range on a part of the distribution the page does not
# contain. The part it DOES contain is wide: over the DCV-rich pool the somatic count runs
# 118 - 13,012 in FAFB and 90 - 15,467 in BANC (2nd-98th percentile, n = 7,387 and 12,190),
# against whole-dataset medians of 24 and 184. That is roughly two decades of real variation the
# old encoding discarded.
#
# CHECKED BEFORE SPENDING THE RENDER (2026-09-03), because a break set that piles everything into
# one bin looks exactly like the problem it was meant to fix. Neurons per bin over the DCV-rich
# pool, in the order <=100 / 200 / 400 / 800 / 1600 / 3200 / 6400 / >6400:
#     BANC (n = 12,222):   337 / 795 / 1901 / 3060 / 2961 / 1713 / 771 / 684
#     FAFB (n =  7,407):   122 / 391 / 1289 / 2453 / 1926 /  751 / 245 / 230
# Every colour in the ramp is used, both distributions are smooth and unimodal, and they peak in
# the SAME bins -- which is the empirical half of the argument for sharing one key between the
# datasets. Under the old paper-wide percentile these same neurons occupied one or two bins.
#
# The breaks are a DOUBLING SERIES, so the scale is log-uniform over exactly that range, and it is
# SHARED between the datasets rather than computed per dataset -- defensible only because the two
# pools happen to span nearly the same counts (118-13,012 against 90-15,467); if that stops being
# true the shared scale has to go. The exception is deliberate: do not "restore" the percentile version.
CAG_DCV_BREAKS <- c(0, 100, 200, 400, 800, 1600, 3200, 6400, Inf)   # DCV count per neuron
# every other edge: "0" and "100" sit one narrow bin apart and printed as "0100" (aesthetic pass 2026-11-02)
CAG_DCV_LABS   <- c("0", "", "200", "", "800", "", "3.2k", "", "")   # k notation (house style 2026-10-21)
# The paper's DCV ramp, from theme.R's dcv_ramp() -- STANDARD magma, dark = LOW, yellow = HIGH
# (ASB, 2026-08-28; the old reversed convention is gone paper-wide). The RAMP is still the shared
# one -- only the DOMAIN is local, which is the narrow part of the exception above: direction and
# hue still match every other DCV panel, so a reader is not learning a second colour language.
CAG_DCV_COLS <- dcv_ramp(256)[round(seq(1, 256, length.out = length(CAG_DCV_BREAKS) - 1L))]
CAG_DCV_NA   <- "grey80"   # measured but unscored: shown, not silently dropped
CAG_PTS <- 6000            # mesh vertices kept per neuron for these small panels
# EVERY DEFAULT BELOW IS CALIBRATED FOR A TILE HOLDING HUNDREDS OF NEURONS, AND A TILE HOLDING
# TWO BREAKS THEM ONE AT A TIME (added 2026-09-22, after it did). The count breaks, the face
# budget and the "N types" counts line were each found separately, on separate rebuilds of the
# VNC endocrine gallery, and they are ONE fault: a constant whose justification is "a tile is
# ~2 in wide and draws a mass" stops being true when the tile draws a pair. None of the three
# errors -- the page renders, and reads as a finding rather than as a scale that does not fit.
# So each is now a PARAMETER with its default unchanged (`breaks_in`/`cols_in`, `faces_in`), and
# a caller with few neurons per tile is expected to set all of them. If a fourth constant here
# is ever copied to such a caller, assume it is wrong until it is measured on that pool.
#
# AND THE FACE BUDGET IS THE ONE THAT HAS TO SCALE WITH THE **MESH**, NOT WITH THE TILE. A flat
# cap is a page-memory limit, which is what a tile of hundreds of neurons needs. On a tile of one
# it is a resolution, and a flat cap gives every neuron the same number of faces however big it
# is -- so the largest arbours are drawn faintest. Measured across the VNC endocrine roster, a
# flat 40,000 kept 1.83% to 13.18% of the input meshes, and the two tiles that looked emptiest
# held the two LARGEST neurons. Use `faces_frac_in` for such callers.
#
# FACES KEPT PER NEURON, and this is what makes the uncapped gallery buildable at all.
# The raw meshes carry ~307,000 faces each. Uncapped, a tile draws up to ~300 neurons and the page
# has 30 tiles, so the full build asked ggplot to hold on the order of two BILLION faces -- it was
# killed by the OOM killer after 19 clusters, with no R-level error to read. A tile is ~2 in wide,
# so the neuron is a few hundred pixels of ink; 3,000 faces is already far more than that can
# show. Decimated ONCE per neuron and cached beside the full mesh, which is left intact for every
# other caller.
CAG_MAX_FACES <- 3000L
# 7 columns: the label band must be the labels' own full height, and at 5 columns it does not fit
# at any label count (even a one-line label puts the page at ~9.05 in against the 8.90 cap). More
# COLUMNS is the one way to pay for it that costs the reader nothing they can name (the others are
# fewer TILES or a shorter MESH).
CAG_NCOL <- 7              # grid columns; sets the per-panel cell width below (at 6, 35 clusters made S16 9.6 in)
# Characters per label line, scaled from the 22 that was calibrated for a 5-column tile.
CAG_WRAP <- max(12L, as.integer(round(22 * 5 / CAG_NCOL)))
CAG_CELL_W <- (PAGE_W - 8 / 72) / 0.625 / CAG_NCOL  # inches each panel is saved at (slot less the 8 pt tag gutter)
# THE TILE LABEL SIZE, in one place because TWO things depend on it: the text drawn in
# `.cag_panel()` and the label band `.cag_label_band_in()` computes to hold it. Setting one
# without the other either clips the list or wastes an inch of page.
# 6 pt (ASB: "Cluster text in figure_S14 should be smaller as it is now overlapping"). The
# tiles carry a two-line cluster NAME on top of their type list, and at 8 pt the block outgrew
# the space between neurons.
# Tile caveats collected during the build and reported at the end, so the LEGEND can carry text
# that does not fit on a 1.37 in tile. Reset per build by build_cluster_anatomy_gallery().
.cag_tile_caveats <- list()
CAG_LABEL_PT <- 6
CAG_ROW_MAX <- 4.0         # sanity cap on a computed row height -- past this the panel
                           # design is broken, so ERROR rather than draw it

# ---------------------------------------------------------------------------------------------
# ONE DRAWING WINDOW PER BLOCK -- a BLOCK being the set of tiles that share a surface and a
# rotation (added 2026-09-22, the self-framing-tile sweep; the same fix as
# panels_example_neuron_mesh.R's `.ex_window()` and panels_optic_dcv_rich_anatomy.R:117).
#
# WHAT THIS REPLACED, AND WHY THAT WAS WRONG. Every tile used to end in a bare `coord_equal()`,
# preceded by a PER-TILE top expansion computed by the old `.cag_label_geometry()` from (a) the
# cloud THAT tile happened to draw -- the surface union this cluster's own neurons -- and (b)
# THAT tile's own label count. Both inputs vary from tile to tile, so the axes were fitted
# separately in each one: the SAME neuropil silhouette drew at a different size and in a
# different place in every tile of the page, and a reader comparing two clusters' spatial spread
# was comparing zoom levels. The arithmetic in that function was not wrong -- it is kept below,
# unchanged, in `.cag_label_band_in()`. It was APPLIED PER TILE, which made it a COMPENSATION
# for free axes instead of a removal of them.
#
# Now the union bounding box of the block's surface and of everything every tile in the block
# draws is taken ONCE, padded once, given ONE label band, and handed to every tile of the block
# as explicit `coord_equal(xlim =, ylim =, expand = FALSE)` limits. Tiles in DIFFERENT blocks
# (the FAFB brain and the BANC nerve cord) still frame differently, and should: they are
# different volumes seen through different rotations, so there is no shared scale to hold.
CAG_WIN_PAD <- 0.02   # isotropic pad, as a fraction of the window's longer side

#' Project to the drawing plane, ROTATION BLOCK ONLY.
#'
#' `rot[, 1:3]` is nat.ggplot::geom_neuron()'s own form -- it applies `t(rot[, 1:3] %*% t(xyz))`
#' and so DROPS column 4. Measuring through a translation the renderer ignores would put the
#' window where the ink is not, which is why both of this file's rotation call sites zero
#' `m[1:3, 4]` and why nothing here reinstates it.
.cag_rot_xy <- function(xyz, rot) {
  m <- as.matrix(xyz)[, 1:3, drop = FALSE]
  t(rot[, 1:3] %*% t(m))[, 1:2, drop = FALSE]
}

#' The rotated x/y bounding box of a set of point clouds: c(xmin, xmax, ymin, ymax), or NULL.
#'
#' A 4-vector rather than the points themselves, because the window needs only the extremes and
#' the gallery holds ~1,800 drawn neurons at once -- keeping every vertex to bound them later is
#' tens of megabytes for four numbers.
.cag_bbox <- function(pts_list, rot) {
  xy <- lapply(pts_list, function(p) {
    if (is.null(p)) return(NULL)
    p <- tryCatch(as.matrix(p), error = function(e) NULL)
    if (is.null(p) || !length(p) || !nrow(p) || ncol(p) < 3) return(NULL)
    .cag_rot_xy(p, rot)
  })
  xy <- do.call(rbind, Filter(Negate(is.null), xy))
  if (is.null(xy) || !nrow(xy)) return(NULL)
  bb <- suppressWarnings(c(range(xy[, 1], na.rm = TRUE), range(xy[, 2], na.rm = TRUE)))
  if (!all(is.finite(bb))) NULL else bb
}

#' Union of bounding boxes; NULL entries skipped, NULL returned when there is nothing to union.
.cag_bbox_union <- function(bbs) {
  bbs <- Filter(function(b) !is.null(b) && length(b) == 4L && all(is.finite(b)), bbs)
  if (!length(bbs)) return(NULL)
  m <- do.call(rbind, bbs)
  c(min(m[, 1]), max(m[, 2]), min(m[, 3]), max(m[, 4]))
}

#' How many INCHES the tile's label block occupies, measured down from the drawing area's top.
#'
#' BOUND TO THE vjust IN `.cag_panel()`, AND THE BINDING IS THE WHOLE POINT. The block is one
#' grid::textGrob at y = 1 npc with `vjust = 1.3 + 1.25 * (seq_len(n) - 1)`: the first baseline
#' sits 1.3 line-heights below the top edge, lines are 1.25 apart, and 0.7 is the descender
#' allowance under the last one. `+ 0.10` is the clearance. This is the OLD `.cag_label_geometry()`
#' arithmetic verbatim, KEPT rather than replaced: it is calibrated against a vjust that only a
#' rendered page can check. Change the vjust and this function together, or neither.
.cag_label_band_in <- function(n_labels, tail = 0.7, clear = 0.10) {
  fs_in <- (pt_size(CAG_LABEL_PT) * ggplot2::.pt) / 72   # the label fontsize, in inches
  (1.3 + 1.25 * (max(1L, as.integer(n_labels)) - 1L) + tail) * fs_in + clear
}

#' The shared drawing window for one BLOCK of tiles.
#'
#' `bbs` are the block's tiles' own rotated bounding boxes (`prep$bb`), and `n_labels` is the
#' LARGEST label count in the block -- so the band is a constant number of DATA UNITS within the
#' block, costs the same inches in every tile of it, and cannot bend the scale. A tile with
#' fewer lines simply has more headroom; it does not get a smaller window.
#'
#' STOPS rather than returning an unframed window. A bare `coord_equal()` renders
#' differently-zoomed tiles that look finished, so there is no safe fallback here.
#'
#' The nerve-cord tiles would clip their label lists MID-GLYPH while
#' blank space sat below, because the VNC surface in its rotation is a wide thin strip -- a fixed
#' top expansion bought almost no height, while the label block, drawn from the top in text-line
#' units, ran past the viewport. So the geometry is MEASURED: the block's rotated aspect gives
#' the drawn mesh height, and the band is whatever the label block needs on top of it.
.cag_window <- function(surf, rot, bbs = NULL, n_labels = 1L, what = "block",
                        pad = CAG_WIN_PAD, cell_w = CAG_CELL_W, band_floor = 0.26,
                        label_tail = 0.7, label_clear = 0.10) {
  s_bb <- .cag_bbox(list(tryCatch(nat::xyzmatrix(surf), error = function(e) NULL)), rot)
  if (is.null(s_bb) && !is.null(surf))
    warning("cluster anatomy window (", what, "): the neuropil surface yielded NO readable ",
            "vertices, so the window is taken from the drawn neurons alone and every tile in ",
            "this block is framed tighter than the region it sits in.", call. = FALSE)
  bb <- .cag_bbox_union(c(list(s_bb), as.list(bbs)))
  if (is.null(bb))
    stop("cluster anatomy window (", what, "): nothing measurable -- neither the neuropil ",
         "surface nor any drawn neuron gave a bounding box, so this block's tiles have no ",
         "shared frame. Drawing them on a bare coord_equal() would give each its own zoom and ",
         "still look finished, which is the defect this stops.")
  xr <- bb[1:2]; yr <- bb[3:4]
  # HOW MUCH DID THE NEURONS WIDEN THE SURFACE'S FRAME? The window is the UNION of the surface
  # and everything the block draws (this differs from panels_optic_dcv_rich_anatomy.R, which
  # prefers the surface alone -- cord neurons genuinely leave the VNC neuropil surface, so a
  # surface-only window would clip them). The cost of a union is that ONE neuron with a long
  # process -- an uncut nerve, a reconstruction fragment -- enlarges the window for EVERY tile
  # in the block and draws the anatomy smaller across the whole page. That is invisible on the
  # page, so the ratio is recorded in the sidecar line and shouted past 1.25x.
  grow <- if (is.null(s_bb)) c(NA_real_, NA_real_)
          else c(diff(xr) / diff(s_bb[1:2]), diff(yr) / diff(s_bb[3:4]))
  if (all(is.finite(grow)) && max(grow) > 1.25)
    warning("cluster anatomy window (", what, "): the drawn neurons enlarge the frame to ",
            sprintf("%.2fx", grow[1]), " the surface's x-extent and ", sprintf("%.2fx", grow[2]),
            " its y-extent, so every tile of this block draws that much smaller. Check whether ",
            "one neuron carries an uncut process -- the decapitation cut, or a reconstruction ",
            "fragment -- before accepting the page.", call. = FALSE)
  sp <- pad * max(diff(xr), diff(yr))
  if (!is.finite(sp) || sp <= 0)
    stop("cluster anatomy window (", what, "): degenerate bounding box (x ",
         paste(signif(xr, 4), collapse = " to "), ", y ", paste(signif(yr, 4), collapse = " to "),
         ") -- a window of zero extent would draw every tile blank.")
  xr <- xr + c(-sp, sp); yr <- yr + c(-sp, sp)
  mh <- cell_w * diff(yr) / diff(xr)                    # drawn mesh height, inches
  lab_in <- .cag_label_band_in(n_labels, tail = label_tail, clear = label_clear)
  # The band is the old e_top rule expressed in inches: at least 0.26 of the mesh height (the
  # floor that gave the brain tiles their headroom), and always enough that the whole label
  # block fits inside the drawing area. The labels may overlap the top of the anatomy, as they
  # always have; what must never happen is the block running off the bottom of the viewport.
  # `lab_in`, NOT `lab_in - mh` (ASB's ruling, 2026-09-22, executed 2026-09-25 with the column
  # change above). The old form guaranteed only that the label BLOCK stayed inside the viewport --
  # it let the labels sit ON the mesh, which is what "the labels may overlap the top of the
  # anatomy, as they always have" meant, and for the brain block the labels needed 0.70 in against
  # a band of 0.33 so the third line landed on the neurons. Giving the band the labels' own full
  # height puts the mesh entirely BELOW them.
  # `band_floor` is that 0.26; S14a passes 0 so its brains sit right under their two-line labels.
  band_in <- max(band_floor * mh, lab_in)
  band <- band_in * diff(xr) / cell_w                   # the same allowance in DATA units
  yr[2] <- yr[2] + band
  h_need <- mh + band_in + 0.12
  if (h_need > CAG_ROW_MAX)
    stop("cluster anatomy window (", what, "): ", n_labels, " labels need a ", round(h_need, 2),
         " in row against the ", CAG_ROW_MAX, " in cap (block aspect ",
         round(diff(yr) / diff(xr), 2), "). The list would CLIP mid-glyph, which is the defect ",
         "this guard exists to stop -- shorten the name list or widen the grid, do not raise ",
         "the cap blindly.")
  list(x = xr, y = yr, band = band, band_in = band_in, h_need = h_need, grow = grow,
       n_labels = as.integer(n_labels), aspect = diff(yr) / diff(xr), what = what)
}

#' `coord_equal()` on a block window.
#'
#' `expand = FALSE` because the window already carries the pad AND the label band; leaving
#' ggplot's default expansion on top of it would reintroduce exactly the per-tile term this
#' replaced -- an expansion proportional to each tile's own data range.
.cag_coord <- function(win) ggplot2::coord_equal(xlim = win$x, ylim = win$y, expand = FALSE)

#' One sidecar line per window, so the next person can grep the numbers instead of re-deriving
#' them from a 45-minute build.
.cag_window_line <- function(win)
  sprintf(paste0("Window %s: x [%.0f, %.0f], y [%.0f, %.0f] (rotated nm, the frame every tile ",
                 "of this block shares); label band %.0f data units = %.3f in for up to %d ",
                 "label line(s); tile ink %.2f in tall at %.2f in wide; the drawn neurons take ",
                 "the frame to %s x / %s y of the neuropil surface's own extent."),
          win$what, win$x[1], win$x[2], win$y[1], win$y[2], win$band, win$band_in,
          win$n_labels, win$h_need - 0.12, CAG_CELL_W,
          ifelse(is.finite(win$grow[1]), sprintf("%.2fx", win$grow[1]), "?"),
          ifelse(is.finite(win$grow[2]), sprintf("%.2fx", win$grow[2]), "?"))

.cag_cache_read <- function(ds_name, id, fetch) {
  dir <- file.path("data", ds_name, "cluster_meshes")
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  f <- file.path(dir, paste0(id, ".rds"))
  if (file.exists(f)) {
    # A TRUNCATED cache file (a job killed mid-saveRDS, a full quota, or two jobs sharing the cache) made
    # readRDS() die with "error reading from connection" and took the whole gallery down (O2, 2026-11-02).
    # Treat it as a miss: say so, delete it, re-fetch.
    v <- tryCatch(readRDS(f), error = function(e) {
      warning("cluster anatomy: unreadable mesh cache ", f, " (", conditionMessage(e), ") -- deleted and re-fetched.",
              call. = FALSE); NULL })
    # VALIDATE what came back. This cache was written by the previous, point-cloud version of
    # this panel and is full of bare vertex MATRICES; handing one to geom_neuron() fails with
    # a bare UseMethod error that names neither the file nor the panel. A cache that silently
    # returns the wrong TYPE is worse than a cache miss, so anything that is not a mesh-like
    # object is discarded and re-fetched rather than passed on.
    # AND AN EMPTY MESH IS A MISS: a failed fetch can return an empty neuronlist that passes the
    # class check, and the neuron would silently vanish from the gallery.
    if (inherits(v, c("mesh3d", "neuronlist", "hxsurf")) ||
        (is.list(v) && length(v) && inherits(v[[1]], "mesh3d"))) {
      if (.cag_nverts(v) > 0L) return(v)
      warning("cluster anatomy: empty mesh cache ", f, " -- deleted and re-fetched.", call. = FALSE)
    }
    unlink(f)
  }
  # ONE RETRY AFTER A PAUSE. On 2026-10-14 about 660 of 4,679 fetches failed in one run, all of
  # C8 and C21 among them, and each id fetched cleanly when tried again minutes later: the
  # failures were transient, so a single delayed retry is the fix, not a different source.
  v <- tryCatch(fetch(id), error = function(e) { warning("panels_cluster_anatomy_gallery.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(v)) { Sys.sleep(5); v <- tryCatch(fetch(id), error = function(e) {
    warning("cluster anatomy: mesh fetch FAILED twice for ", ds_name, " ", id, ": ",
            conditionMessage(e), " -- neuron not drawn.", call. = FALSE); NULL }) }
  if (is.null(v)) return(NULL)
  if (.cag_nverts(v) == 0L) {   # never cache an empty answer: it would hide this neuron from every later build
    warning("cluster anatomy: mesh fetch returned NOTHING for ", ds_name, " ", id, " -- neuron not drawn, not cached.",
            call. = FALSE)
    return(NULL)
  }
  tmp <- paste0(f, ".tmp", Sys.getpid()); saveRDS(v, tmp); file.rename(tmp, f)   # atomic: a killed job leaves no truncated cache
  v
}

#' Read a mesh for the gallery, DECIMATED to something a 2-inch tile can actually show.
#'
#' Kept separate from `.cag_cache_read()` so the full-resolution cache stays untouched for every
#' other caller; only this panel wants a coarse mesh. The decimated copy is cached under its own
#' name, so the cost is paid once per neuron rather than once per build.
.cag_cache_read_small <- function(ds_name, id, fetch, tarface = CAG_MAX_FACES, frac = NULL) {
  dir <- file.path("data", ds_name, "cluster_meshes")
  # THE CACHE KEY CARRIES THE SPEC, NOT THE OUTCOME. With `frac` the effective target differs per
  # mesh, so keying on it would mean loading the full mesh just to name the file -- which defeats
  # the skip. Keying on the REQUESTED (tarface, frac) is enough: the same request on the same
  # neuron always decimates the same way (stage 1 is seeded). No `frac` keeps the old filename
  # exactly, so every existing `_f3000.rds` is still a hit and supplement-13 re-reads its cache.
  fs <- file.path(dir, if (is.null(frac)) sprintf("%s_f%d.rds", id, tarface)
                       else sprintf("%s_f%d_p%03d.rds", id, tarface, round(frac * 1000)))
  if (file.exists(fs)) {
    # A CACHE FILE THAT EXISTS IS NOT A CACHE FILE THAT IS FINISHED. The batch pre-pass writes
    # these in parallel, so a render that starts while a worker is mid-write reads a truncated
    # file and readRDS dies with "error reading from connection" -- which is what killed a gallery
    # build after 28 of 30 clusters. Same shape as the validation .cag_cache_read() already does
    # for the full meshes: a cache that hands back something unusable is worse than a cache miss,
    # so the file is discarded and rebuilt rather than trusted because it is present.
    v <- tryCatch(readRDS(fs), error = function(e) { warning("panels_cluster_anatomy_gallery.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
    # AND VALIDATE ITS CLASS, not just that it read. This reader checked ONLY readability while
    # its sibling .cag_cache_read() checked the class, and the gap is a live defect measured
    # 2026-09-21: 26 of a 600-file sample of `*_f3000.rds` are bare vertex MATRICES from the
    # point-cloud era of this panel -- about 190 of the 4,388 decimated files. A matrix passes
    # `!is.null(v)` and is handed straight to geom_neuron, which dies with
    #   no applicable method for 'geom_neuron' applied to an object of class "c('double','numeric')"
    # naming neither the file, nor the id, nor the panel. It killed the VNC endocrine gallery at
    # 4 of 19 tiles, and the neuron it killed on was NOT the one the traceback pointed at.
    # A pre-flight through .cag_cache_read() reports every mesh usable and is telling the truth
    # about a DIFFERENT file, which is what made this hard to find from outside.
    if (!is.null(v) && .cag_nverts(v) > 0L && (inherits(v, c("mesh3d", "neuronlist", "hxsurf")) ||
                        (is.list(v) && length(v) && inherits(v[[1]], "mesh3d")))) return(v)
    warning("cluster anatomy: decimated cache ", basename(fs), " is unusable (",
            if (is.null(v)) "unreadable -- truncated or half-written"
            else if (.cag_nverts(v) == 0L && !is.numeric(v)) "empty mesh"
            else paste0("class ", paste(class(v), collapse = "/"),
                        ", not a mesh -- a leftover from the point-cloud version of this panel"),
            ") -- discarding and rebuilding it from the full mesh.", call. = FALSE)
    unlink(fs)
  }
  v <- .cag_cache_read(ds_name, id, fetch)
  if (is.null(v) || !length(v)) return(v)
  # ONE decimation implementation, in R/process/mesh_decimate.R, shared with the batch pre-pass
  # so a mesh made by either route is identical. It has no dependencies beyond Rvcg on purpose:
  # the batch workers run without the project's metadata and must not drag load_light.R in.
  if (!exists("dcv_decimate_any")) source("R/process/mesh_decimate.R")
  v <- dcv_decimate_any(v, tarface, what = paste(ds_name, id), frac = frac)
  tmp <- paste0(fs, ".tmp", Sys.getpid()); saveRDS(v, tmp); file.rename(tmp, fs)   # atomic, as in .cag_cache_read()
  v
}

# Vertex count of a mesh / neuronlist, 0 when it is empty or unreadable (the shape
# Morpho::cutMeshPlane returns when nothing is left on the kept side of the plane).
.cag_nverts <- function(m) {
  if (is.null(m) || !length(m)) return(0L)
  xyz <- tryCatch(nat::xyzmatrix(m), error = function(e) NULL)
  if (is.null(xyz)) 0L else nrow(xyz)
}

# Return the MESH, not a sample of its vertices: nat.ggplot::geom_neuron() renders the
# object, and handing it a point matrix is what produced the scatter-of-dots look.
.cag_fetch_fafb <- function(id) fafbseg::read_cloudvolume_meshes(id)
.cag_fetch_banc <- function(id) bancr::banc_read_neuron_meshes(id)

#' Cell types with members on BOTH sides, in the given table (ASB: paired types only).
#' `side` is the annotation both datasets carry; a type whose members are all one side is
#' dropped, and the count is reported so the filter is visible rather than silent.
.cag_paired_types <- function(tab, what) {
  if (!"side" %in% names(tab)) {
    warning("cluster anatomy (", what, "): no `side` column, so the LEFT/RIGHT pairing filter ",
            "ASB asked for CANNOT be applied and every type is kept.", call. = FALSE)
    return(unique(tab$ct))
  }
  sides <- tab %>% dplyr::filter(side %in% c("left", "right")) %>%
    dplyr::distinct(ct, side) %>% dplyr::count(ct)
  keep <- sides$ct[sides$n >= 2]
  message(sprintf("  %s: %d of %d cell types have both a left and a right copy; %d dropped",
                  what, length(keep), dplyr::n_distinct(tab$ct),
                  dplyr::n_distinct(tab$ct) - length(keep)))
  keep
}

#' Cluster membership with ids per dataset, from the joint embedding.
.cag_members <- function() {
  if (!file.exists(CAG_UMAP)) { warning("cluster anatomy: ", CAG_UMAP, " ABSENT -- SKIPPED."); return(NULL) }
  u <- readRDS(CAG_UMAP)
  cl <- u$df %>% dplyr::filter(cluster != "other") %>%
    dplyr::transmute(dataset, ct = cell_type, cluster = as.character(cluster))
  # THE RAW DCV COUNT, on the shared count breaks at the head of this file, not the
  # within-dataset PERCENTILE. FAFB's and BANC's densities are different measurements on
  # different scales, so only a percentile is the same statement in both for DENSITY; that does
  # not carry to COUNT: a count of vesicles
  # is the same physical quantity in either volume, which is why one key can serve the page
  # without the percentile step -- and, measured, the two DCV-rich pools span nearly the same
  # counts (118-13,012 against 90-15,467).
  fafb_ids <- fafb.meta %>%
    dplyr::mutate(.dcvp = soma_dcv_count) %>%
    dplyr::filter(cell_type %in% cl$ct[cl$dataset == "FAFB"]) %>%
    dplyr::transmute(ct = cell_type, id = as.character(root_783), dcv_val = .dcvp,
                     side = if ("side" %in% names(fafb.meta)) side else NA_character_,
                     # carried for figure 4e (panels_cluster_influence_gallery.R), which draws
                     # INTRINSIC members only; this gallery does not filter on it
                     flow = if ("flow" %in% names(fafb.meta)) as.character(flow) else NA_character_)
  banc_ids <- banc.dcv %>%
    dplyr::mutate(ct = dplyr::coalesce(as.character(fafb_cell_type), as.character(cell_type)),
                  .dcvp = banc_soma_dcv_count) %>%
    dplyr::filter(ct %in% cl$ct[cl$dataset == "BANC"]) %>%
    dplyr::transmute(ct, id = as.character(banc_root_id), dcv_val = .dcvp,
                     side = if ("side" %in% names(banc.dcv)) side else NA_character_,
                     region = banc_region,
                     flow = if ("flow" %in% names(banc.dcv)) as.character(flow) else NA_character_)
  # ASB: paired types only. Applied per dataset, because the two annotate `side` separately.
  fafb_ids <- fafb_ids %>% dplyr::filter(ct %in% .cag_paired_types(fafb_ids, "FAFB"))
  banc_ids <- banc_ids %>% dplyr::filter(ct %in% .cag_paired_types(banc_ids, "BANC"))
  list(cl = cl, fafb = fafb_ids, banc = banc_ids)
}

#' A tile's candidate neurons, and the ones it draws. Shared with .cag_gallery_count_table(), which writes the table
#' a machine without the pinned metadata renders from, so the table and the tiles cannot pick different neurons.
.cag_tile_ids <- function(cluster, ds_name, mem, pick_in = NULL) {
  if (!is.null(pick_in)) return(pick_in)
  cl_types <- mem$cl %>%
    dplyr::filter(cluster == !!cluster, dataset == toupper(ds_name)) %>% dplyr::pull(ct)
  (if (ds_name == "fafb") mem$fafb else mem$banc) %>% dplyr::filter(ct %in% cl_types)
}
.cag_tile_pick <- function(ids_tab, all_members = FALSE) {
  if (isTRUE(all_members)) return(ids_tab)
  ids_tab %>% dplyr::group_by(ct, side) %>% dplyr::slice_head(n = 1) %>% dplyr::ungroup()
}

#' Every neuron the S21 gallery can draw, one row per neuron per tile, in draw order within a tile.
#' `cluster` is the membership exactly as .cag_members() reads it (NA on the three sets outside the embedding).
#' `dcv_val` is what the tile colours by: soma DCV count, except the afferent tile's AXONAL count (`dcv_kind`).
.cag_gallery_count_table <- function() {
  mem <- .cag_members()
  clusters <- unique(mem$cl$cluster)
  tis <- .cag_cluster_tissue(mem, clusters)
  tab1 <- function(tile, ds, ids, kind, cl) {
    pk <- .cag_tile_pick(ids)
    drawn <- paste(pk$ct, pk$side, pk$id)
    dplyr::transmute(ids, dataset = toupper(ds), id = as.character(id), cell_type = ct, side, dcv_val,
                     dcv_kind = kind, cluster = cl, tile,
                     drawn = paste(ct, side, id) %in% drawn) %>%
      dplyr::arrange(dplyr::desc(drawn))
  }
  rows <- lapply(clusters, function(cl) {
    ds <- if (isTRUE(tis$is_vnc[[cl]])) "banc" else "fafb"
    tab1(cl, ds, .cag_tile_ids(cl, ds, mem), "soma_dcv_count", cl)
  })
  ex <- .cag_extra_sets()
  for (nm in names(ex))
    rows[[length(rows) + 1L]] <- tab1(nm, ex[[nm]]$ds, ex[[nm]]$pick,
                                      if (nm == "afferent_brain") "axonal_dcv_count" else "soma_dcv_count",
                                      NA_character_)
  dplyr::bind_rows(rows)
}

#' ONE CLUSTER'S TILE DATA: the neurons it draws, in draw order, with its label block.
#'
#' SPLIT OUT OF `.cag_panel()` ON 2026-09-22, and the split is what makes a shared drawing
#' window possible at all. A block's window is the union of what EVERY tile in the block draws,
#' so it cannot be known from inside a function that fetches and draws one tile in a single
#' pass. Prep therefore does the choosing, fetching, decapitating and binning and hands back the
#' meshes plus `bb`, the bounding box they occupy in the rotated frame; the builder unions the
#' block's boxes, calls `.cag_window()` once, and `.cag_panel()` draws each tile inside it.
#'
#' `surf` is the region's own neuropil mesh and `rot` its matching rotation, both passed in --
#' the whole-CNS surface spends most of a small panel on a region the cluster never enters.
#' `pick_in` short-circuits the cluster lookup: hand it a table of ct/id/side/dcv_val and the
#' tile draws THAT set instead. It is how the afferent and efferent tiles are built (ASB,
#' 2026-08-28: "have a separate panel for the afferent and the efferent neurons, which are not in
#' the figure 6 clustering") WITHOUT a second copy of the mesh-fetch, decapitation, colour and
#' label code -- one drawing implementation, two ways of choosing what goes into it.
.cag_tile_prep <- function(cluster, ds_name, mem, surf, rot, fetch, note = NULL,
                           vnc_panel = FALSE, pick_in = NULL, head_in = NULL, sub_in = NULL,
                           blank_note = NULL, counts_in = TRUE,
                           breaks_in = CAG_DCV_BREAKS, cols_in = CAG_DCV_COLS,
                           faces_in = CAG_MAX_FACES, faces_frac_in = NULL,
                            all_members = FALSE, dcv_fetch = NULL, dcv_cap = DCV_MARKER_MAX_POINTS) {
  # `dcv_fetch` (2026-11-03, ASB: draw these tiles as supplement 2 does): a function(ids) returning
  # the x/y/z (nm, dataset space) of every DCV detection of those neurons, or NULL. When given, the
  # detections of exactly the neurons drawn ride on the prep (uniformly subsampled to
  # DCV_MARKER_MAX_POINTS, the house cap) and .cag_panel(dcv_col =) draws them with dcv_points().
  # The count colouring above is then not used: callers pass neuron_col to .cag_panel as well.
  # AND THE FACE BUDGET IS OVERRIDABLE FOR THE SAME REASON (added 2026-09-22). CAG_MAX_FACES is
  # 3,000, and the comment beside it justifies that with "a tile is ~2 in wide, so the neuron is
  # a few hundred pixels of ink" -- true when the tile draws a MASS of up to ~300 neurons, where
  # losing 99% of each mesh's faces still leaves a solid shape. It is false when the tile draws
  # ONE OR TWO neurons: 3,000 faces spread along a single long thin arbour survive as scattered
  # triangles, and the neuron renders as a faint dotted scatter over the neuropil rather than as
  # a neuron. That is what the VNC endocrine gallery drew -- visible only when a tile was blown
  # up to 8 in, because at tile size it reads as noise in the surface. Galleries with few
  # neurons per tile pass a larger budget; the DEFAULT is unchanged, and so is the OOM argument
  # it was chosen for, which is about total faces on the page and not about this caller.
  # THE COUNT DOMAIN IS OVERRIDABLE BECAUSE IT IS A PROPERTY OF THE POOL, NOT OF THE PANEL.
  # CAG_DCV_BREAKS spans 100-6,400, which is the spread of the DCV-rich connectivity clusters
  # this file was written for; the one deliberate exception to the paper's percentile scale rests
  # on the two pools spanning similar counts, so re-measure before assuming it holds. It does not hold for every roster: the VNC
  # endocrine set runs 1,003-76,935, so 55 of its 66 neurons sit in the top bin and the page is
  # a uniform wash at the bright end -- the same failure as passing a density, from the other
  # side. Callers with a different pool pass their own breaks and colours; the DEFAULTS are
  # unchanged, so supplement-13 is untouched.
  if (length(cols_in) != length(breaks_in) - 1L)
    stop("cluster anatomy: cols_in has ", length(cols_in), " colours for ",
         length(breaks_in) - 1L, " bins.")
  ids_tab <- .cag_tile_ids(cluster, ds_name, mem, pick_in)
  # A DELIBERATELY EMPTY TILE, drawn rather than skipped (ASB, 2026-09-03: *"for now afferent VNC
  # will be blank"*). Returning NULL here would make the caller skip it with a message -- an
  # absence visible in the build log and NOWHERE ON THE PAGE, so a reader would see three tiles
  # where the legend describes a fourth and could only conclude the nerve cord has no DCV-rich
  # afferents. It has none MEASURED: the sensory threshold is calibrated on FAFB, a brain volume.
  # The tile therefore draws its region's surface, its heading, and the reason in place of counts.
  if (!is.null(blank_note)) {
    lab <- c(unlist(strsplit(if (is.null(head_in)) cluster else head_in, "\n", fixed = TRUE)),
             blank_note)
    nh <- length(lab) - 1L
    message("  ", cluster, " tile: drawn EMPTY on purpose -- ", blank_note)
    return(list(cluster = cluster, surf = surf, rot = rot, blank = TRUE,
                labels = lab, label_cols = c(rep("black", nh), "black"),   # tile text black (ASB 2026-11-03)
                label_face = c(rep("bold", nh), "italic"),
                draw = list(), bb = NULL))
  }
  if (!nrow(ids_tab)) return(NULL)
  # EVERY paired type in the cluster, ONE MEMBER PER SIDE (ASB, 2026-08-28). No type cap: the
  # complaint this answers was that types we have ground-truth peptide evidence for were absent
  # from the page, and a "commonest four" rule is exactly the thing that hides them.
  top_types <- ids_tab %>% dplyr::count(ct, sort = TRUE) %>% dplyr::pull(ct)
  # ONE PER SIDE IS THE DEFAULT, NOT A LAW. `all_members = TRUE` draws every neuron the caller
  # handed in, which is what a gallery of a FEW named types wants: the VNC endocrine page (S14a)
  # shows 19 types and ASB asked for "every member of given types on the right hemisphere", where
  # one-per-side drew 2 of EN27X010's 5. The 28-cluster gallery keeps the default, where the same
  # change would be thousands of neurons a page.
  pick <- .cag_tile_pick(ids_tab, all_members)
  # SAY WHAT IS BEING LEFT OUT. Without this, a panel showing 3 of a cluster's 108 paired types
  # is indistinguishable from one showing all of them. A branch that degrades the output must
  # name what it dropped. This is a message(), not a warning(): it is
  # the intended behaviour, not a fallback, and it fires for nearly every cluster.
  n_types_all <- dplyr::n_distinct(ids_tab$ct)
  message(sprintf("    %s: %d paired cell types, %d neurons drawn (%s) of %d members",
                  cluster, n_types_all, nrow(pick),
                  if (isTRUE(all_members)) "every member" else "one per side", nrow(ids_tab)))

  meshes <- lapply(seq_len(nrow(pick)), function(i)
    .cag_cache_read_small(ds_name, pick$id[i], fetch, tarface = faces_in,
                          frac = faces_frac_in))
  ok <- !vapply(meshes, is.null, logical(1))
  if (!any(ok)) return(NULL)
  # DECAPITATE ASCENDING AND DESCENDING NEURONS TO THE PANEL'S OWN REGION (ASB, 2026-08-19:
  # "make use of banc_decapitate appropriately for ANs and DNs"). An AN or DN spans brain and
  # cord, so on a nerve-cord panel its brain arbour runs far outside the VNC surface -- and
  # that arbour would also widen the WHOLE BLOCK's shared window, shrinking
  # every neuron in every cord tile rather than only this one. banc_decapitate() cuts at the
  # neck (y.cut = 325,000 nm in BANC space); invert = TRUE keeps the head instead. BANC only --
  # FAFB is a brain volume, so nothing there crosses the cut.
  y_cut <- 325000
  if (ds_name == "banc") {
    # THE CUT SITS AT THE TOP OF THE DRAWN SURFACE ON A CORD PANEL, not at the default neck
    # (ASB, 2026-08-25: "BANC_decapitate from bancr needs to be used in e.g. figure_S14 C15").
    # It WAS being used -- but `y.cut = 325000` is the neck, and the VNC neuropil surface begins
    # well caudal of it, so an ascending neuron kept its whole cervical connective: a long thin
    # process running off the top of the tile, which stretched the window and shrank every
    # neuron drawn in it. C15, the DN/AN-rich cluster, is the worst case. Cutting at the
    # surface's own leading edge keeps exactly what the panel draws a surface for.
    y_cut <- if (vnc_panel && !is.null(surf)) {
      yy <- tryCatch(nat::xyzmatrix(surf)[, 2], error = function(e) NULL)
      if (is.null(yy)) 325000 else min(yy, na.rm = TRUE)
    } else 325000
    n_cut <- 0L
    meshes <- lapply(seq_along(meshes), function(i) {
      m <- meshes[[i]]
      if (is.null(m)) return(m)
      who <- sprintf("%s %s (%s)", pick$ct[i], pick$id[i], cluster)
      # Morpho::cutMeshPlane() warns "nothing left" for a neuron wholly on the far side of
      # the cut and hands back an EMPTY element that nat::xyzmatrix() cannot read, so the
      # size check is done by .cag_nverts(), which counts 0 in that case rather than erroring.
      cut <- tryCatch(
        withCallingHandlers(bancr::banc_decapitate(m, y.cut = y_cut, invert = !vnc_panel),
                            warning = function(w) if (grepl("nothing left", conditionMessage(w)))
                              invokeRestart("muffleWarning")),
        error = function(e) e)
      if (inherits(cut, "error")) {
        # A FAILED CUT MUST NOT KEEP THE UNCUT MESH IN SILENCE, or it draws exactly like a
        # successful one (a quiet fallback is worse than an error). The neuron
        # is DROPPED and the page says so.
        warning("cluster anatomy: banc_decapitate FAILED for ", who, ": ",
                conditionMessage(cut), " -- neuron DROPPED from the panel, not drawn uncut.",
                call. = FALSE)
        return(NULL)
      }
      n_before <- .cag_nverts(m); n_after <- .cag_nverts(cut)
      if (n_after == 0L) {
        # wholly on the other side of the neck: it has no business on this panel
        message(sprintf("    %s: %s lies entirely in the %s, dropped from this %s panel",
                        cluster, who, if (vnc_panel) "brain" else "nerve cord",
                        if (vnc_panel) "nerve-cord" else "brain"))
        return(NULL)
      }
      if (n_after < n_before) n_cut <<- n_cut + 1L
      cut
    })
    ok <- !vapply(meshes, is.null, logical(1))
    if (!any(ok)) {
      warning("cluster anatomy (", cluster, "): NO neuron survives the neck cut on the ",
              if (vnc_panel) "nerve-cord" else "brain", " side -- panel omitted.", call. = FALSE)
      return(NULL)
    }
    if (n_cut)
      message(sprintf("    %s: decapitated %d of %d drawn neurons to the %s side of the neck",
                      cluster, n_cut, sum(ok), if (vnc_panel) "cord" else "brain"))
    gone <- setdiff(top_types, unique(pick$ct[ok]))
    if (length(gone))
      message(sprintf("    %s: %d type(s) have no member on this side of the neck: %s",
                      cluster, length(gone), paste(utils::head(gone, 6), collapse = ", ")))
    top_types <- setdiff(top_types, gone)
    n_types_all <- length(top_types)
  }
  # COLOUR CARRIES DCV LOAD, NOT MEMBER IDENTITY. With every paired type on the tile there is
  # no categorical palette that separates ~90 hues, so keying members by colour was the thing
  # that had to go (this file's own route 1, written before ASB asked for it). What replaces it
  # is the paper's house ramp: standard magma, BRIGHT = HIGH, on the neuron's soma DCV COUNT over
  # the DCV-rich pool's own range (see the header note -- a deliberate local exception to the
  # paper-wide percentile domain). The tile answers "where does this cluster live, and which of
  # its members carry the vesicles" instead of naming four neurons out of ninety.
  #
  # BINNED, not continuous: nat.ggplot::geom_neuron() takes a single colour per call, so a
  # continuous shade would mean one call per neuron. Eight bins keep it to eight calls a tile and
  # are more resolution than a 2 in tile can show anyway.
  pick$dcv_bin <- cut(pick$dcv_val, breaks = breaks_in, include.lowest = TRUE)
  # CAG_DCV_BREAKS ARE A DCV **COUNT**, AND HANDING THIS A DENSITY IS SILENT (added 2026-09-21).
  # A density is ~0.001-0.2, so every neuron falls in the first bin [0,100], every tile draws in
  # ONE colour, and the page renders as a uniform wash that looks like a result -- "these cells
  # are all alike" -- rather than like the unit error it is. It cost a build of the VNC endocrine
  # gallery, which passed `banc_soma_dcv_density` where `banc_soma_dcv_count` was meant. Nothing
  # errors, so the check has to be here.
  .dv <- pick$dcv_val[!is.na(pick$dcv_val)]
  if (length(.dv) && max(.dv) < breaks_in[2])
    warning("cluster anatomy (", cluster, "): every dcv_val is below the first break (",
            breaks_in[2], "), so all ", length(.dv), " scored neurons land in ONE color ",
            "bin and the tile draws in a single color. The breaks are a DCV **COUNT** per ",
            "neuron -- the observed maximum here is ", signif(max(.dv), 3), ", which is the ",
            "range of a soma DCV DENSITY. Pass `banc_soma_dcv_count`, not ",
            "`banc_soma_dcv_density`.", call. = FALSE)
  # AND THE SAME CHECK AT THE OTHER END (added 2026-09-22). The warning above catches a density
  # handed to a count scale; it does NOT catch a pool whose counts simply run higher than the
  # breaks, which produces an identical uniform wash at the bright end and was missed for
  # exactly that reason. Both are "one bin holds everything", and the fix is the same: give
  # this caller its own breaks.
  if (length(.dv) > 1L && min(.dv) >= breaks_in[length(breaks_in) - 1L])
    warning("cluster anatomy (", cluster, "): every one of the ", length(.dv), " scored ",
            "neurons is at or above the last break (", breaks_in[length(breaks_in) - 1L],
            "), so the tile draws in ONE color. Observed range ", signif(min(.dv), 3), " to ",
            signif(max(.dv), 3), " -- this pool's counts are outside the default domain. Pass ",
            "`breaks_in`/`cols_in` scaled to it.", call. = FALSE)
  bin_lv  <- levels(pick$dcv_bin)
  bin_cols <- stats::setNames(cols_in[seq_along(bin_lv)], bin_lv)
  n_nodcv <- sum(is.na(pick$dcv_bin) & ok)
  if (n_nodcv)
    message(sprintf("    %s: %d drawn neuron(s) have no soma DCV score -- drawn in the ",
                    cluster, n_nodcv), CAG_DCV_NA, " 'not scored' gray, not omitted")

  # ONE ENTRY PER DCV BIN, each a single colour: nothing is mapped, so no colour bar is produced
  # (the page's key is a tile of its own, built by .cag_key_tile()). LOW BIN FIRST so the
  # DCV-rich neurons this figure is about end up on top rather than buried under whatever
  # happened to be plotted last.
  draw <- list()
  for (bn in c(bin_lv, NA)) {
    sel <- if (is.na(bn)) is.na(pick$dcv_bin) else !is.na(pick$dcv_bin) & pick$dcv_bin == bn
    ms <- unlist(meshes[ok & sel], recursive = FALSE)
    # LAST GATE BEFORE THE DRAW, added 2026-09-21 after the cache fault above. Two readers have
    # now let a non-mesh through on different routes, so the check belongs where the object is
    # USED as well as where it is loaded: geom_neuron()'s failure names the offending CLASS and
    # nothing else, so without this the next instance costs the same afternoon.
    if (!length(ms)) next
    drawable <- vapply(ms, function(z) inherits(z, c("mesh3d", "neuron", "hxsurf")), logical(1))
    if (!all(drawable)) {
      warning("cluster anatomy (", cluster, "): ", sum(!drawable), " of ", length(ms),
              " object(s) reaching geom_neuron are not meshes (",
              paste(unique(vapply(ms[!drawable], function(z) paste(class(z), collapse = "/"), "")),
                    collapse = ", "), ") -- DROPPED rather than drawn. This is a cache fault, not ",
              "a data one: delete the offending data/", ds_name, "/cluster_meshes/<id>_f*.rds ",
              "and it will rebuild.", call. = FALSE)
      ms <- ms[drawable]
    }
    if (!length(ms)) next
    draw[[length(draw) + 1L]] <- list(
      col = if (is.na(bn)) CAG_DCV_NA else unname(bin_cols[[bn]]), meshes = ms)
  }
  # THE TILE'S CONTRIBUTION TO ITS BLOCK'S WINDOW, measured on what is ACTUALLY drawn -- after
  # the neck cut and after the drawable gate above, so a dropped neuron cannot widen a frame it
  # never appears in.
  tile_pts <- unlist(lapply(draw, function(d) lapply(d$meshes, function(z)
    tryCatch(nat::xyzmatrix(z), error = function(e) NULL))), recursive = FALSE)
  # AND THAT tryCatch MUST NOT BE SILENT. A mesh whose vertices cannot be read still DRAWS --
  # geom_neuron has its own reader -- but it contributes nothing to the window, so it is framed
  # by its neighbours and is clipped if it reaches past them, on a page where every other tile
  # looks correct. A degraded branch names what it dropped, so count them.
  n_unread <- sum(vapply(tile_pts, is.null, logical(1)))
  if (n_unread)
    warning("cluster anatomy (", cluster, "): ", n_unread, " of ", length(tile_pts),
            " drawn mesh(es) yielded NO readable vertices, so they are missing from this ",
            "tile's contribution to its block's window and will be CLIPPED if they fall ",
            "outside what the rest of the block spans.", call. = FALSE)
  bb <- .cag_bbox(tile_pts, rot)
  if (is.null(bb) && length(draw))
    warning("cluster anatomy (", cluster, "): none of the drawn meshes yielded readable ",
            "vertices, so this tile contributes NOTHING to its block's window -- it is framed ",
            "by its neighbors and anything outside their extent will be clipped.",
            call. = FALSE)

  # THE LABEL IS THE CLUSTER, NOT A LIST OF FOUR NAMES. The names went with the colour key they
  # belonged to; what a reader needs on a tile showing everything is which cluster it is and how
  # much is in it. The full membership is Supplemental Data 4, which is where a list of ninety
  # cell types can actually be read.
  # THE WRAP WIDTH FOLLOWS THE COLUMN COUNT. 22 was calibrated against a 5-column gallery's
  # 2.19 in tile; at narrower tiles 22 characters no longer fit and names are CLIPPED mid-word.
  # Scaling with the column count keeps it right whichever way CAG_NCOL moves.
  head_lab <- if (is.null(head_in)) cluster_label(cluster, wrap = CAG_WRAP) else head_in
  # THE NOTE GETS ITS OWN LINE NOW, and the comment below explaining why it could not is spent.
  # It was pasted onto the already-wrapped last line precisely because a fourth line did not fit;
  # that was true under the OLD band rule `max(0.26 * mh, lab_in - mh)`, which only guaranteed the
  # label block stayed in the viewport and let it sit ON the mesh. Under ASB's ruling the band IS
  # the labels' full height and the mesh sits below it, so an extra line costs band height and
  # nothing else. Pasting it was what pushed C7 and C10 past the wrap width the wrap exists to
  # enforce.
  head_lab <- if (is.null(note)) head_lab else paste0(head_lab, "\n", note)
  # ONE counts line, with any tile-specific caveat folded INTO it rather than added as a fourth
  # line. The afferent tile's caveat was its own line and the block then overlapped the brain
  # surface: the label band is sized from the line count, and four lines does not fit a gallery
  # tile whose height is set by the row.
  # A SINGLE-TYPE TILE DOES NOT SAY "1 types". The gallery this file was written for never has
  # one type per tile, so the plural was safe; the VNC endocrine gallery is one type per tile and
  # every label read "1 types, 2 neurons" (2026-09-22). The types clause carries no information
  # when it is always 1, so it goes.
  .counts <- if (n_types_all == 1L)
    sprintf("%d neuron%s", sum(ok), if (sum(ok) == 1L) "" else "s")
  else sprintf("%d types, %d neurons", n_types_all, sum(ok))
  # THE CAVEAT DOES NOT GO ON THE TILE (2026-08-30). Folding it into the counts line made
  # "40 types, 80 neurons \u00b7 DCV rank axonal, not somatic" -- about 50 characters on a tile
  # 1.37 in wide. annotation_custom does not clip, so it ran straight across the neighbouring
  # tile's label and was then cut mid-word at the plot edge. Wrapping it instead would cost a
  # fourth label line, which the comment above records as overlapping the brain surface.
  # It is descriptive text, and ASB (2026-08-25) puts descriptive text in the legend: it is
  # RETURNED here and the S14 lead states it, so the tile stays legible and nothing is lost.
  if (!is.null(sub_in)) .cag_tile_caveats[[cluster]] <<- sub_in
  # `counts_in = FALSE` (S22a, review 2026-11-09: no counts on panels, they go to the stats sidecar) drops the counts
  # line; the counts are still returned as n_types / n_drawn.
  name_labels <- c(unlist(strsplit(head_lab, "\n", fixed = TRUE)), if (counts_in) .counts)
  n_head <- length(name_labels) - as.integer(counts_in)
  dcv <- NULL; n_dcv <- 0L
  if (!is.null(dcv_fetch)) {
    ids_drawn <- as.character(pick$id[ok])
    dcv <- tryCatch(dcv_fetch(ids_drawn), error = function(e) {
      warning("cluster anatomy (", cluster, "): DCV detection read FAILED (", conditionMessage(e),
              ") -- tile drawn WITHOUT its detections.", call. = FALSE); NULL })
    if (!is.null(dcv) && nrow(dcv)) {
      # same cut as the meshes: a cord panel keeps y >= y_cut, a brain panel y < y_cut (BANC only)
      if (ds_name == "banc") dcv <- dcv[if (vnc_panel) dcv$y >= y_cut else dcv$y < y_cut, , drop = FALSE]
      n_dcv <- nrow(dcv)
      if (n_dcv > dcv_cap) { set.seed(42); dcv <- dcv[sample.int(n_dcv, dcv_cap), , drop = FALSE] }
    }
    message(sprintf("    %s: %s DCV detections of the %d drawn neurons (%s drawn)", cluster,
                    format(n_dcv, big.mark = ","), sum(ok),
                    format(if (is.null(dcv)) 0L else nrow(dcv), big.mark = ",")))
  }
  list(cluster = cluster, surf = surf, rot = rot, blank = FALSE,
       labels = name_labels, label_cols = rep("black", length(name_labels)),   # tile text black (ASB 2026-11-03)
       label_face = c(rep("bold", n_head), if (counts_in) "plain"),
       draw = draw, bb = bb, dcv = dcv, n_dcv = n_dcv, n_drawn = sum(ok), n_types = n_types_all)
}

#' Draw one prepared tile INSIDE ITS BLOCK'S SHARED WINDOW.
#'
#' `win` comes from `.cag_window()` and is the same object for every tile of the block, which is
#' the whole of the fix: the surface silhouette then draws at one size and one position across
#' the page. There is no default and no fallback -- a bare `coord_equal()` would fit the axes to
#' whatever this one tile happens to draw, and the result looks finished, so it stops instead.
#' BOTH callers (this file's build_cluster_anatomy_gallery(), and
#' panels_vnc_endocrine_gallery.R) were updated to pass one.
.cag_panel <- function(prep, win = NULL, neuron_col = NULL, neuron_col_hi = neuron_col, neuron_alpha = 0.95,
                       surf_cols = c("grey88", "grey72"), surf_alpha = 0.12,
                       dcv_col = NULL, anat_size = 0.25) {
  # dcv_col: when set, the tile's detections (prep$dcv) are drawn over the neurons with the house
  # dcv_points() in that colour (supplement 2's idiom: grey neurons, coloured DCVs).
  # neuron_col / surf_*: figure 6(c) draws black neurons over a faint grey neuropil (ASB 2026-11-02); S21 keeps the
  # DCV-count colours and these defaults.
  if (is.null(prep)) return(NULL)
  if (is.null(win))
    stop("cluster anatomy (", prep$cluster, "): .cag_panel() was given no window. Every tile is ",
         "framed by its BLOCK's window (.cag_window()); falling back to a bare coord_equal() ",
         "would fit the axes to this one tile's own data and render a differently-zoomed tile ",
         "that still looks finished. Both callers pass `win`; a new one must too.")
  g <- ggplot()
  if (!is.null(prep$surf))
    g <- g + ggrastr::rasterise(
      nat.ggplot::geom_neuron(x = prep$surf, cols = surf_cols,
                              rotation_matrix = prep$rot, alpha = surf_alpha), dpi = 300)
  # ONE geom_neuron CALL PER DCV BIN, in the order .cag_tile_prep() built them (low bin first).
  # RASTERISED -- a mesh is thousands of polygons and the sibling panel reached 387 MB as vector.
  for (d in prep$draw)
    g <- g + ggrastr::rasterise(
      nat.ggplot::geom_neuron(x = d$meshes, cols = if (is.null(neuron_col)) c(d$col, d$col) else c(neuron_col, neuron_col_hi),   # a ramp between the two: 6(c) spans black to 'grey' (ASB 2026-11-03)
                             
                              # alpha 0.95: at 1.37 in per tile, half-transparent decimated meshes
                              # wash every bin toward the grey neuropil and the DCV colour the page
                              # is keyed on can barely be read.
                              rotation_matrix = prep$rot, alpha = neuron_alpha), dpi = 300)
  if (!is.null(dcv_col) && !is.null(prep$dcv) && nrow(prep$dcv)) {
    xy <- t(prep$rot[1:3, 1:3] %*% t(as.matrix(prep$dcv[, c("x", "y", "z")])))
    g <- g + dcv_points(data.frame(X = xy[, 1], Y = xy[, 2]), anat_size, colour = dcv_col)
  }
  # One grid::textGrob in npc space pins every line to the same x with hjust = 0, so the block is
  # flush left whatever each line's length; annotation_custom() is safe here (linear axes, no
  # facets). fontsize is in authored points, so pt_size() * .pt recovers it as drawn.
  # x and y are REPEATED per label: grid only vectorises a textGrob over
  # max(length(x), length(y)) elements, so a length-1 x/y silently draws the first label alone.
  # THE vjust HERE IS THE ONE `.cag_label_band_in()` IS CALIBRATED AGAINST -- change both or
  # neither, or the band stops matching the block it is sizing.
  n_labels <- length(prep$labels)
  g <- g + annotation_custom(grid::textGrob(
    label = prep$labels,
    x = grid::unit(rep(0.02, n_labels), "npc"), y = grid::unit(rep(1, n_labels), "npc"),
    hjust = 0, vjust = 1.3 + 1.25 * (seq_len(n_labels) - 1),
    gp = grid::gpar(col = prep$label_cols, fontsize = pt_size(CAG_LABEL_PT) * ggplot2::.pt,
                    fontface = prep$label_face)))
  if (n_labels > win$n_labels)
    warning("cluster anatomy (", prep$cluster, "): this tile has ", n_labels, " label lines but ",
            "its block's window was sized for ", win$n_labels, " -- the last line(s) will CLIP. ",
            "The window's n_labels must be the MAXIMUM over the block.", call. = FALSE)
  # The window carries the pad AND the label band, so there is no per-tile scale expansion left
  # to set: `expand = FALSE` inside .cag_coord() is what keeps it that way.
  g <- g + .cag_coord(win) + theme_void() +
    # geom_neuron() adds a Z-depth colour scale on EVERY call, and theme_void() does not
    # remove legends -- so a panel with a surface plus three cell types emitted four colour
    # bars, and the 28-cluster grid was more colour bar than anatomy. Suppress them: depth is
    # shading here, not a quantity anyone reads off a key.
    theme(legend.position = "none")
  attr(g, "cag_h_need") <- win$h_need
  g
}

#' The two populations the figure-6 embedding cannot contain: afferents and efferents.
#'
#' ASB, 2026-08-28: "have a separate panel for the afferent and the efferent neurons, which are
#' not in the figure 6 clustering". They are absent from it by construction, not by oversight --
#' the embedding is built on intrinsic connectivity between DCV-rich types, and an afferent's
#' inputs and an efferent's outputs lie outside the volume. A reader has no way to know that from
#' the gallery, so the two populations are drawn beside it.
#'
#' THE AFFERENT TILE IS COLOURED ON A DIFFERENT MEASURE, and this is not a slip. An afferent's
#' soma is peripheral, so `soma_dcv_density` is NA for every one of them by construction; their
#' DCV-rich call comes from the axonal cell-DCV metric that R/process/cell_dcv_threshold.R
#' calibrates (per unit axonal VOLUME). The tile says so on its face, because a
#' percentile silently computed on a different quantity from its neighbour is exactly the
#' substitution this project keeps being bitten by.
#'
#' Unlike the cluster tiles these do NOT require a type to be bilaterally paired: pairing is a
#' property of the embedding's input, and imposing it here would drop types for a reason that
#' does not apply to them. One neuron per side wherever a side is annotated.
.cag_extra_sets <- function() {
  out <- list()

  # ---- afferent (FAFB: the only volume with a sensory measure) --------------
  tp <- "data/thresholds/cell_dcv_threshold.rds"
  dp <- "data/fafb/fafb_783_axonal_dcv_density.csv"
  if (file.exists(tp) && file.exists(dp) && exists("fafb.meta")) {
    th <- readRDS(tp)
    met <- th$metric %||% "dcv_per_um_axon"
    dens <- readr::read_csv(dp, show_col_types = FALSE,
                            col_types = readr::cols(id = "c", .default = readr::col_guess()))
    if (!met %in% names(dens)) {
      warning("cluster anatomy: the cell-DCV threshold is on `", met, "` but ", dp,
              " has no such column -- the AFFERENT tile is OMITTED rather than colored on a ",
              "different quantity from the one that defined its membership.", call. = FALSE)
    } else if (is.null(th$sensory_types)) {
      warning("cluster anatomy: ", tp, " carries no `sensory_types` -- afferent tile OMITTED.",
              call. = FALSE)
    } else {
      rich <- th$sensory_types$cell_type[th$sensory_types$f >= th$threshold]
      sens <- dens %>% dplyr::filter(grp == "sensory", is.finite(.data[[met]])) %>%
        dplyr::mutate(dcv_val = n_dcv_axon)
      pk <- fafb.meta %>%
        dplyr::filter(cell_type %in% rich, !is.na(side), side %in% c("left", "right")) %>%
        dplyr::transmute(ct = cell_type, id = as.character(root_783), side) %>%
        dplyr::left_join(sens %>% dplyr::select(id, dcv_val), by = "id") %>%
        dplyr::group_by(ct, side) %>% dplyr::slice_head(n = 1) %>% dplyr::ungroup()
      if (nrow(pk))
        # AFFERENT IS BRAIN-ONLY BY CONSTRUCTION, not by choice: the sensory measure comes from
        # the FAFB axonal cell-DCV threshold and FAFB is a brain volume. ASB, 2026-09-03: *"for
        # now afferent VNC will be blank"* -- and the cord tile IS now drawn, empty and labelled,
        # via `.cag_tile_prep(blank_note = )`. Skipping it would have put the absence in the build log
        # and nowhere on the page, leaving a reader to conclude the cord has no DCV-rich
        # afferents; it has none MEASURED, which is a different statement.
        out$afferent_brain <- list(ds = "fafb", vnc = FALSE, pick = pk,
                             head = "afferent, central brain\nnot in the embedding",   # "central brain" beside nerve cord, the house region names
                             sub  = "DCV rank axonal, not somatic")
      else warning("cluster anatomy: no DCV-rich afferent type has a sided neuron -- tile OMITTED.",
                   call. = FALSE)
    }
  } else {
    warning("cluster anatomy: ", tp, " or ", dp, " absent -- the AFFERENT tile is OMITTED, not ",
            "drawn empty.", call. = FALSE)
  }

  # ---- efferent (BANC: where the motor and neurosecretory cells are) --------
  # SOURCE THE CLASSIFIER RATHER THAN TEST FOR IT. `exists("peptidergic_class")` treats a missing
  # FUNCTION as a data condition: run the builder from an environment that has not sourced
  # R/process/peptidergic_classes.R and the efferent tile simply does not appear, on a page whose
  # legend promises it. That is what happened on 2026-08-31 -- the tile was absent from S14 for a
  # build, and only a pixel-level look at the last row caught it.
  if (!exists("peptidergic_class") && file.exists("R/process/peptidergic_classes.R"))
    source("R/process/peptidergic_classes.R")
  if (!exists("peptidergic_class"))
    warning("cluster anatomy: peptidergic_class() could not be loaded from ",
            "R/process/peptidergic_classes.R -- the EFFERENT tile will be missing from a page ",
            "whose legend describes it.", call. = FALSE)
  if (exists("banc.dcv") && exists("peptidergic_class")) {
    cls <- tryCatch(peptidergic_class(banc.dcv, "banc"), error = function(e) { warning("panels_cluster_anatomy_gallery.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
    if (is.null(cls)) {
      warning("cluster anatomy: peptidergic_class() failed on banc.dcv -- efferent tile OMITTED.",
              call. = FALSE)
    } else {
      pk <- banc.dcv %>%
        dplyr::mutate(.cls = as.character(cls), dcv_val = banc_soma_dcv_count) %>%
        dplyr::filter(.cls %in% "efferent peptidergic", !is.na(side),
                      side %in% c("left", "right"),
                      !is.na(banc_root_id), banc_root_id != "") %>%
        dplyr::transmute(ct = dplyr::coalesce(as.character(fafb_cell_type), as.character(cell_type)),
                         id = as.character(banc_root_id), side, dcv_val,
                         .region = as.character(banc_region)) %>%
        dplyr::filter(!is.na(ct), ct != "") %>%
        dplyr::group_by(ct, side) %>% dplyr::slice_head(n = 1) %>% dplyr::ungroup()
      # SPLIT BRAIN FROM CORD (ASB, 2026-09-03: *"Afferent and efferent set in figure_S17 should
      # show brain (FAFB) and VNC (BANC) for both, but for now afferent VNC will be blank"*).
      # Efferents are not ONE tile over the whole BANC CNS: they are not a cord population --
      # the neurosecretory cells are cerebral and the motor neurons are not -- so a single
      # whole-CNS tile would let the reader infer a cord story from what is largely a brain
      # one, and vice versa.
      # THE CORD TILE IS BANC; THE BRAIN TILE IS FAFB, built below. ASB was explicit: *"brain
      # (FAFB) and VNC (BANC)"*; splitting BANC into brain and cord would substitute BANC for the
      # brain half he named.
      #
      # A CORRECTION TO MY OWN JUSTIFICATION, kept because the wrong version is the tempting one.
      # I first argued FAFB was also the LARGER set -- 149 efferent peptidergic neurons against
      # BANC's 77. That compared a RAW FAFB count with a POST-SLICE BANC one. Both tiles draw one
      # neuron per (cell type, side), so the drawn numbers are FAFB 76 and BANC 77: effectively
      # identical. The switch rests on ASB's instruction alone, which is sufficient; the size
      # argument was an artefact of comparing two different quantities.
      pk_v <- pk %>% dplyr::filter(.region %in% "ventral_nerve_cord")
      if (nrow(pk_v))
        out$efferent_vnc <- list(ds = "banc", vnc = TRUE,
                                 pick = pk_v %>% dplyr::select(-.region),
                                 head = "efferent, nerve cord\nnot in the embedding", sub = NULL)
      else warning("cluster anatomy: no DCV-rich BANC efferent neuron in the nerve cord -- the ",
                   "cord tile is OMITTED.", call. = FALSE)
      message("  efferent (BANC, cord): ", nrow(pk_v), " neurons")
    }
  }
  # THE "afferent, nerve cord" PLACEHOLDER TILE IS NOT DRAWN (aesthetic review 2026-10-21, must-fix: a
  # finished page shipped an empty outline reading "no DCV measure yet"). Nerve-cord afferents have no
  # DCV measure yet; the caption has to say so rather than a blank tile (layout request to the lead).

  # ---- efferent, BRAIN (FAFB), the half ASB named as FAFB --------------------
  if (exists("fafb.meta") && exists("peptidergic_class")) {
    clf <- tryCatch(peptidergic_class(fafb.meta, "fafb"), error = function(e) { warning("panels_cluster_anatomy_gallery.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
    if (is.null(clf)) {
      warning("cluster anatomy: peptidergic_class() failed on fafb.meta -- the efferent BRAIN ",
              "tile is OMITTED from a page whose legend describes it.", call. = FALSE)
    } else {
      pkb <- fafb.meta %>%
        dplyr::mutate(.cls = as.character(clf), dcv_val = soma_dcv_count) %>%
        dplyr::filter(.cls %in% "efferent peptidergic", !is.na(side),
                      side %in% c("left", "right"), !is.na(root_783), root_783 != "") %>%
        dplyr::transmute(ct = as.character(cell_type), id = as.character(root_783),
                         side, dcv_val) %>%
        dplyr::filter(!is.na(ct), ct != "") %>%
        dplyr::group_by(ct, side) %>% dplyr::slice_head(n = 1) %>% dplyr::ungroup()
      message("  efferent (FAFB, brain): ", nrow(pkb), " neurons, ",
              dplyr::n_distinct(pkb$ct), " cell types")
      if (nrow(pkb))
        out$efferent_brain <- list(ds = "fafb", vnc = FALSE, pick = pkb,
                                   head = "efferent, central brain\nnot in the embedding", sub = NULL)
      else warning("cluster anatomy: no sided FAFB efferent peptidergic neuron -- brain tile ",
                   "OMITTED.", call. = FALSE)
    }
  }

  # CANONICAL ORDER, imposed here rather than left to the order the blocks happen to run in.
  # The page orders everything BRAIN FIRST, then the crossing cluster, then nerve cord -- its own
  # legend says so -- but these tiles were appended as their source data became available, which
  # put efferent CORD before efferent BRAIN. Ordering by construction rather than by accident, so
  # adding a tile later cannot silently re-shuffle the row.
  .order <- c("afferent_brain", "afferent_vnc", "efferent_brain", "efferent_vnc")
  out <- out[c(intersect(.order, names(out)), setdiff(names(out), .order))]
  out
}

#' The page's own colour key, drawn as a grid tile.
#'
#' The gallery's tiles emit no legend by design (geom_neuron() adds a Z-depth scale on every
#' call and theme_void() does not remove legends, so a mapped colour would have produced one bar
#' per neuron). The key therefore has to be drawn, not generated -- and drawing it as a TILE
#' rather than a page annotation means it obeys the same grid geometry as everything else and
#' cannot land on top of a cluster.
.cag_key_tile <- function(cols_in = CAG_DCV_COLS, labs_in = CAG_DCV_LABS,
                          # TWO lines, and SHORT ones. The key tile's band is sized like every other tile's, so a
                       # third line is simply not drawn -- the 6-column build rendered "DCV count per neuron, /
                       # scaled to the" and dropped "DCV-rich pool" entirely, which reads as a truncated
                       # sentence rather than a key. "scaled to the DCV-rich pool" is 27 characters and clips
                       # at the 1.83 in tile; "scaled to this page" is 19 and fits, and it says the same thing
                       # -- the domain is local to this gallery, the one documented exception
                       # to the paper-wide percentile scale.
                       title_in = c("DCV count per neuron,", "scaled to this page"),
                          # "bright = high; " dropped (2026-11-02): S21 clipped it to "not scor". Bright-high is the paper's
                          # standard ramp; the gray swatch is the one thing a reader cannot infer
                          sub_in = "gray = not scored",
                          pt_in = CAG_LABEL_PT) {
  # `pt_in` EXISTS BECAUSE THE KEY'S TEXT IS SIZED IN POINTS AND ITS TILE IS SIZED IN COLUMNS.
  # The note below says a grid cell is "~2.2 in" -- true of a 4-column gallery. At VEG_NCOL = 5
  # the cell is narrower, the SAME strings run off the tile, and ggplot clips them mid-word:
  # figure S16 shipped "DCV count per neuro / scaled to this endoc / bright = high; grey = not s"
  # before this was parameterised. Callers with narrow cells pass a smaller `pt_in`; shortening
  # the strings instead would have cost the grey swatch's meaning, which is the one thing on the
  # key a reader cannot infer. Defaults are unchanged, so no existing caller moves.
  n <- length(cols_in)
  if (length(labs_in) != n + 1L)
    stop("cluster anatomy key: labs_in needs ", n + 1L, " edge labels for ", n, " bins.")
  d <- data.frame(i = seq_len(n), col = cols_in)
  # NOT every break is labelled. The top bins are 99, 99.9, 100 and at this size their labels
  # overlapped into an unreadable smear -- the first render read "99 99.9100". The bins are all
  # still drawn; only the crowded labels are dropped, and the omitted edge is between two labels
  # that remain, so nothing is misread as a boundary it is not.
  lab <- labs_in
  ggplot(d, aes(x = i, y = 1)) +
    geom_tile(fill = d$col, width = 1, height = 0.5) +
    annotate("text", x = seq_len(n + 1) - 0.5, y = 0.68, label = lab, vjust = 1,
             size = pt_size(pt_in - 1), colour = "black") +
    # TWO LINES, because one ran off the tile. A grid cell here is ~2.2 in and the single-line
    # title was clipped mid-word ("within datas"), which is the ggplot title behaviour the
    # project already documents -- it draws full length and the device cuts it.
    annotate("text", x = 0.5, y = 1.58, label = title_in[1],
             hjust = 0, vjust = 0, size = pt_size(pt_in), colour = "black",
             fontface = "bold") +
    annotate("text", x = 0.5, y = 1.43, label = title_in[2],
             hjust = 0, vjust = 0, size = pt_size(pt_in), colour = "black",
             fontface = "bold") +
    annotate("text", x = 0.5, y = 1.28, label = sub_in,
             hjust = 0, vjust = 0, size = pt_size(pt_in - 1), colour = "black") +
    geom_tile(data = data.frame(i = n + 1.6, y = 1), aes(x = i, y = y),
              fill = CAG_DCV_NA, width = 1, height = 0.5, inherit.aes = FALSE) +
    scale_x_continuous(limits = c(0.2, n + 2.4)) +
    scale_y_continuous(limits = c(0.5, 1.85)) +
    theme_void() + theme(legend.position = "none")
}

#' Which tissue each cluster lives in, from its BANC members' `banc_region`.
#'
#' Shared by this gallery and figure 4e (panels_cluster_influence_gallery.R), so the two pages
#' route a cluster to the same dataset and order it the same way. `is_vnc` is the >0.5 routing
#' (draw in BANC on the cord surface); `rank` is 1 brain-only (<=20% cord), 2 crossing, 3
#' cord-only (>=80%), 0 unmeasured.
.cag_cluster_tissue <- function(mem, clusters) {
  vnc_share <- mem$banc %>% dplyr::left_join(dplyr::filter(mem$cl, dataset == "BANC"), by = "ct") %>%   # BANC rows only: a type's FAFB row may sit in another cluster
    dplyr::filter(!is.na(cluster)) %>% dplyr::group_by(cluster) %>%
    dplyr::summarise(v = mean(region %in% "ventral_nerve_cord", na.rm = TRUE), .groups = "drop")
  share <- stats::setNames(vnc_share$v, vnc_share$cluster)
  rank <- vapply(clusters, function(cl) {
    v <- share[cl]
    if (is.na(v)) 0L else if (v >= 0.8) 3L else if (v <= 0.2) 1L else 2L
  }, integer(1))
  list(share = share, rank = rank, is_vnc = stats::setNames(vnc_share$v > 0.5, vnc_share$cluster))
}

#' Build the 28-cluster anatomy gallery (supplement-13).
#'
#' WHAT THIS PANEL WOULD HAVE TO BECOME TO SHOW EVERYTHING.
#' The caps cannot simply be lifted, for the reasons recorded beside them above. Showing all
#' 5,389 members of all 1,298 paired types needs a display that does not key members by
#' colour, because that is the thing that breaks first. Three routes, in order of preference:
#'
#'  1. DROP THE PER-TYPE COLOUR AND DRAW THE WHOLE CLUSTER AS ONE MASS. Every member of every
#'     paired type in one colour (or shaded by soma DCV density, which is the paper's own
#'     convention and would make the panel say something a gallery currently does not). The
#'     panel then answers "where does this cluster live", which is what it is really for, and
#'     it scales to 505 neurons because it no longer needs a legend. Identity moves out of the
#'     picture into a companion table of the cluster's cell types. Still needs the meshes, so
#'     it wants a per-cluster PNG cache with a file.exists() skip, assembled from images
#'     rather than re-rendered on every build_figures() run.
#'  2. KEEP THE KEY, RAISE ONLY THE MEMBER CAP. All members of the 6 commonest paired types is
#'     1,787 neurons (~45 min of render) and stays inside the palette. This is the honest
#'     increment: "all copies of the types we show", not "all types". It answers the
#'     reproducibility half of ASB's request (within-type consistency, both hemispheres)
#'     without pretending to be exhaustive.
#'  3. ONE PAGE PER CLUSTER. 28 pages is an atlas, not a supplement. It belongs as a
#'     supplementary data file if wanted.
#'
#' Whichever is chosen, the panel subtitle and the supplement-13 legend must state the
#' sampling explicitly -- at present they state the caps, which is right, and any change has
#' to keep that true.
#' The S2 idiom for a mesh gallery (ASB, 2026-11-03: "as we show the nat.ggplot images of S2, no EM
#' insert"): neurons in the house dark grey `mark_dark`, their detected DCVs in the `dcv_em` amber, drawn by
#' the SAME dcv_points() that panels_chosen_cell_types.R uses. Returns the fetcher for
#' `.cag_tile_prep(dcv_fetch =)` and the colours for `.cag_panel(neuron_col =, dcv_col =)`.
#' Both datasets draw whole-cell NP-DCVs on the final class call. The page caps a tile at 2,500 dots and holds ~15,000 neurons,
#' so it reads a uniform per-tile sample (O2 script gallery_np_final_extract.py --tiles), not every detection.
CAG_NP_SAMPLE <- "data/si_gallery/s21_np_dcv_final_sample.parquet"
.cag_s2_style <- function(ds_name) {
  if (!exists("fafb_dcv_coordinates")) source("R/figures/panels_chosen_cell_types.R")
  list(dcv_fetch = function(ids) {
         if (!file.exists(CAG_NP_SAMPLE)) stop(CAG_NP_SAMPLE, " ABSENT: see O2 script gallery_np_final_extract.py --tiles")
         ids <- as.character(ids)
         d <- arrow::open_dataset(CAG_NP_SAMPLE) %>% dplyr::filter(dataset == !!ds_name, root_id %in% ids) %>%
           dplyr::select(x, y, z) %>% dplyr::collect() %>% as.data.frame()
         if (nrow(d)) d else NULL
       },
       neuron_col = house_col("mark_dark"), dcv_col = paper_col("dcv_em"))
}

# A tile here holds up to ~190 neurons, so at the house 15,000 cap the amber saturated and hid the
# neurons (seen 2026-11-03, first build). 2,500 uniformly subsampled detections per tile leave the grey visible.
CAG_DCV_CAP <- 2500L

build_cluster_anatomy_gallery <- function() {
  .cag_tile_caveats <<- list()   # collected per tile, reported below for the legend to carry
  mem <- .cag_members()
  if (is.null(mem)) return(invisible(NULL))
  clusters <- unique(mem$cl$cluster)
  clusters <- clusters[order(as.integer(sub("^C", "", clusters)))]   # C1..C28, not C1,C10,...
  # SURFACE MESHES, not point clouds -- geom_neuron renders the object.
  surf_f <- tryCatch(elmr::FAFB.surf, error = function(e) NULL)
  surf_v <- tryCatch(bancr::banc_vnc_neuropil.surf, error = function(e) NULL)
  # THE WHOLE BANC CNS. KEPT AS THE FALLBACK ONLY -- no tile uses it today (2026-09-22).
  # It was the surface for every BANC tile, justified by "efferents are not a cord population --
  # the neurosecretory ones are in the brain". That reasoning belonged to a single combined
  # efferent tile; the set is now split into `efferent_brain` (FAFB) and `efferent_vnc` (BANC),
  # so the cord tile is a cord population and draws on `surf_v`. This stays as the `else` branch
  # for any future BANC set that is genuinely whole-CNS.
  surf_b <- tryCatch(bancr::banc.surf, error = function(e) NULL)
  rot_b  <- local({ m <- bancr:::banc_rotation_matrices[["front"]]; m[1:3, 4] <- 0; m })
  if (is.null(surf_f) || is.null(surf_v)) {
    warning("cluster anatomy: a neuropil surface is unavailable -- gallery SKIPPED rather ",
            "than drawn without its outline.", call. = FALSE); return(invisible(NULL)) }
  rot_f <- local({ m <- diag(4); m[2, 2] <- -1; m })
  rot_v <- local({ m <- bancr:::banc_rotation_matrices[["vnc"]]; m[1:3, 4] <- 0; m })
  # ASB: "Just use FAFB for the brain, and BANC for the VNC." A cluster is drawn ONCE, in the
  # dataset that actually reconstructs the region it occupies -- FAFB is brain-only, so a
  # nerve-cord cluster has no FAFB anatomy to show, and drawing both halves said the same
  # thing twice across a doubled page.
  tis <- .cag_cluster_tissue(mem, clusters)
  is_vnc <- tis$is_vnc
  # ORDER: BRAIN FIRST, THEN CROSSING, THEN NERVE CORD (ASB, 2026-08-12: "neuroanatomy images:
  # brain first, then VNC. Do any clusters cross?"). Measured: taking >=80% of members in one
  # tissue as pure, 24 clusters are brain-only, 3 cord-only and exactly ONE crosses -- C15, at
  # 69.2% cord / 30.8% brain when first measured, 80% cord on the 2026-08-21 embedding. So his third category is real but is a single cluster, and it is
  # placed between the two blocks and labelled, rather than being silently filed as cord by the
  # >0.5 routing (which is what used to happen and hid its brain third).
  .share <- tis$share
  .tissue_rank <- tis$rank
  .n_cross <- sum(.tissue_rank == 2L)
  message(sprintf("  gallery order: %d brain-only, %d CROSSING, %d cord-only",
                  sum(.tissue_rank == 1L), .n_cross, sum(.tissue_rank == 3L)))
  clusters <- clusters[order(.tissue_rank, as.integer(sub("^C", "", clusters)))]

  # ---- PREP EVERY TILE, THEN FRAME EACH BLOCK, THEN DRAW --------------------
  # THREE PHASES, WHERE THERE USED TO BE ONE (2026-09-22). A block's drawing window is the
  # union of what EVERY tile in that block draws, which is not known until all of them have
  # been fetched, decapitated and filtered -- so a loop that prepared and drew one tile at a
  # time could only frame each tile on its own contents, which is precisely what made the same
  # neuropil silhouette a different size and position in every tile of the page (the note above
  # CAG_WIN_PAD has the measurement and the history).
  #
  # A BLOCK IS A SURFACE PLUS A ROTATION. Three are defined and two carry tiles: `cns` has had
  # none since the extra sets were split into a brain tile and a cord tile, and is kept for the
  # same reason `surf_b` is.
  blk <- list(brain = list(surf = surf_f, rot = rot_f, what = "FAFB brain (front)"),
              cord  = list(surf = surf_v, rot = rot_v, what = "BANC nerve cord (vnc view)"),
              cns   = list(surf = surf_b, rot = rot_b, what = "BANC whole CNS (front)"))
  preps <- list(); pblock <- character(0)
  for (cl in clusters) {
    vk <- isTRUE(is_vnc[[cl]])
    # SHORTENED. `cluster_label(wrap = 22)` wraps the
    # name and the NEXT line pastes this note onto the already-wrapped last line, so the suffix
    # pushes that line past the width the wrap exists to enforce -- which is why only the two
    # tiles that carry a note (C7, C10) overflowed and every other caption is fine. Re-flowing
    # is BLOCKED: the comment beside `.counts` in `.cag_tile_prep()` records that a fourth line
    # does not fit a gallery tile, because the label band is derived from the line count and the
    # afferent tile's caveat then overlapped the brain surface. So the remedy is a shorter note,
    # not a re-wrap. The tile already draws both territories, so the "brain + cord: " prefix was
    # restating what the picture shows; the percentage is the part that is not visible.
    .note <- if (isTRUE(.tissue_rank[[cl]] == 2L))
      sprintf("(%.0f%% cord)", 100 * .share[[cl]]) else NULL
    b <- if (vk) "cord" else "brain"
    pk <- .cag_tile_prep(cl, if (vk) "banc" else "fafb", mem, blk[[b]]$surf, blk[[b]]$rot,
                         if (vk) .cag_fetch_banc else .cag_fetch_fafb, .note, vnc_panel = vk,
                         dcv_fetch = .cag_s2_style(if (vk) "banc" else "fafb")$dcv_fetch,
                         dcv_cap = CAG_DCV_CAP)
    if (is.null(pk)) { warning("cluster anatomy: cluster ", cl, " has no drawable members -- ",
                               "OMITTED from the page; check the mesh fetches.", call. = FALSE); next }
    preps[[cl]] <- pk; pblock[[cl]] <- b
    message("  prepared cluster ", cl, if (vk) " (BANC, nerve cord)" else " (FAFB, brain)")
  }
  if (!length(preps)) { warning("cluster anatomy: no cluster produced a panel -- SKIPPED."); return(invisible(NULL)) }
  # the two populations the embedding cannot hold, prepared by the SAME .cag_tile_prep()
  for (nm in names(.extra <- .cag_extra_sets())) {
    e <- .extra[[nm]]
    # ROUTED ON e$vnc, NOT ON e$ds: the efferent nerve-cord tiles show just the VNC. There are a
    # brain tile and a cord tile (`efferent_brain` is fafb, `efferent_vnc` is banc), so the cord
    # tile is drawn on the cord surface; `afferent_vnc` follows the same rule. With the cord
    # surface `surf_v`, the decapitation lands at the VNC surface's own leading edge.
    # IT ALSO CHOOSES THE BLOCK, so these tiles share their window with the cluster
    # tiles they sit beside -- an efferent cord tile framed on its own neurons would have drawn
    # the cord at a different size from the cord clusters two rows above it.
    b <- if (e$ds == "fafb") "brain" else if (isTRUE(e$vnc)) "cord" else "cns"
    ft <- if (e$ds == "fafb") .cag_fetch_fafb else .cag_fetch_banc
    pk <- .cag_tile_prep(nm, e$ds, mem, blk[[b]]$surf, blk[[b]]$rot, ft, vnc_panel = e$vnc,
                         pick_in = e$pick, head_in = e$head, sub_in = e$sub,
                         blank_note = e$blank, dcv_fetch = .cag_s2_style(e$ds)$dcv_fetch, dcv_cap = CAG_DCV_CAP)
    if (is.null(pk)) { message("  ", nm, " tile: no drawable members, omitted"); next }
    preps[[nm]] <- pk; pblock[[nm]] <- b
    message(sprintf("  prepared %s tile (%s, %d neurons)", nm, toupper(e$ds), nrow(e$pick)))
  }
  # ONE WINDOW PER BLOCK. `n_labels` is the MAXIMUM over the block, so the label band is a
  # constant number of data units inside it and costs the same inches in every one of its
  # tiles; a tile with fewer lines gets more headroom, not a different scale.
  wins <- list()
  for (b in unique(unname(pblock))) {
    ix <- names(pblock)[pblock == b]
    wins[[b]] <- .cag_window(blk[[b]]$surf, blk[[b]]$rot,
                             bbs = lapply(preps[ix], `[[`, "bb"),
                             n_labels = max(vapply(preps[ix], function(p) length(p$labels),
                                                   integer(1))),
                             what = sprintf("%s, %d tile(s)", blk[[b]]$what, length(ix)))
    message("  ", .cag_window_line(wins[[b]]))
  }
  # ONE ASPECT FOR EVERY BLOCK, so the labels of the bottom cell types align. Each tile's labels
  # hang from the top of its PANEL, and coord_equal centres a panel vertically in its grid cell --
  # so a cord or CNS tile (a flatter window) would sit lower in the same row as a brain tile, and
  # its title block too. Extending every flatter window DOWNWARD to the tallest block's aspect gives
  # all panels one shape, so every title starts at the same height and the extra room falls in
  # the empty space under the anatomy. The label band at the top is untouched.
  .asp_max <- max(vapply(wins, function(w) w$aspect, numeric(1)))
  for (b in names(wins)) {
    w <- wins[[b]]; extra <- (.asp_max - w$aspect) * diff(w$x)
    if (extra > 0) {
      w$y[1] <- w$y[1] - extra
      w$h_need <- w$h_need + CAG_CELL_W * (.asp_max - w$aspect)
      w$aspect <- .asp_max
      wins[[b]] <- w
    }
  }
  rows <- list()
  for (nm in names(preps)) {
    st <- .cag_s2_style(if (grepl("^C[0-9]+$", nm)) (if (pblock[[nm]] == "cord") "banc" else "fafb")
                        else (.extra[[nm]]$ds))
    rows[[nm]] <- .cag_panel(preps[[nm]], wins[[pblock[[nm]]]], neuron_col = st$neuron_col,
                             dcv_col = st$dcv_col)
    message("  rendered ", nm)
  }
  # SAY WHAT THE LEGEND NOW HAS TO CARRY. A caveat that was moved off a tile and then never
  # written into the lead is simply a lost caveat, so the build names them every time.
  if (length(.cag_tile_caveats))
    message("  tile caveats MOVED TO THE LEGEND -- the S21 lead must state these:\n",
            paste(sprintf("    %s: %s", names(.cag_tile_caveats),
                          unlist(.cag_tile_caveats)), collapse = "\n"))
  ncol_grid <- CAG_NCOL
  # PER-ROW HEIGHTS FROM THE MEASURED NEED: a grid row is as tall as its tallest
  # panel's label-fit requirement, floored at the old uniform 2.1 in so brain rows do not
  # shrink. The stop() below is the overflow guard the review asked for: if a panel ever
  # needs more than its row was given -- a future edit re-fixing the heights, more names,
  # a new rotation -- the build ERRORS instead of shipping a page that clips mid-glyph.
  h_need <- vapply(rows, function(p) { v <- attr(p, "cag_h_need"); if (is.null(v)) 2.1 else v },
                   numeric(1))
  row_id <- ceiling(seq_along(rows) / ncol_grid)
  row_hs <- as.numeric(tapply(pmax(h_need, 2.1), row_id, max))
  over <- h_need > row_hs[row_id] + 1e-6
  if (any(over))
    stop("cluster anatomy: panel(s) ", paste(names(rows)[over], collapse = ", "),
         " need more height than their grid row was allocated -- the name list would clip ",
         "mid-glyph. Fix the row allocation, never ship the clip.")
  fig <- patchwork::wrap_plots(rows, ncol = ncol_grid, heights = row_hs) +
    patchwork::plot_annotation(
      title = "The anatomy of every DCV-rich connectivity cluster",
      subtitle = paste(
        paste(
          "One panel per cluster, drawn as RENDERED MESHES (nat.ggplot::geom_neuron) over the",
          "region's own neuropil surface. Each cluster appears ONCE, in the dataset that",
          "reconstructs the region it occupies: FAFB for brain clusters, BANC for nerve-cord",
          "clusters. EVERY cell type with both a left and a right copy is drawn, one neuron per",
          "side, so no member of the embedding is left off the page. Neurons are gray; the amber",
          "dots are their whole-cell NP-DCV detections, a uniform random subsample of at most 2,500 per tile. The afferent",
          "tile carries axonal detections, its somata being outside the volume. Color does not",
          "encode cell type, whose full membership is Supplemental Data 4."),
        "Clusters from the joint connectivity embedding (figure 5b)."),
      theme = theme_house())
  # the saved height is the SUM of the measured row heights, not rows x a constant --
  # a taller nerve-cord row must buy real inches or its labels clip anyway
  save_panel(fig, "soma_dcv_cluster_anatomy_gallery_combined", w = (PAGE_W - 8 / 72) / 0.625,
             h = 1.096 + sum(row_hs), fig = "figure_6",
             h_main = 0.365 + sum(row_hs))
  # THE SIDECAR EXISTS FOR THE STAMP, AND THIS IS THE PANEL THE STAMP WAS BUILT FOR.
  # This build takes ~45 minutes and reads data/derived/clusters/cluster_names.csv ONCE, at the start
  # (cluster_label(), called by .cag_tile_prep()). On 2026-09-01 a name was corrected WHILE a
  # run was in flight and the finished page carried the corrected C3 beside the stale C6 --
  # every mtime in the right
  # order, the content wrong, and nothing able to say so. `cluster_names = TRUE` records the
  # name state this render actually used; R/process/check_cluster_name_stamp.R (removed in aeac5733bf) compares it with
  # the live one. It also had NO stats sidecar at all until now, so there was nowhere to put it.
  write_stat_sidecar(
    "figures/figure_6/links/soma_dcv_cluster_anatomy_gallery_combined",
    "Anatomy of every DCV-rich connectivity cluster (rendered meshes)",
    c(sprintf("Tiles drawn: %d, in %d row(s) of %d.", length(rows), length(row_hs), ncol_grid),
      sprintf("Row heights (in): %s; saved height %.3f.",
              paste(sprintf("%.2f", row_hs), collapse = ", "), 1.096 + sum(row_hs)),
      "Row height is the measured label-fit need of the tallest tile in that row, floored at 2.1 in; a tile needing more than its row errors rather than shipping a clipped page.",
      "SHARED DRAWING WINDOWS, one per block -- a block being one neuropil surface seen through one rotation. Every tile of a block is drawn with the SAME coord_equal(xlim, ylim, expand = FALSE), so its silhouette is the same size in the same place in all of them; tiles used to end in a bare coord_equal() and framed themselves one by one. The windows this build used:",
      unname(vapply(wins, .cag_window_line, "")),
      "Tile titles carry approved cluster names from data/derived/clusters/cluster_names.csv, which is why this sidecar is stamped.",
      "Neurons are drawn in the house gray and their DCV detections in the dcv_em amber (supplement 2's idiom); detections are subsampled uniformly to at most 2,500 per tile."),
    cluster_names = TRUE)
  invisible(fig)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
