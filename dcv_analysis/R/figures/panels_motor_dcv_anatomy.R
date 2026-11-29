#!/usr/bin/env Rscript
########################################################################
#### DCV-rich BANC motor neurons, tiled by the body part they move ####
########################################################################
# THE SPECIFICATION, in three instalments, the third of which reverses part of the second.
#
#   2026-08-30 (ASB): "As figure_S19d we want a nat.ggplot of all the DCV-rich motor neuron types
#     in BANC. Show the brain and vnc separately using bancr::banc_decapitate."
#   2026-09-03 (ASB): "Figure_S6d need to just show DCV rich motor cell types (no longer color by
#     DCV density), coloured by their body_part_effector. ... The brain and VNC should be scale
#     matched."
#   2026-09-22 (ASB): "enlarge the neuroanatomy images; zoom to the GNG rather than drawing the
#     whole brain, most of which is blank; tile the space, facet on body-part effector, colour
#     neurons by soma DCV density."
#
# WHY THE THIRD IS NOT A CONTRADICTION OF THE SECOND, and why the 2026-09-03 argument still
# stands. That instruction removed a DCV colour because effector WAS the colour channel: it was a
# choice between two encodings for one channel, and DCV lost because every neuron here is
# DCV-rich by the cell-type median, so the colourbar spent itself telling the reader that the
# cells chosen for being DCV-rich are DCV-rich. The third instalment moves effector to the TILE,
# which frees the channel, so nothing has to lose. The old argument still defeats a paper-wide
# PERCENTILE domain, which is why this panel does not use one -- see .mn_bins(), where the
# measurement that settles it is recorded.
#
# WHAT IS DRAWN, one tile per (region x effector): the block's neuropil surface in grey, then
# that effector's neurons grouped by colour bin. The brain block is framed on the SEZ rather than
# the whole brain, which is the zoom ASB asked for. MN_SCALE_MATCHED carries the one instruction
# that could not be kept alongside that zoom, with the measurement that shows why.
#
# WHY DECAPITATE RATHER THAN SORT BY SOMA. `banc_decapitate` cuts GEOMETRY at y = 325000, so the
# half of a neuron that leaves its own region is not drawn. Sorting whole neurons by soma
# position alone would put a cord neuron's entire ascending arbour in the cord block. BOTH rules
# are applied: the SOMA decides which block a neuron appears in (ASB, 2026-09-01 -- before that a
# cord neuron's ascending arbour appeared in the brain tile carrying no soma and no vesicles,
# which reads as "motor neurons in the brain with no DCVs"), and the CUT decides how much of it
# is drawn there. A neuron therefore appears in exactly ONE tile.
#
#   Rscript R/figures/panels_motor_dcv_anatomy.R
suppressMessages({ library(dplyr); library(ggplot2); library(patchwork) })
source("R/startup/load_light.R")
if (!exists("dcv_decimate_any")) source("R/process/mesh_decimate.R")

MN_FACES     <- 9000L    # 9000 (ASB: "must use neuron meshes not skeletons" -- the source is meshes; at fewer faces decimation makes them read as wireframe at drawn size)
MN_BATCH     <- 20L      # ids per CloudVolume call
MN_MIN_N     <- 10L      # effectors rarer than this are folded into "other"
# OUT OF THE REPO (ASB, 2026-09-29). Was data/banc/mesh_cache, 2,330 files and 4.8 GB.
MESH_DIR     <- dcv_mesh_cache("banc")

#' Every DCV-rich BANC motor neuron. DCV-rich is a CELL-TYPE call on the median --
#' never per neuron -- and the threshold is the one computed once in R/process/compute_threshold.R.
.mn_select <- function() {
  .rc <- dcv_rich_cut("banc"); thr <- .rc$cut   # the DCV-rich call on soma NP-DCV density (ROADMAP §790)
  m <- banc.dcv %>%
    dplyr::filter(super_class %in% "motor", !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0)
  # NEUROSECRETORY CELLS ARE NOT MOTOR NEURONS (ASB, 2026-08-31: "Some non-motor neurons seem
  # to be plotted?"). banc_888 carries at least one abdomen_neurosecretory_cell with
  # super_class == "motor"; a panel titled motor must not draw it. Excluded LOUDLY.
  nsec <- grepl("neurosecretory", dplyr::coalesce(as.character(m$cell_class), ""), ignore.case = TRUE) |
          grepl("neurosecretory", dplyr::coalesce(as.character(m$cell_sub_class), ""), ignore.case = TRUE)
  if (any(nsec)) {
    warning("motor anatomy: EXCLUDING ", sum(nsec), " neurosecretory neuron(s) that carry ",
            "super_class == 'motor' upstream (", paste(unique(stats::na.omit(
              dplyr::coalesce(as.character(m$cell_class[nsec]), as.character(m$cell_sub_class[nsec])))),
              collapse = ", "), ") -- they are not motor neurons.", call. = FALSE)
    m <- m[!nsec, , drop = FALSE]
  }
  rich <- m %>% dplyr::group_by(cell_type) %>%
    dplyr::summarise(med = stats::median(.data[[.rc$col]], na.rm = TRUE), .groups = "drop") %>%
    dplyr::filter(!is.na(med), med > thr)
  d <- m %>% dplyr::filter(cell_type %in% rich$cell_type,
                           !is.na(banc_root_id), banc_root_id != "",
                           !is.na(banc_id), banc_id != "")
  # the percentile is taken against EVERY scored BANC neuron, not against these
  ref <- banc.dcv$banc_soma_dcv_density
  ref <- ref[is.finite(ref) & ref > 0]
  if (!length(ref)) stop("motor anatomy: no BANC DCV values to set the color scale")
  d$pct <- 100 * stats::ecdf(ref)(d$banc_soma_dcv_density)
  eff <- d$body_part_effector
  eff[is.na(eff) | eff == ""] <- "unknown"
  keep <- names(which(table(eff) >= MN_MIN_N))
  # FOLDED, AND SAID SO. 15 effectors is more than a small legend can carry legibly; the rare ones
  # go to "other" and the caption names them, rather than quietly vanishing into a colour.
  d$effector <- ifelse(eff %in% keep, eff, "other")
  attr(d, "folded") <- sort(setdiff(unique(eff), keep))
  attr(d, "threshold") <- thr
  attr(d, "n_types") <- dplyr::n_distinct(d$cell_type)
  d
}

#' Meshes, cached per id and decimated once. Fetched in batches because a CloudVolume call costs
#' far more in setup than in payload.
.mn_meshes <- function(ids) {
  dir.create(MESH_DIR, showWarnings = FALSE, recursive = TRUE)
  fs <- file.path(MESH_DIR, sprintf("%s_f%d.rds", ids, MN_FACES))
  need <- ids[!file.exists(fs)]
  if (length(need)) {
    raw <- file.path(MESH_DIR, paste0(need, ".rds"))
    todo <- need[!file.exists(raw)]
    for (i in seq(1, max(1, length(todo)), by = MN_BATCH)) {
      if (!length(todo)) break
      chunk <- todo[i:min(i + MN_BATCH - 1L, length(todo))]
      chunk <- chunk[!is.na(chunk)]
      if (!length(chunk)) next
      message("  fetching meshes ", i, "-", i + length(chunk) - 1L, " of ", length(todo))
      got <- tryCatch(bancr::banc_read_neuron_meshes(chunk), error = function(e) { warning("panels_motor_dcv_anatomy.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
      if (is.null(got)) {
        warning("motor anatomy: mesh batch starting ", chunk[1], " FAILED -- those neurons are ",
                "NOT drawn and the caption says how many were lost.", call. = FALSE); next
      }
      for (id in chunk) {
        v <- tryCatch(got[[id]], error = function(e) NULL)
        if (!is.null(v)) saveRDS(v, file.path(MESH_DIR, paste0(id, ".rds")))
      }
    }
    for (id in need) {
      f <- file.path(MESH_DIR, paste0(id, ".rds"))
      if (!file.exists(f)) next
      v <- tryCatch(readRDS(f), error = function(e) { warning("panels_motor_dcv_anatomy.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
      if (is.null(v)) next
      saveRDS(dcv_decimate_any(v, MN_FACES, what = id),
              file.path(MESH_DIR, sprintf("%s_f%d.rds", id, MN_FACES)))
    }
  }
  out <- stats::setNames(lapply(ids, function(id) {
    f <- file.path(MESH_DIR, sprintf("%s_f%d.rds", id, MN_FACES))
    if (file.exists(f)) tryCatch(readRDS(f), error = function(e) { warning("panels_motor_dcv_anatomy.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL }) else NULL
  }), ids)
  out
}

# ---------------------------------------------------------------------------------------------
# THE GRID. One tile per (region x effector), not one tile per region. ASB, 2026-09-22:
# "tile the space, facet on body-part effector". `facet_wrap` cannot do it -- nat.ggplot's
# geom_neuron builds each layer's data internally (X/Y/Z/group only) and installs its own fill
# scale per call, so there is no facet variable in the data and a facet would replicate every
# neuron into every panel. Every mesh gallery in this repo is patchwork tiles; so is this.
#
# THE REGION IS PART OF THE TILE KEY, not just the effector, because the two regions are drawn in
# different projections on different surfaces. `neck` is the only effector that straddles them
# (8 brain, 9 cord, measured 2026-09-22), and it appears in both blocks with the region in its
# name -- a silent split would read as two different populations.
# 5 -> 6 columns (aesthetic review 2026-11-04): with 5, the three brain tiles and the key each sat on a
# half-empty row and the panel drew in three rows. With 6 the brain row holds the key in its spare cells
# and the six cord tiles fill the second row, so the panel is two rows of ONE grid (see the layout below).
MN_NCOL          <- 6L
MN_LAB_IN        <- 0.20     # saved inches reserved at the top of each tile for its name
MN_PAD           <- 1.04     # the window is the content bbox plus 2% on each side
MN_BAR_NM        <- 100000   # the drawn scale bar, 100 um
# Key names that would otherwise collide (aesthetic review 2026-11-04). BANC's `leg_motor_neuron` class does not
# say which leg -- its neurons sit in all three leg tiles -- while `hind_leg_motor_neuron` is a separate class, so
# "leg" beside "hind leg" read as if the hind-leg tile should be brown. The classes are kept as BANC has them.
MN_KEY_LABEL     <- c(leg_motor_neuron = "leg (unspecified)")

# THE BRAIN FRAME IS THE SEZ BLOCK, NOT THE BRAIN (ASB, 2026-09-22: "zoom to the GNG rather than
# drawing the whole brain, most of which is blank"). GNG alone is 229,474 nm wide in the front
# projection and the proboscis and pharyngeal motor neurons run outside it, so the frame is the
# GNG with the neuropils it is continuous with -- 284,315 nm, against 780,162 for the whole brain.
MN_BRAIN_REGIONS <- c("ITO_midbrain_GNG", "ITO_midbrain_PRW", "ITO_midbrain_SAD",
                      "ITO_midbrain_AMMC_L", "ITO_midbrain_AMMC_R")

# ONE SCALE FOR BOTH BLOCKS, OR ONE PER BLOCK. THIS IS THE ONE PLACE THE TWO ASB INSTRUCTIONS
# CANNOT BOTH HOLD, and the constant exists so the choice is one word rather than a rewrite.
#
#   2026-09-03: "The brain and VNC should be scale matched."
#   2026-09-22: "zoom to the GNG rather than drawing the whole brain, most of which is blank."
#
# MEASURED, which is what makes them incompatible. Each block's window must hold its
# own surface AND the neurons that leave it: the cord block spans 717,542 nm in x (the VNC
# neuropil is 512,743 and the leg and abdominal nerves run outside it), the brain block 343,188.
# A shared window is therefore ~746,000 nm wide -- so the brain tiles would be framed 746,000 nm
# across to show a 284,315 nm SEZ, which is 96% of the 780,162 nm whole-brain frame. Scale
# matching does not merely cost some white space here; it CANCELS THE ZOOM ASB ASKED FOR.
#
# Every tile carries a 100 um scale bar drawn in DATA coordinates, which makes the scale legible
# without any nm-per-inch claim; the window widths are printed in the subtitle, the sidecar and
# the legend. TRUE (ASB: "neuroanatomy facets need to be better aligned"): with FALSE each block's
# window is its own union-of-drawn-extent, so the brain tiles and the cord tiles run at different
# nm-per-inch and the two rows do not register. TRUE sets `spanx[] <- max(spanx)`, which makes the
# scales equal by construction. NB this fixes the SCALE, not the FRAMING: the centring is still per
# block (`cx`, `cy` from each block's own window), so the tiles are the same size without being
# registered to a common landmark; "aligned" could mean either, and the y centring has no switch.
MN_SCALE_MATCHED <- TRUE

#' Neuron colour: the BANC `cell_class` (ASB, 2026-11-03: "Color neurons by cell class, rather than by
#' DCV density"). The class labels are keys of settings/paper_colours.csv (type `cell_class`), so the
#' palette lives in the one place colour is allowed to. Soma DCV density no longer colours anything
#' here: every neuron belongs to a DCV-rich type by the selection, so the colour only restated it.
.mn_class_levels <- function(x) {
  lv <- names(sort(table(x), decreasing = TRUE))
  miss <- setdiff(lv, names(paper.cols))
  if (length(miss)) stop("motor anatomy: no paper_colours.csv key for cell class(es): ", paste(miss, collapse = ", "))
  lv
}

#' The ORDER of the grid, head to tail (ASB, 2026-11-03: "Facet neuroanatomy into a grid. Arrangement is
#' rather illogical"). Ranking by neuron count would put a different effector first in each
#' block. Brain row, then the cord from the legs backwards, so a body part sits in the same place
#' on every rebuild; `other` (effectors with fewer than MN_MIN_N neurons) closes each block.
MN_ORDER <- list(brain = c("proboscis", "pharynx", "other"),
                 cord  = c("front_leg", "middle_leg", "hind_leg", "haltere", "abdomen", "other"))

#' Project into the tile's drawn coordinates -- THE ROTATION BLOCK ONLY, NO TRANSLATION.
#'
#' This must match what `nat.ggplot` actually does, not what the matrix offers. Its
#' `ggplot2_neuron_path.mesh3d` projects with `rotation_matrix[, 1:3] %*% t(vertices)`: it takes
#' COLUMNS 1:3 and DROPS column 4, so the translation never enters the drawing. Every other mesh
#' panel in this repo zeroes that column at the call site for the same reason
#' (`panels_cluster_anatomy_gallery.R`, `panels_vnc_endocrine_gallery.R`, `fafb_mesh_fetch.R`).
#'
#' THIS DOCSTRING SAID THE OPPOSITE UNTIL 2026-09-22 -- "`rot` carries a translation that the vnc
#' matrix uses ... so it has to be applied" -- and the code did apply it. `banc_rotation_matrices`
#' has a zero translation for `front` and **(169877, 8135, -598)** for `vnc`, so the brain block
#' was framed correctly and the CORD block's window sat 169,877 nm to the right of its own ink.
#' With `coord_equal(expand = FALSE)` that clips: in the committed 13:35 asset the VNC surface was
#' flush against the left edge of all five cord tiles with ~40% of each tile blank on the right,
#' and the `cord abdomen` arbour was cut flat. Textual checks cannot see that; opening the panel
#' can, and the tile I opened before committing was a BRAIN tile, where the translation is zero.
#'
#' A translation shifts `range()` by a constant and leaves `diff()` alone, so the spans, nm-per-inch
#' and row heights below are all unaffected. Only the window's POSITION moves.
.mn_proj <- function(z, rot) {
  xyz <- tryCatch(nat::xyzmatrix(z), error = function(e) NULL)
  if (is.null(xyz) || !nrow(xyz)) return(NULL)
  t(rot[1:3, 1:3] %*% t(as.matrix(xyz)))
}

#' One tile: the block's surface, then the neurons of one effector grouped by colour bin.
#'
#' GROUPED BY BIN, NOT DRAWN ONE BY ONE. `geom_neuron` takes a list and one colour, so 412 calls
#' become at most 7 per tile. It also installs its own `z` scale per call, which is why the key is
#' drawn by hand below instead of being a guide: a tile with seven layers would otherwise carry
#' seven colourbars titled "z", and `guides()` cannot suppress them because each is a scale.
.mn_tile <- function(by_bin, cols, surf, rot, win, lab, sy_lab, bar) {
  p <- ggplot()
  if (!is.null(surf))
    # AND THE GREY GOES BACK, in the same pass. "More opaque neurons" fails if the surface comes
    # up with them -- on figure 5's axis the fix was as much about pushing the context back as
    # about the subject. 0.20 -> 0.12.
    p <- p + ggrastr::rasterise(nat.ggplot::geom_neuron(x = surf, cols = c("grey90", "grey78"),
                                rotation_matrix = rot, alpha = 0.12), dpi = 300)
  for (b in seq_along(by_bin)) {
    if (!length(by_bin[[b]])) next
    cc <- cols[[b]]
    # STROKED, WHICH IS WHAT "MORE OPAQUE" ACTUALLY NEEDS (ASB: "neurons need to be more
    # opaque"). At alpha 0.85 the tiles still read as faint dust, because `geom_neuron.mesh3d` is
    # `geom_polygon(color = NA)`, so a 9,000-face neurite triangle -- ~100 nm in a tile spanning
    # most of a brain -- is far under one pixel and antialiases away whatever the opacity. Raising
    # alpha alone cannot fix a sub-pixel polygon. `dcv_stroked_neuron()` gives every triangle a
    # visible minimum width; alpha to 0.95 with it.
    #
    # lw 0.06, MEASURED BY LOOKING. At 0.22 the neurons come back solid -- the stroke is
    # per TRIANGLE, and a 9,000-face arbour at this tile size has enough of them that a heavy
    # stroke fills the whole arbour into a blob and deletes the morphology the panel is for. The
    # figure-5 axis panel uses 0.30 because its meshes are ~110,000 vertices drawn at 4.6 in; this
    # is a twelfth of that width. The stroke has to be sized to the drawn tile, not copied.
    # GUARDED, because `dcv_stroked_neuron()` returns NULL for an object it cannot project and
    # `ggrastr::rasterise(NULL)` dies with `UseMethod("rasterise", input)` -- an error naming the
    # dispatch rather than the cause.
    .lay <- dcv_stroked_neuron(by_bin[[b]], rot, cc, alpha = 0.95, lw = 0.06)
    if (!is.null(.lay)) p <- p + ggrastr::rasterise(.lay, dpi = 300)
  }
  y1 <- win$y[2] + sy_lab
  # THE TILE NAME LIVES INSIDE THE COORD, not in a plot title: these are sub-plots of a patchwork
  # and `strip_plot_labels()` recurses into them, so a labs(title=) is present in the draft asset
  # and GONE from the `_main` one the page draws. The band is the same number of NANOMETRES in
  # every tile, so it costs the same inches everywhere and cannot bend the scale.
  p <- p +
    annotate("text", x = mean(win$x), y = y1 - sy_lab / 2, label = lab,
             # HOUSE LADDER: 6 pt, the size the sibling mesh galleries (S19 a, e) name their tiles at;
             # larger sizes clip the longer names at the tile edge.
             size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black", hjust = 0.5, vjust = 0.5) +
    { if (!isFALSE(bar$draw)) annotate("segment", x = bar$x0, xend = bar$x0 + MN_BAR_NM, y = bar$y, yend = bar$y,
                                       linewidth = 0.4, colour = house_col("ink")) } +
    # THE BAR IS LABELLED ON THE FIRST TILE (aesthetic review 2026-11-04: a bare line said nothing); every tile
    # is at one scale, so one number serves the grid.
    # LEFT of the bar, level with it: above it the label clipped at the tile edge and met the anatomy
    # centred ABOVE the bar, upright mu (style spec 2026-11-09); was left of the bar
    # RIGHT-ALIGNED to the bar's end (layout fix 2026-11-11): centred, the label is wider than the bar and the tile
    # clipped it to "100 \u03bcr"; the bar ends 4% inside the tile edge, so a right-aligned label stays inside.
    { if (isTRUE(bar$label)) annotate("text", x = bar$x0 + MN_BAR_NM, y = bar$y + bar$gap, label = "100 \u03bcm",
                                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black",
                                      hjust = 1, vjust = 0) } +
    coord_equal(clip = "on", xlim = win$x, ylim = c(win$y[1], y1), expand = FALSE) +
    theme_void() + theme(legend.position = "none", plot.margin = margin(2, 2, 2, 2))
  p
}

#' The class key, drawn by hand as a cell of the grid rather than as a guide (see .mn_tile).
#'
#' LAID OUT IN INCHES of its own cell (aesthetic review 2026-11-04): it now sits in the brain row's spare cells,
#' which are wide and short, so the entries run in `n_col` columns of `n_row` lines with the title inline at
#' the left rather than above. `w_in`/`h_in` are the cell's saved size; the coord maps one unit to one inch.
.mn_key_tile <- function(lv, cols, w_in, h_in, n_row = 3L) {
  lab <- ifelse(lv %in% names(MN_KEY_LABEL), MN_KEY_LABEL[lv], gsub("_", " ", sub("_motor_neuron$", "", lv)))
  kd <- data.frame(i = seq_along(lv), lab = unname(lab), fill = factor(seq_along(lv)))
  title_w <- 0.75                                  # saved inches for "cell class"
  kd$col  <- (kd$i - 1L) %/% n_row
  # COLUMNS AS WIDE AS THEIR LONGEST NAME (6 pt drawn = 9.6 pt saved, ~0.075 in per character), spread over
  # the cell: equal columns put "leg (unspecified)" into the next column's swatch. 4 lines a column overprinted
  # their descenders in this short row, hence 3.
  need    <- tapply(nchar(kd$lab), kd$col, max) * 0.075 + 0.16
  col_w   <- need + max(0, (w_in - title_w - sum(need)) / length(need))
  pitch   <- min(0.17, h_in / (n_row + 0.4))       # line pitch: 6 pt drawn is 0.133 in saved
  top     <- h_in / 2 + (n_row - 1) * pitch / 2    # entries centred vertically in the row
  kd$x <- title_w + c(0, cumsum(col_w))[kd$col + 1L]
  kd$y <- top - ((kd$i - 1L) %% n_row) * pitch
  ggplot() +
    geom_tile(data = kd, aes(x = x + 0.06, y = y, fill = fill), width = 0.12, height = 0.09) +
    house_text(data = kd, aes(x = x + 0.16, y = y, label = lab), hjust = 0, vjust = 0.5, colour = "black") +
    # plain, at the entries' size (aesthetic review 2026-11-04: the bold title was decorative); the other key
    # titles on this page ("enrichment vs whole atlas") are plain too
    annotate("text", x = 0.02, y = top, hjust = 0, vjust = 0.5, size = pt_size(HOUSE_PT$text),
             fontface = "plain", family = "Helvetica", label = "cell class") +
    scale_fill_manual(values = stats::setNames(cols, as.character(seq_along(lv)))) +
    scale_x_continuous(limits = c(0, w_in), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, h_in), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void() +
    theme(legend.position = "none", plot.margin = margin(2, 2, 2, 2))
}

build_motor_dcv_anatomy <- function(slot_in = PAGE_W) {
  d <- .mn_select()
  message("motor anatomy: ", nrow(d), " neurons in ", attr(d, "n_types"), " DCV-rich motor types")
  ms <- .mn_meshes(as.character(d$banc_root_id))
  ok <- !vapply(ms, is.null, logical(1))
  if (!any(ok)) stop("motor anatomy: not one mesh could be read")

  thr <- attr(d, "threshold")
  lv  <- .mn_class_levels(d$cell_class)
  cls_cols <- unname(paper.cols[lv])
  d$bin <- match(d$cell_class, lv)   # colour index = cell class, most numerous first

  # EACH NEURON IS DRAWN IN ONE TILE ONLY -- the one its SOMA is in (ASB, 2026-09-01), and its
  # geometry is still cut at the decapitation plane so the half that leaves its own region is not
  # drawn either. invert = TRUE keeps the BRAIN: measured 2026-09-02 on bancr's own surfaces,
  # because the sign is not guessable from the argument's name and reasoning from the plane's
  # normal got it wrong once (brain 8, nerve cord 0, on a page that still rendered).
  d$region <- ifelse(d$banc_region %in% "ventral_nerve_cord", "cord", "brain")
  rots <- list(brain = tryCatch(bancr:::banc_rotation_matrices[["front"]], error = function(e) diag(4)),
               cord  = tryCatch(bancr:::banc_rotation_matrices[["vnc"]],   error = function(e) diag(4)))
  nps  <- tryCatch(bancr::banc_brain_neuropils.surf, error = function(e) NULL)
  keep_reg <- if (is.null(nps)) character(0) else intersect(MN_BRAIN_REGIONS, nps$RegionList)
  if (length(keep_reg) != length(MN_BRAIN_REGIONS))
    warning("motor anatomy: ", length(MN_BRAIN_REGIONS) - length(keep_reg), " of the SEZ region(s) ",
            "named in MN_BRAIN_REGIONS are absent from bancr::banc_brain_neuropils.surf -- the ",
            "brain frame is drawn on the ", length(keep_reg), " that are present.", call. = FALSE)
  surfs <- list(brain = if (length(keep_reg)) subset(nps, keep_reg) else NULL,
                cord  = tryCatch(bancr::banc_vnc_neuropil.surf, error = function(e) NULL))
  ycut <- formals(bancr::banc_decapitate)$y.cut
  ycut <- if (is.numeric(ycut)) ycut else 325000

  cut_ms <- vector("list", nrow(d))
  for (i in which(ok)) {
    z <- tryCatch(bancr::banc_decapitate(ms[[i]], invert = d$region[i] == "brain"),
                  error = function(e) NULL)
    if (is.null(z)) next
    if (!isTRUE(tryCatch(nrow(nat::xyzmatrix(z)) > 3, error = function(e) FALSE))) next
    cut_ms[[i]] <- z
  }
  drawn <- !vapply(cut_ms, is.null, logical(1))
  if (!any(drawn)) stop("motor anatomy: every mesh cut to nothing -- check the `invert` sign")

  # THE TILE ROSTER, ordered within each block by how many neurons it holds.
  d$tile <- paste(d$region, d$effector, sep = ":")
  roster <- d[drawn, ] %>% dplyr::count(region, effector, tile) %>%
    dplyr::mutate(ord = mapply(function(g, e) match(e, MN_ORDER[[g]]), region, effector)) %>%
    dplyr::arrange(factor(region, levels = c("brain", "cord")), ord)
  if (anyNA(roster$ord))
    stop("motor anatomy: effector(s) with no place in MN_ORDER: ",
         paste(roster$tile[is.na(roster$ord)], collapse = ", "))

  # THE WINDOW, per block: the union of the block's surface and everything drawn in it, so every
  # tile of a block frames the identical field and a reader can compare positions between them.
  .bbox <- function(pts) if (is.null(pts) || !nrow(pts)) NULL else
    list(x = range(pts[, 1], na.rm = TRUE), y = range(pts[, 2], na.rm = TRUE))
  .union <- function(a, b) if (is.null(a)) b else if (is.null(b)) a else
    list(x = range(c(a$x, b$x)), y = range(c(a$y, b$y)))
  blocks <- c("brain", "cord")
  win <- stats::setNames(vector("list", length(blocks)), blocks)
  for (g in blocks) {
    bb <- .bbox(.mn_proj(surfs[[g]], rots[[g]]))
    for (i in which(drawn & d$region == g)) bb <- .union(bb, .bbox(.mn_proj(cut_ms[[i]], rots[[g]])))
    if (is.null(bb)) { warning("motor anatomy: nothing drawn in the ", g, " block", call. = FALSE); next }
    win[[g]] <- bb
  }
  ok_win <- !vapply(win, is.null, logical(1))
  if (!any(ok_win)) stop("motor anatomy: no drawn extent in either block")

  # THE SCALE. Per block by default; one scale for both under MN_SCALE_MATCHED -- see the header.
  spanx <- vapply(win[ok_win], function(v) diff(v$x), numeric(1))
  spany <- vapply(win[ok_win], function(v) diff(v$y), numeric(1))
  if (MN_SCALE_MATCHED) spanx[] <- max(spanx)
  xwin <- max(spanx) * MN_PAD
  for (g in names(spanx)) {
    cx <- mean(win[[g]]$x); cy <- mean(win[[g]]$y)
    win[[g]]$x <- cx + c(-1, 1) * spanx[[g]] * MN_PAD / 2
    win[[g]]$y <- cy + c(-1, 1) * spany[[g]] * MN_PAD / 2
  }
  # nm per saved inch, PER BLOCK: every tile is the same width in inches, so a block's own x span
  # sets its scale. Equal spans (MN_SCALE_MATCHED) make these equal by construction.
  # SAVE WIDTH (lead, 2026-10-21): (slot - 8 pt tag gutter) / 0.625, so the panel is not shrunk at placement
  w       <- (slot_in - 8 / 72) / 0.625
  MARG_IN <- MN_NCOL * 2 * 2 / 72              # the 2 pt tile margins, MN_NCOL of them per row
  tile_w  <- (w - MARG_IN) / MN_NCOL
  # KEPT, AND ITS ONE REMAINING USE IS LEGITIMATE. `nm_in` is analytic and therefore wrong about
  # the DELIVERED scale (see the stats block below), but `sy_lab` only needs it to be
  # SELF-CONSISTENT: the label band and the anatomy sit in the same coord and letterbox together,
  # so a band specified as a fixed number of inches stays a fixed number of inches whatever the
  # row delivers. Nothing outside this file may quote it.
  nm_in   <- vapply(win[ok_win], function(v) diff(v$x) / tile_w, numeric(1))

  # THE LABEL BAND, in nanometres, is the same INCHES in every tile -- so it is a different number
  # of nm per block whenever the blocks are at different scales. Computing it per block is what
  # keeps the anatomy's scale untouched by the band.
  sy_lab <- MN_LAB_IN * nm_in

  # WHICH TILE CARRIES THE BAR (layout fix 2026-11-11): the first brain tile is too short, so its label ran into the
  # proboscis meshes; the cord tiles have free space at bottom right except the front-leg tile, whose tail reaches it.
  # The second cord tile, else the first, else tile 1.
  cord_r <- which(roster$region != "brain"); bar_r <- if (length(cord_r) >= 2L) cord_r[2] else if (length(cord_r)) cord_r[1] else 1L
  tiles <- list(); labs_ord <- character(0)
  for (r in seq_len(nrow(roster))) {
    g <- roster$region[r]; e <- roster$effector[r]
    sel <- which(drawn & d$region == g & d$effector == e)
    by_bin <- lapply(seq_along(lv), function(b) cut_ms[sel[d$bin[sel] == b]])
    # "brain: proboscis (31)" -- one separator, not a double space (aesthetic review 2026-10-21). "cord" kept
    # short: this panel could not be re-rendered here (meshes not local), so the tile width is not re-checked.
    # NO NEURON COUNT since the 2026-11-09 style pass (ASB panel rule: no n on panels); counts in the sidecar
    lab <- sprintf("%s: %s", if (g == "brain") "brain" else "cord", gsub("_", " ", e))
    # BOTTOM-RIGHT (aesthetic review 2026-11-04): bottom-left left the bar floating in empty space beside the
    # cord tiles and far left of the small SEZ render. Labelled once, on the first CORD tile, which has empty
    # space left of its bar (the first brain tile's SEZ render runs up to it).
    bar <- list(x0 = win[[g]]$x[2] - diff(win[[g]]$x) * 0.04 - MN_BAR_NM,
                y  = win[[g]]$y[1] + diff(win[[g]]$y) * 0.05 + 0.05 * nm_in[[g]],   # + 0.05 in: room for the label's descender
                # ONE BAR FOR THE GRID since the 2026-11-09 style pass (spec: one per gallery when every tile shares
                # the scale, in the first tile, label above): nine bars, one labelled, before
                draw = r == bar_r, label = r == bar_r, gap = 0.03 * nm_in[[g]])
    tiles[[length(tiles) + 1L]] <- .mn_tile(by_bin, cls_cols, surfs[[g]], rots[[g]], win[[g]],
                                            lab, sy_lab[[g]], bar)
    labs_ord <- c(labs_ord, g)
  }

  # THE GRID. A row's HEIGHT is its block's y window over its own x window -- that is how the
  # brain tiles stay short instead of being padded to the cord's aspect. ONE design shares the
  # column widths across every row, so the brain row's tile centres sit over the cord row's
  # columns. The key takes the brain row's spare cells (when there are at least two), else a cell
  # after the cord tiles. No `.` in the design (patchwork 1.3.2 mis-assigns every plot in a
  # design containing one): short rows are filled with a plot_spacer() area instead.
  row_tile_h <- function(g) (diff(win[[g]]$y) + sy_lab[[g]]) / diff(win[[g]]$x) * tile_w
  cells <- list(); design_rows <- character(0); row_h <- numeric(0); key_placed <- FALSE
  letter <- function() c(LETTERS, letters)[length(cells) + 1L]
  add <- function(p, span) { l <- letter(); cells[[length(cells) + 1L]] <<- p; strrep(l, span) }
  for (g in blocks) {
    idx <- which(labs_ord == g)
    if (!length(idx)) next
    for (k in seq(1L, length(idx), by = MN_NCOL)) {
      chunk <- idx[k:min(k + MN_NCOL - 1L, length(idx))]
      line <- paste(vapply(chunk, function(j) add(tiles[[j]], 1L), character(1)), collapse = "")
      spare <- MN_NCOL - length(chunk)
      if (spare >= 2L && !key_placed) {
        line <- paste0(line, add(.mn_key_tile(lv, cls_cols, w_in = spare * tile_w, h_in = row_tile_h(g)), spare))
        key_placed <- TRUE
      } else if (spare > 0L) {
        line <- paste0(line, add(patchwork::plot_spacer(), spare))
      }
      design_rows <- c(design_rows, line); row_h <- c(row_h, row_tile_h(g))
    }
  }
  if (!key_placed) {
    warning("motor anatomy: no row had two spare cells, so the class key takes a row of its own", call. = FALSE)
    design_rows <- c(design_rows, add(.mn_key_tile(lv, cls_cols, w_in = MN_NCOL * tile_w, h_in = 0.7), MN_NCOL))
    row_h <- c(row_h, 0.7)
  }
  rows <- design_rows
  fig <- patchwork::wrap_plots(cells, design = paste(design_rows, collapse = "\n")) +
    patchwork::plot_layout(heights = row_h)
  h_anat <- sum(row_h) + length(rows) * 2 * 2 / 72

  folded <- attr(d, "folded")
  sub <- sprintf(paste("%d neurons in %d DCV-rich motor cell types, %d drawn, one tile per body",
                       "part the cell moves, in a fixed grid (brain, then cord from the legs backwards). Color is",
                       "the BANC cell class (key). The brain frame is the SEZ (GNG, PRW, SAD,",
                       "AMMC), not the whole brain; geometry is cut at y = %s nm, so a neuron",
                       "appears only in the block its soma is in. %s Scale bar 100 um.%s"),
                 nrow(d), attr(d, "n_types"), sum(drawn), format(ycut, big.mark = ","),
                 if (MN_SCALE_MATCHED)
                   "All tiles are drawn at one scale."
                 else sprintf(paste("The two blocks are at DIFFERENT scales -- the cord window is",
                                    "%.2fx the brain window -- so each carries its own bar."),
                              diff(win$cord$x) / diff(win$brain$x)),
                 if (length(folded)) paste0(" Effectors with fewer than ", MN_MIN_N,
                                            " neurons are folded into 'other': ",
                                            paste(sprintf("'%s'", folded), collapse = ", "), ".")
                 else "")
  fig <- fig + patchwork::plot_annotation(
    title = "DCV-rich motor neurons in BANC, by the body part they move",
    subtitle = sub,
    # draft-only title block (stripped from _main), on the ladder: pt_theme, not pt_size, inside element_text
    theme = theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold"),
                  plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text))))
  save_panel(fig, "soma_dcv_motor_anatomy_banc", w = w, h = h_anat + 0.9, fig = "figure_1",
             h_main = h_anat)

  st <- file.path("figures", "figure_1", "links", "soma_dcv_motor_anatomy_banc_stats.txt")
  writeLines(c("DCV-rich BANC motor neurons drawn as meshes, tiled by body-part effector",
               "-----------------------------------------------------------------------",
               paste("Date:", format(Sys.time())),
               sprintf("threshold (median %s): %.5g", dcv_rich_density_col("banc"), thr),
               sprintf("cell types: %d   neurons: %d   meshes read: %d   meshes drawn: %d",
                       attr(d, "n_types"), nrow(d), sum(ok), sum(drawn)),
               sprintf("tiles: %d (%d brain, %d cord) at ncol %d",
                       nrow(roster), sum(roster$region == "brain"), sum(roster$region == "cord"),
                       MN_NCOL),
               sprintf("brain frame: %s (%s nm x %s nm)",
                       paste(keep_reg, collapse = "+"),
                       format(round(diff(win$brain$x)), big.mark = ","),
                       format(round(diff(win$brain$y)), big.mark = ",")),
               sprintf("cord frame: banc_vnc_neuropil.surf (%s nm x %s nm)",
                       format(round(diff(win$cord$x)), big.mark = ","),
                       format(round(diff(win$cord$y)), big.mark = ",")),
               # WINDOW WIDTHS, NOT nm-PER-INCH. An nm/in computed ANALYTICALLY -- `diff(win$x) /
               # tile_w`, with `tile_w` derived from the saved width -- measured 14-21% wrong against
               # the 100 um bars the panel itself draws, because `plot_layout(heights = )` takes
               # RELATIVE heights: the set is normalised into whatever `h_main` gives, and
               # `coord_equal` then letterboxes a row whose delivered height is short, shrinking
               # the drawn tile in WIDTH too. So the inches the scale was computed from are not
               # the inches delivered, and no arithmetic here can know that.
               #
               # A WINDOW WIDTH IS A PROPERTY OF THE DATA and cannot rot. And the panel never
               # needed nm-per-inch to defend its scaling: the 100 um bar is drawn in DATA
               # coordinates (`MN_BAR_NM`), so it is correct at whatever scale is delivered --
               # it is self-calibrating, which is exactly what letterboxing cannot break.
               if (MN_SCALE_MATCHED)
                 sprintf(paste("scale: MATCHED -- both blocks share one window %s nm wide, and the",
                               "tiles are one grid of %d equal columns, so every tile is at one",
                               "scale. Read the delivered nm/in off the drawn 100 um bar, not from",
                               "here."),
                         format(round(xwin), big.mark = ","), MN_NCOL)
               else sprintf(paste("scale: PER BLOCK -- brain window %s nm wide, cord window %s nm",
                                  "wide, ratio %.2fx. Set MN_SCALE_MATCHED <- TRUE to draw both at",
                                  "one scale; the shared window is then ~%s nm wide and the brain",
                                  "tiles lose the zoom."),
                            format(round(diff(win$brain$x)), big.mark = ","),
                            format(round(diff(win$cord$x)), big.mark = ","),
                            diff(win$cord$x) / diff(win$brain$x),
                            format(round(xwin), big.mark = ",")),
               sprintf("geometry: slot %.3f in drawn, asset %.2f in wide; h_main %.2f in (computed from the windows, not chosen)",
                       slot_in, w, h_anat),
               "",
               "colour = BANC cell_class (settings/paper_colours.csv, type cell_class):",
               paste(sprintf("  %-26s %d neurons", lv, as.integer(table(d$cell_class[drawn])[lv])), collapse = "\n"),
               "",
               "neurons per tile:",
               paste(sprintf("  %-22s %d", roster$tile, roster$n), collapse = "\n")), st)
  message("wrote ", st)
  invisible(fig)
}
if (identical(environment(), globalenv())) invisible(build_motor_dcv_anatomy())
