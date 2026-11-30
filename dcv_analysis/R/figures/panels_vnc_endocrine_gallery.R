########################################################################
#### Figure 5 -- the nerve-cord endocrine gallery                   ####
########################################################################
#
# Constraints: a separate file, no `panel()` calls (it wires
# `figure_4()`), meshes not skeletons, no hex at the call site, a `file.exists()` skip on
# every fetch.
#
# WHY IT REUSES panels_cluster_anatomy_gallery.R RATHER THAN COPYING IT. That file's
# `.cag_tile_prep()` / `.cag_panel()` pair already carries the mesh fetch, the cache validation,
# the decapitation, the label block and -- most importantly -- `.cag_window()`, which MEASURES
# how tall a tile must be for its name list to fit under `coord_equal()`. The VNC surface is a
# wide, thin strip in its rotation, and without that measurement the nerve-cord row clips
# mid-glyph. A second implementation here would reproduce that bug. `.cag_tile_prep`'s
# `pick_in` argument exists for this: hand it a table of ct/id/side and it draws THAT set.
#
# ONE TILE PER CELL TYPE, not per cluster, which is the only thing that differs.
#
# AND THE TILES ARE GROUPED INTO THE FOUR PEPTIDE CLASSES (2026-09-28). The manuscript sentence
# that cites this page is entirely about the grouping -- octopaminergic, leucokinin (ABLK), CAPA,
# FMRFa -- and until today the file held no class vocabulary at all and drew the roster in
# alphabetical order, which interleaves the two large classes. The grouping is carried by tile
# ORDER, by a tag written on each tile, by the type name's colour, and by a class key tile. See
# VEG_CLASS below for where the assignment comes from: light microscopy, not this repo.
#
# EVERY TILE HERE IS ONE BLOCK (2026-09-22). All 19 tiles share ONE surface and ONE rotation, so
# they take a single `.cag_window()` and are drawn inside it with `coord_equal(xlim =, ylim =,
# expand = FALSE)`. Until today each tile ended in a bare `coord_equal()` and framed itself on
# its own two neurons plus the surface, so the same cord silhouette drew at a different size in
# every tile and a reader comparing two endocrine types was comparing zoom levels. This gallery
# is the cleanest instance of that defect in the repo and it is fixed in the shared helper, not
# here.
#
#   source("R/startup/load_light.R"); source("R/startup/load_meta.R")
#   source("R/figures/panels_vnc_endocrine_gallery.R"); build_vnc_endocrine_gallery()
suppressMessages({ library(dplyr); library(ggplot2); library(patchwork) })

if (!exists(".cag_panel")) source("R/figures/panels_cluster_anatomy_gallery.R")

# The 19 types O2 measured present in banc_888, every one super_class ==
# visceral_circulatory and region == ventral_nerve_cord. Re-verified here: 19 of 19 resolve,
# 66 neurons, and the class/region split is 66/66 on both -- so the list is not a filter this
# panel has to re-apply, it is a roster.
#
# 19 RESOLVE BUT ONLY 16 ARE DRAWN, AND THE REASON IS THE SIDE RULE, NOT THE ANNOTATION
# (measured 2026-09-28; the built page and its legend both said 16 while this comment said 19,
# which is how the discrepancy survived). All 19 names are present in banc_888 -- so
# `.veg_members()`'s ABSENT-type warning never fires -- but EFFabg50, EN00B008_T1 and EN00B024
# carry `side == "left"` on every member, and this page draws the right hemisphere. See
# VEG_SIDE_FALLBACK.
VEG_TYPES <- c("EFFabg36", "EFFabg38", "EFFabg39", "EFFabg44", "EFFabg47", "EFFabg48",
               "EFFabg49", "EFFabg50", "EN00B001", "EN00B008_T1", "EN00B008_T2",
               "EN00B008_T3", "EN00B011", "EN00B015", "EN00B015_T1", "EN00B024",
               "EN00B025", "ENXXX012", "EN27X010")

# ---------------------------------------------------------------------------------------------
# THE FOUR CLASSES -- TRANSCRIBED FROM THE MANUSCRIPT, NOT DERIVED HERE.
#
# The paper's claim, which cites this page: *"we assigned the VNC endocrine cells to four classes
# (Figure SXX). The first comprised octopaminergic neurons (EN00B001, EN00B008 T1-T3, EN00B011,
# EN00B015, EN00B015 T1, EN00B024, EN00B025, EFFabg39 and EFFabg50). The second comprised
# leucokinin-producing ABLKs (EFFabg36, 38, 44, 47, 48 and 49). The remaining two were CAPA
# neurons (ENXXX012) and FMRFa neurons (EN27X010), the latter having the highest DCV density
# among VNC NSCs."*
#
# THE EVIDENCE IS LIGHT MICROSCOPY AND IT IS THE COLLABORATOR'S, NOT OURS -- immunostaining and
# driver-line anatomy of the nerve-cord efferent/neurosecretory types: Deng et al. 2019 (the
# EN/EFFabg efferent typology and its octopaminergic members) and Zandawala et al. 2021 (the
# ABLK/leucokinin, CAPA and FMRFa neurosecretory cells). So this map is a TRANSCRIPTION. It must
# not be "corrected" from anything in this repo: a peptide identity is not a quantity a DCV count
# can adjudicate, and the one clause of the sentence that IS ours -- EN27X010 having the highest
# DCV density -- checks out and is recorded beside VEG_CLASS_ORDER below.
#
# THE KEYS ARE BANC'S SPELLING, NOT THE SENTENCE'S. The manuscript writes "EN00B008 T1-T3" and
# "EN00B015 T1" with spaces; banc_888's `cell_type` uses underscores. Measured 2026-09-28 against
# data/banc/banc_888_annotations_cache.feather (188,508 rows): `EN00B015` (2 neurons, both right)
# and `EN00B015_T1` (1 neuron, right) are DISTINCT `cell_type` values, so the sentence naming
# both is correct and neither is a typo for the other. All 19 roster names resolve there, 66
# neurons, every one visceral_circulatory / ventral_nerve_cord.
#
# THE SENTENCE ASSIGNS ALL 19 (11 + 6 + 1 + 1), so "unassigned" is empty today. It exists anyway,
# because a roster change must not be able to push a type into a peptide class it has no evidence
# for, and dropping such a type instead would silently shrink a gallery whose whole point is that
# every named type appears.
VEG_CLASS <- c(
  # -- octopaminergic (Deng et al. 2019) --------------------------------------------------------
  EN00B001    = "octopaminergic", EN00B008_T1 = "octopaminergic",
  EN00B008_T2 = "octopaminergic", EN00B008_T3 = "octopaminergic",
  EN00B011    = "octopaminergic", EN00B015    = "octopaminergic",
  EN00B015_T1 = "octopaminergic", EN00B024    = "octopaminergic",
  EN00B025    = "octopaminergic", EFFabg39    = "octopaminergic",
  EFFabg50    = "octopaminergic",
  # -- leucokinin, the abdominal ABLKs (Zandawala et al. 2021) ---------------------------------
  EFFabg36 = "leucokinin (ABLK)", EFFabg38 = "leucokinin (ABLK)",
  EFFabg44 = "leucokinin (ABLK)", EFFabg47 = "leucokinin (ABLK)",
  EFFabg48 = "leucokinin (ABLK)", EFFabg49 = "leucokinin (ABLK)",
  # -- CAPA, and FMRFa (Zandawala et al. 2021) -------------------------------------------------
  ENXXX012 = "CAPA",
  EN27X010 = "FMRFa")
# BLOCK ORDER ON THE PAGE, largest class first, so the two singleton classes sit together at the
# end beside the keys rather than stranding a row each. "unassigned" is last by construction.
#
# THE SENTENCE'S ONE MEASURABLE CLAUSE, CHECKED (2026-09-28, so the next reader need not).
# Over all 43 visceral_circulatory / ventral_nerve_cord cell types in banc_888, ranked on the
# per-type MEDIAN of `dcv_density_score` in data/banc/banc_888_soma_dcv_density_scores.parquet,
# EN27X010 is first at 0.0874 against 0.0384 for the runner-up (EFFabg48) -- 2.3x the next type
# and the top of 43. So "the latter having the highest DCV density among VNC NSCs" holds as
# written. It is a DENSITY claim; the tiles are coloured by COUNT (see VEG_BREAKS), and on counts
# EN27X010 is also first (median 62,553 against 42,007), so the page does not contradict it.
VEG_CLASS_ORDER <- c("octopaminergic", "leucokinin (ABLK)", "CAPA", "FMRFa", "unassigned")
# THE TAG IS WHAT GOES ON THE TILE, because a tile is 1.83 in wide and "leucokinin (ABLK)" is 17
# characters on a label line that already carries the neuron count. The tags are expanded in
# full on the class key tile, which is drawn in the grid's spare cell -- so the abbreviation is
# never the only thing a reader has.
VEG_CLASS_TAG <- c("octopaminergic" = "OA", "leucokinin (ABLK)" = "Lk", "CAPA" = "Capa",
                   "FMRFa" = "FMRFa", "unassigned" = "no class")
# PEPTIDE TAGS IN FlyBase CASE (Lk, Capa).
#
# CLASS COLOUR ON THE TYPE NAMES, FROM settings/paper_colours.csv ONLY. `octopaminergic` is the paper's octopamine purple and the three
# peptide classes take the peptide keys `np_leucokinin`, `np_capability` (Capa is the capability
# gene product) and `np_fmrfa`; `other` for a class we have no evidence for. Colour is the THIRD
# encoding -- after the tile's class block and the tag written on it -- because np_leucokinin and
# np_fmrfa are close yellow-browns, and the fix for a close pair is a second channel.
VEG_CLASS_COLKEY <- c("octopaminergic" = "octopaminergic", "leucokinin (ABLK)" = "np_leucokinin",
                      "CAPA" = "np_capability", "FMRFa" = "np_fmrfa", "unassigned" = "other")

#' The class of one roster type, or "unassigned" -- never a guess.
.veg_class <- function(ct) {
  cl <- unname(VEG_CLASS[ct])
  ifelse(is.na(cl), "unassigned", cl)
}

#' A class's colour, read from the palette and never typed at the call site.
.veg_class_col <- function(cl) {
  if (!exists("paper.cols"))
    stop("vnc endocrine gallery: paper.cols not loaded -- source R/startup/startup.R.")
  key <- unname(VEG_CLASS_COLKEY[cl])
  if (is.na(key) || !key %in% names(paper.cols))
    stop("vnc endocrine gallery: no paper_colours.csv row for class '", cl, "' (wanted key '",
         key, "'). ADD the row to settings/paper_colours.csv -- do not hardcode a hex here.")
  unname(paper.cols[[key]])
}

# DRAW A TYPE THAT HAS NO RIGHT-SIDE MEMBER FROM ITS LEFT ONE? OFF, AND THE COST IS WHY.
# Three of the 19 roster types are annotated LEFT-side only in banc_888 -- EFFabg50 (2 neurons),
# EN00B008_T1 (1) and EN00B024 (1), measured 2026-09-28 -- so the right-hemisphere rule below
# empties their tiles and the page draws 16 of the 19 names the manuscript lists. That is a real
# mismatch with the text and it is NOT hidden: the three are named in a warning, in the subtitle
# and in the stats sidecar.
#
# It is not fixed by default because the fix costs a ROW. 16 tiles + the two keys is 18 cells,
# exactly 3 rows of 6; 19 tiles + 2 keys is 21 cells and needs 4, which takes the saved height
# from 6.63 to ~8.70 in, i.e. 4.14 -> ~5.44 in of DRAWN page, and figure_S17 had ~0.2 in of page
# budget spare when it was last measured. Flipping this to TRUE is therefore a PAGE decision, not
# a panel one: it needs the page reassembled and re-measured in the same pass, which is why the
# constant is here rather than the behaviour being silent.
#
# When it IS flipped: the left member is drawn and the tile says so, and the shared window may
# widen slightly (it is a union over everything drawn), so re-read the aspect from the sidecar
# rather than assuming the numbers above.
VEG_SIDE_FALLBACK <- FALSE

# FOUR COLUMNS, NOT FIVE (2026-09-23). Drawing every member rather than one per side enlarged
# the block's shared window, which shrank every tile, and the key tile's text -- already reduced
# to 0.82 pt-scale once -- clipped again ("DCV count per neur"). Widening the cell fixes both at
# once and is not a marginal tweak that can regress the next time the roster changes: at 4
# columns a cell is 2.74 in against 2.19, so the key has 25% more room than the text was first
# sized for, and the tiles are correspondingly larger. The page gains a row and absorbs it --
# figure_S17 was 1.81 in under budget.
# 4 -> 6 (SS636bt finding 3, measured 2026-09-25). The panel is SAVED at the full 10.96 in and was
# DRAWING in half of it: measured on the rendered asset, ink spans 50% of the canvas width with 25%
# dead on each side, while filling 93% of the height. That is the signature of aspect-locked tiles
# compressed HORIZONTALLY to fit an allocated height that is too small -- not a save-width defect,
# which is why `page_metrics.py` cannot see it (the waste is inside the panel, in vertical bands).
#
# The row-height factor below is the cause: at 0.53 the grid is given roughly half the height its
# tiles' own aspect needs, so patchwork shrinks the whole grid to fit. Measured tile aspect from the
# rendered asset is 421 px wide against a ~450 px row pitch -- about 0.94, not 0.53.
#
# Six columns rather than four because it wins on BOTH axes: 16 tiles become 3 rows, each tile
# 10.96/6 = 1.83 in wide against the 1.40 in they were actually drawing at, and the panel gets
# SHORTER (3 x 1.83 x 0.94 + 0.35 = 5.5 in saved, against 6.16), which matters because S14 has only
# 0.21 in of page budget spare.
VEG_NCOL <- 6

# THE COUNT DOMAIN IS THIS ROSTER'S, NOT THE CLUSTER GALLERY'S (2026-09-22, measured).
# `.cag_tile_prep()` defaults to CAG_DCV_BREAKS, 100-6,400, which is the spread of the DCV-rich
# connectivity clusters supplement-13 draws. These cells are not that pool: the 66 roster
# neurons carry 1,003 to 76,935 vesicles (median 14,279), so on the default breaks 55 of 66
# land in the top bin and the page is a uniform wash at the bright end -- which reads as a
# finding ("these endocrine cells are all alike") rather than as a scale that does not fit.
# Sharing one count key with the cluster gallery would rest on the two pools spanning similar
# counts; measured, they do not. Doubling breaks over THIS pool, which is the same construction the cluster gallery
# used for its own -- only the numbers differ, and the RAMP is still the shared dcv_ramp(), so
# no reader learns a second colour language.
VEG_BREAKS <- c(0, 2000, 4000, 8000, 16000, 32000, 64000, Inf)
# NOT EVERY EDGE IS LABELLED. All seven bins are drawn; 2k, 8k and 32k carry no label because
# at this key's size the high end rendered as one smear -- "8k16k32k64k" with the glyphs
# touching. What is left reads 0, 4k, 16k, 64k, a regular x4 sequence, and every omitted edge
# lies BETWEEN two labels that remain, so no boundary can be misread as one it is not.
VEG_LABS   <- c("0", "", "4k", "", "16k", "", "64k", "")
VEG_COLS   <- dcv_ramp(256)[round(seq(1, 256, length.out = length(VEG_BREAKS) - 1L))]

# FACES PER NEURON. The shared default is 3,000, chosen so a tile holding ~300 neurons does not
# take the page into the billions of faces. This gallery draws ONE OR TWO neurons per tile, and
# at 3,000 faces a single VNC arbour survives as a dotted scatter rather than a neuron -- which
# at tile size is invisible, and at 8 in reads as noise in the neuropil. 66 neurons x 40,000 is
# 2.6M faces for the whole page, an order of magnitude under what supplement-13 holds.
# AND IT IS A FLOOR, NOT THE BUDGET. A flat cap gives a 2.19M-face mesh and a 305k-face mesh the
# same 40,000 faces, i.e. 1.83% against 13.18% -- so the LARGEST neurons on the page are drawn
# faintest, which is the opposite of what a reader assumes ink means. Measured on the first build
# with this cap: the two emptiest-looking tiles (EN00B008_T1, EN00B015_T1) hold the 2nd and 4th
# largest arbours of the 19. The decapitation was not doing it -- those two keep 97.6% and 80.2%
# of their vertices through the cord cut. 12% of each mesh, floored at 40,000, holds the fraction
# roughly constant across the roster; the page comes to ~2.2M faces, under the 2.6M the flat cap
# already cost.
VEG_MAX_FACES <- 40000L
VEG_FACE_FRAC <- 0.12
VEG_FIG  <- "figure_4"
# SAVE WIDTH (lead, 2026-10-21): (slot - 8 pt tag gutter) / 0.625, so the panel is not shrunk at placement
VEG_SAVE_W <- (PAGE_W - 8 / 72) / 0.625   # 10.78 (was 10.96)
# DCV DOTS SMALLER AND FEWER THAN THE HOUSE GALLERY CAP (2026-11-09 style pass): at 2,500 dots of size 0.25 per
# ~1.1 in tile the amber covered every arbour, so each tile read as an amber neuron and the gray cable vanished
# (spec: a neuron is never drawn wholly in the DCV amber). 800 dots at 0.1 keep gray cable with amber DCVs on it.
# Shared with panels_efferent_motor_candidates.R so (g) draws as (a).
VEG_DCV_CAP  <- 800L
VEG_DCV_SIZE <- 0.1
VEG_TILE_W <- VEG_SAVE_W / VEG_NCOL        # one tile's saved width; panels_efferent_motor_candidates.R uses it too

#' The gallery's shared window, read back from its own stats sidecar (the line .cag_window_line() writes), so
#' panels_efferent_motor_candidates.R can draw (e) in EXACTLY the frame of (a) on the same page (aesthetic review
#' 2026-11-04: e drew ~20% smaller because it framed itself). Stops when the line is absent: rebuild (a) first.
veg_read_window <- function(path = file.path("figures", VEG_FIG, "links", "cell_dcv_vnc_endocrine_gallery_banc_stats.txt")) {
  ln <- grep("^Window BANC nerve cord", if (file.exists(path)) readLines(path, warn = FALSE) else character(0), value = TRUE)
  if (length(ln) != 1L)
    stop("veg_read_window(): no single 'Window BANC nerve cord' line in ", path, " -- build (a) with ",
         "build_vnc_endocrine_gallery() first.")
  num <- function(re) as.numeric(regmatches(ln, regexec(re, ln))[[1]][-1])
  xy <- num("x \\[(-?[0-9]+), (-?[0-9]+)\\], y \\[(-?[0-9]+), (-?[0-9]+)\\]")
  bd <- num("label band ([0-9]+) data units = ([0-9.]+) in for up to ([0-9]+) label")
  ink <- num("tile ink ([0-9.]+) in tall")
  gr <- suppressWarnings(num("frame to ([0-9.?]+)x x / ([0-9.?]+)x y"))
  if (length(xy) != 4L || length(bd) != 3L || length(ink) != 1L)
    stop("veg_read_window(): could not parse the window line in ", path, ": ", ln)
  list(x = xy[1:2], y = xy[3:4], band = bd[1], band_in = bd[2], n_labels = as.integer(bd[3]),
       h_need = ink + 0.12, grow = if (length(gr) == 2L) gr else c(NA_real_, NA_real_),
       aspect = diff(xy[3:4]) / diff(xy[1:2]), what = sub("^Window (.*?): x \\[.*$", "\\1", ln, perl = TRUE))
}

#' NO PATCHWORK MARGINS IN A GALLERY GRID (aesthetic review 2026-11-04). theme_paper()'s global 10 pt plot.margin lands
#' on the annotation and on every plot_spacer(), and that overhead (0.3-0.8 in, different per layout) is why (e) drew
#' ~10-20% smaller than (a) whatever its height. With it zeroed a tile is exactly VEG_TILE_W wide and
#' VEG_TILE_W * aspect tall in BOTH grids (a mesh-free mock of both layouts: 1.79 in, 5.85 in for three rows).
VEG_GRID_THEME <- ggplot2::theme(plot.margin = ggplot2::margin(0, 0, 0, 0))
#' The saved _main height of a gallery grid of `nrow` rows on window `win` (shared by (a) and (e)).
veg_grid_h <- function(nrow, win) nrow * VEG_TILE_W * win$aspect + 0.04

#' A 100 um scale bar at the bottom right of a shared window (BANC nm), at the house text size (aesthetic review
#' 2026-11-04: neither gallery had one). The bottom right is clear of the cord in this view: the window's lower part
#' is held open by EN00B015's long process, not by the cord.
veg_scale_bar <- function(win, um = 100) {
  bx1 <- win$x[2] - diff(win$x) * 0.10; by <- win$y[1] + diff(win$y) * 0.05   # 10% in: the label is wider than the bar
  list(ggplot2::annotate("segment", x = bx1 - um * 1000, xend = bx1, y = by, yend = by,
                         colour = house_col("ink"), linewidth = 0.6, lineend = "butt"),
       ggplot2::annotate("text", x = bx1 - um * 1000 / 2, y = by + diff(win$y) * 0.035, label = paste(um, "\u03bcm"),   # upright mu (style spec 2026-11-09)
                        
                         hjust = 0.5, vjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                         colour = house_col("ink")))
}

# THE DCVs ON BOTH GALLERIES (a, e) ARE WHOLE-CELL NP-DCVs ON THE FINAL CLASS CALL, as S2 and S21. Made by
# R/process/build_np_gallery_np_dcv.R from O2 script gallery_np_final_extract.py, roster data/derived/vignettes/np_gallery_roster.csv.
VEG_DCV_FINAL <- "data/derived/vignettes/np_gallery_np_dcv_final.csv.gz"
.veg_dcv_cache <- new.env(parent = emptyenv())

#' x, y, z (BANC nm) of the whole-cell NP-DCVs of the given v888 root ids, in the shape .cag_tile_prep(dcv_fetch =) takes.
#' Names any member with no rows, so a partly empty tile cannot pass unnoticed.
.veg_dcv_fetch <- function(ids) {
  if (is.null(.veg_dcv_cache$d)) {
    if (!file.exists(VEG_DCV_FINAL)) stop("vnc endocrine gallery: ", VEG_DCV_FINAL, " ABSENT. Build it with R/process/build_np_gallery_np_dcv.R")
    .veg_dcv_cache$d <- utils::read.csv(gzfile(VEG_DCV_FINAL), colClasses = c(root_id = "character", x = "numeric", y = "numeric", z = "numeric"))
  }
  # ids stay text: as doubles an 18-digit id loses digits and the join silently empties
  ids <- as.character(ids)
  absent <- setdiff(ids, .veg_dcv_cache$d$root_id)
  if (length(absent))
    warning("vnc endocrine gallery: ", length(absent), " member(s) have no rows in ", VEG_DCV_FINAL, " (",
            paste(absent, collapse = ", "), "), so those neurons draw NO DCVs. Add them to data/derived/vignettes/np_gallery_roster.csv ",
            "and re-run the extract and R/process/build_np_gallery_np_dcv.R.", call. = FALSE)
  d <- .veg_dcv_cache$d[.veg_dcv_cache$d$root_id %in% ids, c("x", "y", "z"), drop = FALSE]
  if (nrow(d)) d else NULL
}

#' The roster, resolved against the live annotation rather than hardcoded ids.
.veg_members <- function() {
  if (!exists("banc.meta.all"))
    stop("vnc endocrine gallery: banc.meta.all not loaded -- source R/startup/load_meta.R")
  m <- banc.meta.all
  s <- m[!is.na(m$cell_type) & m$cell_type %in% VEG_TYPES, , drop = FALSE]
  got <- unique(s$cell_type); missing <- setdiff(VEG_TYPES, got)
  if (length(missing))
    warning("vnc endocrine gallery: ", length(missing), " of ", length(VEG_TYPES),
            " roster types are ABSENT from banc.meta.all and will be drawn as empty tiles ",
            "rather than silently dropped -- ", paste(missing, collapse = ", "),
            ". A missing tile in the log and nowhere on the page is how a reader miscounts ",
            "the gallery.", call. = FALSE)
  # NOT re-filtered on super_class/region: the roster IS the selection, and re-applying a
  # filter here would silently shrink the gallery if the annotation were refreshed under us.
  # It is CHECKED instead, so a drift is reported rather than absorbed.
  off <- s[!(s$super_class %in% "visceral_circulatory") |
           !(s$region %in% "ventral_nerve_cord"), , drop = FALSE]
  if (nrow(off))
    warning("vnc endocrine gallery: ", nrow(off), " roster neurons are no longer ",
            "visceral_circulatory/ventral_nerve_cord in the annotation. Still drawn; the ",
            "roster is the selection. Types: ",
            paste(sort(unique(off$cell_type)), collapse = ", "), call. = FALSE)
  # A COUNT, NOT A DENSITY -- and the difference is silent. `.cag_tile_prep()` bins on
  # CAG_DCV_BREAKS <- c(0, 100, 200, 400, 800, 1600, 3200, 6400, Inf), which is the gallery's
  # deliberate exception to the paper-wide percentile scale: vesicles PER NEURON, on doubling
  # breaks. A density is ~0.001-0.2, so every neuron on every tile lands in the first bin and
  # the whole page draws in one colour -- nothing errors, and 19 uniform tiles read as a
  # finding ("these endocrine cells are all alike") rather than as a unit error. That is what
  # the first build of this panel did (dcv-79, 2026-09-22, who opened the PNG and caught it).
  #
  # THE COLUMN LIVES ON banc.dcv.all, NOT banc.meta.all (banc.dcv/banc.dcv.all carry the
  # soma DCV columns). Reading it off the annotation table
  # returns NULL, which tibble() turns into a size-0 column and a size mismatch -- an error
  # that names the tibble call and not the missing column, so it is worth the comment.
  # banc.dcv.all rather than banc.dcv: the annotated subset would drop any roster neuron that
  # is DCV-scored but unannotated, and the roster is the selection.
  dens <- stats::setNames(suppressWarnings(as.numeric(banc.dcv.all$banc_soma_dcv_count)),
                          as.character(banc.dcv.all$root_id))
  ids <- as.character(s$root_id)
  val <- unname(dens[ids])
  if (all(is.na(val)))
    warning("vnc endocrine gallery: NO roster neuron has a somatic DCV count. The tiles ",
            "will draw but carry no density coloring, which looks like a result rather ",
            "than a missing join -- check the root_id key before trusting the page.",
            call. = FALSE)
  out <- tibble::tibble(ct = as.character(s$cell_type), id = ids,
                        side = as.character(s$side), dcv_val = val)
  # RIGHT HEMISPHERE ONLY, EVERY MEMBER (ASB, 2026-09-23: "should include every member of given
  # types on the right hemispheres"). One side rather than both because the page is now drawing
  # ALL members of each type, not one per side: with both sides a bilateral type draws its mirror
  # pair on top of itself and the tile reads as twice the arbour. Types whose side is unannotated
  # are KEPT -- dropping them would silently lose a type from the page, and the point of the
  # roster is that every named type appears.
  keep <- is.na(out$side) | !grepl("^l", trimws(tolower(out$side)))
  n_drop <- sum(!keep)
  if (n_drop)
    message("  right hemisphere only: dropped ", n_drop, " left-side neuron(s) of ", nrow(out),
            "; ", dplyr::n_distinct(out$ct[keep]), " of ", dplyr::n_distinct(out$ct),
            " types still represented")
  # AND A TYPE THAT LOSES **EVERY** MEMBER TO THAT RULE HAS TO BE NAMED, NOT COUNTED
  # (added 2026-09-28). The message above reported "16 of 19 types still represented" and stopped
  # there, so the page has been three types short of the roster -- and short of the manuscript's
  # own list -- since the right-hemisphere rule landed on 2026-09-23, with the names visible
  # nowhere. Measured 2026-09-28 on banc_888: EFFabg50 (2 neurons), EN00B008_T1 (1) and EN00B024
  # (1) carry `side == "left"` on every member, which is an ANNOTATION fact and not a claim that
  # the cell type is unilateral. A count is not an identity: "16 of 19" cannot be checked against
  # the manuscript sentence, and three names can.
  left_only <- setdiff(unique(out$ct), unique(out$ct[keep]))
  if (length(left_only)) {
    if (isTRUE(VEG_SIDE_FALLBACK)) {
      keep <- keep | out$ct %in% left_only
      warning("vnc endocrine gallery: ", length(left_only), " roster type(s) have NO right-side ",
              "member in banc_888 and are drawn from their LEFT member instead (",
              "VEG_SIDE_FALLBACK = TRUE): ", paste(left_only, collapse = ", "),
              ". The mirror-overlap this panel's right-only rule exists to prevent cannot ",
              "occur for them -- there is no right member to overlap with -- but the page now ",
              "mixes sides, so the tiles say so and the legend must too.", call. = FALSE)
    } else {
      warning("vnc endocrine gallery: ", length(left_only), " of ", dplyr::n_distinct(out$ct),
              " roster type(s) have NO right-side member in banc_888, so the right-only rule ",
              "leaves them off the page entirely: ", paste(left_only, collapse = ", "),
              ". The manuscript's four-class sentence lists all 19 names, so the page and the ",
              "text DISAGREE on the count until this is resolved -- set VEG_SIDE_FALLBACK = TRUE ",
              "to draw their left members (costs a grid row; see the constant's note), or cut ",
              "them from the sentence. It is stated in the subtitle and the sidecar meanwhile.",
              call. = FALSE)
    }
  }
  out <- out[keep, , drop = FALSE]
  # CARRIED ON THE TABLE so the builder can say it on the page without re-deriving it. An
  # attribute rather than a global: two sessions share this checkout, and a global left behind by
  # one build would be read by the next as if it were this roster's.
  attr(out, "left_only") <- left_only
  out
}

#' The CLASS key, drawn as a tile of its own in the grid's spare cell.
#'
#' WHY A TILE AND NOT A LEGEND. Nothing on this page is mapped -- `.cag_panel()` draws one
#' `geom_neuron()` call per DCV bin with a single colour each and suppresses every scale, for the
#' reason recorded in the shared file (geom_neuron emits a depth colour bar on EVERY call, so a
#' tile with a surface and three bins produced four of them). The DCV key is already a tile for
#' exactly that reason; the class key is its sibling.
#'
#' IT COSTS NOTHING. 16 type tiles plus the DCV key is 17 cells in a 6-wide grid, which occupies
#' 3 rows of 18 -- so there is a spare cell whatever happens, and it was previously blank. A
#' second key fills it. The arithmetic is not assumed: if the roster grows past 17 types the grid
#' gains a row for the tiles, not for this.
.veg_class_key_tile <- function(classes) {
  if (!length(classes)) return(NULL)
  # x IS A COLUMN, NOT A CONSTANT IN aes(). ggplot2 4.0's check_nondata_cols REJECTS a literal
  # inside aes() -- this repo's known-bugs list names exactly that -- so the left edge every row
  # shares is carried in the data.
  d <- data.frame(x = 0.05, y = rev(seq_along(classes)), cl = classes, stringsAsFactors = FALSE)
  top <- max(d$y)
  ggplot2::ggplot(d, ggplot2::aes(x = x, y = y)) +
    # The tag and the full name on ONE line, in the class's own colour. hjust = 0 at a fixed x
    # pins every row to the same left edge whatever the string length, the same construction
    # `.cag_panel()` uses for the tile labels. A tag that IS the class name ("CAPA", "FMRFa")
    # prints once -- "CAPA  CAPA" reads as a mistake and is what the first version drew.
    ggplot2::geom_text(ggplot2::aes(label = ifelse(tolower(VEG_CLASS_TAG[cl]) == tolower(cl), VEG_CLASS_TAG[cl],
                                                   paste0(VEG_CLASS_TAG[cl], "  ", cl))),
                       hjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                       colour = vapply(d$cl, .veg_class_col, character(1))) +
    # HOUSE LADDER (2026-10-21): key title 7 pt bold, entries and note 6 pt -- the same two sizes as the DCV key
    # tile beside it (the aesthetic review measured four sizes in this block, two of them under 5 pt).
    # "endocrine class", PLAIN (aesthetic review 2026-11-04): bold is for panel letters and DCV-rich type names, and
    # "peptide class" was wrong for the octopaminergic (monoamine) class.
    ggplot2::annotate("text", x = 0.05, y = top + 1, label = "VC class", hjust = 0,   # "VC class" as in the Doc legend (D-20, 2026-11-12)
                      vjust = 0, size = pt_size(HOUSE_PT$title), family = "Helvetica",
                      colour = "black") +
    # NO "from light microscopy" NOTE ON THE KEY (aesthetic review 2026-11-04): it was explanatory prose in grey on
    # the panel, and the legend already says the classes come from immunostaining and driver lines.
    # LIMITS, NOT EXPANSION: geom_text is clipped to the panel, so the x range has to be wide
    # enough for the longest row ("LK  leucokinin (ABLK)", ~0.75 in at this size against a
    # 1.83 in tile) to sit inside it.
    ggplot2::scale_x_continuous(limits = c(0, 1)) +
    ggplot2::scale_y_continuous(limits = c(0.4, top + 2.5)) +   # the top stays where it was, so the key does not move
    ggplot2::theme_void() + ggplot2::theme(legend.position = "none")
}

build_vnc_endocrine_gallery <- function() {
  mem <- .veg_members()
  # CAPTURED HERE, NOT WHERE IT IS USED. `mem` is re-subset by the mesh pre-flight below, and
  # subsetting a tibble drops custom attributes -- so reading attr(mem, "left_only") after that
  # point returns NULL and the page silently stops saying which types are missing.
  left_only <- attr(mem, "left_only") %||% character(0)
  message("vnc endocrine gallery: ", dplyr::n_distinct(mem$ct), " types, ",
          nrow(mem), " neurons")
  cached <- file.path(dcv_mesh_cache("banc"), paste0(mem$id, ".rds"))
  message("  meshes already cached: ", sum(file.exists(cached)), " of ", nrow(mem),
          " -- the rest are fetched once and cached")

  # PRE-FLIGHT EVERY MESH, and drop the unusable ones BY NAME.
  # THIS COMMENT ORIGINALLY BLAMED THE FETCH AND THE FULL-MESH VALIDATOR, AND BOTH WERE WRONG
  # (corrected 2026-09-22 after dcv-79 traced it). The build died at 4 of 19 tiles with
  # `no applicable method for 'geom_neuron' applied to an object of class "c('double','numeric')"`,
  # naming neither the neuron nor the tile. The cause was neither the fetch nor
  # `.cag_cache_read()`: all 66 roster meshes are clean neuronlists of mesh3d. `.cag_tile_prep()`
  # calls a DIFFERENT reader, `.cag_cache_read_small()`, for the decimated `<id>_f3000.rds`
  # copies, and that one checked only that readRDS did not throw. EFFabg44's decimated file was
  # a bare vertex matrix left over from the point-cloud era of that panel -- one of ~190 such
  # files among 4,388. So a pre-flight through `.cag_cache_read()` reported every mesh usable
  # and was telling the truth about a different file, which is what made it hard to find from
  # outside. Fixed in the shared file (9bc795fe5): that reader now validates class, and a last
  # gate before `geom_neuron()` names the class of anything that is not mesh-like.
  #
  # The pre-flight is KEPT, for the full-mesh cache it does cover and because it drops a bad
  # neuron BY NAME rather than at the draw. A dropped neuron must be audible: silently thinning
  # a gallery is indistinguishable from a type genuinely having fewer members.
  .usable <- function(v) {
    if (inherits(v, "mesh3d")) return(TRUE)
    is.list(v) && length(v) > 0 && all(vapply(v, function(e) inherits(e, "mesh3d"), logical(1)))
  }
  bad <- character(0)
  for (i in seq_len(nrow(mem))) {
    v <- tryCatch(.cag_cache_read("banc", mem$id[i], .cag_fetch_banc), error = function(e) { warning("panels_vnc_endocrine_gallery.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
    if (!.usable(v)) bad <- c(bad, mem$id[i])
  }
  if (length(bad)) {
    drop_ct <- sort(unique(mem$ct[mem$id %in% bad]))
    warning("vnc endocrine gallery: ", length(bad), " of ", nrow(mem), " roster neurons have ",
            "no usable mesh and are EXCLUDED from the drawing -- affected types: ",
            paste(drop_ct, collapse = ", "), ". Their tiles still draw, with fewer members. ",
            "Ids: ", paste(bad, collapse = ", "), call. = FALSE)
    mem <- mem[!(mem$id %in% bad), , drop = FALSE]
    empty <- setdiff(VEG_TYPES, unique(mem$ct))
    if (length(empty))
      warning("vnc endocrine gallery: these types lost EVERY member to unusable meshes and ",
              "will not be drawn at all: ", paste(empty, collapse = ", "), call. = FALSE)
  }
  message("  drawable neurons after the mesh pre-flight: ", nrow(mem))

  surf <- tryCatch(bancr::banc_vnc_neuropil.surf, error = function(e) NULL)
  if (is.null(surf))
    stop("vnc endocrine gallery: the BANC VNC neuropil surface is unavailable, and this ",
         "gallery must not be drawn without its outline -- 19 tiles of bare neurites on ",
         "white would read as a rendering fault.")
  rot <- local({ m <- bancr:::banc_rotation_matrices[["vnc"]]; m[1:3, 4] <- 0; m })

  # PREPARE EVERY TILE FIRST, FRAME THEM TOGETHER, THEN DRAW. The window is the union of the
  # cord surface and of every neuron on the page, so it cannot be known until all 19 tiles have
  # been fetched and cut -- which is why `.cag_tile_prep()` and `.cag_panel()` are two calls and
  # not one. `.cag_panel()` has no window default: a tile that reached it unframed would be
  # drawn on its own two neurons' extent and would look finished, so it stops instead.
  # TILE ORDER IS CLASS ORDER, NOT ALPHABETICAL (2026-09-28). Alphabetical interleaved the two
  # big classes -- EFFabg36/38 (ABLK) then EFFabg39 (octopaminergic) then EFFabg44-49 (ABLK) then
  # EFFabg50 (octopaminergic) -- so the page showed no grouping at all while the manuscript
  # sentence it is cited for is entirely about the grouping. Within a class the order stays
  # alphabetical, which keeps the ABLK block in the sentence's own reading order.
  #
  # THE BLOCKS ARE NOT ROW-ALIGNED, and that is a budget decision rather than an oversight. At 6
  # columns the octopaminergic block is 8 tiles, so padding each class out to a whole number of
  # rows (patchwork::plot_spacer(), NOT a `design =` string -- a design containing `.`
  # misassigns every plot) takes the grid from 18 cells to 24, i.e. a fourth row
  # and ~1.3 in of drawn page height. The class is on every tile in words and in colour, so a
  # class break mid-row costs a reader nothing they cannot see.
  cts <- unique(mem$ct)
  cts <- cts[order(match(.veg_class(cts), VEG_CLASS_ORDER), cts)]
  cls_req <- table(factor(.veg_class(cts), levels = VEG_CLASS_ORDER))
  cls_req <- cls_req[cls_req > 0]
  message("  class blocks requested: ",
          paste(sprintf("%s (%d type%s)", names(cls_req), as.integer(cls_req),
                        ifelse(as.integer(cls_req) == 1L, "", "s")), collapse = ", "))
  .s2 <- .cag_s2_style("banc")   # grey neurons, amber DCVs (supplement 2's idiom, ASB 2026-11-03)
  preps <- lapply(cts, function(ct) {
    pick <- mem[mem$ct == ct, , drop = FALSE]
    .cag_tile_prep(cluster = ct, ds_name = "banc", mem = NULL, surf = surf, rot = rot,
                   fetch = .cag_fetch_banc, vnc_panel = TRUE, pick_in = pick,
                   all_members = TRUE,
                   breaks_in = VEG_BREAKS, cols_in = VEG_COLS, faces_in = VEG_MAX_FACES,
                   faces_frac_in = VEG_FACE_FRAC, dcv_fetch = .veg_dcv_fetch, dcv_cap = VEG_DCV_CAP)
  })
  preps <- Filter(Negate(is.null), preps)
  if (!length(preps)) stop("vnc endocrine gallery: no tile rendered.")
  # THE CLASS GOES ON THE TILE, AND IT COSTS NO PAGE HEIGHT. The label band is sized from the
  # MAXIMUM label-line count over the block (`.cag_label_band_in()`), so a third line would cost
  # every tile 0.17 in of band -- 0.33 in of drawn page over three rows -- for a word. Instead the
  # tag is prefixed to the counts line `.cag_tile_prep()` already draws, and the type name is
  # recoloured to its class. Two edits to a returned prep, no new line, no band change.
  #
  # THE TAG GOES FIRST so it lines up down a class block and the grouping is scannable; the
  # longest result is "FMRFa - 2 neurons", 17 characters against the ~18 a 1.83 in tile holds at
  # CAG_LABEL_PT. annotation_custom() does NOT clip, so a line that overruns runs across the
  # neighbouring tile rather than being cut -- which is why the tag is an abbreviation expanded on
  # the class key and not the class name itself. The separator is written as the escape
  # "\u00b7" so this file stays ASCII and cannot be mangled by a locale, which is a live hazard:
  # these panels are also built on O2, in a shell where LANG is not set.
  #
  # A LEFT-SIDE FALLBACK TILE SAYS SO ON ITS FACE. Under VEG_SIDE_FALLBACK the page mixes sides,
  # and a tile drawn from the left member is otherwise indistinguishable from the 16 drawn from
  # the right -- a quiet substitution, which must never go unmarked.
  preps <- lapply(preps, function(p) {
    cl <- .veg_class(p$cluster)
    n  <- length(p$labels)
    # THE CLASS TAG ALONE since the 2026-11-09 style pass: no neuron count on the tile (ASB panel rule: no n on
    # panels); the counts are in the stats sidecar ("Neurons per type").
    p$labels[n] <- paste0(VEG_CLASS_TAG[[cl]], if (p$cluster %in% left_only) " (left)" else "")
    p$label_cols[seq_len(n - 1L)] <- .veg_class_col(cl)
    p
  })
  # ONE BLOCK: one surface, one rotation, 19 tiles. `n_labels` is the MAXIMUM over them, so the
  # label band is the same number of data units -- and so the same number of inches -- in every
  # tile, and cannot bend the scale of the one that happens to carry the longest name.
  # THE LABEL BAND IS THE TWO LABEL LINES AND NOTHING MORE (aesthetic review 2026-11-04: half of every tile was white).
  # cell_w is THIS grid's tile width -- the default is the 7-column cluster gallery's, 15% narrower, which inflated
  # the band in data units -- and band_floor = 0 drops the 0.26 x mesh-height minimum, as S14a does.
  win <- .cag_window(surf, rot,
                     bbs = lapply(preps, `[[`, "bb"),
                     n_labels = max(vapply(preps, function(p) length(p$labels), integer(1))),
                     what = sprintf("BANC nerve cord (vnc view), %d endocrine tile(s)",
                                    length(preps)),
                     cell_w = VEG_TILE_W, band_floor = 0,
                     # descender allowance and clearance cut to what two lines need: S15 was 0.46 in over budget, and
                     # this returns 0.3 in without shrinking a single cord
                     label_tail = 0.3, label_clear = 0.03)
  message("  ", .cag_window_line(win))
  tiles <- lapply(preps, .cag_panel, win = win, neuron_col = .s2$neuron_col, dcv_col = .s2$dcv_col,
                  neuron_alpha = 1, anat_size = VEG_DCV_SIZE)
  # ONE SCALE BAR, on the first tile only (the window is shared, so one serves the array).
  tiles[[1]] <- tiles[[1]] + veg_scale_bar(win)
  # A TILE WITH NO AMBER IS NAMED (aesthetic review 2026-11-04). None is expected (.veg_dcv_fetch).
  no_dcv <- vapply(preps, function(p) p$cluster, character(1))[vapply(preps, function(p) p$n_dcv == 0L, logical(1))]
  if (length(no_dcv))
    warning("vnc endocrine gallery: ", length(no_dcv), " tile(s) draw NO DCVs because ", VEG_DCV_FINAL, " has no ",
            "rows for their nuclei: ", paste(no_dcv, collapse = ", "), ". The legend must say so.", call. = FALSE)

  # THE KEYS GO IN THE GRID'S SPARE CELLS -- TWO OF THEM SINCE 2026-09-28.
  #
  # Without the DCV key the page colours every neuron by DCV count and tells the reader nothing
  # about what the colour means; the first build shipped exactly that. `.cag_key_tile()` draws the
  # shared ramp and is given THIS panel's breaks, so the key and the tiles cannot disagree.
  # `pt_in` IS REDUCED because this gallery's grid cell is narrower than the ~2.2 in
  # `.cag_key_tile()`'s default text was sized for. At the default the key clipped mid-word on
  # figure S18. 0.82 was chosen to clear the longest line (the subtitle, 31 chars) with margin. It
  # was not sufficient on its own: at 0.82 the second title line still lost its last word ("scaled
  # to this endocrine" with `set` clipped), so that line is shortened too. Checked by opening the
  # rebuilt panel, not by re-reading this comment.
  #
  # THE CLASS KEY IS THE SECOND, and at the current roster it is FREE: 16 tiles plus two keys is
  # 18 cells, which is exactly 3 rows of 6 -- the same 3 rows the page already had, with the cell
  # that was blank now carrying the key. That is arithmetic about TODAY'S roster and not a
  # guarantee; `nrow_grid` is computed from the tile count below, so a longer roster simply gains
  # a row, and the saved height follows it.
  #
  # BOTH KEYS ARE COUNTED OVER WHAT WAS DRAWN, not over what was asked for: a type can be
  # requested and still return no tile (no usable mesh, nothing left after the neck cut), and a
  # key naming a class the page does not show is worse than no key.
  cts_drawn <- vapply(preps, `[[`, character(1), "cluster")
  cls_n <- table(factor(.veg_class(cts_drawn), levels = VEG_CLASS_ORDER))
  cls_n <- cls_n[cls_n > 0]
  cls_drawn <- names(cls_n)
  # HOUSE LADDER (2026-10-21): .cag_key_tile() draws its title at pt_in and its ticks / note at pt_in - 1, so
  # pt_in = 7 gives a 7 pt title and 6 pt ticks (was 4.9 / 3.9 pt printed). The longer strings did not fit a
  # 1.83 in tile at that size: the title is shortened, and the note keeps only what the swatch beside the bar
  # cannot say ("bright = high" is the ramp itself; the subtitle says it too).
  keys <- list(.veg_class_key_tile(cls_drawn))   # no DCV-count key: neurons are gray, DCVs amber
  keys <- Filter(Negate(is.null), keys)
  tiles <- c(tiles, keys)
  # TITLE AND SUBTITLE, for the reason given in panels_same_peptide_anatomy.R: a `wrap_plots`
  # grid has no labels of its own, `save_panel()` harvests whatever the plot draws, and this panel
  # drew nothing -- so its page's collected legend read "(a)" and stopped. Counts computed, not
  # typed.
  #
  # THE TITLE IS THE CLAIM THE PAGE IS CITED FOR. It read "Every DCV-rich efferent cell type of
  # the nerve cord", which is what the roster IS but not what the manuscript sends a reader here
  # to see: the sentence is about the four classes. The subtitle carries the sampling, the
  # provenance of the classes, and -- when they exist -- the roster names the page cannot draw,
  # because a reader counting tiles against the sentence's list is otherwise left to guess.
  .n_tiles <- length(tiles) - length(keys)
  .miss <- if (length(left_only) && !isTRUE(VEG_SIDE_FALLBACK))
    sprintf(paste("%d of the %d named types are not drawn (%s): banc_888 annotates every member",
                  "of each as left-side, and this page draws the right hemisphere."),
            length(left_only), length(VEG_TYPES), paste(left_only, collapse = ", "))
  else if (length(left_only))
    sprintf(paste("%s have no right-side member in banc_888 and are drawn from their left member,",
                  "marked (left) on the tile."), paste(left_only, collapse = ", "))
  else ""
  .nodcv_txt <- if (length(no_dcv))
    sprintf(paste("%s carr%s a DCV score but no rows in the NP table, so no DCV is drawn there."),
            paste(no_dcv, collapse = ", "), if (length(no_dcv) == 1L) "ies" else "y") else ""
  p <- patchwork::wrap_plots(tiles, ncol = VEG_NCOL) +
    patchwork::plot_annotation(
      # THE CLASS COUNT IS COMPUTED, NOT TYPED "four". The manuscript says four and the roster has
      # four, but a type dropped by the side rule or by a failed mesh can empty a singleton class
      # (CAPA and FMRFa are ONE type each), and a title asserting four over a page showing three
      # is the kind of stale number this repo keeps paying for.
      theme = VEG_GRID_THEME,
      title = sprintf("The nerve-cord endocrine cell types, in their %d endocrine classes",
                      length(cls_n)),
      # gsub COLLAPSES THE DOUBLE SPACE an empty %s leaves behind. When every roster type is
      # drawn `.miss` is "", and "here.  Every tile" is the sort of thing a reader reads as a
      # typo in the figure rather than as a conditional clause that did not fire.
      subtitle = trimws(gsub("[[:space:]]+", " ", sprintf(paste(
        "One tile per cell type, %d of them, grouped into the classes the collaborators",
        "assigned by light microscopy -- %s -- and ordered by class, not alphabetically. The class",
        "is written on each tile and expanded on the class key; it comes from immunostaining and",
        "driver-line anatomy (Deng et al. 2019; Zandawala et al. 2021), NOT from anything drawn",
        "here. %s Every tile shares ONE window, so the tiles can be compared directly rather than",
        "each being scaled to its own contents. DCV-rich is the cell-type median call against the",
        "BANC threshold, never a per-neuron one. Neurons are gray and their neuropeptidergic DCVs amber",
        "(whole-cell detections; at most 800 drawn per tile). %s The window",
        "is recorded in the panel's stats sidecar."), .n_tiles,
        paste(sprintf("%s (%d)", names(cls_n), as.integer(cls_n)), collapse = ", "), .miss, .nodcv_txt))))
  nrow_grid <- ceiling(length(tiles) / VEG_NCOL)
  # THE ROW FACTOR IS MEASURED, AND THE QUANTITY THAT SETS IT IS THE SHARED WINDOW, NOT THE INK.
  # It was 1.15, then 0.53. At 0.53 with four columns the grid used exactly HALF its canvas width
  # (measured: ink cols 811..2466 of 3288, 25% dead on each side) while filling 93% of the height,
  # which is the signature of a cell that is HEIGHT-limited under coord_equal. At 0.94 with six
  # columns the same measurement reads 81% of the width and 90% of the height, and the tiles grow
  # from 1.40 to 1.83 in.
  #
  # THE TRAP, AND IT IS WHY 0.53 LOOKED RIGHT: the VISIBLE ink of a tile is about 0.45 x its width
  # (the cord silhouette is wide and flat from this view), so a factor near 0.5 looks generous. But
  # the tiles share ONE window, and that window is stretched in y by the single longest process in
  # the set -- EN00B015's, which runs well below the cord. The window is 601,025 nm wide by 649,532
  # nm tall, i.e. an aspect of 1.08, and coord_equal sizes the cell to the WINDOW. So the apparent
  # 55% of vertical slack inside each tile is not slack at all: it is the matched scale, and any
  # factor that tries to reclaim it makes every tile smaller instead. Do not "recover" it.
  #
  # 0.94 rather than the 1.08 + label band (~1.18) that would fill the width completely, because
  # that costs 0.48 in of DRAWN page height and S14 has 0.21 in of budget. 0.94 instead RETURNS
  # 0.41 in (h 6.16 -> 5.50) while more than tripling the tile area. The remaining 19% of dead
  # width is the price of the page fitting.
  # AND THE FACTOR IS NOW DERIVED, NOT TYPED. `win$aspect` IS the row factor: the window already
  # carries the label band (`yr[2] <- yr[2] + band`), so a cell of width `w` needs exactly
  # `w * win$aspect` of height and nothing more. x1.06 for the inter-row margin patchwork inserts,
  # measured at 28 px of a 515 px pitch. A typed constant cannot track a roster change -- the
  # window is a union over the drawn neurons, so adding one cell type with a long process changes
  # the aspect and re-strands the grid, which is how 0.53 and 1.15 both came to be wrong.
  # SAVE WIDTH (lead, 2026-10-21): (slot - 8 pt tag gutter) / 0.625, so the panel is not shrunk at placement
  # x 0.92 (2026-11-01, 10-27 pin roster): EN00B015's long process widened the union window, the derived height
  # grew and S14 came to 9.11 in against the 9 in cap (9.07 at x 0.95). 8% off the row pitch puts it back under; the neurons
  # keep one matched scale, they only draw a little smaller.
  # The x 0.92 is GONE (aesthetic review 2026-11-04): the label band now holds only the two label lines, which took
  # more height out of the window than the 0.92 did, so each tile is again as tall as its width needs.
  # AND THE ROW PITCH IS A SHARED RULE (veg_grid_h), so (e) on the same page draws at exactly this size.
  h <- min(9.0 / 0.625, veg_grid_h(nrow_grid, win) + 0.35)
  save_panel(p, "cell_dcv_vnc_endocrine_gallery_banc", VEG_SAVE_W, h,
             fig = VEG_FIG, h_main = h - 0.35)
  message("  saved at w = ", round(VEG_SAVE_W, 2), ", h = ", round(h, 2), ", ", nrow_grid, " rows of ", VEG_NCOL)
  # THE WINDOW GOES IN THE SIDECAR so the next person can grep the numbers rather than re-derive
  # them from a build. This panel had no sidecar at all until now.
  write_stat_sidecar(
    file.path("figures", VEG_FIG, "links", "cell_dcv_vnc_endocrine_gallery_banc"),
    "Nerve-cord endocrine gallery (rendered meshes, one tile per cell type, grouped by peptide class)",
    c(sprintf("Tiles drawn: %d (%d cell types plus %d key tile(s)), %d rows of %d, saved %.2f x %.2f in.",
              length(tiles), length(preps), length(keys), nrow_grid, VEG_NCOL, VEG_SAVE_W, h),
      sprintf("Neurons drawn: %d across %d roster types.", nrow(mem), dplyr::n_distinct(mem$ct)),
      paste0("Neurons per type (not printed on the tiles since 2026-11-09): ",
             paste(sprintf("%s %d", names(table(mem$ct)), as.integer(table(mem$ct))), collapse = ", "), "."),
      # THE CLASSES, THEIR SOURCE, AND WHAT IS MISSING -- all three in the sidecar, because the
      # figure legend and the manuscript sentence are both written from it and the roster/page
      # mismatch is the thing a reader of either would otherwise have to count tiles to find.
      sprintf("PEPTIDE CLASSES (tile order, largest block first): %s. The assignment is the collaborators', from light microscopy -- immunostaining and driver-line anatomy, Deng et al. 2019 (octopaminergic EN/EFFabg types) and Zandawala et al. 2021 (ABLK/leucokinin, CAPA, FMRFa). It is TRANSCRIBED from the manuscript into VEG_CLASS, not derived from any measurement in this repo.",
              paste(sprintf("%s = %d type(s)", names(cls_n), as.integer(cls_n)), collapse = "; ")),
      sprintf("ROSTER vs PAGE: %d of the %d roster types are drawn. %s",
              length(preps), length(VEG_TYPES),
              if (!length(left_only))
                "Every roster type has a right-side member, so the page and the manuscript's list agree."
              else if (isTRUE(VEG_SIDE_FALLBACK))
                sprintf(paste("VEG_SIDE_FALLBACK = TRUE, so %s are drawn from their LEFT member",
                              "(banc_888 annotates no right-side member for them) and are marked",
                              "(left) on the tile."), paste(left_only, collapse = ", "))
              else
                sprintf(paste("%s are NOT drawn: banc_888 annotates every member of each as",
                              "left-side and this page draws the right hemisphere. The",
                              "manuscript's four-class sentence lists all %d names, so the text",
                              "and the page disagree on the count until either",
                              "VEG_SIDE_FALLBACK is set TRUE (costs a grid row) or the sentence",
                              "is cut."), paste(left_only, collapse = ", "), length(VEG_TYPES))),
      {
        # the manuscript's claim, measured here rather than typed: EN27X010 against the other nerve-cord visceral/circulatory types
        .d <- banc.dcv[banc.dcv$super_class %in% "visceral_circulatory" & banc.dcv$banc_region %in% "ventral_nerve_cord", ]
        .m <- sort(tapply(.d$banc_soma_dcv_density, .d$cell_type, stats::median, na.rm = TRUE), decreasing = TRUE)
        sprintf("Highest-DCV nerve-cord visceral/circulatory types of %d, median soma DCV density: %s %.4f, %s %.4f.", length(.m), names(.m)[1], .m[[1]], names(.m)[2], .m[[2]])
      },
      "SHARED DRAWING WINDOW. All tiles share one surface and one rotation, so they are one block and are drawn with the same coord_equal(xlim, ylim, expand = FALSE); until 2026-09-22 each ended in a bare coord_equal() and framed itself, so the cord silhouette drew at a different size in every tile.",
      .cag_window_line(win),
      sprintf("DCVs drawn: whole-cell NP-DCVs on the final class call (fig3final flags), %s; one vintage for every tile.", VEG_DCV_FINAL),
      sprintf("Tiles with no DCV drawn: %s.",
              if (length(no_dcv)) paste(no_dcv, collapse = ", ") else "none"),
      "Neurons gray (house mark_dark colour), NP-DCV detections amber (dcv_em, whole cell), at most 800 drawn per tile (uniform subsample), dot size 0.1. The count-colour breaks (VEG_BREAKS) are no longer used by this page.",
      sprintf("Faces per neuron: %g%% of each mesh, floored at %d, so the largest arbors are not drawn faintest.",
              100 * VEG_FACE_FRAC, VEG_MAX_FACES)))
  invisible(p)
}
