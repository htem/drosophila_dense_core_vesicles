########################################################################
#### The anatomy of cell types that make the SAME peptide          ####
########################################################################
# ASB, 2026-09-22: the new supplement "looks and show the neruopanatomy of neurons that express
# the same neuropeptide from drosophila_neuropeptides, and then shows a influence plot showing
# within-group hereogeneity."
#
# THIS FILE IS THE ANATOMY HALF. The heterogeneity half is
# `panels_same_peptide_connectivity.R`, and the two share their population EXACTLY -- this file
# calls `spc_groups()` rather than re-deriving the peptide sets, so a tile and a box on the two
# pages cannot come to describe different cells.
#
# DELIBERATE REUSE, NOT A NEW GALLERY. `.cag_panel()` in panels_cluster_anatomy_gallery.R already
# draws "a set of cell types on a neuropil surface, coloured by soma DCV, cached per neuron" and
# was parameterised on 2026-09-22 to take its count breaks, its colours and its face budget from
# the caller. Those parameters are exactly what a new pool needs, and the lessons paid for there
# -- a flat face budget draws the largest neurons faintest; count breaks calibrated for one pool
# are a uniform wash on another -- apply here unchanged.
#
# S2 STYLE SINCE 2026-11-09 (ASB: "show as we show neurons in S2, i.e. meshes with DCVs in amber"): gray meshes, each tile's
# whole-cell NP-DCV detections as dcv_em amber points, one 100 um scale bar, no colour key. The detections are a uniform
# per-tile sample written on O2 (O2 script gallery_np_final_extract.py --tiles, the S21 recipe; run record in
# SPA_NP_SAMPLE's PROVENANCE row). Until then each neuron was coloured by its soma DCV density percentile within the set.
#
#   source("R/startup/load_light.R"); source("R/startup/load_meta.R")
#   source("R/figures/panels_same_peptide_anatomy.R"); build_same_peptide_anatomy()
suppressMessages({ library(dplyr); library(ggplot2); library(patchwork) })

if (!exists(".cag_panel")) source("R/figures/panels_cluster_anatomy_gallery.R")
if (!exists("spc_groups")) source("R/figures/panels_same_peptide_connectivity.R")

SPA_FIG  <- "figure_6"   # re-homed with S13 on 2026-09-28; a panel lives where its page is
# 5 columns x 3 rows for the 15 neuropeptides
SPA_NCOL <- 5
# EVERY NEURON OF EACH TYPE (Meet, Doc comment 2026-10-19: "Lk is missing ... most of the l_NSC_ITP;
# sNPF is missing most of the sLNv and some l_NSC_ITP"). It drew one neuron per side per type
# (SPA_MAX_PER_TYPE = 2), which a reader who knows these cells reads as cells missing.
SPA_FACE_FRAC <- 0.12   # proportional, per SS622af-c -- a flat cap draws big neurons faintest
SPA_FACE_MIN  <- 40000L
# NP-DCV detections per tile: the O2 sample (at most 4,000 NP rows per tile, uniform), drawn at the S21 cap of 2,500, so the
# gray of the larger tiles (AstA, Dh44: ~70 neurons) is not hidden under amber.
SPA_NP_SAMPLE <- "data/si_gallery/s22a_np_dcv_final_sample.parquet"
SPA_DCV_CAP   <- 2500L
SPA_BAR_UM    <- 100

#' Members to draw for each peptide: every neuron of each cell type.
spa_members <- function() {
  g <- spc_groups()
  m <- banc.dcv %>%
    filter(.data$cell_type %in% unique(g$cell_type),
           !is.na(.data$banc_root_id), nzchar(as.character(.data$banc_root_id))) %>%
    select(cell_type, id = "banc_root_id", side) %>%
    mutate(id = as.character(.data$id))
  out <- g %>% inner_join(m, by = "cell_type", relationship = "many-to-many") %>%
    distinct(.data$peptide, .data$id, .keep_all = TRUE)
  if (!nrow(out)) stop("panels_same_peptide_anatomy: no drawable neuron for any peptide group.")
  message("  ", n_distinct(out$peptide), " peptide groups, ",
          n_distinct(out$cell_type), " cell types, ", nrow(out), " neurons to draw")
  out
}

#' The tile set as the O2 extract reads it (dataset, cluster = peptide, id), for O2 script gallery_np_final_extract.py --tiles.
write_same_peptide_tiles <- function(path) {
  mem <- spa_members()
  utils::write.csv(dplyr::distinct(data.frame(dataset = "banc", cluster = mem$peptide, id = mem$id)), path,
                   row.names = FALSE, quote = FALSE)
  invisible(path)
}

build_same_peptide_anatomy <- function(slot_in = PAGE_W) {
  mem <- spa_members()
  if (!file.exists(SPA_NP_SAMPLE))
    stop(SPA_NP_SAMPLE, " ABSENT: write the tile list with write_same_peptide_tiles() and run ",
         "O2 script gallery_np_final_extract.py --tiles <it> --per-tile 4000 --sample-name s22a_np_dcv_final_sample.parquet on O2.")
  dcv_fetch <- function(ids) {
    d <- arrow::open_dataset(SPA_NP_SAMPLE) %>% dplyr::filter(dataset == "banc", root_id %in% !!as.character(ids)) %>%
      dplyr::select(x, y, z) %>% dplyr::collect() %>% as.data.frame()
    if (nrow(d)) d else NULL
  }
  miss <- setdiff(unique(mem$id), unique(arrow::open_dataset(SPA_NP_SAMPLE) %>% dplyr::distinct(root_id) %>%
                                            dplyr::collect() %>% dplyr::pull(root_id)))
  if (length(miss))
    message(sprintf("  %d of %d neurons have no NP-DCV row in the sample (no whole-cell NP-DCV, or sampled out): they draw as meshes without dots",
                    length(miss), dplyr::n_distinct(mem$id)))

  # THE SURFACE IS DECAPITATED TOO, NOT JUST THE NEURONS (ASB, 2026-09-23: "figure_S16 a)
  # should use banc_decapitate to show just the brain"). The neurons were ALREADY cut to the
  # brain -- `.cag_tile_prep(vnc_panel = FALSE)` passes `invert = TRUE` -- but the surface was
  # `bancr::banc.surf`, the whole CNS, so `.cag_window()` framed brain-only neurons inside a
  # brain+cord outline and every tile spent most of its height on empty nerve cord. Cutting the
  # surface at the same neck plane makes the drawn frame the region the panel is about.
  surf <- tryCatch(bancr::banc_decapitate(bancr::banc.surf, invert = TRUE),
                   error = function(e) NULL)
  if (is.null(surf))
    stop("panels_same_peptide_anatomy: the BANC surface is unavailable, and these tiles must ",
         "not be drawn without an outline -- bare neurites on white read as a rendering fault.")
  rot <- local({ m <- bancr:::banc_rotation_matrices[["front"]]; m[1:3, 4] <- 0; m })

  # PREP EVERY TILE, THEN ONE SHARED WINDOW, THEN DRAW (the three-step flow of panels_cluster_anatomy_gallery.R), so every
  # tile is drawn at one scale and one 100 um bar serves the panel. One mesh bin: the neurons no longer encode a value.
  peps <- sort(unique(mem$peptide))
  preps <- lapply(peps, function(pp) {
    pick <- mem %>% filter(.data$peptide == pp) %>%
      transmute(ct = .data$cell_type, id = .data$id, side = as.character(.data$side), dcv_val = 1)
    .cag_tile_prep(cluster = pp, ds_name = "banc", mem = NULL, surf = surf, rot = rot,
                   fetch = .cag_fetch_banc, vnc_panel = FALSE, pick_in = pick,
                   # FlyBase case via np_symbol() for peptide names.
                   head_in = np_symbol(pp),
                   breaks_in = c(0, 2), cols_in = house_col("mark_dark"), faces_in = SPA_FACE_MIN,
                   faces_frac_in = SPA_FACE_FRAC, all_members = TRUE,
                   counts_in = FALSE,   # no counts on the panel (review 2026-11-09): they go to the stats sidecar
                   dcv_fetch = dcv_fetch, dcv_cap = SPA_DCV_CAP)
  })
  names(preps) <- peps
  preps <- Filter(Negate(is.null), preps)
  if (!length(preps)) stop("panels_same_peptide_anatomy: no tile prepared.")
  cell_w <- (slot_in - 8 / 72) / 0.625 / SPA_NCOL
  win <- .cag_window(surf, rot, bbs = lapply(preps, function(x) x$bb),
                     n_labels = max(vapply(preps, function(x) length(x$labels), integer(1))),
                     what = "same-peptide anatomy", cell_w = cell_w,
                     band_floor = 0, label_tail = 0.2, label_clear = 0.02)
  # mark_dark, as S21 and the VNC endocrine gallery (.cag_s2_style()): the decimated arbours in the mid grey `mark` were
  # nearly invisible on the pale surface under the amber (first build, 2026-11-09).
  tiles <- Filter(Negate(is.null), lapply(preps, .cag_panel, win = win, neuron_col = house_col("mark_dark"),
                                          dcv_col = paper_col("dcv_em")))
  if (!length(tiles)) stop("panels_same_peptide_anatomy: no tile rendered.")
  # ONE SCALE BAR, bottom-right of the first tile (every tile shares the window): near-black, label centred above,
  # Greek mu (U+03BC), which Helvetica draws upright (style spec 2026-11-09).
  sb_x1 <- win$x[2] - 0.08 * diff(win$x); sb_x0 <- sb_x1 - SPA_BAR_UM * 1000   # 0.08: at 0.03 the label ran past the tile edge
  sb_y  <- win$y[1] + 0.06 * diff(win$y)
  tiles[[1]] <- tiles[[1]] +
    ggplot2::annotate("segment", x = sb_x0, xend = sb_x1, y = sb_y, yend = sb_y, linewidth = 0.75, colour = "black",
                      lineend = "butt") +
    ggplot2::annotate("text", x = (sb_x0 + sb_x1) / 2, y = sb_y + 0.03 * diff(win$y), label = paste0(SPA_BAR_UM, " \u03bcm"),
                      hjust = 0.5, vjust = 0, size = pt_size(CAG_LABEL_PT), colour = "black", family = "Helvetica")
  # Counts are computed here, never typed (numbers.R reads "<n> neuropeptides over <n> cell types" from the labs sidecar).
  .drawn <- names(preps)
  .n_pep <- length(preps)
  .n_ct  <- dplyr::n_distinct(mem$cell_type[mem$peptide %in% .drawn])
  if (!.n_ct) warning("panels_same_peptide_anatomy: cell-type count came out 0 -- the subtitle ",
                      "would understate the panel. Check the prep's head field.", call. = FALSE)
  p <- patchwork::wrap_plots(tiles, ncol = SPA_NCOL) +
    patchwork::plot_annotation(
      title = "Neurons that share a neuropeptide, drawn together",
      subtitle = sprintf(paste(
        "One tile per neuropeptide carried by more than one BANC cell type: %d neuropeptides over %d",
        "cell types, every neuron of each type, in gray over the brain surface (cut at the neck), with their whole-cell",
        "NP-DCV detections in amber (a uniform sample of at most %s per tile). One window and one scale bar for every tile."),
        .n_pep, .n_ct, format(SPA_DCV_CAP, big.mark = ",")))
  nr <- ceiling(length(tiles) / SPA_NCOL)
  w <- (slot_in - 8 / 72) / 0.625   # (slot - 8 pt tag gutter) / PANEL_SCALE (lead, 2026-10-21)
  # ROW HEIGHT FROM THE WINDOW'S OWN ASPECT, not a fixed 0.55: a cell taller than its coord_equal
  # window centres the brain and leaves the gap above it that Meet asked to close (2026-10-19).
  h <- min(9.0 / 0.625, nr * (w / SPA_NCOL) * win$aspect + 0.35)
  save_panel(p, "soma_dcv_same_peptide_anatomy_banc", w, h, fig = SPA_FIG, h_main = h - 0.35)
  # THE COUNTS THE TILES DO NOT PRINT (review 2026-11-09), per tile from the prep that drew it
  write_stat_sidecar(
    "figures/figure_6/links/soma_dcv_same_peptide_anatomy_banc",
    "Neurons that share a neuropeptide: counts per tile",
    c(sprintf("%d neuropeptides over %d BANC cell types; gray meshes, amber = whole-cell NP-DCV detections (%s, at most %d drawn per tile).",
              .n_pep, .n_ct, SPA_NP_SAMPLE, SPA_DCV_CAP),
      "Per tile (neuropeptide, cell types, neurons drawn, NP-DCV rows in the sample, drawn):",
      sprintf("  %s %d %d %d %d", names(preps), vapply(preps, function(x) as.integer(x$n_types), 0L),
              vapply(preps, function(x) as.integer(x$n_drawn), 0L), vapply(preps, function(x) as.integer(x$n_dcv), 0L),
              vapply(preps, function(x) if (is.null(x$dcv)) 0L else nrow(x$dcv), 0L))))
  message(sprintf("  saved at w = %.2f, h = %.2f, %d rows of %d", w, h, nr, SPA_NCOL))
  invisible(p)
}
