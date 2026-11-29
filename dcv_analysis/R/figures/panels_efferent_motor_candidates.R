########################################################################
#### Figure S20(e) -- the MANC "motor" types above the endocrine cut ####
########################################################################
#
# ASB, 2026-10-12: the sentence "Of the 82 cell types the MANC project designated as motor
# neurons, 14 lie above the fitted cut and 6 of these (Figure SXXX) ..." needs the neurons
# themselves on a page. Measured that day, three of the six were drawn anywhere -- as unmarked
# vignette tiles in S14(b) (MNxm03, EFFabg30, EFFabg31) -- and three nowhere (EFFabg16, CMU,
# sternal_adductor_MesoLN_dorsal_5). So this is a new panel, not a marking of an old one.
#
# THE SIX ARE COMPUTED, NOT TYPED. They come from panels_efferent_identity_split.R's own tables
# and its own fitted cut, so this panel and the `efferent_relabel_candidate_types` number
# (figure 5b's sidecar) cannot disagree. A typed list would keep drawing yesterday's six after
# a re-fit or an annotation refresh.
#
# IT REUSES THE S18(a) GALLERY'S MACHINERY AND ITS COUNT SCALE. The tiles go through
# `.cag_tile_prep()` / `.cag_panel()` with VEG_BREAKS and VEG_COLS, so a tile here and a tile in
# the endocrine gallery above it on the same page are coloured on ONE key: a reader can see that
# these "motor" types carry loads in the endocrine range by comparing colours directly.
#
# EVERY MEMBER, BOTH SIDES. The endocrine gallery draws the right hemisphere only, because there
# it draws up to eight neurons per tile and a bilateral pair would overprint. Here a type has one
# to four scored neurons, every one of which is counted in the sentence, so all are drawn.
#
#   source("R/startup/load_light.R"); source("R/startup/load_meta.R")
#   source("R/figures/panels_efferent_motor_candidates.R"); build_efferent_motor_candidates()
suppressMessages({ library(dplyr); library(ggplot2); library(patchwork) })

if (!exists(".eis_types")) source("R/figures/panels_efferent_identity_split.R")
if (!exists("VEG_BREAKS")) source("R/figures/panels_vnc_endocrine_gallery.R")

EMC_ASSET <- "cell_dcv_efferent_motor_candidates_banc"
EMC_FIG   <- "figure_4"
EMC_W     <- (6.85 - 8 / 72) / 0.625   # 10.78: full page width LESS the 8 pt tag gutter (lead 2026-10-21; was 10.96)
# SIX COLUMNS, NO KEY TILE. The panel sits on S18 beneath (a), which already draws this exact
# count key, so a second copy would buy nothing and cost the tiles a seventh of the width.
EMC_NCOL  <- 6          # the MOST columns; fewer tiles take fewer, wider columns

#' The candidate types and their members, from the efferent split's own tables and cut.
.emc_candidates <- function() {
  n  <- .eis_neurons()
  ct <- .eis_types(n)
  fit <- .eis_fit_cut(ct[ct$evidence_class %in% c("lm_motor", "lm_vc"), ] |>
                        transform(grp = ifelse(evidence_class == "lm_vc", "vc", "motor")))
  unk <- ct[!ct$evidence_class %in% c("lm_motor", "lm_vc"), , drop = FALSE]
  above <- unk[unk$mn_manc & unk$dcv > fit$cut, , drop = FALSE]
  cand  <- above[above$banc_class == "motor", , drop = FALSE]
  cand  <- cand[order(-cand$dcv), , drop = FALSE]
  if (!nrow(cand))
    stop("efferent motor candidates: NO MN*-named type BANC calls motor sits above the cut ",
         "(", signif(fit$cut, 3), "). The sentence quotes six; find out what moved before ",
         "drawing an empty panel.")
  # THE MEMBERS ARE THE SCORED NEURONS THE TYPE MEDIAN WAS TAKEN OVER -- the same rows .eis_types()
  # summarised -- so the neuron count on each tile is the count behind the sentence's number.
  mem <- n[n$cell_type %in% cand$cell_type & !is.na(n$banc_soma_dcv_density), , drop = FALSE]
  cnt <- stats::setNames(suppressWarnings(as.numeric(banc.dcv.all$banc_soma_dcv_count)),
                         as.character(banc.dcv.all$banc_root_id))
  mem <- tibble::tibble(ct = mem$cell_type, id = as.character(mem$root_id),
                        side = NA_character_, dcv_val = unname(cnt[as.character(mem$root_id)]))
  if (all(is.na(mem$dcv_val)))
    warning("efferent motor candidates: no member has a soma DCV COUNT -- the root_id join to ",
            "banc.dcv.all missed. The tiles will draw uncolored, which reads as a result.",
            call. = FALSE)
  list(cand = cand, mem = mem, cut = fit$cut, n_above = nrow(above), n_mn = sum(unk$mn_manc))
}

build_efferent_motor_candidates <- function() {
  x <- .emc_candidates()
  cand <- x$cand; mem <- x$mem
  message(sprintf("efferent motor candidates: %d types, %d neurons, cut %.4g (%s)",
                  nrow(cand), nrow(mem), x$cut, paste(cand$cell_type, collapse = ", ")))

  surf <- tryCatch(bancr::banc_vnc_neuropil.surf, error = function(e) NULL)
  if (is.null(surf))
    stop("efferent motor candidates: the BANC VNC neuropil surface is unavailable; the tiles ",
         "must not be drawn without their outline.")
  rot <- local({ m <- bancr:::banc_rotation_matrices[["vnc"]]; m[1:3, 4] <- 0; m })

  # A NAME LONGER THAN A TILE IS SPLIT AT AN UNDERSCORE, over two heading lines (`head_in`
  # splits on "\n"). `sternal_adductor_MesoLN_dorsal_5` is 32 characters against the ~18 a tile
  # holds, and annotation_custom() does not clip, so unsplit it ran across the next tile's name.
  # HOUSE STYLE (2026-10-21, aesthetic review): the break drops the underscore it is made at (the name read
  # "sternal_adductor_ / MesoLN_dorsal_5"), and a name that fits one line gets an empty second heading line, so
  # every tile reserves two and the count lines under the headings share one baseline across the row.
  # ONE HEADING LINE, AS IN (a) (aesthetic review 2026-11-04): the reserved blank second line put the count a full
  # line below the name. Only a name that would run into the next tile's still breaks (sternal_adductor_MesoLN_dorsal_5,
  # measured on the page: one line reached EFFabg16), dropping the underscore it breaks at.
  .wrap_name <- function(nm) {
    if (nchar(nm) <= 26 || !grepl("_", nm)) return(nm)
    cuts <- gregexpr("_", nm)[[1]]
    k <- cuts[which.min(abs(cuts - nchar(nm) / 2))]
    paste0(substr(nm, 1, k - 1), "\n", substr(nm, k + 1, nchar(nm)))
  }
  .s2 <- .cag_s2_style("banc")   # grey neurons, amber DCVs (supplement 2's idiom, ASB 2026-11-03)
  preps <- lapply(cand$cell_type, function(ct) {
    .cag_tile_prep(cluster = ct, ds_name = "banc", mem = NULL, surf = surf, rot = rot,
                   fetch = .cag_fetch_banc, vnc_panel = TRUE, head_in = .wrap_name(ct),
                   pick_in = mem[mem$ct == ct, , drop = FALSE], all_members = TRUE,
                   counts_in = FALSE,   # no neuron count on the tile (ASB panel rule, 2026-11-09); counts in the sidecar
                   breaks_in = VEG_BREAKS, cols_in = VEG_COLS, faces_in = VEG_MAX_FACES,
                   faces_frac_in = VEG_FACE_FRAC, dcv_fetch = .veg_dcv_fetch, dcv_cap = VEG_DCV_CAP)   # whole-cell NP-DCVs, as (a)
  })
  drawn <- !vapply(preps, is.null, logical(1))
  if (!all(drawn))
    warning("efferent motor candidates: ", sum(!drawn), " type(s) returned no tile and are ",
            "NOT on the panel: ", paste(cand$cell_type[!drawn], collapse = ", "),
            ". The sentence counts them; the legend must say they are missing.", call. = FALSE)
  preps <- preps[drawn]
  if (!length(preps)) stop("efferent motor candidates: no tile rendered.")

  # (a)'S WINDOW, NOT ITS OWN (aesthetic review 2026-11-04: the legend says "drawn as in (a)", but a self-fitted
  # window drew the cord ~20% smaller). Read from (a)'s sidecar, so (a) must be built first. A candidate neuron
  # reaching outside (a)'s frame would be clipped, so that is checked and named rather than drawn short.
  win <- veg_read_window()
  n_lab <- max(vapply(preps, function(p) length(p$labels), integer(1)))
  # (a)'s band holds two lines. One extra line is allowed on a broken name's tile: the cord's top sits well below the
  # band in this window (it is held open by EN00B015's process in (a), not by anything drawn here), so it lands on white.
  if (n_lab > win$n_labels + 1L)
    stop("efferent motor candidates: a tile carries ", n_lab, " label lines but (a)'s window holds ", win$n_labels, ".")
  win$n_labels <- max(win$n_labels, n_lab)
  out_bb <- vapply(preps, function(p) !is.null(p$bb) && (p$bb[1] < win$x[1] || p$bb[2] > win$x[2] ||
                                                         p$bb[3] < win$y[1] || p$bb[4] > win$y[2] - win$band), logical(1))
  if (any(out_bb))
    warning("efferent motor candidates: ", paste(cand$cell_type[drawn][out_bb], collapse = ", "), " reach(es) outside ",
            "the window of (a) and will be clipped at the tile edge.", call. = FALSE)
  message("  ", .cag_window_line(win))
  tiles <- lapply(preps, .cag_panel, win = win, neuron_col = .s2$neuron_col, dcv_col = .s2$dcv_col,
                  neuron_alpha = 1, anat_size = VEG_DCV_SIZE)   # dots as in (a) (VEG_DCV_CAP / VEG_DCV_SIZE)
  tiles[[1]] <- tiles[[1]] + veg_scale_bar(win)   # one bar for the array, as in (a)
  no_dcv <- vapply(preps, `[[`, character(1), "cluster")[vapply(preps, function(p) p$n_dcv == 0L, logical(1))]
  if (length(no_dcv))
    warning("efferent motor candidates: ", length(no_dcv), " tile(s) draw NO DCVs because ", VEG_DCV_FINAL, " ",
            "has no rows for them: ", paste(no_dcv, collapse = ", "), ". The legend must say so.", call. = FALSE)

  # THE TILES SPREAD ACROSS THE FULL ROW (ASB, 2026-11-03: "e should be spaced to fill the horizontal
  # extent of the row"). One column per tile at the full panel width; each tile stays the size a
  # six-column row would give it (coord_equal letterboxes it inside its wider cell), so the row
  # height is unchanged -- widening the TILES instead would make four tiles 9.45 in tall -- and the
  # spare width falls between the tiles.
  ncol <- length(tiles)
  tile_w <- EMC_W / EMC_NCOL      # what one of EMC_NCOL tiles would be; == VEG_TILE_W, so the cord draws as in (a)
  # Tiles keep their natural width (tile_w); spacers of equal width between them take up the rest of
  # the slot, so the first tile starts at the left edge and the last ends at the right.
  w_save <- EMC_W
  gap_w <- if (ncol > 1) max(0, (EMC_W - ncol * tile_w) / (ncol - 1)) else 0
  cells <- list(tiles[[1]])
  # the spacers carry no margin of their own: see VEG_GRID_THEME
  for (k in seq_along(tiles)[-1]) cells <- c(cells, list(patchwork::plot_spacer() + VEG_GRID_THEME), list(tiles[[k]]))
  wd <- c(rbind(rep(tile_w, ncol), c(rep(gap_w, ncol - 1), 0)))[seq_len(2 * ncol - 1)]
  p <- patchwork::wrap_plots(cells, nrow = 1, widths = wd) +
    patchwork::plot_annotation(
      theme = VEG_GRID_THEME,
      title = "MANC-named motor types that BANC still calls motor, above the endocrine cut",
      subtitle = trimws(gsub("[[:space:]]+", " ", sprintf(paste(
        "Every member of the %d cell types whose MANC name begins MN, that carry no",
        "light-microscopy evidence, that BANC classes as motor, and whose median soma DCV density",
        "lies above the cut fitted on the light-microscopy-known types (%.4g; (b)): %d of",
        "the %d MN*-named types above that cut, out of %d MN*-named types. Ordered by median",
        "density, highest first. Neurons are gray and their neuropeptidergic DCVs amber (soma model, so the",
        "dots sit in the somata), drawn as in the endocrine gallery of (a). %s Above the cut is a",
        "flag for review, not a re-labeling."),
        length(preps), x$cut, nrow(cand), x$n_above, x$n_mn,
        if (length(no_dcv)) sprintf("%s carr%s a soma DCV score but no rows in the NP table, so no DCV is drawn there.",
                                    paste(no_dcv, collapse = ", "), if (length(no_dcv) == 1L) "ies" else "y") else ""))))
  nrow_grid <- 1L
  # Row height from the shared window, as the S18(a) gallery derives it (see VEG_NCOL's note).
  # The DRAFT asset carries a seven-line subtitle (~1.4 in at this width); the _main asset
  # strips it. Without the extra height the draft drew the tiles as a sliver under the text.
  # No 1.06 slack: the shared window already reserves a label band
  # for three lines and these tiles use two, so slack would only overrun the page.
  # (a)'s pitch rule, so a cord in (e) draws at the size it does in (a) (aesthetic review 2026-11-04)
  h_main <- veg_grid_h(nrow_grid, win)
  save_panel(p, EMC_ASSET, w_save, h_main + 1.6, fig = EMC_FIG, h_main = h_main)
  write_stat_sidecar(
    file.path("figures", EMC_FIG, "links", EMC_ASSET),
    "MANC MN*-named efferent types BANC still calls motor, above the fitted endocrine cut (rendered meshes)",
    c("Producer: R/figures/panels_efferent_motor_candidates.R; selection from panels_efferent_identity_split.R (.eis_types, .eis_fit_cut).",
      sprintf("Fitted cut (Youden J on light-microscopy-known types): %.6g soma DCV density.", x$cut),
      sprintf("MN*-named types with no LM evidence: %d; above the cut: %d; of those BANC calls motor: %d.",
              x$n_mn, x$n_above, nrow(cand)),
      sprintf("Types drawn (median density, neurons): %s.",
              paste(sprintf("%s (%.4g, %d)", cand$cell_type, cand$dcv, cand$n_neurons), collapse = "; ")),
      sprintf("Neurons drawn: %d, every scored member, both sides.", nrow(mem)),
      sprintf("Neurons gray (house mark_dark colour), whole-cell NP-DCVs amber (dcv_em; fig3final flags, %s), at most 800 drawn per tile (uniform subsample).", VEG_DCV_FINAL),
      .cag_window_line(win),
      sprintf("Tiles with no DCV drawn: %s.",
              if (length(no_dcv)) paste(no_dcv, collapse = ", ") else "none")))
  invisible(p)
}
