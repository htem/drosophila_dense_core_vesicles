# =============================================================================
# Re-save the Figure 3 supplement assets at their slots on the two pages built by figure_3_supplement() (cytonemes) and
# figure_3_supplement_membrane() (membrane apposition and fusion) in R/figures/assemble_manuscript.R.
# Each producer keeps its own default save; this script only re-saves the panels whose page slot differs from it, at the
# 0.625 house scale, so the page draws them at full size (no PANEL SHRUNK). Sidecars (_stats.txt) are the producers'.
#   cytoneme page (24-col grid): a score at its producer slot, shorter x title; b apposition matrix 12/24 x 2.2 in (producer 14/24 x 1.8); d cell body contact meshes 10/24 x 2.0 in (producer 1.8);
#                                e contact EM as a 2-column grid, one contact per row, 10/24 x 3.1 in (a 14/24 strip)
#   fusion page (S12, 28-col grid): d s-LNv_b fusion bands 14/28 x 1.37 in,
#   under c (the SIFa omega panel, 1.11 in) so the pair is as tall as b (the omega zoom, 2.58 in, re-saved by placement_slot_resave.R "i").
#   The membrane-apposition producers are kept for the ground-truth work; their panels are on no page.
# Run (repo root): Rscript R/figures/cytoneme_membrane_slot_resave.R [contacts] [score] [fusion]
# =============================================================================
source("R/startup/load_light.R")
args <- commandArgs(TRUE); if (!length(args)) args <- c("contacts", "score", "fusion")
S11P <- 0.625

if ("contacts" %in% args) {
  source("R/figures/panels_cytoneme_contacts.R")
  build_cytoneme_contact_panels()   # the producer first: it writes the three sidecars (a re-save alone left the old ones beside new panels)
  # the matrix right after its producer (whose last save it is): re-saved after the EM and mesh slots, its panel was more than
  # 10 min newer than its sidecar and check_npdcv_sidecars.py read the sidecar as stale
  save_panel(panel_cytoneme_apposition_matrix(M = .csc_matrix()), "cell_dcv_s11_cytoneme_apposition_matrix_fafb",
             house_w(12 / 24 * PAGE_W), 2.2 / S11P, fig = "figure_3", h_main = 2.2 / S11P)   # 2.2 in: its x axis meets a's
  save_panel(panel_cytoneme_contact_em(ncol = 2), "cell_dcv_s11_cytoneme_contact_em_fafb", house_w(10 / 24 * PAGE_W), 3.1 / S11P,
             fig = "figure_3", h_main = 3.1 / S11P)
  v <- panel_cytoneme_soma_contact_meshes(labels_above = TRUE)   # names above the meshes (they sat on them at this width)
  save_panel(v$p, "cell_dcv_s11_cb2919_soma_contact_fafb", house_w(10 / 24 * PAGE_W), 2.0 / S11P, fig = "figure_3", h_main = 2.0 / S11P)
}

if ("score" %in% args) {   # a: the producer's x title ran past the 12/24 cell; same panel, shorter one-line title
  source("R/figures/panels_cytoneme_survey.R")
  p <- panel_cytoneme_neuron_score()
  # the named-type ticks: names in two rows (DNc above, clock neurons below), DNc in ink, clock neurons in the
  # clock colour, so the BANC names do not crowd.
  k <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel") && "cell_type" %in% names(l$data) &&
                      any(c("DNc01", "s-LNv") %in% l$data$cell_type), FALSE))
  stopifnot(length(k) == 1)
  RL <- p$layers[[k]]$data
  RL$row <- ifelse(grepl("^DNc", RL$cell_type), "dnc", "clock"); RL$y_lab <- ifelse(RL$row == "dnc", 0.30, 0.11)
  # per dataset and row, the left name ends just left of its median and the right one starts just right of its median
  RL <- do.call(rbind, lapply(split(RL, list(RL$ds, RL$row), drop = TRUE), function(z) { z <- z[order(z$score_dcv), ]
    z$hj <- if (nrow(z) == 2) c(1, 0) else 0.5; z$xl <- z$score_dcv + c(-0.12, 0.12)[seq_len(nrow(z))] * (nrow(z) == 2); z }))
  p$layers[[k]] <- ggplot2::geom_text(data = RL, ggplot2::aes(x = xl, y = y_lab, label = cell_type, colour = cell_type, hjust = hj),
                                      vjust = 0.5, size = pt_size(HOUSE_PT$text) * 0.8, family = "Helvetica", show.legend = FALSE)
  # the mesh-confirmed type names over the triangles: keep every one (the default max.overlaps drops some)
  k2 <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomTextRepel"), FALSE))
  for (j in k2) p$layers[[j]]$geom_params$max.overlaps <- Inf
  ylim <- 10^p$scales$get_scales("y")$limits
  p <- suppressMessages(p +
    ggplot2::scale_x_continuous("cell-body-process score (log2, vs matched neurons)", breaks = seq(-8, 8, 2), labels = house_minus) +   # true minus
    ggplot2::scale_y_log10("neurons", limits = c(0.07, ylim[2]), breaks = c(1, 10, 100, 1000, 10000),
                           labels = c("1", "10", "100", "1,000", "10,000")) +
    ggplot2::scale_colour_manual(values = c(DNc01 = house_col("ink"), DNc02 = house_col("ink"),
                                            `s-LNv` = paper_col("clock"), `l-LNv` = paper_col("clock")), guide = "none"))
  save_panel(p, "cell_dcv_s11_cytoneme_neuron_score_combined", house_w(12 / 24 * PAGE_W), 2.1 / S11P, fig = "figure_3", h_main = 2.1 / S11P)
}

if ("fusion" %in% args) {   # S12d: the s-LNv fusion bands at 14/28 x 1.37 in (b's height less c's and one row gap)
  # The producer (R/figures/panels_presyn_loading.R) writes ten panels and saves this one at 3/12. Only its setup (the lines
  # before the r1 header) and its self-contained fusion block (from "FLOOR <- 1 / 8" to this stem's sidecar) are replayed,
  # with saves limited to this stem: its other assets are on no page and are not rewritten. The wrappers are closures, so
  # the producer's own globals cannot overwrite them.
  local({
    stem <- "cell_dcv_s12v2_slnv_fusion_bands_fafb"
    h_main <- 1.37 / S11P   # printed 1.37 in = 2.58 (zoom, S12b) - 1.11 (SIFa omega, S12c) - 0.10 (ROW_GAP_PT)
    keep_save <- function(sp) { force(sp); f <- function(p, name, w, h, ...) {
      if (!identical(name, stem)) return(invisible(NULL))
      a <- list(...); a$h_main <- h_main
      do.call(sp, c(list(p, name, house_w(14 / 28 * PAGE_W), h_main + 1.3), a))
    }; attr(f, "s11_keep") <- TRUE; f }
    keep_side <- function(ws) { force(ws); g <- function(path, ...) if (grepl(stem, path, fixed = TRUE)) ws(path, ...) else invisible(NULL)
      attr(g, "s11_keep") <- TRUE; g }
    wrapped <- function(nm) exists(nm, globalenv()) && !is.null(attr(get(nm, globalenv()), "s11_keep"))
    src <- "R/figures/panels_presyn_loading.R"; L <- readLines(src)
    r1_line <- grep("^# =+ r1:", L)[1]; f_line <- grep("^FLOOR <- 1 / 8", L)[1]
    if (is.na(r1_line) || is.na(f_line)) stop("cytoneme_membrane_slot_resave fusion: cannot find the r1 header or the fusion block in ", src)
    ex <- parse(src, keep.source = TRUE); at <- vapply(attr(ex, "srcref"), function(r) r[1], 0L)
    done <- FALSE
    for (k in which(at < r1_line | at >= f_line)) {
      e <- ex[[k]]
      eval(e, globalenv())
      if (exists("save_panel", globalenv()) && !wrapped("save_panel")) assign("save_panel", keep_save(get("save_panel", globalenv())), globalenv())
      if (exists("write_stat_sidecar_asc", globalenv()) && !wrapped("write_stat_sidecar_asc"))
        assign("write_stat_sidecar_asc", keep_side(get("write_stat_sidecar_asc", globalenv())), globalenv())
      if (any(grepl("stub(nm_f)", deparse(e), fixed = TRUE))) { done <- TRUE; break }
    }
    if (!done) stop("cytoneme_membrane_slot_resave fusion: never reached the fusion-band sidecar in panels_presyn_loading.R; nothing re-saved at 14/28.")
  })
}
