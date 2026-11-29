# =============================================================================
# panels_s11_cytoneme_em_proof.R -- EM along each main cytoneme hit's soma process (ASB 2026-11-11: "For main cytoneme cell type
# hits, can we show EM cutouts in the supp, so reader is assured they are indeed cytonemes of that neuron and not false merges
# of another neuron.").
#
#   cell_dcv_s11_cytoneme_em_proof_combined   cytonemes page: one row per Figure 3e hit (s-LNv_b BANC; DNc02, DNc01, KCg-m,
#                                             OCC02b, Dm20, IbSpsP FAFB), the SAME neuron and process as 3e. Per row: a locator
#                                             (the neuron's mesh projected on the EM section plane, x right / y down as in the
#                                             tiles; amber = the process's NP-DCVs; 1-4 = tile centres) and four 2.0 um EM tiles:
#                                             1 where the process leaves the soma, 2 the next section, 3 mid-process, 4 the
#                                             NP-DCV-filled part (amber arrowheads = the process's NP-DCVs within one section).
#                                             Host outline in the dataset colour; other segments' boundaries faint grey.
# Inputs: data/derived/cytoneme_em_proof/em_proof_{tiles,dcvs,tile_marks,locator,merge}.csv and the tile / locator PNGs in
#   data/derived/cytoneme_em_proof/tiles/ (python/em_panels/s11_cytoneme_em_proof.py points -> O2 fetch -> tiles).
# Run: source("R/startup/load_light.R"); source("R/figures/panels_s11_cytoneme_em_proof.R"); build_cytoneme_em_proof()
# =============================================================================
EMP_DER <- "data/derived/cytoneme_em_proof"; EMP_CACHE <- file.path(EMP_DER, "tiles")
EMP_ROWS <- c("s-LNv_b", "DNc02", "DNc01", "KCg-m", "OCC02b", "Dm20", "IbSpsP")
EMP_FIELD_NM <- 2000

panel_cytoneme_em_proof <- function(rows = EMP_ROWS, per_line = 1, bar_label_rows = 1) {
  T <- utils::read.csv(file.path(EMP_DER, "em_proof_tiles.csv"), colClasses = c(root = "character"), stringsAsFactors = FALSE)
  Mk <- utils::read.csv(file.path(EMP_DER, "em_proof_tile_marks.csv"), stringsAsFactors = FALSE)
  Lc <- utils::read.csv(file.path(EMP_DER, "em_proof_locator.csv"), stringsAsFactors = FALSE)
  stopifnot(all(rows %in% T$row))
  rd <- function(f) { a <- png::readPNG(f); if (length(dim(a)) == 3) a[, , 1] else a }
  GAP <- 0.04; RGAP <- 0.10; BGAP <- 0.25
  W1 <- 5 + 4 * GAP
  p <- ggplot2::ggplot() + ggplot2::theme_void(base_family = "Helvetica")
  arr <- list(); bars <- list(); nums <- list(); labs <- list(); lpts <- list(); lnum <- list()
  for (i in seq_along(rows)) {
    rw <- rows[i]; t <- T[T$row == rw, ]; ds <- t$ds[1]
    li <- (i - 1) %/% per_line; ci <- (i - 1) %% per_line
    bx <- ci * (W1 + BGAP); y1 <- -li * (1 + RGAP); y0 <- y1 - 1
    # host outline in the dataset colour; BANC slate is mid-dark and vanishes on EM (lesson 11 of the aesthetic review), so it is
    # drawn as a 45% tint toward white -- the same hue, lighter
    hcol <- if (ds == "banc") grDevices::colorRampPalette(c(paper_col("banc"), "white"))(100)[46] else paper_col(ds)
    # locator
    lm <- rd(file.path(EMP_CACHE, sprintf("%s_locator.png", rw))) > 0.5
    ras <- matrix(grDevices::adjustcolor(house_col("context"), 1), nrow(lm), ncol(lm)); ras[!lm] <- "#FFFFFF00"
    p <- p + ggplot2::annotation_raster(ras, bx, bx + 1, y0, y1, interpolate = TRUE)
    l <- Lc[Lc$row == rw, ]
    d <- l[l$what == "dcv", ]; lpts[[i]] <- data.frame(x = bx + d$fx, y = y1 - d$fy)
    tt <- l[grepl("^tile", l$what) & l$what != "tile2", ]
    lnum[[i]] <- data.frame(x = bx + tt$fx, y = y1 - tt$fy, lab = sub("tile", "", tt$what))
    # the row name in the full dataset colour, as in 3e (the 45% BANC tint is for the outline on EM only; as text on white it
    # read pale grey -- final aesthetic pass 2026-11-14)
    labs[[i]] <- data.frame(x = bx + 0.02, y = y1 - 0.02, lab = rw, col = paper_col(ds))
    for (k in 1:4) {
      x0 <- bx + k * (1 + GAP)
      em <- rd(file.path(EMP_CACHE, sprintf("%s_%d_em.png", rw, k)))
      p <- p + ggplot2::annotation_raster(grDevices::as.raster(em), x0, x0 + 1, y0, y1)
      ot <- rd(file.path(EMP_CACHE, sprintf("%s_%d_other.png", rw, k))) > 0.5
      ov <- matrix(grDevices::adjustcolor(house_col("context"), alpha.f = 0.55), nrow(ot), ncol(ot)); ov[!ot] <- "#00000000"
      p <- p + ggplot2::annotation_raster(ov, x0, x0 + 1, y0, y1, interpolate = FALSE)
      hs <- rd(file.path(EMP_CACHE, sprintf("%s_%d_host.png", rw, k))) > 0.5
      hv <- matrix(grDevices::adjustcolor(hcol, alpha.f = 0.95), nrow(hs), ncol(hs)); hv[!hs] <- "#00000000"
      p <- p + ggplot2::annotation_raster(hv, x0, x0 + 1, y0, y1, interpolate = FALSE)
      nums[[length(nums) + 1]] <- data.frame(x = x0 + 0.035, y = y1 - 0.035, lab = as.character(k))
      if (k == 4) {
        m <- Mk[Mk$row == rw, ]
        if (nrow(m)) arr[[length(arr) + 1]] <- data.frame(x = x0 + m$fx + 0.06, y = y1 - m$fy + 0.06, xend = x0 + m$fx + 0.022, yend = y1 - m$fy + 0.022)
        bars[[length(bars) + 1]] <- data.frame(x = x0 + 0.95 - 500 / EMP_FIELD_NM, xend = x0 + 0.95, y = y0 + 0.06,
                                               lab = if (i <= bar_label_rows) "500 nm" else "")
      }
    }
  }
  A <- do.call(rbind, arr); B <- do.call(rbind, bars); N <- do.call(rbind, nums); Lb <- do.call(rbind, labs)
  LP <- do.call(rbind, lpts); LN <- do.call(rbind, lnum)
  nl <- ceiling(length(rows) / per_line)
  W_U <- per_line * W1 + (per_line - 1) * BGAP; H_U <- nl * (1 + RGAP) - RGAP
  p <- p +
    # locator NP-DCVs in 3e's NP-DCV colour (final aesthetic pass 2026-11-14: they were amber, the EM-overlay colour, so the
    # same process read in two colours between 3e and S11c). The EM arrowheads stay amber (lesson 11: DCV ON EM is dcv_em).
    # The process itself is not drawn sky blue as in 3e: the locator is a section-plane mask with no process geometry.
    # gold-brown on the grey mask has mid-grey lightness (lesson 11), so each dot gets a thin white rim to stay visible
    ggplot2::geom_point(data = LP, ggplot2::aes(x, y), shape = 21, fill = paper_col("dcv_detection"), colour = "white", size = 0.8, stroke = 0.12) +
    ggplot2::geom_label(data = LN, ggplot2::aes(x, y, label = lab), size = pt_size(HOUSE_PT$dense), family = "Helvetica",
                        label.padding = grid::unit(0.6, "pt"), label.r = grid::unit(0.6, "pt"), label.size = 0.15,
                        colour = house_col("ink"), fill = "white") +
    ggplot2::geom_text(data = Lb, ggplot2::aes(x, y, label = lab), colour = Lb$col, hjust = 0, vjust = 1,
                       size = pt_size(HOUSE_PT$text), fontface = "bold", family = "Helvetica") +
    ggplot2::geom_label(data = N, ggplot2::aes(x, y, label = lab), hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$dense),
                        family = "Helvetica", colour = "white", fill = house_col("ink"), label.size = 0,
                        label.padding = grid::unit(0.8, "pt"), label.r = grid::unit(0, "pt")) +
    ggplot2::geom_segment(data = B, ggplot2::aes(x = x, xend = xend, y = y, yend = y), colour = "white", linewidth = 0.8, lineend = "butt") +
    ggplot2::geom_text(data = B, ggplot2::aes(x = xend, y = y + 0.04, label = lab), hjust = 1, vjust = 0, colour = "white",
                       size = pt_size(HOUSE_PT$dense), family = "Helvetica") +
    ggplot2::coord_equal(xlim = c(0, W_U), ylim = c(-H_U, 0), expand = FALSE, clip = "off") +
    ggplot2::theme(plot.margin = ggplot2::margin(1, 1, 1, 1, "pt"))
  if (!is.null(A)) p <- p + ggplot2::geom_segment(data = A, ggplot2::aes(x, y, xend = xend, yend = yend), colour = paper_col("dcv_em"),
                                                  linewidth = 0.3, arrow = grid::arrow(length = grid::unit(1.4, "pt"), type = "closed"))
  attr(p, "aspect") <- H_U / W_U
  p
}

build_cytoneme_em_proof <- function(rows = EMP_ROWS, per_line = 1, cols = 13, stem = "cell_dcv_s11_cytoneme_em_proof_combined",
                                    pdf_out = NULL) {
  p <- panel_cytoneme_em_proof(rows, per_line)
  w_in <- house_w(cols / 24 * PAGE_W); h_in <- w_in * attr(p, "aspect")
  if (!is.null(pdf_out)) {   # the full-gallery PDF (every hit), outside figures/
    ggplot2::ggsave(pdf_out, p, width = w_in * 0.625, height = h_in * 0.625, device = cairo_pdf)
    return(invisible(pdf_out))
  }
  sub <- paste("Per row: locator (mesh on the EM section plane; gold-brown, the process's NP-DCVs; 1-4 tile centres) and 2.0 um EM tiles:",
               "1 where the process leaves the soma, 2 the next section, 3 mid-process, 4 the NP-DCV-filled part (arrowheads, NP-DCVs).",
               "Outline: the neuron's segment (FAFB red, BANC blue); grey: other segments.")
  save_panel(p + ggplot2::labs(title = "Soma processes in EM: continuous with the soma, not merged neighbours", subtitle = sub),
             stem, w_in, h_in + 0.9, fig = "figure_3", h_main = h_in, p_main = p)
  T <- utils::read.csv(file.path(EMP_DER, "em_proof_tiles.csv"), colClasses = c(root = "character"), stringsAsFactors = FALSE)
  G <- utils::read.csv(file.path(EMP_DER, "em_proof_merge.csv"), colClasses = c(root = "character"), stringsAsFactors = FALSE)
  S <- utils::read.csv(file.path(EMP_DER, "em_proof_scores.csv"), colClasses = c(root = "character"), stringsAsFactors = FALSE)
  src <- jsonlite::fromJSON(file.path(EMP_DER, "em_proof_em_source.json"))
  lines <- c("Producer: R/figures/panels_s11_cytoneme_em_proof.R; tiles python/em_panels/s11_cytoneme_em_proof.py (points -> O2 fetch -> tiles).",
    "EM: FAFB = public FlyWire-aligned FAFB v14, 8 nm (bossdb fafbv14 mip 1; a missing chunk falls back to mip 0 2x2 mean, then mip 2);",
    "BANC = EM-4nm (native 4 nm) on O2. Segmentation: FlyWire v783 flat (16 x 16 x 40 nm) / BANC v888 flat (16 x 16 x 45 nm); host = the",
    "neuron's root plus enclosed holes <= 0.5 um^2 (organelles); grey = boundaries between other labels.",
    "Tile centres (python points stage): the process = 3e's (FAFB: mesh-confirmed survey process with most NP-DCVs; BANC: the 0.8-um",
    "single-linkage cluster of >= 10 in_thin NP-DCVs reaching farthest past the soma surface). Junction = on the shortest mesh-surface path",
    "from the process to the soma, the first vertex inside the calibrated soma surface + 0.5 um; its section = the nearest (within 12) whose in-plane mesh slice joins soma and",
    "process, else its own section. Tile 2 = the next section. Tile 3 = half-way along the path; tile 4 = the process NP-DCV nearest",
    "the centroid of the process's NP-DCVs.",
    "Per row (row, dataset, root, junction section, EM source per tile; then the merge check and the by-eye score):")
  for (rw in rows) {
    t <- T[T$row == rw, ]; g <- G[G$row == rw, ]; s <- S[S$row == rw, ]
    es <- vapply(1:4, function(k) { v <- src[[paste0(rw, "|", k)]]; if (is.null(v)) "native" else v }, "")
    lines <- c(lines, sprintf("  %s (%s %s): tiles at sections %s; %s; EM %s", rw, toupper(t$ds[1]), t$root[1], paste(t$section, collapse = "/"),
                              t$junction_section[1], paste(es, collapse = ", ")),
               sprintf("    merge check: %s", if (nrow(g) && "error" %in% names(g) && !is.na(g$error) && nzchar(g$error)) paste("NOT RUN --", g$error) else
                 sprintf("FlyWire chunkedgraph roots on 2020-06-01 of the host supervoxels in tiles 1-4: %s early root(s); process tiles share the junction's dominant early root: %s; per tile %s",
                         g$n_early_roots_all_tiles, g$process_tiles_share_junction_early_root, g$early_2020_by_tile)),
               sprintf("    by eye (one scorer): junction %s; %s", s$junction, s$note))
  }
  write_stat_sidecar(file.path("figures", "figure_3", "links", stem), "Soma processes of the main cytoneme hits in EM", lines)
  invisible(p)
}
