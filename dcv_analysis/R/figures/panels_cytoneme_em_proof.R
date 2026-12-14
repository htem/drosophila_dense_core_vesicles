# =============================================================================
# panels_cytoneme_em_proof.R -- EM along each main cytoneme hit's soma process, showing each is a cytoneme of
# that neuron and not a false merge with another neuron.
#
#   cell_dcv_s11_cytoneme_em_proof_combined   cytonemes page: one row per hit (s-LNv_b BANC; DNc02, DNc01,
#                                             OCC02b FAFB), the same neuron as Figure 3D and a process that passes the paper's
#                                             process rule (python stage `points`). Per row: a locator
#                                             (the neuron's mesh projected on the EM section plane, x right / y down as in the
#                                             tiles; amber = the process's NP-DCVs; 1-4 = tile centres) and four 2.0 um EM tiles:
#                                             1 where the process leaves the soma, 2 the next section, 3 mid-process, 4 the
#                                             NP-DCV-filled part (amber arrowheads = the process's NP-DCVs within one section).
#                                             Host outline in the dataset colour over a white casing; arrows amber over an ink casing; other segments' boundaries faint grey.
# Inputs: data/derived/cytoneme_em_proof/em_proof_{tiles,dcvs,tile_marks,locator,merge}.csv and the tile / locator PNGs in
#   data/derived/cytoneme_em_proof/tiles/ (python/em_panels/cytoneme_em_proof.py points -> O2 fetch -> tiles).
# Run: source("R/startup/load_light.R"); source("R/figures/panels_cytoneme_em_proof.R"); build_cytoneme_em_proof()
# =============================================================================
EMP_DER <- "data/derived/cytoneme_em_proof"; EMP_CACHE <- file.path(EMP_DER, "tiles")
EMP_ROWS <- c("s-LNv_b", "DNc02", "DNc01", "OCC02b")   # the rows drawn; KCg-m, Dm20 and IbSpsP keep their tiles and scores
EMP_FIELD_NM <- 2000
EMP_EDGE_PX <- 1000        # host outlines are drawn on a 1000 px grid (2 nm per px of a 2.0 um tile) in both datasets
EMP_LINE_NM <- 32          # outline width; prints at 0.9 pt on a 54 pt tile (it was 16 nm FAFB, about 24 nm BANC)
# NP-DCV arrows, tile fractions and saved units: tail at +from, tip at +to from the NP-DCV (both along the diagonal); they ran
# from 0.06 to 0.022, 0.3 wide with a 1.4 pt head
EMP_ARROW <- list(from = 0.098, to = 0.028, lw = 0.5, head_pt = 2.8, casing = 0.4)
EMP_CASING_NM <- 8         # white casing each side of the outline, so it shows on dark membrane as well as on pale cytoplasm
# binary dilation by r px (square neighbourhood), base R: OR of the mask shifted along rows, then along columns
.emp_dilate <- function(m, r) {
  if (r < 1) return(m)
  nr <- nrow(m); nc <- ncol(m); o1 <- m
  for (d in seq_len(r)) { o1[-seq_len(d), ] <- o1[-seq_len(d), ] | m[seq_len(nr - d), ]; o1[seq_len(nr - d), ] <- o1[seq_len(nr - d), ] | m[-seq_len(d), ] }
  out <- o1
  for (d in seq_len(r)) { out[, -seq_len(d)] <- out[, -seq_len(d)] | o1[, seq_len(nc - d)]; out[, seq_len(nc - d)] <- out[, seq_len(nc - d)] | o1[, -seq_len(d)] }
  out
}
# The host edge mask (250 px FAFB, 500 px BANC; about 16 nm wide) on the EMP_EDGE_PX grid, widened to EMP_LINE_NM, with its casing:
# a raster of the outline colour over white.
.emp_outline <- function(hs, col) {
  f <- EMP_EDGE_PX / nrow(hs); stopifnot(f == round(f), nrow(hs) == ncol(hs))
  m <- hs[rep(seq_len(nrow(hs)), each = f), rep(seq_len(ncol(hs)), each = f)]
  nm_px <- EMP_FIELD_NM / EMP_EDGE_PX
  w0 <- 2 * sum(m) / max(1, sum(m & !(rbind(m[-1, ], FALSE) & rbind(FALSE, m[-nrow(m), ]) & cbind(m[, -1], FALSE) & cbind(FALSE, m[, -ncol(m)]))))   # mean width, px: 2 x area / boundary px
  r <- max(0, round((EMP_LINE_NM / nm_px - w0) / 2))
  line <- .emp_dilate(m, r); casing <- .emp_dilate(line, round(EMP_CASING_NM / nm_px))
  out <- matrix("#00000000", nrow(m), ncol(m)); out[casing] <- "#FFFFFFFF"; out[line] <- grDevices::adjustcolor(col, alpha.f = 1)
  out
}

# Locator tile numbers closer than `dmin` (locator fractions; a number box is about 0.09 wide) are moved apart along the line
# joining them, by equal steps, until every pair is `dmin` apart; positions stay inside the locator.
.emp_spread <- function(x, y, dmin = 0.12, iter = 200) {
  n <- length(x); if (n < 2) return(list(x = x, y = y))
  for (it in seq_len(iter)) {
    moved <- FALSE
    for (a in seq_len(n - 1)) for (b in (a + 1):n) {
      dx <- x[b] - x[a]; dy <- y[b] - y[a]; d <- sqrt(dx^2 + dy^2)
      if (d < dmin - 1e-6) {
        if (d < 1e-6) { dx <- 1; dy <- 0; d <- 1 }
        sh <- (dmin - d) / 2; x[a] <- x[a] - sh * dx / d; y[a] <- y[a] - sh * dy / d; x[b] <- x[b] + sh * dx / d; y[b] <- y[b] + sh * dy / d
        moved <- TRUE
      }
    }
    x <- pmin(0.94, pmax(0.06, x)); y <- pmin(0.94, pmax(0.06, y))
    if (!moved) break
  }
  list(x = x, y = y)
}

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
    # host outline in the dataset colour over a white casing (.emp_outline): the casing carries it over dark membrane, the
    # colour over pale cytoplasm, so BANC slate is drawn at full strength (it was a 45% tint toward white, lost on pale EM)
    hcol <- paper_col(ds)
    # locator
    lm <- rd(file.path(EMP_CACHE, sprintf("%s_locator.png", rw))) > 0.5
    ras <- matrix(grDevices::adjustcolor(house_col("context"), 1), nrow(lm), ncol(lm)); ras[!lm] <- "#FFFFFF00"
    p <- p + ggplot2::annotation_raster(ras, bx, bx + 1, y0, y1, interpolate = TRUE)
    l <- Lc[Lc$row == rw, ]
    d <- l[l$what == "dcv", ]; lpts[[i]] <- data.frame(x = bx + d$fx, y = y1 - d$fy)
    tt <- l[grepl("^tile", l$what) & l$what != "tile2", ]
    sp <- .emp_spread(tt$fx, tt$fy)   # tile numbers that would overlap (a short process) are pushed apart
    lnum[[i]] <- data.frame(x = bx + sp$x, y = y1 - sp$y, lab = sub("tile", "", tt$what))
    # the row name in the full dataset colour, as in 3e (the 45% BANC tint is for the outline on EM only; as text
    # on white it reads pale grey)
    # rows are keyed on the meta's name (tile files, tables); the drawn name is the cell type (s-LNv_b -> s-LNv)
    labs[[i]] <- data.frame(x = bx + 0.02, y = y1 - 0.02, lab = sub("_[a-z]$", "", rw), col = paper_col(ds))
    for (k in 1:4) {
      x0 <- bx + k * (1 + GAP)
      em <- rd(file.path(EMP_CACHE, sprintf("%s_%d_em.png", rw, k)))
      p <- p + ggplot2::annotation_raster(grDevices::as.raster(em), x0, x0 + 1, y0, y1)
      ot <- rd(file.path(EMP_CACHE, sprintf("%s_%d_other.png", rw, k))) > 0.5
      ov <- matrix(grDevices::adjustcolor(house_col("context"), alpha.f = 0.55), nrow(ot), ncol(ot)); ov[!ot] <- "#00000000"
      p <- p + ggplot2::annotation_raster(ov, x0, x0 + 1, y0, y1, interpolate = FALSE)
      hs <- rd(file.path(EMP_CACHE, sprintf("%s_%d_host.png", rw, k))) > 0.5
      p <- p + ggplot2::annotation_raster(.emp_outline(hs, hcol), x0, x0 + 1, y0, y1, interpolate = FALSE)
      nums[[length(nums) + 1]] <- data.frame(x = x0 + 0.035, y = y1 - 0.035, lab = as.character(k))
      if (k == 4) {
        m <- Mk[Mk$row == rw, ]
        if (nrow(m)) arr[[length(arr) + 1]] <- data.frame(x = x0 + m$fx + EMP_ARROW$from, y = y1 - m$fy + EMP_ARROW$from, xend = x0 + m$fx + EMP_ARROW$to, yend = y1 - m$fy + EMP_ARROW$to)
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
    # locator NP-DCVs in 3e's NP-DCV colour, so the process reads in one colour between 3e and S11c. The EM
    # arrowheads stay amber (DCVs on EM use dcv_em).
    # The process itself is not drawn sky blue as in 3e: the locator is a section-plane mask with no process geometry.
    # gold-brown on the grey mask has mid-grey lightness, so each dot gets a thin white rim to stay visible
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
  # arrows: amber over an ink casing (the same arrow, a wider stroke), so they show on pale cytoplasm and on dark membrane
  if (!is.null(A)) for (z in list(list(col = house_col("ink"), lw = EMP_ARROW$lw + EMP_ARROW$casing), list(col = paper_col("dcv_em"), lw = EMP_ARROW$lw)))
    p <- p + ggplot2::geom_segment(data = A, ggplot2::aes(x, y, xend = xend, yend = yend), colour = z$col, linewidth = z$lw, linejoin = "mitre",
                                   arrow = grid::arrow(length = grid::unit(EMP_ARROW$head_pt, "pt"), type = "closed"), arrow.fill = z$col)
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
               "1 where the process leaves the cell body, 2 the next section, 3 mid-process, 4 the NP-DCV-filled part (arrowheads, NP-DCVs).",
               "Outline: the neuron's segment (FAFB red, BANC blue); grey: other segments. Tile numbers on the locator are moved apart where they would overlap.")
  save_panel(p + ggplot2::labs(title = "Cell body processes in EM: continuous with the cell body, not merged neighbours", subtitle = sub),
             stem, w_in, h_in + 0.9, fig = "figure_3", h_main = h_in, p_main = p)
  T <- utils::read.csv(file.path(EMP_DER, "em_proof_tiles.csv"), colClasses = c(root = "character"), stringsAsFactors = FALSE)
  G <- utils::read.csv(file.path(EMP_DER, "em_proof_merge.csv"), colClasses = c(root = "character"), stringsAsFactors = FALSE)
  S <- utils::read.csv(file.path(EMP_DER, "em_proof_scores.csv"), colClasses = c(root = "character"), stringsAsFactors = FALSE)
  src <- jsonlite::fromJSON(file.path(EMP_DER, "em_proof_em_source.json"))
  lines <- c("Producer: R/figures/panels_cytoneme_em_proof.R; tiles python/em_panels/cytoneme_em_proof.py (points -> O2 fetch -> tiles).",
    "EM: FAFB = public FlyWire-aligned FAFB v14, 8 nm (bossdb fafbv14 mip 1; a missing chunk falls back to mip 0 2x2 mean, then mip 2);",
    "BANC = EM-4nm (native 4 nm) on O2. Segmentation: FlyWire v783 flat (16 x 16 x 40 nm) / BANC v888 flat (16 x 16 x 45 nm); host = the",
    "neuron's root plus enclosed holes <= 0.5 um^2 (organelles); grey = boundaries between other labels.",
    { x <- utils::read.csv("settings/cytoneme_definition.csv", stringsAsFactors = FALSE)
      sprintf(paste("Tile centres (python points stage): the process = a mesh process of the census that passes the paper's process rule (>= %s um long,",
                    "equivalent radius >= %s um; settings/cytoneme_definition.csv), the one with the most NP-DCVs; the python stage stops if a drawn row's",
                    "tiles lie on no such process. Junction = on the shortest mesh-surface path"), x$value[x$key == "min_length_um"], x$value[x$key == "min_radius_um"]) },
    "from the process to the cell body, the first vertex inside the calibrated cell body surface + 0.5 um; its section = the nearest (within 12) whose in-plane mesh slice joins cell body and",
    "process, else its own section. Tile 2 = the next section. Tile 3 = half-way along the path; tile 4 = the process NP-DCV nearest",
    "the centroid of the process's NP-DCVs.",
    "Per row (row, dataset, root, junction section, EM source per tile; then the merge check and the by-eye score):")
  for (rw in rows) {
    t <- T[T$row == rw, ]; g <- G[G$row == rw, ]; s <- S[S$row == rw, ]
    es <- vapply(1:4, function(k) { v <- src[[paste0(rw, "|", k)]]; if (is.null(v)) "native" else v }, "")
    lines <- c(lines, sprintf("  %s (%s %s): %s; tiles at sections %s; %s; EM %s", sub("_[a-z]$", "", rw), toupper(t$ds[1]), t$root[1], t$process[1],
                              paste(t$section, collapse = "/"), t$junction_section[1], paste(es, collapse = ", ")),
               sprintf("    merge check: %s", if (nrow(g) && "error" %in% names(g) && !is.na(g$error) && nzchar(g$error)) paste("NOT RUN --", g$error) else
                 sprintf("FlyWire chunkedgraph roots on 2020-06-01 of the host supervoxels in tiles 1-4: %s early root(s); process tiles share the junction's dominant early root: %s; per tile %s",
                         g$n_early_roots_all_tiles, g$process_tiles_share_junction_early_root, g$early_2020_by_tile)),
               sprintf("    by eye (one scorer): junction %s; %s", s$junction, s$note))
  }
  write_stat_sidecar(file.path("figures", "figure_3", "links", stem), "Soma processes of the main cytoneme hits in EM", lines)
  invisible(p)
}
