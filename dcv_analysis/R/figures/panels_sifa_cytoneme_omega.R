# S11: an omega profile in a SIFa soma process (two consecutive sections,
# FlyWire states 6577461467283456 and 5778468701208576). Stem cell_dcv_sifa_cytoneme_omega_fafb, S11 slot ~12/24 x 2.0 in.
#
# Panel: left, the SIFa soma and the soma process (FlyWire v783 mesh within 14 um of the soma centre, faces back to front, the
# S11b style; dashed circle = the survey's calibrated soma surface; the site ringed); right, the two consecutive sections
# (crosshair sections floor(z) = 3164 and 3165), the same 1.2 um field, FAFB v14 EM shown at 8 nm (2 x 2 mean of 4 nm),
# the SIFa outline (FlyWire v783, warped onto the v14 pixels with the flywire_v1_inverse offset grid, as S11a), arrowhead on the
# omega profile, 200 nm bar. No text beyond the tile labels; provenance and coordinates in the _stats.txt sidecar.
#
# Inputs (O2): O2 script f3r_main_omega_asb.py --state <id> --field 2.0 --dz 1 (job 84f747f0; states read with
#   caveclient flywire_fafb_production) -> data/derived/sifa_cytoneme_omega/state_<id>/{state,info}.json, offset_grid.csv;
#   EM data/cache/sifa_cytoneme_omega/v14_dz{-1,+0,+1}.png (state 6577461467283456; gitignored); python/cytonemes/sifa_cytoneme_extra.py
#   (job 807eaa1d) -> masks seg_<root>_dz<k>.png and mesh crops
#   mesh_<root>_{v,f}.csv.gz (25 um around the site) in data/cache/sifa_cytoneme_omega/, data/derived/sifa_cytoneme_omega/extra.json.
#   Survey: data/derived/cytoneme_survey/cytoneme_survey_neurons_fafb.csv.gz (soma centre, R), _run_fafb.json (SURF_K).
#
# Run: source("R/startup/load_light.R"); source("R/figures/panels_sifa_cytoneme_omega.R"); build_sifa_cytoneme_omega()

SCO_DIR <- "data/derived/sifa_cytoneme_omega"; SCO_CACHE <- "data/cache/sifa_cytoneme_omega"
SCO_STATES <- c("6577461467283456", "5778468701208576")
SCO_SIFA <- "720575940632991815"            # DNc01 (SIFa), left; selected in both states; the omega's membrane is its own
SCO_FRAG <- "720575940543456632"            # the v783 root under the crosshair: a 27-vertex sliver of the same profile, not
                                            # merged into the SIFa root (no meta row); drawn as part of the outline
SCO_NPX <- 500; SCO_PX <- 4; SCO_FIELD <- 300   # 4 nm crop px; 300 px = 1.2 um

.sco_png <- function(f) { m <- png::readPNG(f); if (length(dim(m)) == 3) m <- m[, , 1]; m }

.sco_warp <- function(info, extra, dz, roots) {
  og <- utils::read.csv(file.path(SCO_DIR, paste0("state_", SCO_STATES[1]), "offset_grid.csv")); og <- og[og$dz == dz, ]
  gv <- sort(unique(og$gx_nm)); DX <- matrix(NA, 5, 5); DY <- DX; ij <- cbind(match(og$gy_nm, gv), match(og$gx_nm, gv))
  DX[ij] <- og$dx_nm; DY[ij] <- og$dy_nm
  u <- ((seq_len(SCO_NPX) - 0.5) - SCO_NPX / 2) * SCO_PX; X <- rep(u, each = SCO_NPX); Y <- rep(u, times = SCO_NPX)
  bil <- function(M) { fx <- pmin(pmax((X - gv[1]) / diff(gv)[1] + 1, 1), 5 - 1e-9); fy <- pmin(pmax((Y - gv[1]) / diff(gv)[1] + 1, 1), 5 - 1e-9)
    i <- floor(fy); j <- floor(fx); a <- fx - j; b <- fy - i
    (1 - a) * (1 - b) * M[cbind(i, j)] + a * (1 - b) * M[cbind(i, j + 1)] + (1 - a) * b * M[cbind(i + 1, j)] + a * b * M[cbind(i + 1, j + 1)] }
  p14 <- info$v14$p14_nm; so <- extra$seg_crop_origin_vx16
  ci <- floor((p14[1] + X + bil(DX)) / 16) - so[1] + 1; ri <- floor((p14[2] + Y + bil(DY)) / 16) - so[2] + 1
  seg <- Reduce(`|`, lapply(roots, function(r) .sco_png(file.path(SCO_CACHE, sprintf("seg_%s_dz%+d.png", r, dz))) > 0.5))
  ok <- ci >= 1 & ci <= ncol(seg) & ri >= 1 & ri <= nrow(seg); m <- rep(FALSE, length(ci)); m[ok] <- seg[cbind(ri[ok], ci[ok])]
  matrix(m, SCO_NPX, SCO_NPX)
}
.sco_edge <- function(m) m & !(cbind(m[, -1], FALSE) & cbind(FALSE, m[, -ncol(m)]) & rbind(m[-1, ], FALSE) & rbind(FALSE, m[-nrow(m), ]))

panel_sifa_cytoneme_omega <- function() {
  info <- jsonlite::fromJSON(file.path(SCO_DIR, paste0("state_", SCO_STATES[1]), "info.json"))
  extra <- jsonlite::fromJSON(file.path(SCO_DIR, "extra.json"))
  stopifnot(SCO_SIFA %in% unlist(info$segmentation_layers$segments), info$root_783_at_crosshair == SCO_FRAG)
  # ---- EM tiles: dz -1 (section 3164, state 1's crosshair section) and dz 0 (3165, state 2's crosshair section)
  h <- SCO_FIELD / 2; rr <- (SCO_NPX / 2 - h + 1):(SCO_NPX / 2 + h); cc <- rr
  tiles <- list(); edges <- list(); k <- 0
  secs <- floor(info$position_vx_4_4_40[3]) + c(0, 1)
  for (dz in c(-1, 0)) {
    k <- k + 1
    a <- .sco_png(file.path(SCO_CACHE, sprintf("v14_dz%+d.png", dz)))[rr, cc]
    a8 <- (a[c(TRUE, FALSE), c(TRUE, FALSE)] + a[c(FALSE, TRUE), c(TRUE, FALSE)] + a[c(TRUE, FALSE), c(FALSE, TRUE)] + a[c(FALSE, TRUE), c(FALSE, TRUE)]) / 4
    q <- stats::quantile(a8, c(0.005, 0.995)); a8[] <- pmin(1, pmax(0, (a8 - q[1]) / (q[2] - q[1])))
    tiles[[k]] <- a8
    e <- which(.sco_edge(.sco_warp(info, extra, dz, c(SCO_SIFA, SCO_FRAG)))[rr, cc], arr.ind = TRUE)
    edges[[k]] <- data.frame(x = e[, 2] / 2 + (k - 1) * (h + 8), y = -e[, 1] / 2)
  }
  n8 <- h                                          # 150 px at 8 nm per tile
  ed <- do.call(rbind, edges)
  pr <- c(n8 / 2 + 1, -n8 / 2 - 1)                 # the omega at the crosshair (tile centre; checked by eye on both sections)
  arr <- data.frame(x = pr[1] + c(0, n8 + 8) + 14, y = pr[2] - 12, xend = pr[1] + c(0, n8 + 8) + 2.5, yend = pr[2] - 2)
  bar <- 200 / 8
  em <- ggplot2::ggplot() +
    ggplot2::annotation_raster(grDevices::as.raster(tiles[[1]]), 0.5, n8 + 0.5, -n8 - 0.5, -0.5) +
    ggplot2::annotation_raster(grDevices::as.raster(tiles[[2]]), n8 + 8.5, 2 * n8 + 8.5, -n8 - 0.5, -0.5) +
    ggplot2::geom_point(data = ed, ggplot2::aes(x, y), colour = paper_col("dcv_em"), size = 0.25, stroke = 0, alpha = 0.7) +
    ggplot2::geom_segment(data = arr, ggplot2::aes(x, y, xend = xend, yend = yend), colour = "white", linewidth = 0.6,
                          arrow = grid::arrow(length = grid::unit(3.5, "pt"), type = "closed")) +
    ggplot2::annotate("segment", x = 2 * n8 + 8 - 5 - bar, xend = 2 * n8 + 8 - 5, y = -n8 + 6, yend = -n8 + 6, colour = "white",
                      linewidth = 0.9, lineend = "butt") +
    # the bar's value above the bar, white on a black box as in (A), right-aligned with the bar so it stays on the tile
    ggplot2::annotate("label", x = 2 * n8 + 8 - 5, y = -n8 + 9, label = "200 nm", hjust = 1, vjust = 0, colour = "white",
                      fill = "black", label.r = grid::unit(0, "pt"), label.padding = grid::unit(0.8, "pt"), border.colour = NA,
                      size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    ggplot2::annotate("text", x = c(n8 / 2, 1.5 * n8 + 8), y = 4, label = paste("section", secs), vjust = 0,
                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink")) +
    ggplot2::coord_equal(xlim = c(0.5, 2 * n8 + 8.5), ylim = c(-n8 - 0.5, 16), expand = FALSE, clip = "off") + ggplot2::theme_void()
  # ---- mesh locator: soma + process, the S11b style
  N <- utils::read.csv(gzfile("data/derived/cytoneme_survey/cytoneme_survey_neurons_fafb.csv.gz"), colClasses = c(id = "character"))
  r <- N[N$id == SCO_SIFA, ]; stopifnot(nrow(r) == 1)
  surf <- jsonlite::fromJSON("data/derived/cytoneme_survey/cytoneme_survey_run_fafb.json")$call$surf_k * r$R_um
  ctr <- c(r$cx, r$cy, r$cz); site <- (info$position_nm - ctr) / 1000
  v <- sweep(as.matrix(utils::read.csv(file.path(SCO_CACHE, sprintf("mesh_%s_v.csv.gz", SCO_SIFA)))), 2, ctr) / 1000
  f <- as.matrix(utils::read.csv(file.path(SCO_CACHE, sprintf("mesh_%s_f.csv.gz", SCO_SIFA))))
  e1 <- site / sqrt(sum(site^2)); t0 <- c(0, 0, 1) - sum(c(0, 0, 1) * e1) * e1; e2 <- t0 / sqrt(sum(t0^2))
  e3 <- c(e1[2] * e2[3] - e1[3] * e2[2], e1[3] * e2[1] - e1[1] * e2[3], e1[1] * e2[2] - e1[2] * e2[1])
  L <- 14; keep <- which(rowSums(matrix(sqrt(rowSums(v^2))[f] <= L, ncol = 3)) == 3)
  dep <- rowMeans(matrix((v %*% e3)[f[keep, ]], ncol = 3)); keep <- keep[order(dep)]
  hx <- as.vector(v %*% e2); vy <- as.vector(v %*% e1)
  poly <- data.frame(g = rep(seq_along(keep), each = 3), x = hx[t(f[keep, ])], y = vy[t(f[keep, ])])
  tt <- seq(0, 2 * pi, length.out = 200); circ <- data.frame(x = surf * cos(tt), y = surf * sin(tt))
  st <- data.frame(x = sum(site * e2), y = sum(site * e1))
  loc <- ggplot2::ggplot() +
    ggplot2::geom_polygon(data = poly, ggplot2::aes(x, y, group = g), fill = house_col("context"), colour = house_col("context"), linewidth = 0.02) +
    ggplot2::geom_path(data = circ, ggplot2::aes(x, y), linetype = "dashed", linewidth = 0.25, colour = house_col("ref")) +
    ggplot2::geom_point(data = st, ggplot2::aes(x, y), shape = 21, size = 2.6, stroke = 0.7, colour = paper_col("dcv_em"), fill = NA) +
    ggplot2::annotate("segment", x = -L + 0.5, xend = -L + 5.5, y = -L + 0.6, yend = -L + 0.6, linewidth = 0.5, colour = house_col("ink")) +
    ggplot2::annotate("text", x = -L + 3, y = -L + 0.6, label = "5 \u00b5m", vjust = -0.6, size = pt_size(HOUSE_PT$text), colour = house_col("ink")) +
    ggplot2::annotate("text", x = -L + 0.5, y = L - 0.5, label = "SIFa", hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$title),
                      fontface = "bold", family = "Helvetica") +
    ggplot2::coord_equal(xlim = c(-L, L), ylim = c(-L, L), expand = FALSE, clip = "off") + ggplot2::theme_void()
  list(p = patchwork::wrap_plots(loc, em, widths = c(0.8, 1.6)), info = info, site_um = site, surf = surf, root = r)
}

#' The survey's NP-DCV group that lies in the site's direction from the soma centre (python/cytonemes/cytoneme_survey.py, the
#' processes table of the active NP-DCV call): the candidate process of this neuron whose centroid makes the smallest angle
#' with the site. Words for the sidecar; the numbers move with the call, so they are read, never typed.
.sco_survey_group <- function(site_um) {
  f <- "data/derived/cytoneme_survey/cytoneme_survey_processes_fafb.csv.gz"
  if (!file.exists(f)) { warning(".sco_survey_group: ", f, " ABSENT -- the sidecar says so in place of the survey's group", call. = FALSE)
    return("no group that could be read (the survey's process table is absent)") }
  P <- utils::read.csv(gzfile(f), colClasses = c(id = "character")); P <- P[P$id == SCO_SIFA, ]
  if (!nrow(P)) return("no candidate NP-DCV group of this neuron")
  C <- as.matrix(P[, c("cx_um", "cy_um", "cz_um")]); u <- site_um / sqrt(sum(site_um^2))
  ang <- acos(pmin(1, as.vector(C %*% u) / sqrt(rowSums(C^2)))) * 180 / pi; k <- which.min(ang); g <- P[k, ]
  thin <- as.logical(g$cyt_k2)
  sprintf("the NP-DCV group proc %d (%d NP-DCVs, %.1f um wide, %.0f deg from the site's direction; %s)", g$proc, g$n_dcv, g$width_um, ang[k],
          if (thin) "called as a thin process" else "broad, not called as thin, probably because the screen merged this process's NP-DCVs with neighbouring ones")
}

build_sifa_cytoneme_omega <- function() {
  stem <- "cell_dcv_sifa_cytoneme_omega_fafb"
  x <- panel_sifa_cytoneme_omega()
  save_panel(x$p, stem, house_w(12 / 24 * PAGE_W), 2.0 / 0.625, fig = "figure_3", h_main = 2.0 / 0.625)
  i <- x$info; i2 <- jsonlite::fromJSON(file.path(SCO_DIR, paste0("state_", SCO_STATES[2]), "info.json"))
  pv <- function(ii) sprintf("voxelCoordinates (%.2f, %.2f, %.2f) x voxelSize (4, 4, 40) = FlyWire (%.1f, %.1f, %.1f) nm; crosshair section %d",
                             ii$position_vx_4_4_40[1], ii$position_vx_4_4_40[2], ii$position_vx_4_4_40[3], ii$position_nm[1], ii$position_nm[2],
                             ii$position_nm[3], floor(ii$position_vx_4_4_40[3]))
  write_stat_sidecar(file.path("figures", "figure_3", "links", stem),
    "An omega profile in a SIFa cell body process (FAFB)",
    c(sprintf("States (ASB, two consecutive sections): https://ngl.flywire.ai/?json_url=https://globalv1.flywire-daf.com/nglstate/%s and .../%s; read on O2 with %s (job 84f747f0); layout xy, crossSectionScale 3.85.", SCO_STATES[1], SCO_STATES[2], i$read_via),
      paste("State 1:", pv(i)), paste("State 2:", pv(i2)),
      sprintf("Selected segments (layer 'Public Release 783-segmentation_with_graph'): %s (both DNc01 = SIFa, right and left). The omega's membrane belongs to %s (DNc01, left; nearest mesh vertex 37 nm from the crosshair); the v783 root under the crosshair is %s, a 27-vertex sliver of the same profile not merged into the SIFa root (no meta row), outlined with it.",
              paste(unlist(i$segmentation_layers$segments), collapse = ", "), SCO_SIFA, SCO_FRAG),
      sprintf("Cell body process: the site is %.1f um past the calibrated cell body surface (centre = SWC root, R_surf %.2f um); FlyWire mesh within 5.8 um of the surface is one connected piece containing the site; the skeleton path from the site to the cell body is 11.2 um of cable and never more than 5.1 um past the surface; the primary-neurite path is 10.7 um away; mesh cross-section on that path ~0.5-0.8 um (2 SD) at 2.9 and 4.1 um past the surface. In the survey's 2-3 um shell this direction holds %s; the mesh shows a thin cell body process.", sqrt(sum(x$site_um^2)) - x$surf, x$surf, .sco_survey_group(x$site_um)),
      sprintf("EM: %s at the FlyWire crosshair mapped to FAFB14 (services.itanna.io flywire_v1; offset %.0f, %.0f nm; round trip %.1f nm); sections %d and %d, 1.2 um field, shown at 8 nm (2 x 2 mean), contrast 0.5-99.5th percentile; outline warped with the flywire_v1_inverse offset grid (5 x 5 per 2 um field); arrowhead at the crosshair (the omega, checked by eye in both sections); bar 200 nm.",
              i$em_used$source, i$v14$offset_fw_to_14_nm[1], i$v14$offset_fw_to_14_nm[2], i$v14$roundtrip_err_nm, floor(i$position_vx_4_4_40[3]), floor(i2$position_vx_4_4_40[3])),
      "Locator: FlyWire v783 mesh of the same root within 14 um of the cell body centre, projected onto the plane of the site direction and z; dashed circle = calibrated cell body surface; ring = the site; bar 5 um. NP-DCVs are not drawn."))
  invisible(stem)
}
