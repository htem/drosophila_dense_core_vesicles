########################################################################
#### S11d -- the omega profile ASB located in FlyWire, as EM         ####
#### (cell_dcv_s12v3_omega_em_fafb, 12/24 of PAGE_W)                  ####
########################################################################
# The omega profile ASB located in FlyWire (state 4854244822220800); this builds the stem in place of
# R/figures/panels_omega_slnv_flywire.R build_panel (our own pick). Panel: the EM cut-out of the omega (200 nm bar, arrow at the pore) and a small arbor
# locator with the site ringed; label "s-LNv"; NO explanatory text or coordinates on the panel (ASB's rule); provenance in
# the _stats.txt sidecar.
#
# INPUTS (O2 script f3r_main_omega_asb.py; authenticated GET of the state with the O2 CAVE token)
#   data/derived/presyn_exemplars/omega_asb/state.json   the Neuroglancer state as read
#   data/derived/presyn_exemplars/omega_asb/info.json    crosshair (voxelCoordinates x voxelSize = FlyWire nm), selected segments, the
#        v783 root under the crosshair, EM attempts and the source used
#   data/derived/presyn_exemplars/omega_asb/offset_grid.csv   FAFB14 -> FlyWire offsets (5 x 5 per section) for the warp
#   data/cache/presyn_exemplars/omega_asb/v14_dz<k>.png, seg_dz<k>.png (gitignored): 2 um fields, sections 4456-4460 (the fetch
#        centred on 4458 after rounding 4457.85; the crosshair section is floor() = 4457, file dz-1)
#   data/cache/presyn_exemplars/<root>.ply   FlyWire v783 mesh (O2 script f3r_main_fetch_meshes.py)
# EM SOURCE: the state's image layer (bossdb flywire/fafbv14) and FlyWire's aligned image (microns-seunglab image_rechunked)
#   both read BLANK on O2, so the EM is fafb_v14_orig (4 nm) at the crosshair mapped FlyWire -> FAFB14 (services.itanna.io
#   flywire_v1, mip 4; round trip 6 nm), and the FlyWire v783 outline is warped onto it (flywire_v1_inverse offset grid).
#
#   Rscript R/figures/panels_omega_flywire_profile.R [gallery|site1|fig3]   (from the repo root; default gallery = S11d; fig3 = Figure 3(i),
#   cell_dcv_v4_omega_em_fafb, sites 1-3)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
source("R/figures/panels_presyn_exemplars.R")              # house setup, .v2_rot, .v2_mesh_dec, V2_ROT, INK (runner guarded)
suppressPackageStartupMessages({ library(nat); library(nat.ggplot) })

OA_DIR <- "data/derived/presyn_exemplars/omega_asb"; OA_EM <- "data/cache/presyn_exemplars/omega_asb"
OA_STATE <- 4854244822220800
info <- jsonlite::fromJSON(file.path(OA_DIR, "info.json"))
SEC_FETCH <- info$section                               # 4458 (rounded at fetch)
SEC <- floor(info$position_info$raw_position[3])        # the crosshair section Neuroglancer shows (voxel containing the point)
DZ <- SEC - SEC_FETCH                                   # file index of the crosshair section
NPX <- 500; PX <- 4
# the omega in the crosshair section, crop px (by eye on a pixel grid, report section 10): vesicle centre and the pore (the
# neck where the vesicle joins the plasma membrane)
VES <- c(row = 244, col = 247); PORE <- c(row = 255, col = 250)
FIELD_PX <- 150                                         # 600 nm cut-out
CEN <- c(row = 250, col = 250)

.png1 <- function(f) { m <- png::readPNG(f); if (length(dim(m)) == 3) m <- m[, , 1]; m }
warp_mask <- function(dz) {
  og <- utils::read.csv(file.path(OA_DIR, "offset_grid.csv")); og <- og[og$dz == dz, ]
  gv <- sort(unique(og$gx_nm)); DX <- matrix(NA, 5, 5); DY <- DX; ij <- cbind(match(og$gy_nm, gv), match(og$gx_nm, gv))
  DX[ij] <- og$dx_nm; DY[ij] <- og$dy_nm
  u <- ((seq_len(NPX) - 0.5) - NPX / 2) * PX; X <- rep(u, each = NPX); Y <- rep(u, times = NPX)
  bil <- function(M) { fx <- pmin(pmax((X - gv[1]) / diff(gv)[1] + 1, 1), 5 - 1e-9); fy <- pmin(pmax((Y - gv[1]) / diff(gv)[1] + 1, 1), 5 - 1e-9)
    i <- floor(fy); j <- floor(fx); a <- fx - j; b <- fy - i
    (1 - a) * (1 - b) * M[cbind(i, j)] + a * (1 - b) * M[cbind(i, j + 1)] + (1 - a) * b * M[cbind(i + 1, j)] + a * b * M[cbind(i + 1, j + 1)] }
  p14 <- info$v14$p14_nm; so <- info$seg_crop_origin_vx16
  ci <- floor((p14[1] + X + bil(DX)) / 16) - so[1] + 1; ri <- floor((p14[2] + Y + bil(DY)) / 16) - so[2] + 1
  seg <- .png1(file.path(OA_EM, sprintf("seg_dz%+d.png", dz))) > 0.5
  ok <- ci >= 1 & ci <= ncol(seg) & ri >= 1 & ri <= nrow(seg); m <- rep(FALSE, length(ci)); m[ok] <- seg[cbind(ri[ok], ci[ok])]
  matrix(m, NPX, NPX)
}
.edge <- function(m) m & !(cbind(m[, -1], FALSE) & cbind(FALSE, m[, -ncol(m)]) & rbind(m[-1, ], FALSE) & rbind(FALSE, m[-nrow(m), ]))

build_omega_asb <- function(stem = "cell_dcv_s12v3_omega_em_site1_fafb") {
  root <- info$root_783_at_crosshair; stopifnot(identical(info$root_783_meta$cell_type, "s-LNv_b"))
  pos <- info$position_nm
  # ---- EM cut-out
  h <- FIELD_PX / 2; rr <- (CEN[["row"]] - h + 1):(CEN[["row"]] + h); cc <- (CEN[["col"]] - h + 1):(CEN[["col"]] + h)
  a <- .png1(file.path(OA_EM, sprintf("v14_dz%+d.png", DZ)))[rr, cc]
  q <- stats::quantile(a, c(0.005, 0.995)); a[] <- pmin(1, pmax(0, (a - q[1]) / (q[2] - q[1])))
  e <- which(.edge(warp_mask(DZ))[rr, cc], arr.ind = TRUE)
  ed <- data.frame(x = e[, 2], y = -e[, 1])
  pr <- c(PORE[["col"]] - min(cc) + 1, -(PORE[["row"]] - min(rr) + 1))
  bar <- 200 / PX
  em <- ggplot() + annotation_raster(grDevices::as.raster(a), 0.5, FIELD_PX + 0.5, -FIELD_PX - 0.5, -0.5) +
    geom_point(data = ed, aes(x, y), colour = paper_col("dcv_em"), size = 0.35, stroke = 0, alpha = 0.6) +
    # arrow from lower right, tip ON the pore (the neck below the vesicle)
    annotate("segment", x = pr[1] + 24, y = pr[2] - 16, xend = pr[1] + 2.5, yend = pr[2] - 1.5, colour = "white", linewidth = 0.7,
             arrow = grid::arrow(length = unit(4, "pt"), type = "closed")) +
    annotate("segment", x = FIELD_PX - 8 - bar, xend = FIELD_PX - 8, y = -FIELD_PX + 9, yend = -FIELD_PX + 9, colour = "white",
             linewidth = 1.0, lineend = "butt") +
    annotate("text", x = FIELD_PX - 8 - bar / 2, y = -FIELD_PX + 12, label = "200 nm", vjust = 0, colour = "white",
             size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    coord_equal(xlim = c(0.5, FIELD_PX + 0.5), ylim = c(-FIELD_PX - 0.5, -0.5), expand = FALSE) + theme_void()
  # ---- arbor locator (same view as the exemplars), the site ringed
  m <- .v2_mesh_dec(root); mv <- .v2_rot(m$vb[1, ], m$vb[2, ], m$vb[3, ]); xr <- range(mv$X); yr <- range(mv$Y)
  span <- max(diff(xr), diff(yr)); site <- .v2_rot(pos[1], pos[2], pos[3])
  loc <- ggplot() + nat.ggplot::geom_neuron(m, rotation_matrix = V2_ROT, cols = c(paper_col("mid_grey"), paper_col("mid_grey")), alpha = 1) +
    annotate("point", x = site$X, y = site$Y, shape = 21, size = 3.2, stroke = 0.7, colour = INK, fill = NA) +
    annotate("text", x = xr[1], y = yr[2] + 0.06 * span, label = "s-LNv", hjust = 0, vjust = 0, size = pt_size(HOUSE_PT$title),
             family = "Helvetica", fontface = "bold") +
    .v2_bar(xr + c(-0.04, 0.04) * span, NULL, y0 = yr[1] - 0.05 * span, um = 20) +
    coord_equal(xlim = xr + c(-0.05, 0.05) * span, ylim = c(yr[1] - 0.09 * span, yr[2] + 0.13 * span), expand = FALSE, clip = "off") +
    theme_void(base_family = "Helvetica") + theme(legend.position = "none")
  p <- loc + em + plot_layout(widths = c(0.62, 1))
  p_draft <- p + plot_annotation(title = "An omega profile on an s-LNv bouton",
    subtitle = paste("FAFB, s-LNv_b", root, "; omega profile identified by ASB in FlyWire (Neuroglancer state", OA_STATE, ").",
      "EM: FAFB v14 4 nm, section", SEC, "(FlyWire's own image read blank; the FlyWire point mapped to FAFB14). Faint orange: the",
      "s-LNv's FlyWire v783 outline, warped. Arrow: the pore, where the vesicle opens to the plasma membrane. Left: locator, site ringed."),
    theme = theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold", family = "Helvetica"),
                  plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text), family = "Helvetica")))
  save_panel(p_draft, stem, house_w(6 / 12 * PAGE_W), 2.15 / 0.625 + 0.8, fig = "exploratory/presyn_exemplars", h_main = 2.15 / 0.625, p_main = p)
  pore_nm <- function(rc) {                            # crop px -> FAFB14 nm -> FlyWire nm (offset at that point)
    xrel <- (rc[["col"]] - 0.5 - NPX / 2) * PX; yrel <- (rc[["row"]] - 0.5 - NPX / 2) * PX
    og <- utils::read.csv(file.path(OA_DIR, "offset_grid.csv")); og <- og[og$dz == DZ, ]
    k <- which.min((og$gx_nm - xrel)^2 + (og$gy_nm - yrel)^2)
    c(info$v14$p14_nm[1] + xrel, info$v14$p14_nm[2] + yrel, SEC * 40, og$dx_nm[k], og$dy_nm[k])
  }
  pz <- pore_nm(PORE); pfw <- c(pz[1] + pz[4], pz[2] + pz[5], pz[3])
  sl <- info$segmentation_layers
  writeLines(c(paste("Date:", Sys.Date()), "Producer: R/figures/panels_omega_flywire_profile.R",
    sprintf("omega profile identified by ASB in FlyWire (state %s; https://ngl.flywire.ai/?json_url=https://globalv1.flywire-daf.com/nglstate/%s)", OA_STATE, OA_STATE),
    sprintf("State read on O2 by %s; saved as data/derived/presyn_exemplars/omega_asb/state.json.", info$read_via),
    sprintf("Crosshair: voxelCoordinates (%.2f, %.2f, %.2f) x voxelSize (%s) = FlyWire (%.1f, %.1f, %.1f) nm; FlyWire voxels 4 x 4 x 40 nm (%.1f, %.1f, %.2f); section %d (the voxel containing the point)",
            info$position_info$raw_position[1], info$position_info$raw_position[2], info$position_info$raw_position[3],
            paste(info$position_info$voxelSize, collapse = ", "), pos[1], pos[2], pos[3], pos[1] / 4, pos[2] / 4, pos[3] / 40, SEC),
    sprintf("Neuron under the crosshair (FlyWire v783 flat segmentation): %s, %s, %s side (fafb_783_meta); matched to CATMAID s-LNv 1882 of the Hofbauer et al. 2024 annotation (omega_slnv_points.csv).",
            root, info$root_783_meta$cell_type, info$root_783_meta$side),
    sprintf("Selected segments in the state (layer '%s'): %s", sl$name[1], paste(unlist(sl$segments[[1]]), collapse = ", ")),
    sprintf("Pore (arrow; by eye): crop px row %d col %d of section %d = FAFB14 (%.0f, %.0f, %.0f) nm = FlyWire (%.0f, %.0f, %.0f) nm; vesicle centre crop px row %d col %d",
            PORE[["row"]], PORE[["col"]], SEC, pz[1], pz[2], pz[3], pfw[1], pfw[2], pfw[3], VES[["row"]], VES[["col"]]),
    sprintf("EM: %s, 4 nm, section %d, %d nm field, contrast 0.5-99.5th percentile; the crosshair mapped FlyWire -> FAFB14 by services.itanna.io flywire_v1 mip 4 (offset %.0f, %.0f nm; round trip %.1f nm).",
            info$em_used$source, SEC, FIELD_PX * PX, info$v14$offset_fw_to_14_nm[1], info$v14$offset_fw_to_14_nm[2], info$v14$roundtrip_err_nm),
    paste("EM sources tried first and blank (std 0) on O2:", paste(sprintf("%s (%s)", info$attempts$label, info$attempts$source), collapse = "; ")),
    "Outline: FlyWire v783 flat segmentation (16 nm) of that root, warped onto the v14 pixels with the flywire_v1_inverse offset field (5 x 5 grid per 2 um field).",
    "Neighbouring sections (4456, 4458) fetched and not shown: 4456 repeats the vesicle on its neck; 4458 has only a faint core.",
    "Locator: FlyWire v783 mesh of the same root, frontal view as the S11 exemplar; ring at the crosshair."),
    file.path("figures", "exploratory/presyn_exemplars", "links", paste0(stem, "_stats.txt")))
  invisible(p)
}


# =====================================================================================================================
# S12d GALLERY (2026-11-09, report section 11): the five omega profiles ASB located, in ASB's order. Site 1 = state
# 4854244822220800 (section 10); sites 2-5 = 5942672146038784, 5293160683536384, 5121259650678784, 5661141653520384
# (O2 script f3r_main_omega_asb.py). Locator: the arbors of every s-LNv carrying a site, faint, sites
# ringed and numbered; five equal 600 nm EM tiles (crosshair section = floor of the state's z), arrow at the pore, number,
# faint warped s-LNv outline; one 200 nm bar on tile 1. No other text; provenance per site in the _stats.txt sidecar.
# PORE and CEN: by eye on 4 nm pixel grids of each crosshair section (crop px of the 500 x 500 fetch, row/col).
# SURE: TRUE where the vesicle's opening to the plasma membrane is resolved in the crosshair section by my reading; FALSE
# = the dense-core vesicle abuts the membrane at the crosshair but I cannot resolve an opening at 4 nm (flagged for ASB).
GAL <- data.frame(
  site  = 1:5,
  state = c("4854244822220800", "5942672146038784", "5293160683536384", "5121259650678784", "5661141653520384"),
  pore_row = c(255, 256, 254, 260, 253), pore_col = c(250, 251, 250, 253, 260),
  cen_row  = c(250, 248, 249, 252, 250), cen_col  = c(250, 251, 250, 252, 254),
  arrow_from = c("se", "se", "sw", "se", "sw"),
  sure = c(TRUE, TRUE, TRUE, FALSE, FALSE), stringsAsFactors = FALSE)
.gpaths <- function(st) if (st == "4854244822220800")
  list(info = file.path(OA_DIR, "info.json"), og = file.path(OA_DIR, "offset_grid.csv"), em = OA_EM, state = file.path(OA_DIR, "state.json")) else
  list(info = file.path(OA_DIR, sprintf("info_%s.json", st)), og = file.path(OA_DIR, sprintf("offset_grid_%s.csv", st)),
       em = file.path(OA_EM, st), state = file.path(OA_DIR, sprintf("state_%s.json", st)))
.gwarp <- function(inf, ogf, emdir, dz) {
  og <- utils::read.csv(ogf); og <- og[og$dz == dz, ]
  gv <- sort(unique(og$gx_nm)); DX <- matrix(NA, 5, 5); DY <- DX; ij <- cbind(match(og$gy_nm, gv), match(og$gx_nm, gv))
  DX[ij] <- og$dx_nm; DY[ij] <- og$dy_nm
  u <- ((seq_len(NPX) - 0.5) - NPX / 2) * PX; X <- rep(u, each = NPX); Y <- rep(u, times = NPX)
  bil <- function(M) { fx <- pmin(pmax((X - gv[1]) / diff(gv)[1] + 1, 1), 5 - 1e-9); fy <- pmin(pmax((Y - gv[1]) / diff(gv)[1] + 1, 1), 5 - 1e-9)
    i <- floor(fy); j <- floor(fx); a <- fx - j; b <- fy - i
    (1 - a) * (1 - b) * M[cbind(i, j)] + a * (1 - b) * M[cbind(i, j + 1)] + (1 - a) * b * M[cbind(i + 1, j)] + a * b * M[cbind(i + 1, j + 1)] }
  p14 <- inf$v14$p14_nm; so <- inf$seg_crop_origin_vx16
  ci <- floor((p14[1] + X + bil(DX)) / 16) - so[1] + 1; ri <- floor((p14[2] + Y + bil(DY)) / 16) - so[2] + 1
  seg <- .png1(file.path(emdir, sprintf("seg_dz%+d.png", dz))) > 0.5
  ok <- ci >= 1 & ci <= ncol(seg) & ri >= 1 & ri <= nrow(seg); m <- rep(FALSE, length(ci)); m[ok] <- seg[cbind(ri[ok], ci[ok])]
  list(mask = matrix(m, NPX, NPX), off = c(bil(DX)[1], 0), DX = DX, DY = DY, gv = gv)
}

# Defaults = the S11 asset (five sites, 3 x 2, 6/12 of PAGE_W). Figure 3(i) (aesthetic pass 2026-11-11, ASB: "re-save a
# narrower version (e.g. 3 EM tiles, not 5, plus the neuron) as a Figure 3 asset (new name), leave S11's version alone"):
#   build_omega_gallery("cell_dcv_v4_omega_em_fafb", sites = 1:3, design = "AB\nCD", slot_in = 9 / 28 * PAGE_W, h_print = 2.05)
# Sites 1-3 are the three whose opening we resolve (GAL$sure); 4 and 5 stay on S11 only.
build_omega_gallery <- function(stem = "cell_dcv_s12v3_omega_em_fafb", sites = seq_len(nrow(GAL)), design = "ABC\nDEF",
                                slot_in = 6 / 12 * PAGE_W, h_print = 2.15, field_h_px = FIELD_PX) {
  # field_h_px > FIELD_PX: taller-than-wide EM fields (same 600 nm width), so the gallery can fill a taller cell without
  # white space (S11b(e), final aesthetic pass 2026-11-14: 180 px = 720 nm). Default = square, as before.
  FH <- field_h_px; stopifnot(FH >= FIELD_PX, FH %% 2 == 0)
  catm <- utils::read.csv("data/derived/presynapse/omega_slnv_points.csv", colClasses = c(root_783 = "character", neuron = "character"))
  catm <- unique(catm[, c("neuron", "root_783")])
  stopifnot(all(sites %in% seq_len(nrow(GAL))))
  S <- lapply(sites, function(i) {
    g <- GAL[i, ]; pp <- .gpaths(g$state); inf <- jsonlite::fromJSON(pp$info)
    stopifnot(identical(inf$root_783_meta$cell_type, "s-LNv_b"), file.exists(pp$state))
    sec <- floor(inf$position_info$raw_position[3]); dz <- sec - inf$section
    list(g = g, pp = pp, inf = inf, sec = sec, dz = dz, root = inf$root_783_at_crosshair,
         catmaid = catm$neuron[match(inf$root_783_at_crosshair, catm$root_783)])
  })
  h <- FIELD_PX / 2; hh <- FH / 2
  tile <- function(x, bar = FALSE) {
    g <- x$g; rr <- (g$cen_row - hh + 1):(g$cen_row + hh); cc <- (g$cen_col - h + 1):(g$cen_col + h)
    a <- .png1(file.path(x$pp$em, sprintf("v14_dz%+d.png", x$dz)))[rr, cc]
    q <- stats::quantile(a, c(0.005, 0.995)); a[] <- pmin(1, pmax(0, (a - q[1]) / (q[2] - q[1])))
    e <- which(.edge(.gwarp(x$inf, x$pp$og, x$pp$em, x$dz)$mask)[rr, cc], arr.ind = TRUE)
    pr <- c(g$pore_col - min(cc) + 1, -(g$pore_row - min(rr) + 1))
    sx <- if (g$arrow_from == "se") 1 else -1
    t <- ggplot() + annotation_raster(grDevices::as.raster(a), 0.5, FIELD_PX + 0.5, -FH - 0.5, -0.5) +
      geom_point(data = data.frame(x = e[, 2], y = -e[, 1]), aes(x, y), colour = paper_col("dcv_em"), size = 0.25, stroke = 0, alpha = 0.55) +
      annotate("segment", x = pr[1] + sx * 26, y = pr[2] - 18, xend = pr[1] + sx * 3, yend = pr[2] - 2, colour = "white",
               linewidth = 0.6, arrow = grid::arrow(length = unit(3.5, "pt"), type = "closed")) +
      annotate("label", x = 3, y = -3, label = g$site, hjust = 0, vjust = 1, label.size = 0, label.r = unit(0, "pt"),
               label.padding = unit(1.2, "pt"), fill = "black", colour = "white", size = pt_size(HOUSE_PT$text), family = "Helvetica")
    if (bar) t <- t + annotate("segment", x = FIELD_PX - 6 - 200 / PX, xend = FIELD_PX - 6, y = -FH + 10, yend = -FH + 10,
                               colour = "white", linewidth = 0.9, lineend = "butt") +
      annotate("label", x = FIELD_PX - 6 - 100 / PX, y = -FH + 20, label = "200 nm", vjust = 0, label.size = 0,
               label.r = unit(0, "pt"), label.padding = unit(1, "pt"), fill = "black", colour = "white",
               size = pt_size(HOUSE_PT$text), family = "Helvetica")
    t + coord_equal(xlim = c(0.5, FIELD_PX + 0.5), ylim = c(-FH - 0.5, -0.5), expand = FALSE) + theme_void()
  }
  tiles <- lapply(seq_along(S), function(i) tile(S[[i]], bar = i == 1))
  # locator: every s-LNv carrying a site, faint, the same frontal view; sites ringed and numbered
  roots <- unique(vapply(S, `[[`, "", "root"))
  ms <- lapply(roots, .v2_mesh_dec)
  allv <- do.call(rbind, lapply(ms, function(m) .v2_rot(m$vb[1, ], m$vb[2, ], m$vb[3, ])))
  xr <- range(allv$X); yr <- range(allv$Y); span <- max(diff(xr), diff(yr))
  st <- do.call(rbind, lapply(S, function(x) cbind(.v2_rot(x$inf$position_nm[1], x$inf$position_nm[2], x$inf$position_nm[3]), site = x$g$site)))
  # number labels placed by hand (sites 4 and 5 lie ~1 um apart): direction per site, 0.07 x span from the ring
  LDIR <- c(`1` = 0, `2` = 180, `3` = 175, `4` = 135, `5` = 45)
  st$lx <- st$X + cos(LDIR[as.character(st$site)] * pi / 180) * 0.075 * span
  st$ly <- st$Y + sin(LDIR[as.character(st$site)] * pi / 180) * 0.075 * span
  loc <- ggplot()
  for (m in ms) loc <- loc + nat.ggplot::geom_neuron(m, rotation_matrix = V2_ROT, cols = c(paper_col("pale_grey"), paper_col("pale_grey")), alpha = 1)
  loc <- loc + geom_point(data = st, aes(X, Y), shape = 21, size = 1.6, stroke = 0.45, colour = INK, fill = NA) +
    geom_text(data = st, aes(lx, ly, label = site), size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK) +
    annotate("text", x = xr[1], y = yr[2] + 0.05 * span, label = "s-LNv", hjust = 0, vjust = 0, size = pt_size(HOUSE_PT$title),
             family = "Helvetica", fontface = "bold") +
    .v2_bar(c(mean(xr) - 0.55 * span, mean(xr) + 0.55 * span), NULL, y0 = mean(yr) - 0.50 * span, um = 20) +
    # a taller tile cell extends the locator window DOWNWARD by the same aspect (lesson 20), the neuron at the same scale
    coord_equal(xlim = mean(xr) + c(-0.58, 0.58) * span, ylim = mean(yr) + c(0.58 - 1.16 * FH / FIELD_PX, 0.58) * span + 0.015 * span,
                expand = FALSE, clip = "off") +
    theme_void(base_family = "Helvetica") + theme(legend.position = "none")
  gap <- theme(plot.margin = margin(1.5, 1.5, 1.5, 1.5, "pt"))
  nc <- nchar(strsplit(design, "\n")[[1]][1]); nr <- length(strsplit(design, "\n")[[1]])
  p <- wrap_plots(c(list(loc + gap), lapply(tiles, `+`, gap)), design = design) + plot_layout(widths = rep(1, nc), heights = rep(1, nr))
  p_draft <- p + plot_annotation(title = "Omega profiles on s-LNv boutons, located by ASB in FlyWire",
    subtitle = paste(length(S), "omega profiles (ASB, FlyWire states in the stats file) on", length(roots), "left s-LNv_b neurons. EM: FAFB v14 4 nm at each",
      "FlyWire crosshair mapped to FAFB14 (FlyWire's own image reads blank), crosshair section, 600 nm. Faint orange: the s-LNv's",
      "FlyWire v783 outline, warped. Arrows: the pore. Sites 4 and 5: vesicle at the membrane, opening not resolved by us (for ASB)."),
    theme = theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold", family = "Helvetica"),
                  plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text), family = "Helvetica")))
  save_panel(p_draft, stem, house_w(slot_in), h_print / 0.625 + 0.8, fig = "figure_3", h_main = h_print / 0.625, p_main = p)
  # stats
  lines <- c(paste("Date:", Sys.Date()), "Producer: R/figures/panels_omega_flywire_profile.R (build_omega_gallery)",
    sprintf("Omega profiles identified by ASB in FlyWire (one Neuroglancer state per site; crosshair = the profile). Order = ASB's. Drawn: site(s) %s of %d.",
            paste(sites, collapse = ", "), nrow(GAL)),
    sprintf("Neurons: %d s-LNv_b, all left: %s. Locator draws all of them faintly (frontal view as the S11 exemplar).", length(roots),
            paste(vapply(roots, function(r) sprintf("%s (CATMAID %s)", r, catm$neuron[match(r, catm$root_783)]), ""), collapse = ", ")),
    "EM (all sites): precomputed://gs://neuroglancer-fafb-data/fafb_v14/fafb_v14_orig, 4 nm, the crosshair section, 600 nm field, contrast 0.5-99.5th percentile; each FlyWire crosshair mapped to FAFB14 by services.itanna.io flywire_v1 mip 4. FlyWire-frame images (the states' bossdb fafbv14 layer, microns-seunglab image_rechunked) read blank on O2.",
    "Outline: FlyWire v783 flat segmentation (16 nm) of the root under the crosshair, warped onto the v14 pixels (flywire_v1_inverse offset field, 5 x 5 grid per 2 um field).",
    "One 200 nm scale bar on tile 1; all tiles share the scale (4 nm px, 150 px).")
  for (x in S) {
    i <- x$inf; g <- x$g
    xrel <- (g$pore_col - 0.5 - NPX / 2) * PX; yrel <- (g$pore_row - 0.5 - NPX / 2) * PX
    w <- .gwarp(i, x$pp$og, x$pp$em, x$dz); k <- which.min((w$gv - xrel)^2); l <- which.min((w$gv - yrel)^2)
    pfw <- c(i$v14$p14_nm[1] + xrel + w$DX[l, k], i$v14$p14_nm[2] + yrel + w$DY[l, k], x$sec * 40)
    lines <- c(lines, sprintf(paste0("Site %d: omega profile identified by ASB in FlyWire (state %s). Read: %s. Crosshair voxel (%.2f, %.2f, %.2f) x (%s) = ",
      "FlyWire (%.1f, %.1f, %.1f) nm; section %d. Neuron: %s %s %s (CATMAID %s). FAFB14 point (%.0f, %.0f) nm, round trip %.1f nm. ",
      "Pore (arrow; by eye) crop px (%d, %d) = FlyWire (%.0f, %.0f, %.0f) nm. Opening resolved by us: %s."),
      g$site, g$state, i$read_via, i$position_info$raw_position[1], i$position_info$raw_position[2], i$position_info$raw_position[3],
      paste(i$position_info$voxelSize, collapse = ", "), i$position_nm[1], i$position_nm[2], i$position_nm[3], x$sec, x$root,
      i$root_783_meta$cell_type, i$root_783_meta$side, x$catmaid, i$v14$p14_nm[1], i$v14$p14_nm[2], i$v14$roundtrip_err_nm,
      g$pore_row, g$pore_col, pfw[1], pfw[2], pfw[3],
      if (g$sure) "yes" else "NO -- dense-core vesicle abuts the s-LNv membrane at the crosshair, opening not resolved at 4 nm; FLAGGED FOR ASB"))
  }
  writeLines(lines, file.path("figures", "figure_3", "links", paste0(stem, "_stats.txt")))
  invisible(p)
}

#' Figure 3j (ASB 2026-11-11, wider row-3 slot): the s-LNv neurons LARGER, with every detected NP-DCV on them, the fusion
#' sites numbered and ringed; the three EM tiles in a 3-up column beside them, same size, one scale bar.
#'   A  whole-neuron locator: both left s-LNv_b carrying a site (FlyWire v783, frontal view as S11), all their NP-DCVs (final
#'      FAFB NP table, fig3final_fafbcellcore3 flags) as small magenta points, the sites ringed and numbered
#'   C-E the EM tiles of sites 1-3 (600 nm, 4 nm px; 200 nm bar on the first)
#' ASB: "MOVE the zoom-in sub-panel to the membrane + fusion supplement ... KEEP in 3j
#' the EM panels and the wider view of the neuron": the zoom is its own asset, cell_dcv_s11_omega_zoom_fafb
#' (build_omega_zoom(), Figure S11 beside the five-site gallery); 3j is the locator (sites ringed and numbered here now) + EM.
.omega_fig3_data <- function(sites = 1:3, zoom_um = 56, zoom_aspect = 1) {
  S <- lapply(sites, function(i) {
    g <- GAL[i, ]; pp <- .gpaths(g$state); inf <- jsonlite::fromJSON(pp$info)
    stopifnot(identical(inf$root_783_meta$cell_type, "s-LNv_b"))
    sec <- floor(inf$position_info$raw_position[3]); list(g = g, pp = pp, inf = inf, sec = sec, dz = sec - inf$section, root = inf$root_783_at_crosshair)
  })
  roots <- unique(vapply(S, `[[`, "", "root"))
  D <- utils::read.csv("data/derived/presyn_exemplars/omega_asb/slnv_np_dcv_fafb_final.csv.gz", colClasses = c(root_783 = "character"))
  D <- D[D$root_783 %in% roots, ]; DV <- .v2_rot(D$x, D$y, D$z)
  st <- do.call(rbind, lapply(S, function(x) cbind(.v2_rot(x$inf$position_nm[1], x$inf$position_nm[2], x$inf$position_nm[3]), site = x$g$site)))
  ms <- lapply(roots, .v2_mesh_dec)
  allv <- do.call(rbind, lapply(ms, function(m) .v2_rot(m$vb[1, ], m$vb[2, ], m$vb[3, ])))
  xr <- range(allv$X); yr <- range(allv$Y); span <- max(diff(xr), diff(yr))
  # zoom window: zoom_um tall, zoom_aspect x as wide, centred on the sites
  zs <- zoom_um * 1000; zc <- c(mean(range(st$X)), mean(range(st$Y)))
  win <- list(x = zc[1] + c(-1, 1) * zs * zoom_aspect / 2, y = zc[2] + c(-1, 1) * zs / 2)
  # ASB 2026-11-11: "use the CATMAID points to map into j as dark dots, the full complement of omega locations". Hofbauer et al. /
  # McKim CATMAID annotations, FAFB14 -> FlyWire, matched to v783 roots (python/presynapse/omega_slnv.py ->
  # data/derived/presynapse/omega_slnv_points.csv): omega profiles near-black dots on top; docked DCVs small open dark circles.
  CP0 <- utils::read.csv("data/derived/presynapse/omega_slnv_points.csv", colClasses = c(root_783 = "character"))
  CP <- CP0[CP0$kind %in% c("omega", "docked") & CP0$root_783 %in% roots & is.finite(CP0$x_fw), ]
  CP <- cbind(CP, .v2_rot(CP$x_fw, CP$y_fw, CP$z_fw))
  list(S = S, roots = roots, D = D, DV = DV, st = st, ms = ms, xr = xr, yr = yr, span = span, zs = zs, win = win,
       OM = CP[CP$kind == "omega", ], DK = CP[CP$kind == "docked", ], n_omega_all = sum(CP0$kind == "omega"),
       n_docked_all = sum(CP0$kind == "docked"))
}

.omega_catmaid_line <- function(O) sprintf(paste("CATMAID omega profiles (near-black dots) and docked DCVs (open circles): Hofbauer et al. / McKim annotations transformed FAFB14 ->",
                  "FlyWire and matched to v783 roots (python/presynapse/omega_slnv.py -> data/derived/presynapse/omega_slnv_points.csv). On the drawn neurons:",
                  "omega %s (%d of %d annotated omega points; the rest sit on the other s-LNvs); docked %s (%d of %d)."),
            paste(sprintf("%s %d", names(table(O$OM$root_783)), as.integer(table(O$OM$root_783))), collapse = ", "), nrow(O$OM), O$n_omega_all,
            paste(sprintf("%s %d", names(table(O$DK$root_783)), as.integer(table(O$DK$root_783))), collapse = ", "), nrow(O$DK), O$n_docked_all)

# 3j: the stack's ink spans the same 0.34-3.58 in (of 3.92 saved) as the 2026-11-19 tiles did, so the page's row-3 axis
# alignment (ink top to plot bottom) is unchanged; white above and below the stack, none between the tiles
OMEGA_TOP_PAD_IN <- 0.34; OMEGA_BOTTOM_PAD_IN <- 0.34
OMEGA_STACK_W_ADJ <- 1.0   # 3j: widen the tile column if the stack is width-limited at the saved size (checked in the PNG)
build_omega_fig3 <- function(stem = "cell_dcv_v4_omega_em_fafb", sites = 1:3, slot_in = 8 / 28 * PAGE_W, h_print = 2.45) {
  O <- .omega_fig3_data(sites)
  h <- FIELD_PX / 2
  # one tile as LAYERS shifted down by `yo` pixels, so the three share one coord_equal plot (exact, even gutters)
  tile <- function(x, bar = FALSE, yo = 0) {
    g <- x$g; rr <- (g$cen_row - h + 1):(g$cen_row + h); cc <- (g$cen_col - h + 1):(g$cen_col + h)
    a <- .png1(file.path(x$pp$em, sprintf("v14_dz%+d.png", x$dz)))[rr, cc]
    q <- stats::quantile(a, c(0.005, 0.995)); a[] <- pmin(1, pmax(0, (a - q[1]) / (q[2] - q[1])))
    e <- which(.edge(.gwarp(x$inf, x$pp$og, x$pp$em, x$dz)$mask)[rr, cc], arr.ind = TRUE)
    pr <- c(g$pore_col - min(cc) + 1, -(g$pore_row - min(rr) + 1)); sx <- if (g$arrow_from == "se") 1 else -1
    t <- list(annotation_raster(grDevices::as.raster(a), 0.5, FIELD_PX + 0.5, -FIELD_PX - 0.5 + yo, -0.5 + yo),
      geom_point(data = data.frame(x = e[, 2], y = -e[, 1] + yo), aes(x, y), colour = paper_col("dcv_em"), size = 0.25, stroke = 0, alpha = 0.55),
      annotate("segment", x = pr[1] + sx * 26, y = pr[2] - 18 + yo, xend = pr[1] + sx * 3, yend = pr[2] - 2 + yo, colour = "white",
               linewidth = 0.6, arrow = grid::arrow(length = unit(3.5, "pt"), type = "closed")),
      annotate("label", x = 3, y = -3 + yo, label = g$site, hjust = 0, vjust = 1, label.size = 0, label.r = unit(0, "pt"),
               label.padding = unit(1.2, "pt"), fill = "black", colour = "white", size = pt_size(HOUSE_PT$text), family = "Helvetica"))
    if (bar) t <- c(t, list(annotate("segment", x = FIELD_PX - 6 - 200 / PX, xend = FIELD_PX - 6, y = -FIELD_PX + 10 + yo, yend = -FIELD_PX + 10 + yo,
                               colour = "white", linewidth = 0.9, lineend = "butt"),
      annotate("label", x = FIELD_PX - 4, y = -FIELD_PX + 16 + yo, label = "200 nm", hjust = 1, vjust = 0, label.size = 0,
               label.r = unit(0, "pt"), label.padding = unit(1, "pt"), fill = "black", colour = "white", size = pt_size(HOUSE_PT$text), family = "Helvetica")))
    t
  }
  # TILE STACK (ASB 2026-11-20: "The EM squares in j are too far apart from one another in Y"): the three square tiles in ONE
  # coord_equal plot, one even gutter between them (TILE_GAP_PT saved ~ 1.2 mm printed at 0.625, the EM-gallery gutter); the
  # stack's column is as wide as the stack needs to fill the panel height, the locator takes the rest.
  W <- house_w(slot_in); H <- h_print / 0.625; TILE_GAP_PT <- 5.5
  # the stack ends where row 3's x axes sit (bottom pad), so the page's axis alignment does not drop i and k (2026-11-20)
  nT <- length(O$S); tile_in <- (H - OMEGA_TOP_PAD_IN - OMEGA_BOTTOM_PAD_IN - (nT - 1) * TILE_GAP_PT / 72) / nT   # saved inches per tile side
  GP <- FIELD_PX * (TILE_GAP_PT / 72) / tile_in                                   # the gutter in tile pixels
  stack <- ggplot()
  for (k in seq_len(nT)) stack <- stack + tile(O$S[[k]], bar = k == 1, yo = -(k - 1) * (FIELD_PX + GP))
  stack <- stack + coord_equal(xlim = c(0.5, FIELD_PX + 0.5), ylim = c(-nT * FIELD_PX - (nT - 1) * GP - 0.5, -0.5), expand = FALSE) +
    theme_void() + theme(plot.margin = margin(0, 0, 0, 0, "pt"))
  NPC <- paper_col("primary_neurite")
  st <- O$st; xr <- O$xr; yr <- O$yr; span <- O$span
  # site labels: offset from the ring, away from the arbor (checked at print size)
  LDIR <- c(`1` = 90, `2` = 180, `3` = 160)
  st$lx <- st$X + cos(LDIR[as.character(st$site)] * pi / 180) * 0.075 * span
  st$ly <- st$Y + sin(LDIR[as.character(st$site)] * pi / 180) * 0.075 * span
  loc <- ggplot()
  for (m in O$ms) loc <- loc + nat.ggplot::geom_neuron(m, rotation_matrix = V2_ROT, cols = c(paper_col("pale_grey"), paper_col("pale_grey")), alpha = 1)
  loc <- loc + geom_point(data = O$DV, aes(X, Y), colour = NPC, size = 0.16, stroke = 0, shape = 16, alpha = 0.7) +
    geom_point(data = O$DK, aes(X, Y), shape = 21, size = 0.5, stroke = 0.2, colour = INK, fill = NA) +
    geom_point(data = O$OM, aes(X, Y), shape = 16, size = 1.0, stroke = 0, colour = INK) +
    geom_point(data = st, aes(X, Y), shape = 21, size = 2.6, stroke = 0.5, colour = INK, fill = NA) +
    geom_text(data = st, aes(lx, ly, label = site), size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK) +
    annotate("text", x = xr[1], y = yr[2] + 0.03 * span, label = "s-LNv", hjust = 0, vjust = 0, size = pt_size(HOUSE_PT$title),
             family = "Helvetica", fontface = "bold") +
    .v2_bar(xr + c(-0.02, 0.02) * span, NULL, y0 = yr[1] - 0.035 * span, um = 20) +
    # frame tight to the neurons (their projection is ~0.9 wide:tall, the cell's shape), not a square around the longer side
    coord_equal(xlim = xr + c(-0.03, 0.08) * span, ylim = c(yr[1] - 0.07 * span, yr[2] + 0.07 * span), expand = FALSE, clip = "off") +
    theme_void(base_family = "Helvetica") + theme(legend.position = "none")
  gap_l <- theme(plot.margin = margin(1.5, TILE_GAP_PT, 1.5, 1.5, "pt"))
  stopifnot(W - tile_in > 0.45 * W)
  p <- wrap_plots(list(loc + gap_l, stack), nrow = 1) + plot_layout(widths = c(W - tile_in, tile_in * OMEGA_STACK_W_ADJ)) +
    plot_annotation(theme = theme(plot.margin = margin(OMEGA_TOP_PAD_IN * 72, 0, OMEGA_BOTTOM_PAD_IN * 72, 0, "pt")))
  save_panel(p, stem, W, H + 0.8, fig = "figure_3", h_main = H, p_main = p)
  lines <- c(paste("Date:", Sys.Date()), sprintf("Producer: R/figures/panels_omega_flywire_profile.R (build_omega_fig3; Figure 3j, %.3f in slot)", slot_in),
    sprintf("Neurons: %s (both left s-LNv_b, FlyWire v783, frontal view as S11). NP-DCVs: every detection on them in the final FAFB NP table (run_final_20261107/np, flags fig3final_fafbcellcore3; O2 job 74ee74a4): %s.",
            paste(O$roots, collapse = ", "), paste(sprintf("%s %d", names(table(O$D$root_783)), as.integer(table(O$D$root_783))), collapse = ", ")),
    sprintf("Left: whole neurons, NP-DCVs magenta, sites %s ringed and numbered. Right: EM of sites %s (FAFB v14 4 nm, crosshair section, 600 nm; arrow = pore; faint orange = the warped v783 outline); one 200 nm bar on tile 1. Scale bar 20 um (left). The zoom on the sites is Figure S11 (cell_dcv_s11_omega_zoom_fafb, 2026-11-19).",
            paste(sites, collapse = ", "), paste(sites, collapse = ", ")),
    "Sites = omega profiles identified by ASB in FlyWire (states and coordinates: cell_dcv_s12v3_omega_em_fafb_stats.txt).",
    .omega_catmaid_line(O))
  writeLines(lines, file.path("figures", "figure_3", "links", paste0(stem, "_stats.txt")))
  invisible(p)
}

#' Figure S11: the zoom on the terminal arbor holding sites 1-3, beside the
#' five-site gallery (cell_dcv_s12v3_omega_em_fafb, whose numbering it shares). Full-resolution mesh crop; NP-DCVs, CATMAID
#' omega profiles and docked DCVs; sites 1-3 ringed and numbered; key in the empty lower-right corner. `zoom_aspect` widens
#' the window to the slot (same height, 56 um).
build_omega_zoom <- function(stem = "cell_dcv_s11_omega_zoom_fafb", sites = 1:3, slot_in = 10 / 28 * PAGE_W, h_print = 2.3,
                             zoom_um = 56, zoom_aspect = 1) {
  O <- .omega_fig3_data(sites, zoom_um, zoom_aspect)
  NPC <- paper_col("primary_neurite"); win <- O$win; zs <- O$zs; st <- O$st; DV <- O$DV
  zm <- ggplot()
  for (r in O$roots) zm <- zm + nat.ggplot::geom_neuron(.v2_crop(.v2_ply(r), win), rotation_matrix = V2_ROT,
                                                         cols = c(paper_col("pale_grey"), paper_col("pale_grey")), alpha = 1)
  inz <- DV$X >= win$x[1] & DV$X <= win$x[2] & DV$Y >= win$y[1] & DV$Y <= win$y[2]
  LDIR <- c(`1` = 0, `2` = 180, `3` = 200)
  st$lx <- st$X + cos(LDIR[as.character(st$site)] * pi / 180) * 0.085 * zs; st$ly <- st$Y + sin(LDIR[as.character(st$site)] * pi / 180) * 0.085 * zs
  kx <- 1 - 0.60 / zoom_aspect   # key anchored in the lower-right corner whatever the window's aspect
  zm <- zm + geom_point(data = DV[inz, ], aes(X, Y), colour = NPC, size = 0.25, stroke = 0, shape = 16, alpha = 0.75) +
    geom_point(data = O$DK, aes(X, Y), shape = 21, size = 0.8, stroke = 0.3, colour = INK, fill = NA) +
    geom_point(data = O$OM, aes(X, Y), shape = 16, size = 1.4, stroke = 0, colour = INK) +
    annotate("point", x = I(kx), y = I(c(0.20, 0.13, 0.06)), shape = c(16, 16, 21), size = c(0.9, 1.4, 0.8), stroke = c(0, 0, 0.3),
             colour = c(NPC, INK, INK), fill = NA) +
    annotate("text", x = I(kx + 0.04 / zoom_aspect), y = I(c(0.20, 0.13, 0.06)), label = c("DCV", "omega (fusion) profile", "docked DCV"), hjust = 0,
             size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK) +
    geom_point(data = st, aes(X, Y), shape = 21, size = 3.0, stroke = 0.6, colour = INK, fill = NA) +
    geom_label(data = st, aes(lx, ly, label = site), size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK, fill = "white",
               label.size = 0, label.padding = unit(0.8, "pt")) +
    .v2_bar(win$x, NULL, y0 = win$y[1] + 0.04 * zs, um = 5) +
    coord_equal(xlim = win$x, ylim = win$y, expand = FALSE, clip = "on") + theme_void(base_family = "Helvetica") +
    theme(panel.border = element_rect(fill = NA, colour = INK, linewidth = 0.3), legend.position = "none",
          plot.margin = margin(1.5, 1.5, 1.5, 1.5, "pt"))
  save_panel(zm, stem, house_w(slot_in), h_print / 0.625 + 0.8, fig = "figure_3", h_main = h_print / 0.625, p_main = zm)
  lines <- c(paste("Date:", Sys.Date()), sprintf("Producer: R/figures/panels_omega_flywire_profile.R (build_omega_zoom; Figure S11, %.3f in slot; Figure 3j's zoom until 2026-11-19)", slot_in),
    sprintf("Neurons: %s (both left s-LNv_b carrying sites %s, FlyWire v783, frontal view as S11 / 3j).", paste(O$roots, collapse = ", "), paste(sites, collapse = ", ")),
    sprintf("Window: %.0f x %.0f um around the sites (full-resolution mesh crop); NP-DCVs in the window: %d (final FAFB NP table); sites ringed and numbered as in the five-site gallery; scale bar 5 um.",
            zoom_um * zoom_aspect, zoom_um, sum(inz)),
    .omega_catmaid_line(O))
  writeLines(lines, file.path("figures", "figure_3", "links", paste0(stem, "_stats.txt")))
  invisible(zm)
}

if (sys.nframe() == 0) {
  what <- commandArgs(TRUE); if (!length(what)) what <- "gallery"
  if ("site1" %in% what) build_omega_asb()
  if ("gallery" %in% what) build_omega_gallery()
  if ("fig3" %in% what) build_omega_fig3()
  if ("zoom" %in% what) build_omega_zoom()
}
