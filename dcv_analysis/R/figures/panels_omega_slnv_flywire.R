########################################################################
# #### S12 fusion EM, FlyWire route: s-LNv tags mapped FAFB14 ->       ####
#### FlyWire, omega profiles searched on the s-LNv membrane           ####
########################################################################
# Aim: map the CATMAID FAFB14 omega coordinates to FAFB14.1 / FlyWire, then find the omega profiles in the EM near them.
#
# Transform  every tag (59 omega, 18 docked of neuron 2006): FAFB14 nm (x*4, y*4, z*40) -> FlyWire nm by services.itanna.io
#   flywire_v1_inverse mip 4 (fafbseg::fafb2flywire's field); O2 script f3r_main_omega_flywire_em.py, job 08c7a40a ->
#   data/derived/presyn_exemplars/omega_fw/points_fw.csv (dx_nm, dy_nm, shift_nm2; identical to x_fw / y_fw of omega_slnv_points.csv).
# EM  FlyWire's FAFB14.1 image (gs://microns-seunglab/drosophila_v0/alignment/image_rechunked) returned blank tiles for all
#   539 crops, so the EM is fafb_v14_orig (4 nm) around the tag, 2 um, sections -3..+3
#   (O2 script f3r_main_omega_v14_warp.py, job 30560a74), and the FlyWire frame is reached by warping: the offset field on a
#   5 x 5 grid over each field and section (offset_grid.csv.gz) is interpolated bilinearly to every v14 pixel, and the FlyWire
#   v783 flat segmentation (16 nm, mask of the matched root; job 08c7a40a) is sampled at pixel + offset. The offset varies by a
#   median 172 / 93 nm (x / y) and up to 0.46 um across a 2 um field, which is why a single shift is not used. Moving the
#   tag into FlyWire and reading FlyWire EM is the same image as v14 at the tag, warped: the transform moves the image with
#   the point.
# Screen (automatic, proposes; the call is by eye). In each section: grey image smoothed (3 x 3 box twice); darkness =
#   mean of the 41 x 41 px ring minus the mean of the central 13 x 13 px (a 50 nm dense core is ~ 12 px); local maxima of
#   darkness >= DARK_MIN grey levels whose centre lies within MEM_NM of the s-LNv's warped membrane (mask edge) and within
#   SEARCH_UM of the tag, then round: the core (9 x 9 px) darker than at least 6 of 8 angular sectors at 44-68 nm by
#   >= ISO_MIN (score = 3rd-smallest sector contrast; a membrane band fails, a vesicle against the membrane passes). Up to 3
#   per tag (all sections, 60 nm apart), ranked by that score.
# Call (by eye, recorded in OMEGA_CALLS below): for each screened candidate, "omega" = a dense-core vesicle whose membrane is
#   continuous with the s-LNv plasma membrane, or an omega-shaped invagination holding a dense core, in >= 1 section;
#   "docked" = a dense core touching the membrane without an opening; "no" otherwise. Rank among omegas: 1 the pore (the
#   neck) is resolved in one section and the core is in the invagination; 2 the invagination is clear but the core faint;
#   3 suggestive only.
#
# Out data/derived/presyn_exemplars/omega_fw/omega_fw_candidates.csv, figures/exploratory/presyn_exemplars/links/cell_dcv_s12v3_omega_fw_contact_fafb
#   Rscript R/figures/panels_omega_slnv_flywire.R [screen|sheet|panel]
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")

FW_DIR <- "data/derived/presyn_exemplars/omega_fw"
FW_EM14 <- "data/cache/presyn_exemplars/omega_fw/em14"
FW_SEG <- "data/cache/presyn_exemplars/omega_fw/seg"
FW_FIG <- "exploratory/presyn_exemplars"
PX <- 4; FIELD_UM <- 2; NPX <- FIELD_UM * 1000 / PX; SEG_PX <- 16; NSEG <- FIELD_UM * 1000 / SEG_PX
DARK_MIN <- 18; ISO_MIN <- 20; MEM_NM <- 80; SEARCH_UM <- 1; MAX_PER_TAG <- 3

pts <- utils::read.csv(file.path(FW_DIR, "points_fw.csv"), colClasses = c(root_783 = "character", neuron = "character"))
offg <- utils::read.csv(gzfile(file.path(FW_DIR, "offset_grid.csv.gz")))
.tag <- function(r, dz) sprintf("%s_%d_%s_dz%+d", r$neuron, r$pic_no, r$kind, dz)
.png <- function(f) { m <- png::readPNG(f); if (length(dim(m)) == 3) m <- m[, , 1]; m }

#' the FlyWire v783 mask of the matched root warped onto the v14 crop's pixels (rows = y, cols = x)
warp_mask <- function(r, dz) {
  tg <- .tag(r, dz); o <- offg[offg$tag == tg, ]
  gv <- sort(unique(o$gx_nm)); DX <- matrix(NA, 5, 5); DY <- DX
  DX[cbind(match(o$gy_nm, gv), match(o$gx_nm, gv))] <- o$dx_nm; DY[cbind(match(o$gy_nm, gv), match(o$gx_nm, gv))] <- o$dy_nm
  u <- ((seq_len(NPX) - 0.5) - NPX / 2) * PX                    # pixel centre offset from the tag, nm
  bil <- function(M, x, y) {                                    # bilinear on the 5 x 5 lattice
    fx <- (x - gv[1]) / diff(gv)[1] + 1; fy <- (y - gv[1]) / diff(gv)[1] + 1
    fx <- pmin(pmax(fx, 1), 5 - 1e-9); fy <- pmin(pmax(fy, 1), 5 - 1e-9); i <- floor(fy); j <- floor(fx); a <- fx - j; b <- fy - i
    (1 - a) * (1 - b) * M[cbind(i, j)] + a * (1 - b) * M[cbind(i, j + 1)] + (1 - a) * b * M[cbind(i + 1, j)] + a * b * M[cbind(i + 1, j + 1)]
  }
  X <- rep(u, each = NPX); Y <- rep(u, times = NPX)             # column-major: X varies by column
  fwx <- r$x14_nm + X + bil(DX, X, Y); fwy <- r$y14_nm + Y + bil(DY, X, Y)
  sx <- round(r$x_fw2 / SEG_PX); sy <- round(r$y_fw2 / SEG_PX)  # the seg crop's voxel origin, as the fetch script
  ci <- floor(fwx / SEG_PX) - (sx - NSEG / 2) + 1; ri <- floor(fwy / SEG_PX) - (sy - NSEG / 2) + 1
  seg <- .png(file.path(FW_SEG, paste0(tg, ".png"))) > 0.5
  ok <- ci >= 1 & ci <= NSEG & ri >= 1 & ri <= NSEG
  m <- rep(FALSE, length(ci)); m[ok] <- seg[cbind(ri[ok], ci[ok])]
  matrix(m, NPX, NPX)                                           # [row = y, col = x]
}
.box <- function(M, k) {                                        # mean filter, k x k, integral image, edges clamped
  n <- nrow(M); h <- k %/% 2; I <- matrix(0, n + 1, n + 1); I[-1, -1] <- apply(apply(M, 2, cumsum), 1, cumsum) |> t()
  lo <- pmax(seq_len(n) - h, 1); hi <- pmin(seq_len(n) + h, n)
  (I[hi + 1, hi + 1] - I[lo, hi + 1] - I[hi + 1, lo] + I[lo, lo]) / outer(hi - lo + 1, hi - lo + 1)
}
.edge <- function(m) m & !(cbind(m[, -1], FALSE) & cbind(FALSE, m[, -ncol(m)]) & rbind(m[-1, ], FALSE) & rbind(FALSE, m[-nrow(m), ]))

screen_tag <- function(r) {
  out <- list()
  for (dz in -3:3) {
    tg <- .tag(r, dz); f <- file.path(FW_EM14, paste0(tg, ".png")); if (!file.exists(f)) next
    a <- .png(f) * 255; g <- .box(.box(a, 3), 3)
    inner <- .box(g, 13); outer41 <- .box(g, 41)
    ring <- (outer41 * 41^2 - inner * 13^2) / (41^2 - 13^2); dk <- ring - inner
    m <- warp_mask(r, dz); e <- which(.edge(m), arr.ind = TRUE); if (!nrow(e)) next
    # local maxima of darkness (9 x 9) above DARK_MIN, away from the crop edge
    mx <- dk >= DARK_MIN
    for (s in c(-4:4)) for (t in c(-4:4)) if (s || t) {
      sh <- matrix(-Inf, NPX, NPX); rr <- max(1, 1 + s):min(NPX, NPX + s); cc <- max(1, 1 + t):min(NPX, NPX + t)
      sh[rr - s, cc - t] <- dk[rr, cc]; mx <- mx & dk >= sh }
    w <- which(mx, arr.ind = TRUE); w <- w[w[, 1] > 25 & w[, 1] < NPX - 25 & w[, 2] > 25 & w[, 2] < NPX - 25, , drop = FALSE]
    if (!nrow(w)) next
    dtag <- sqrt((w[, 1] - NPX / 2)^2 + (w[, 2] - NPX / 2)^2) * PX
    dm <- apply(w, 1, function(p) min(sqrt((e[, 1] - p[1])^2 + (e[, 2] - p[2])^2))) * PX
    inside <- m[w]
    keep <- dtag <= SEARCH_UM * 1000 & dm <= MEM_NM & (inside | dm <= 30)
    if (!any(keep)) next
    w <- w[keep, , drop = FALSE]
    # Roundness: core (r <= 5 px) against 8 angular sectors at 11-17 px (44-68 nm); a membrane band is dark in the sectors
    # along it, a vesicle at the membrane in at most ~2 (the membrane side). score = 3rd-smallest sector contrast.
    th <- seq(0, 2 * pi, length.out = 9)[-9]; rad <- 11:17
    iso <- apply(w, 1, function(pp) {
      core <- mean(g[max(1, pp[1] - 4):min(NPX, pp[1] + 4), max(1, pp[2] - 4):min(NPX, pp[2] + 4)])
      sec <- vapply(th, function(t0) { tt <- t0 + seq(-0.35, 0.35, length.out = 5)
        rr <- pmin(NPX, pmax(1, round(pp[1] + outer(rad, sin(tt))))); cc <- pmin(NPX, pmax(1, round(pp[2] + outer(rad, cos(tt)))))
        mean(g[cbind(as.vector(rr), as.vector(cc))]) - core }, 0)
      sort(sec)[3] })
    out[[length(out) + 1]] <- data.frame(tag0 = .tag(r, 0), tag = tg, dz = dz, row = w[, 1], col = w[, 2],
                                         dark = dk[w], iso = iso, d_mem_nm = dm[keep], inside = inside[keep], d_tag_nm = dtag[keep])
  }
  if (!length(out)) return(NULL)
  o <- do.call(rbind, out) |> filter(iso >= ISO_MIN) |> arrange(desc(iso)); sel <- o[0, ]
  if (!nrow(o)) return(NULL)
  for (i in seq_len(nrow(o))) {                                 # 60 nm apart in xy, any section
    if (nrow(sel) && any(sqrt((sel$row - o$row[i])^2 + (sel$col - o$col[i])^2) * PX < 60)) next
    sel <- rbind(sel, o[i, ]); if (nrow(sel) == MAX_PER_TAG) break
  }
  sel$cand <- seq_len(nrow(sel)); sel
}

run_screen <- function() {
  om <- pts[pts$kind == "omega", ]
  res <- do.call(rbind, lapply(seq_len(nrow(om)), function(i) screen_tag(om[i, ])))
  utils::write.csv(res, file.path(FW_DIR, "omega_fw_candidates.csv"), row.names = FALSE)
  message(sprintf("screen: %d candidates on %d of %d omega tags", nrow(res), length(unique(res$tag0)), nrow(om)))
  invisible(res)
}

# ---- candidates from the DCV model's own detections (the proposer used in place of the image screen) -------------
# The image screen (run_screen) proposes mostly membrane corners. The objective proposer is the model: every detection of
# the matched root in data/fafb/fafb_783_cell_dcv_v2_detections.parquet (all detections, NP or not; FlyWire nm, largest
# section), within SEARCH_UM (3D) of the mapped tag and sections -3..+3, moved into the v14 crop by subtracting the
# interpolated FAFB14 -> FlyWire offset of its section (two fixed-point iterations), and kept when its centre lies within
# DET_MEM_NM of the s-LNv's warped membrane (a DCV of radius ~40 nm touching the membrane has its centre ~40-50 nm in).
DET_MEM_NM <- 70
.offset_at <- function(tg, x_rel, y_rel) {                     # offset (nm) at a point given relative to the v14 tag
  o <- offg[offg$tag == tg, ]; gv <- sort(unique(o$gx_nm))
  DX <- matrix(NA, 5, 5); DY <- DX; ij <- cbind(match(o$gy_nm, gv), match(o$gx_nm, gv)); DX[ij] <- o$dx_nm; DY[ij] <- o$dy_nm
  fx <- pmin(pmax((x_rel - gv[1]) / diff(gv)[1] + 1, 1), 5 - 1e-9); fy <- pmin(pmax((y_rel - gv[1]) / diff(gv)[1] + 1, 1), 5 - 1e-9)
  i <- floor(fy); j <- floor(fx); a <- fx - j; b <- fy - i
  f <- function(M) (1 - a) * (1 - b) * M[cbind(i, j)] + a * (1 - b) * M[cbind(i, j + 1)] + (1 - a) * b * M[cbind(i + 1, j)] + a * b * M[cbind(i + 1, j + 1)]
  c(f(DX), f(DY))
}
run_det_candidates <- function() {
  om <- pts[pts$kind == "omega", ]
  det <- arrow::open_dataset("data/fafb/fafb_783_cell_dcv_v2_detections.parquet") |>
    dplyr::filter(root_783 %in% unique(om$root_783)) |> dplyr::select(root_783, x, y, z, equiv_diam_px8, low_purity) |> dplyr::collect()
  out <- list()
  for (i in seq_len(nrow(om))) {
    r <- om[i, ]; d <- det[det$root_783 == r$root_783, ]
    d <- d[abs(d$z / 40 - r$z) <= 3 & sqrt((d$x - r$x_fw2)^2 + (d$y - r$y_fw2)^2 + (d$z - r$z * 40)^2) <= SEARCH_UM * 1000, ]
    if (!nrow(d)) next
    for (k in seq_len(nrow(d))) {
      dz <- as.integer(round(d$z[k] / 40 - r$z)); tg <- .tag(r, dz)
      xr <- d$x[k] - r$x_fw2; yr <- d$y[k] - r$y_fw2                # first guess: the tag's own offset
      for (it in 1:2) { o <- .offset_at(tg, xr, yr); xr <- d$x[k] - o[1] - r$x14_nm; yr <- d$y[k] - o[2] - r$y14_nm }
      col <- round(xr / PX + NPX / 2 + 0.5); row <- round(yr / PX + NPX / 2 + 0.5)
      if (col < 1 || col > NPX || row < 1 || row > NPX) next
      m <- warp_mask(r, dz); e <- which(.edge(m), arr.ind = TRUE); if (!nrow(e)) next
      dm <- min(sqrt((e[, 1] - row)^2 + (e[, 2] - col)^2)) * PX
      out[[length(out) + 1]] <- data.frame(tag0 = .tag(r, 0), tag = tg, dz = dz, row = row, col = col, d_mem_nm = dm, inside = m[row, col],
                                           d_tag_nm = sqrt(xr^2 + yr^2), diam_nm = d$equiv_diam_px8[k] * 8, low_purity = d$low_purity[k],
                                           x_fw = d$x[k], y_fw = d$y[k], z_fw = d$z[k])
    }
  }
  res <- do.call(rbind, out); res <- res[res$d_mem_nm <= DET_MEM_NM, ] |> arrange(tag0, d_mem_nm)
  res <- res |> group_by(tag0) |> mutate(cand = row_number()) |> ungroup() |> as.data.frame()
  utils::write.csv(res, file.path(FW_DIR, "omega_fw_det_candidates.csv"), row.names = FALSE)
  message(sprintf("detections at the membrane: %d on %d of %d omega tags (max per tag %d)", nrow(res), length(unique(res$tag0)),
                  nrow(om), max(table(res$tag0))))
  invisible(res)
}

# ---- contact sheet: one row per omega tag --------------------------------------------------------------------------
CROP_NM <- 500
.ras <- function(a, lo = 0.01, hi = 0.995) { q <- stats::quantile(a, c(lo, hi)); a[] <- pmin(1, pmax(0, (a - q[1]) / (q[2] - q[1]))); grDevices::as.raster(a) }
.edge_df <- function(m, r0 = 1, c0 = 1) { w <- which(.edge(m), arr.ind = TRUE); data.frame(x = w[, 2] + c0 - 1, y = -(w[, 1] + r0 - 1)) }
.lab <- function(txt) annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, label = txt, label.size = 0, label.r = unit(0, "pt"),
                               label.padding = unit(1, "pt"), fill = "black", colour = "white", size = pt_size(HOUSE_PT$dense), family = "Helvetica")
tile_overview <- function(r, cand) {
  a <- .png(file.path(FW_EM14, paste0(.tag(r, 0), ".png"))); m <- warp_mask(r, 0)
  g <- ggplot() + annotation_raster(.ras(a), 0.5, NPX + 0.5, -NPX - 0.5, -0.5) +
    geom_point(data = .edge_df(m), aes(x, y), colour = paper_col("dcv_em"), size = 0.05, stroke = 0, alpha = 0.6) +
    annotate("point", x = NPX / 2, y = -NPX / 2, shape = 3, size = 2, stroke = 0.6, colour = "#00B4FF") +
    annotate("path", x = NPX / 2 + 250 * cos(seq(0, 2 * pi, length.out = 100)), y = -NPX / 2 + 250 * sin(seq(0, 2 * pi, length.out = 100)),
             colour = "#00B4FF", linewidth = 0.2, linetype = "dotted")
  if (!is.null(cand) && nrow(cand)) g <- g + geom_text(data = cand, aes(col + 14, -row + 14, label = cand), colour = "#00B4FF",
                                                       size = pt_size(HOUSE_PT$text), family = "Helvetica", fontface = "bold")
  g + .lab(sprintf("%s p%d %s (section %d)", r$neuron, r$pic_no, r$quality, r$z)) +
    coord_equal(xlim = c(0.5, NPX + 0.5), ylim = c(-NPX - 0.5, -0.5), expand = FALSE) + theme_void()
}
tile_cand <- function(r, c1) {
  h <- CROP_NM / PX / 2; a <- .png(file.path(FW_EM14, paste0(c1$tag, ".png"))); m <- warp_mask(r, c1$dz)
  rr <- max(1, c1$row - h):min(NPX, c1$row + h - 1); cc <- max(1, c1$col - h):min(NPX, c1$col + h - 1)
  ggplot() + annotation_raster(.ras(a[rr, cc]), min(cc) - 0.5, max(cc) + 0.5, -max(rr) - 0.5, -min(rr) + 0.5) +
    geom_point(data = .edge_df(m[rr, cc, drop = FALSE], min(rr), min(cc)), aes(x, y), colour = paper_col("dcv_em"), size = 0.1, stroke = 0, alpha = 0.5) +
    annotate("segment", x = c1$col + 22, xend = c1$col + 13, y = -c1$row - 22, yend = -c1$row - 13, colour = "#00B4FF", linewidth = 0.4,
             arrow = grid::arrow(length = unit(2, "pt"))) +
    .lab(if (isTRUE(c1$iso > 0)) sprintf("%d  dz%+d  round %.0f  %.0f nm", c1$cand, c1$dz, c1$iso, c1$d_mem_nm) else
           sprintf("%d  dz%+d  %.0f nm to membrane", c1$cand, c1$dz, c1$d_mem_nm)) +
    # fixed square window around the candidate (blank where it runs past the fetched field), so every tile has one scale
    coord_equal(xlim = c(c1$col - h - 0.5, c1$col + h - 0.5), ylim = c(-c1$row - h + 0.5, -c1$row + h + 0.5), expand = FALSE) + theme_void()
}
tile_none <- function() ggplot() + annotate("text", x = 0, y = 0, label = "none found", size = pt_size(HOUSE_PT$text), family = "Helvetica",
                                            colour = "grey40") + theme_void()
contact_rows <- function(om, cands) lapply(seq_len(nrow(om)), function(i) {
  r <- om[i, ]; cd <- cands[cands$tag0 == .tag(r, 0), , drop = FALSE]
  tl <- c(list(tile_overview(r, cd)), lapply(seq_len(MAX_PER_TAG), function(k) if (k <= nrow(cd)) tile_cand(r, cd[k, ]) else tile_none()))
  wrap_plots(tl, nrow = 1)
})
build_sheet <- function(per_page = 12, stem = "cell_dcv_s12v3_omega_fw_contact_fafb") {
  om <- pts[pts$kind == "omega", ] |> arrange(neuron, pic_no)
  cands <- utils::read.csv(file.path(FW_DIR, "omega_fw_candidates.csv"))
  pages <- split(seq_len(nrow(om)), ceiling(seq_len(nrow(om)) / per_page))
  for (k in seq_along(pages)) {
    rows <- contact_rows(om[pages[[k]], ], cands)
    p <- wrap_plots(rows, ncol = 1) + plot_annotation(
      title = sprintf("s-LNv omega tags, FlyWire-registered s-LNv membrane (orange) and screened dense cores at it, page %d of %d", k, length(pages)),
      subtitle = paste("Left: FAFB v14 (4 nm) 2 um around the tag (cyan cross; dotted, 1 um search radius), annotated section, the matched",
        "s-LNv's FlyWire v783 segmentation warped into v14 (orange). Right: up to 3 screened candidates (dark core <= 80 nm from that",
        "membrane, <= 1 um from the tag, any section -3..+3), 500 nm crops, arrow at the candidate. The call is by eye (section 9)."),
      theme = theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold", family = "Helvetica"),
                    plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text), family = "Helvetica")))
    nm <- sprintf("%s_p%d", stem, k); hh <- length(pages[[k]]) * 1.1 / 0.625
    save_panel(p, nm, 4 * 1.1 / 0.625, hh + 0.8, fig = FW_FIG, h_main = hh)
  }
}

# ---- the by-eye calls on the detection candidates (omega_fw_det_candidates.csv) ------------------------------------
# Judged on 480 nm crops of sections dz-1..dz+1 around each candidate (all 40), and for the four best on 5 sections and
# 280 / 800 nm crops with the warped s-LNv outline. Classes, ranked: A = omega -- a vesicle-sized omega-shaped pocket
# continuous with the s-LNv plasma membrane at the DCV's position, the dense core at the membrane in the adjacent section;
# B = docked-like -- the DCV touches the s-LNv membrane, no opening seen in any section; C = near the membrane but separated
# by cytoplasm, or on a membrane that is not the s-LNv's (outline misregistered) -- not an omega. Within a class: by d_mem.
OMEGA_CALLS <- data.frame(
  t0   = c("2006_15", "1861_7", "1926_3", "1964_12"),
  cand = c(1L, 1L, 1L, 2L),
  call = c("A", "B", "B", "B"),
  note = c("dz0: ~100 nm DCV against the s-LNv membrane; dz+1: omega pocket of the same size at that position, open to the outside",
           "dz0: DCV on the membrane, membrane dimpled beneath it; no opening",
           "dz0/dz+1: DCV on the membrane with a short stalk; no opening",
           "dz+1: DCV on the membrane; warped outline ~40 nm off here"))
FIG_PICK <- list(t0 = "2006_15", cand = 1L, em_dz = 1L, core_dz = 0L)   # the panel's site: neuron 2006, picture 15

calls_table <- function() {
  dc <- utils::read.csv(file.path(FW_DIR, "omega_fw_det_candidates.csv"))
  dc$t0 <- sub("_omega_dz\\+0$", "", dc$tag0)
  dc <- merge(dc, OMEGA_CALLS, by = c("t0", "cand"), all.x = TRUE)
  dc$call[is.na(dc$call)] <- "C"; dc$note[is.na(dc$note)] <- ""
  dc <- dc[order(dc$t0, dc$call, dc$d_mem_nm), ]
  dc$rank_in_tag <- stats::ave(seq_len(nrow(dc)), dc$t0, FUN = seq_along)
  utils::write.csv(dc, file.path(FW_DIR, "omega_fw_calls.csv"), row.names = FALSE)
  dc
}

build_det_sheet <- function(per_page = 15, stem = "cell_dcv_s12v3_omega_fw_det_contact_fafb") {
  om <- pts[pts$kind == "omega", ] |> arrange(neuron, pic_no); om$t0 <- paste0(om$neuron, "_", om$pic_no)
  dc <- calls_table()
  # rank tags: best call, then nearest to the membrane; tags with no candidate last
  best <- dc |> group_by(t0) |> summarise(b = min(match(call, c("A", "B", "C"))), d = min(d_mem_nm), .groups = "drop")
  om <- om |> left_join(best, by = "t0") |> arrange(is.na(b), b, d, neuron, pic_no)
  cand_tile <- function(r, c1) {
    t <- tile_cand(r, data.frame(tag = c1$tag, dz = c1$dz, row = c1$row, col = c1$col, cand = c1$rank_in_tag, iso = 0, d_mem_nm = c1$d_mem_nm))
    t + annotate("label", x = Inf, y = -Inf, hjust = 1, vjust = 0, label = c1$call, label.size = 0, label.r = unit(0, "pt"),
                 fill = c(A = "#00B4FF", B = "grey35", C = "grey70")[c1$call], colour = "white", size = pt_size(HOUSE_PT$text),
                 family = "Helvetica", fontface = "bold")
  }
  rows <- lapply(seq_len(nrow(om)), function(i) {
    r <- om[i, ]; cd <- dc[dc$t0 == r$t0, , drop = FALSE]
    tl <- c(list(tile_overview(r, if (nrow(cd)) transform(cd, cand = rank_in_tag) else NULL)),
            lapply(1:3, function(k) if (k <= nrow(cd)) cand_tile(r, cd[k, ]) else tile_none()))
    wrap_plots(tl, nrow = 1)
  })
  pages <- split(seq_along(rows), ceiling(seq_along(rows) / per_page))
  for (k in seq_along(pages)) {
    p <- wrap_plots(rows[pages[[k]]], ncol = 1) + plot_annotation(
      title = sprintf("s-LNv omega tags mapped to FlyWire: the model's DCV detections on the tagged s-LNv's membrane, page %d of %d", k, length(pages)),
      subtitle = paste("One row per tag, best call first. Left: FAFB v14 4 nm, 2 um around the tag (cyan cross; dotted, 1 um), annotated section;",
        "orange, the matched s-LNv's FlyWire v783 segmentation warped into v14. Right: up to 3 detections of that neuron within 1 um and",
        "3 sections of the tag whose centre is <= 70 nm from its membrane, 500 nm, arrow at the detection, in its own section. Call (by eye):",
        "A omega pocket continuous with the membrane, B DCV touching the membrane without an opening, C not at the s-LNv membrane."),
      theme = theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold", family = "Helvetica"),
                    plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text), family = "Helvetica")))
    hh <- length(pages[[k]]) * 1.1 / 0.625
    save_panel(p, sprintf("%s_p%d", stem, k), 4 * 1.1 / 0.625, hh + 0.9, fig = FW_FIG, h_main = hh)
  }
  n_tag <- length(unique(dc$t0))
  writeLines(c(paste("Date:", Sys.Date()), "Producer: R/figures/panels_omega_slnv_flywire.R (build_det_sheet)",
    sprintf("omega tags: %d; with >= 1 detection on the s-LNv membrane: %d; none found: %d", nrow(om), n_tag, nrow(om) - n_tag),
    sprintf("detections on the membrane: %d; calls A %d, B %d, C %d", nrow(dc), sum(dc$call == "A"), sum(dc$call == "B"), sum(dc$call == "C")),
    sprintf("  %s cand %d: %s -- %s", OMEGA_CALLS$t0, OMEGA_CALLS$cand, OMEGA_CALLS$call, OMEGA_CALLS$note)),
    file.path("figures", FW_FIG, "links", paste0(stem, "_stats.txt")))
}

# ---- exploratory build of cell_dcv_s12v3_omega_em_fafb (6/12 of PAGE_W) ----------------------------------------
# S12d shows the located omega (R/figures/panels_omega_flywire_profile.R owns cell_dcv_s12v3_omega_em_fafb).
# This build is kept under its own stem so it can never overwrite that panel.
build_panel <- function(stem = "cell_dcv_s12v3_omega_em_ours_fafb") {
  source("R/figures/panels_presyn_exemplars.R")                     # arbor helpers and band colours (its runner is guarded)
  suppressPackageStartupMessages({ library(nat); library(nat.ggplot); library(data.table) })
  dc <- calls_table(); c1 <- dc[dc$t0 == FIG_PICK$t0 & dc$cand == FIG_PICK$cand, ]; stopifnot(nrow(c1) == 1, c1$call == "A")
  r <- pts[pts$kind == "omega" & paste0(pts$neuron, "_", pts$pic_no) == FIG_PICK$t0, ]; id <- r$root_783
  # ---- arbor (same data and view as cell_dcv_s12v3_exemplar_slnv_fafb)
  d <- fread(file.path(V2_IN, "presyn_exemplar_dcv.csv.gz"), colClasses = list(character = "root_783"))[root_783 == id]
  pre <- fread(file.path(V2_IN, "presyn_exemplar_pre.csv.gz"), colClasses = list(character = "root_783"))[root_783 == id]
  om <- fread(file.path(V2_IN, "presyn_exemplar_omega.csv"), colClasses = list(character = "root_783"))[root_783 == id]
  stopifnot(nrow(d) > 0, nrow(om) > 0)
  d <- cbind(d, .v2_rot(d$x, d$y, d$z)); d$bandl <- factor(V2_BANDS[d$band], V2_BANDS)
  pre <- cbind(pre, .v2_rot(pre$x, pre$y, pre$z)); om <- cbind(om, .v2_rot(om$x, om$y, om$z))
  site <- .v2_rot(c1$x_fw, c1$y_fw, c1$z_fw)
  m <- .v2_mesh_dec(id); mv <- .v2_rot(m$vb[1, ], m$vb[2, ], m$vb[3, ])
  xr <- range(mv$X); yr <- range(mv$Y); span <- max(diff(xr), diff(yr))
  # ---- EM: the omega section (em_dz) large, the core section (core_dz) small; 400 nm fields centred between the two
  H <- 50; rc <- c(c1$row - 5, c1$col - 8)                      # field centre (px), nudged onto the pocket, judged by eye
  em_tile <- function(dz) {
    tg <- .tag(r, dz); a <- .png(file.path(FW_EM14, paste0(tg, ".png")))[(rc[1] - H + 1):(rc[1] + H), (rc[2] - H + 1):(rc[2] + H)]
    mk <- warp_mask(r, dz)[(rc[1] - H + 1):(rc[1] + H), (rc[2] - H + 1):(rc[2] + H)]
    list(ras = .ras(a, 0.005, 0.995), edge = which(.edge(mk), arr.ind = TRUE))
  }
  big <- em_tile(FIG_PICK$em_dz); small <- em_tile(FIG_PICK$core_dz)
  # inset placement in arbor coordinates (nm): right of the arbor
  S <- 0.56 * span; x0 <- xr[2] + 0.08 * span; y1 <- yr[2]; s2 <- 0.30 * span
  px2 <- function(e, x0, y1, S) data.frame(x = x0 + (e[, 2] - 0.5) / (2 * H) * S, y = y1 - (e[, 1] - 0.5) / (2 * H) * S)
  PORE <- c(row = 137, col = 104)                             # the pocket's neck in the em_dz section, crop px (by eye on a px grid)
  pore <- c(row = PORE[["row"]] - (rc[1] - H), col = PORE[["col"]] - (rc[2] - H))
  P <- data.frame(x = x0 + (pore[["col"]] - 0.5) / (2 * H) * S, y = y1 - (pore[["row"]] - 0.5) / (2 * H) * S)
  bar <- 200 / (2 * H * PX) * S
  ys2 <- y1 - S - 0.06 * span                                   # small inset's top
  # pore in FlyWire nm and voxels: v14 px -> nm -> + offset of that section
  prow <- PORE[["row"]]; pcol <- PORE[["col"]]; xrel <- (pcol - 0.5 - NPX / 2) * PX; yrel <- (prow - 0.5 - NPX / 2) * PX
  off <- .offset_at(.tag(r, FIG_PICK$em_dz), xrel, yrel)
  pfw <- c(r$x14_nm + xrel + off[1], r$y14_nm + yrel + off[2], (r$z + FIG_PICK$em_dz) * 40)
  p <- ggplot() +
    nat.ggplot::geom_neuron(m, rotation_matrix = V2_ROT, cols = c(paper_col("mid_grey"), paper_col("mid_grey")), alpha = 1) +
    geom_point(data = d[band == "extra"], aes(X, Y, colour = bandl), size = 0.4, stroke = 0, shape = 16) +
    geom_point(data = d[band == "peri"], aes(X, Y, colour = bandl), size = 0.4, stroke = 0, shape = 16) +
    geom_point(data = pre, aes(X, Y), colour = paper_col("presynapse"), size = 0.36, stroke = 0, shape = 16) +
    geom_point(data = d[band == "az"], aes(X, Y, colour = bandl), size = 0.44, stroke = 0, shape = 16) +
    geom_point(data = om, aes(X, Y), shape = 23, fill = "white", colour = INK, size = 1.4, stroke = 0.4) +
    scale_colour_manual(values = V2_BAND_COL, drop = FALSE, guide = "none") +
    # the chosen site, its leader to the EM
    annotate("point", x = site$X, y = site$Y, shape = 23, fill = "#00B4FF", colour = INK, size = 2.2, stroke = 0.5) +
    annotate("segment", x = site$X, y = site$Y, xend = x0, yend = y1 - S / 2, colour = INK, linewidth = 0.3) +
    # large EM inset: the omega section
    annotation_raster(big$ras, x0, x0 + S, y1 - S, y1) +
    geom_point(data = px2(big$edge, x0, y1, S), aes(x, y), colour = paper_col("dcv_em"), size = 0.16, stroke = 0, alpha = 0.55) +
    annotate("rect", xmin = x0, xmax = x0 + S, ymin = y1 - S, ymax = y1, fill = NA, colour = INK, linewidth = 0.3) +
    annotate("segment", x = P$x - 0.16 * S, y = P$y - 0.16 * S, xend = P$x - 0.03 * S, yend = P$y - 0.03 * S, colour = "white",
             linewidth = 0.6, arrow = grid::arrow(length = unit(3, "pt"), type = "closed")) +
    annotate("segment", x = x0 + S - 0.05 * S - bar, xend = x0 + S - 0.05 * S, y = y1 - S + 0.06 * S, yend = y1 - S + 0.06 * S,
             colour = "white", linewidth = 0.8, lineend = "butt") +
    annotate("label", x = x0 + S - 0.05 * S - bar / 2, y = y1 - S + 0.09 * S, label = "200 nm", hjust = 0.5, vjust = 0, label.size = 0, label.r = unit(0, "pt"), label.padding = unit(1, "pt"), fill = "black", colour = "white", size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    annotate("label", x = x0 + 0.02 * S, y = y1 - 0.02 * S, label = sprintf("section %d", r$z + FIG_PICK$em_dz), hjust = 0, vjust = 1, label.size = 0, label.r = unit(0, "pt"), label.padding = unit(1, "pt"), fill = "black", colour = "white", size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    # small inset: the adjacent section with the dense core at the membrane
    annotation_raster(small$ras, x0, x0 + s2, ys2 - s2, ys2) +
    geom_point(data = px2(small$edge, x0, ys2, s2), aes(x, y), colour = paper_col("dcv_em"), size = 0.12, stroke = 0, alpha = 0.55) +
    annotate("rect", xmin = x0, xmax = x0 + s2, ymin = ys2 - s2, ymax = ys2, fill = NA, colour = INK, linewidth = 0.3) +
    annotate("label", x = x0 + 0.03 * s2, y = ys2 - 0.03 * s2, label = sprintf("section %d", r$z + FIG_PICK$core_dz), hjust = 0, vjust = 1, label.size = 0, label.r = unit(0, "pt"), label.padding = unit(1, "pt"), fill = "black", colour = "white", size = pt_size(HOUSE_PT$dense), family = "Helvetica") +
    annotate("text", x = x0 + s2 + 0.03 * span, y = ys2, hjust = 0, vjust = 1, lineheight = 0.95, size = pt_size(HOUSE_PT$text),
             family = "Helvetica", colour = INK,
             label = paste0("omega profile\nlocated by us\nwithin an\nannotated fusion\nbouton (Hofbauer\net al. 2024 tag)")) +
    annotate("text", x = x0, y = ys2 - s2 - 0.03 * span, hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$text), family = "Helvetica",
             colour = INK, label = sprintf("FlyWire %.0f, %.0f, %.0f nm", pfw[1], pfw[2], pfw[3])) +
    annotate("text", x = xr[1], y = yr[2] + 0.05 * span, label = "s-LNv", hjust = 0, vjust = 0, size = pt_size(HOUSE_PT$title),
             family = "Helvetica", fontface = "bold") +
    .v2_bar(xr + c(-0.04, 0.04) * span, NULL, y0 = yr[1] - 0.06 * span, um = 20) +
    coord_equal(xlim = c(xr[1] - 0.04 * span, x0 + S + 0.02 * span), ylim = c(min(yr[1] - 0.1 * span, ys2 - s2 - 0.09 * span), yr[2] + 0.12 * span),
                expand = FALSE, clip = "off") +
    theme_void(base_family = "Helvetica") + theme(legend.position = "none") +
    labs(title = "An omega profile on an s-LNv bouton tagged for fusion",
         subtitle = paste("FAFB, s-LNv", id, "(CATMAID 2006), NP-DCVs by band and annotated fusion tags (diamonds) as in the exemplar.",
           "Blue diamond: tag of picture 15, mapped FAFB14 -> FlyWire (flywire_v1_inverse). Insets: FAFB v14 4 nm EM, the s-LNv outline",
           "(FlyWire v783 segmentation warped into v14) faint orange; large, an omega-shaped pocket continuous with the s-LNv plasma",
           "membrane (arrow: its neck); small, the adjacent section, a dense-core vesicle at the same place against the membrane.",
           "The profile was found by us on the tagged bouton; the annotators' own vesicle is not known."))
  save_panel(p, stem, house_w(6 / 12 * PAGE_W), 2.15 / 0.625 + 1.0, fig = FW_FIG, h_main = 2.15 / 0.625)
  writeLines(c(paste("Date:", Sys.Date()), "Producer: R/figures/panels_omega_slnv_flywire.R (build_panel)",
    "omega profile located by us within an annotated fusion bouton (Hofbauer et al. 2024 tag); NOT the annotators' marked vesicle.",
    sprintf("Tag: CATMAID neuron %s picture %d (%s, %s), FAFB14 CATMAID px (%d, %d), section %d; mapped to FlyWire by services.itanna.io flywire_v1_inverse mip 4: (%.0f, %.0f, %.0f) nm, shift %.0f nm",
            r$neuron, r$pic_no, r$quality, r$location, r$x, r$y, r$z, r$x_fw2, r$y_fw2, r$z * 40, r$shift_nm2),
    sprintf("Root %s (s-LNv). Omega profile: section %d (pocket; neck at the arrow) and section %d (dense core at the membrane).", id, r$z + FIG_PICK$em_dz, r$z + FIG_PICK$core_dz),
    sprintf("Neck position, FlyWire nm: (%.0f, %.0f, %.0f); FlyWire voxels (4, 4, 40 nm): (%.0f, %.0f, %.0f)", pfw[1], pfw[2], pfw[3], pfw[1] / 4, pfw[2] / 4, pfw[3] / 40),
    sprintf("Dense core (model detection, low_purity %s, equivalent diameter %.0f nm): FlyWire (%.0f, %.0f, %.0f) nm; %.0f nm from the warped s-LNv membrane; %.0f nm from the mapped tag",
            c1$low_purity, c1$diam_nm, c1$x_fw, c1$y_fw, c1$z_fw, c1$d_mem_nm, c1$d_tag_nm),
    "EM: precomputed://gs://neuroglancer-fafb-data/fafb_v14/fafb_v14_orig mip 0 (4 nm). FlyWire's own FAFB14.1 image (microns-seunglab image_rechunked) read blank on O2 (job 08c7a40a), so v14 is shown and the FlyWire frame reached by warping (offset field, 5 x 5 grid per field).",
    "Choice: the only class-A call among 40 detections on the s-LNv membrane at 26 of 59 tags (contact sheet cell_dcv_s12v3_omega_fw_det_contact_fafb_p*); by eye; ASB to confirm.",
    sprintf("Fields: 400 nm (large) and 400 nm (small); scale bar 200 nm.")),
    file.path("figures", FW_FIG, "links", paste0(stem, "_stats.txt")))
  invisible(p)
}

if (sys.nframe() == 0) {
  what <- commandArgs(TRUE); if (!length(what)) what <- "screen"
  if ("screen" %in% what) run_screen()
  if ("det" %in% what) run_det_candidates()
  if ("sheet" %in% what) build_det_sheet()
  if ("panel" %in% what) build_panel()
}
