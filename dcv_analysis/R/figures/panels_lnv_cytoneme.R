# Draft panels for the LNv cytoneme question (Meet Zandawala, on Figure S11g).
# Placement is the figure 3 coordinator's and ASB's call; nothing here is drawn on a page yet.
#
# Stems (coordinator, 2026-11-09: a 6/12-wide s-LNv_b soma zoom with the control comparison in its stats; the
# coordinator's note said _fafb, but the mesh and detections are BANC, so the stems end _banc):
#   cell_dcv_s12v3_slnv_soma_processes_banc  one s-LNv_b soma (720575941505232578, left), BANC mesh within 10 um of the
#                                        soma surface, gray; whole-cell NP-DCVs more than 1 um outside the soma
#                                        surface (sphere of the measured soma volume), amber; NP-DCVs in the soma,
#                                        dark gray. Scale bar 2 um. (The shell's thin-process assignment covers only
#                                        1-3 um, so coloring by it would light DCVs that project onto the soma body.)
#   cell_dcv_s12v3_slnv_soma_share_banc      (optional companion) per neuron, the share of NP-DCVs 1-3 um outside the soma that sit in thin
#                                        processes: s-LNv, l-LNv, and LNv-sized controls from DCV-rich and DCV-poor
#                                        cell types; bars, medians; Mann-Whitney against DCV-rich controls in the sidecar.
#   cell_dcv_s12v3_slnv_process_em_fafb      FAFB EM of one s-LNv process per hemisphere where it leaves the soma (views
#                                        chosen by Meet Zandawala in FlyWire, 2026-11-09), s-LNv outlined (v783 segmentation), our
#                                        whole-cell detections circled; every circled detection is NP (fig3final flags).
#                                        Crops from python/em_panels/fetch_slnv_process_em.py into data/cache/slnv_em/.
# Inputs: data/derived/presynapse/lnv_cytoneme_processes.csv, data/derived/presynapse/lnv_cytoneme_points_exemplar.csv.gz
#         (both from R/analysis/lnv_cytoneme_shell.R), data/banc/banc_888_nuclei.csv.gz, the exemplar's BANC mesh
#         (bancr, cached under data/cache_banc_mesh/, .rds is gitignored).
#
# Run: source("R/startup/load_light.R"); source("R/figures/panels_lnv_cytoneme.R"); build_lnv_cytoneme_panels()

CYT_EXEMPLAR <- "720575941505232578"

# The exemplar's NUCLEUS mesh (ASB 2026-11-09, "12e needs the nuclear mesh"; added by the figure 3 coordinator).
# Nucleus id from data/banc/banc_888_nuclei.csv.gz on the root id; mesh from the public BANC nucleus segmentation
# (precomputed://gs://lee-lab_brain-and-nerve-cord-fly-connectome/nuclei/seg_v1), fetched on O2 by
# python/em_panels/fetch_banc_nucleus_mesh.py into data/cache_banc_mesh/nucleus_<id>.ply (GCS is not reachable from the
# laptop sandbox). No fallback shape: a missing mesh stops the build.
CYT_NUC_SEG <- "precomputed://gs://lee-lab_brain-and-nerve-cord-fly-connectome/nuclei/seg_v1"
.cyt_nucleus <- function(id = CYT_EXEMPLAR) {
  nu <- read.csv("data/banc/banc_888_nuclei.csv.gz", colClasses = c(pt_root_id = "character", nucleus_id = "character"))
  nid <- nu$nucleus_id[nu$pt_root_id == id & nu$n_nuclei_on_root == 1]
  stopifnot(length(nid) == 1)
  f <- file.path("data/cache_banc_mesh", paste0("nucleus_", nid, ".ply"))
  if (!file.exists(f)) stop(".cyt_nucleus: ", f, " ABSENT -- run python/em_panels/fetch_banc_nucleus_mesh.py on O2 (",
                            CYT_NUC_SEG, ") and copy it here")
  L <- readLines(f, warn = FALSE); h <- which(L == "end_header")   # trimesh writes no final newline
  nv <- as.integer(sub("element vertex ", "", grep("^element vertex", L[1:h], value = TRUE)))
  nf <- as.integer(sub("element face ", "", grep("^element face", L[1:h], value = TRUE)))
  vb <- as.matrix(utils::read.table(text = L[h + seq_len(nv)]))                        # nm, BANC space
  it <- as.matrix(utils::read.table(text = L[h + nv + seq_len(nf)]))[, 2:4] + 1L       # ASCII PLY is 0-based
  stopifnot(nrow(vb) == nv, all(it <= nv))
  list(nucleus_id = nid, vb = vb, it = it, file = f)
}

panel_lnv_cytoneme_exemplar <- function(id = CYT_EXEMPLAR) {
  dir.create("data/cache_banc_mesh", showWarnings = FALSE)
  f <- file.path("data/cache_banc_mesh", paste0(id, ".rds"))
  if (!file.exists(f)) saveRDS(bancr::banc_read_neuron_meshes(id), f)
  m <- readRDS(f); if (inherits(m, "neuronlist")) m <- m[[1]]
  nu <- read.csv("data/banc/banc_888_nuclei.csv.gz", colClasses = c(pt_root_id = "character"))
  ctr <- as.numeric(nu[nu$pt_root_id == id & nu$n_nuclei_on_root == 1, c("x_nm", "y_nm", "z_nm")])
  pr <- read.csv("data/derived/presynapse/lnv_cytoneme_processes.csv", colClasses = c(root_id = "character"))
  R <- pr$soma_r_um[pr$root_id == id]
  stopifnot(length(ctr) == 3, length(R) == 1)
  v <- sweep(t(m$vb[1:3, ]), 2, ctr) / 1000                      # um, nucleus at the origin
  d <- sqrt(rowSums(v^2)); tri <- t(m$it)
  keep <- which(rowSums(matrix(d[tri] < R + 10, ncol = 3)) == 3)
  # project onto y-z (the view in which the filaments leave the soma side by side), faces drawn back to front
  depth <- rowMeans(matrix(v[tri[keep, ], 1], ncol = 3)); keep <- keep[order(depth)]
  poly <- data.frame(g = rep(seq_along(keep), each = 3), x = v[t(tri[keep, ]), 2], y = v[t(tri[keep, ]), 3])
  p <- read.csv("data/derived/presynapse/lnv_cytoneme_points_exemplar.csv.gz")
  p <- data.frame(x = p$dy_nm / 1000, y = p$dz_nm / 1000, thin = p$d_minus_r_um > 1)
  p <- p[order(p$thin), ]
  xr <- range(poly$x); yr <- range(poly$y)
  bar <- data.frame(x = xr[2] - 2.4, xend = xr[2] - 0.4, y = yr[1] + 0.3)
  # nucleus, same frame and y-z projection; flat in the 3a nucleus colour, above the soma, below every mark
  nuc <- .cyt_nucleus(id); nvv <- sweep(nuc$vb, 2, ctr) / 1000
  npoly <- data.frame(g = rep(seq_len(nrow(nuc$it)), each = 3), x = nvv[t(nuc$it), 2], y = nvv[t(nuc$it), 3])
  nlab <- data.frame(x = mean(range(nvv[, 2])), y = mean(range(nvv[, 3])))
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = poly, ggplot2::aes(x, y, group = g), fill = house_col("context"),
                          colour = house_col("context"), linewidth = 0.02) +
    ggplot2::geom_polygon(data = npoly, ggplot2::aes(x, y, group = g), fill = paper_col("nucleus"),
                          colour = paper_col("nucleus"), linewidth = 0.02) +
    ggplot2::geom_point(data = p[!p$thin, ], ggplot2::aes(x, y), colour = house_col("mark_dark"), size = 0.12, alpha = 0.5) +
    ggplot2::geom_point(data = p[p$thin, ], ggplot2::aes(x, y), colour = paper_col("dcv_em"), size = 0.45) +
    ggplot2::geom_segment(data = bar, ggplot2::aes(x, y, xend = xend, yend = y), linewidth = 0.6, colour = house_col("ink")) +
    ggplot2::annotate("text", x = mean(c(bar$x, bar$xend)), y = bar$y, label = "2 µm", vjust = -0.6,
                      size = pt_size(6), colour = house_col("ink")) +
    ggplot2::geom_text(data = nlab, ggplot2::aes(x, y), label = "nucleus", size = pt_size(6), colour = "white") +
    ggplot2::coord_equal() + theme_house() + ggplot2::theme_void()
}

panel_lnv_cytoneme_share <- function() {
  pr <- read.csv("data/derived/presynapse/lnv_cytoneme_processes.csv", colClasses = c(root_id = "character"))
  pr <- pr[pr$group %in% c("s-LNv", "l-LNv", "dcv_rich", "dcv_poor"), ]
  lab <- c(`s-LNv` = "s-LNv", `l-LNv` = "l-LNv", dcv_rich = "DCV-rich\ncontrols", dcv_poor = "DCV-poor\ncontrols")
  pr$grp <- factor(lab[pr$group], levels = lab)
  pr$pct <- 100 * pr$thin_share
  med <- stats::aggregate(pct ~ grp, pr, median)
  cols <- c(house_col("accent"), house_col("accent"), house_col("mark"), house_col("mark"))
  set.seed(1)
  ggplot2::ggplot(pr, ggplot2::aes(grp, pct)) +
    ggplot2::geom_jitter(ggplot2::aes(colour = grp), width = 0.18, height = 0, size = 0.9, alpha = 0.8) +
    ggplot2::geom_errorbar(data = med, ggplot2::aes(grp, ymin = pct, ymax = pct), width = 0.5, linewidth = 0.6,
                           colour = house_col("ink")) +
    ggplot2::scale_colour_manual(values = stats::setNames(cols, lab), guide = "none") +
    ggplot2::labs(x = NULL, y = "NP-DCVs 1-3 µm outside the soma\nin thin processes (%)") +
    theme_house()   # statistics in the legend and the sidecar, not on the panel (ASB 2026-11-09)
}

#' FAFB EM tiles (right, left) of s-LNv processes leaving the soma, NP-DCVs circled. One ggplot: the two sections sit
#' side by side in one coordinate frame (save_panel takes a ggplot, not a patchwork).
panel_slnv_process_em <- function(dir = "data/cache/slnv_em", gap = 12) {
  sides <- c("right", "left")
  f <- file.path(dir, as.vector(outer(sides, c("_em.png", "_mask.png", "_det.csv"), paste0)))
  if (!all(file.exists(f))) stop("panel_slnv_process_em: ", paste(f[!file.exists(f)], collapse = ", "),
                                 " ABSENT -- run python3 python/em_panels/fetch_slnv_process_em.py")
  p <- ggplot2::ggplot()
  for (k in seq_along(sides)) {
    sd <- sides[k]
    em <- png::readPNG(file.path(dir, paste0(sd, "_em.png"))); mk <- png::readPNG(file.path(dir, paste0(sd, "_mask.png")))
    dt <- read.csv(file.path(dir, paste0(sd, "_det.csv")))
    n <- nrow(em); x0 <- (k - 1) * (n + gap)
    m <- expand.grid(x = seq_len(ncol(mk)) - 0.5 + x0, y = seq_len(nrow(mk)) - 0.5)
    m$z <- as.vector(t(mk[rev(seq_len(nrow(mk))), ]))            # raster rows run top-down; y runs bottom-up
    dt$x <- dt$px + x0; dt$y <- n - dt$py
    p <- p + ggplot2::annotation_raster(em, xmin = x0, xmax = x0 + n, ymin = 0, ymax = n) +
      ggplot2::geom_contour(data = m, ggplot2::aes(x, y, z = z), breaks = 0.5, colour = "white", linewidth = 0.4) +   # white: no dataset hue on the outline (FAFB orange would meet the amber DCVs)
      ggplot2::geom_point(data = dt, ggplot2::aes(x, y), size = 2.2, shape = 21, colour = paper_col("dcv_em"),
                          stroke = 0.7, fill = NA) +
      ggplot2::annotate("text", x = x0 + n / 2, y = n + 6, label = sd, vjust = 0, size = pt_size(7), colour = house_col("ink"))
  }
  bar <- data.frame(x = 2 * n + gap - 8 - 500 / 8, xend = 2 * n + gap - 8, y = 8)   # 500 nm at 8 nm/px
  p + ggplot2::geom_segment(data = bar, ggplot2::aes(x, y, xend = xend, yend = y), linewidth = 0.6, colour = "white") +
    ggplot2::annotate("text", x = mean(c(bar$x, bar$xend)), y = bar$y + 3, label = "500 nm", vjust = 0, size = pt_size(6),
                      colour = "white") +
    ggplot2::coord_equal(xlim = c(0, 2 * n + gap), ylim = c(0, n + 22), expand = FALSE) +
    theme_house() + ggplot2::theme_void()
}

build_lnv_cytoneme_panels <- function() {
  h <- 2.0 / 0.625
  stem <- "cell_dcv_s12v3_slnv_soma_processes_banc"
  save_panel(panel_lnv_cytoneme_exemplar(), stem, (6 / 12 * PAGE_W - 8 / 72) / 0.625, h, fig = "figure_3", h_main = h)
  em <- "cell_dcv_s12v3_slnv_process_em_fafb"
  # S12 row 3: 13/24 of PAGE_W at 1.80 in
  save_panel(panel_slnv_process_em(), em, (13 / 24 * PAGE_W - 8 / 72) / 0.625, 1.80 / 0.625, fig = "figure_3",
             h_main = 1.80 / 0.625)
  dets <- do.call(rbind, lapply(c("right", "left"), function(sd) cbind(side = sd, read.csv(file.path("data/cache/slnv_em", paste0(sd, "_det.csv"))))))
  write_stat_sidecar(file.path("figures", "figure_3", "links", em),
    "FAFB EM of s-LNv processes leaving the soma, with the NP-DCVs inside them",
    c("Views: chosen by Meet Zandawala in FlyWire (2026-11-09); right nglstate/6362173345890304 (voxel 177724, 64678, 2608), left nglstate/5328779182866432 (82391, 60023, 3451).",
      "EM: public FlyWire-aligned FAFB image at 8 nm/px, one section, 1.6 um square; white outline: s-LNv in the v783 segmentation; scale bar 500 nm.",
      sprintf("Circled: our FAFB whole-cell detections on these s-LNv on the section, %d (right %d, left %d), diameters %s nm; all %d flagged NP in fig2_step1/flags/detection_np_flag_fig3final_fafbcellcore3.parquet (checked on O2, 2026-11-09).",
              nrow(dets), sum(dets$side == "right"), sum(dets$side == "left"), paste(round(dets$diam_nm), collapse = ", "), nrow(dets)),
      "Producer: python/em_panels/fetch_slnv_process_em.py (crops) and panel_slnv_process_em() here."))
  share <- "cell_dcv_s12v3_slnv_soma_share_banc"
  save_panel(panel_lnv_cytoneme_share(), share, (4 / 12 * PAGE_W - 8 / 72) / 0.625,
             2.2 / 0.625, fig = "figure_3", h_main = 2.2 / 0.625, axis_one_line = TRUE)
  # the control comparison, in the zoom panel's stats
  pr <- read.csv("data/derived/presynapse/lnv_cytoneme_processes.csv", colClasses = c(root_id = "character"))
  grp <- c("s-LNv", "l-LNv", "dcv_rich", "dcv_poor")
  tab <- do.call(rbind, lapply(grp, function(g) { x <- pr[pr$group == g, ]
    data.frame(group = g, n = nrow(x), soma_r_um = round(median(x$soma_r_um), 2),
               thin_per_100um2 = round(median(x$thin_per_100um2), 2),
               thin_with_dcv_pct = round(100 * median(x$n_thin_dcv / pmax(x$n_thin, 1)), 0),
               dcv_share_in_thin_pct = round(100 * median(x$thin_share), 1)) }))
  mw <- function(a, b, col) stats::wilcox.test(pr[[col]][pr$group == a], pr[[col]][pr$group == b])$p.value
  ex <- pr[pr$root_id == CYT_EXEMPLAR, ]
  write_stat_sidecar(file.path("figures", "figure_3", "links", stem),
    "Thin processes leaving the soma and the NP-DCVs in them: s-LNv against LNv-sized controls (BANC v888)",
    c(sprintf("Exemplar: %s (%s, %s), soma R %.2f um, %d thin processes (%d with DCVs), %.1f%% of %d shell DCVs in them",
              ex$root_id, ex$cell_type, ex$side, ex$soma_r_um, ex$n_thin, ex$n_thin_dcv, 100 * ex$thin_share, ex$dcv_shell),
      "Method: R/analysis/lnv_cytoneme_shell.R (mesh components crossing a shell R+1..R+3 um of the soma-connected mesh; thin < 1 um).",
      with(.cyt_nucleus(CYT_EXEMPLAR), sprintf("Nucleus (near-black): nucleus %s (data/banc/banc_888_nuclei.csv.gz, v888, one nucleus on the root), mesh from the BANC nucleus segmentation %s (%d vertices, %d faces; python/em_panels/fetch_banc_nucleus_mesh.py on O2, cached %s); projected like the cell mesh.",
              nucleus_id, CYT_NUC_SEG, nrow(vb), nrow(it), file)),
      sprintf("Mann-Whitney, DCV share in thin processes: s-LNv vs DCV-rich P = %.2g; s-LNv vs DCV-poor P = %.2g; l-LNv vs DCV-rich P = %.2g; l-LNv vs DCV-poor P = %.2g",
              mw("s-LNv", "dcv_rich", "thin_share"), mw("s-LNv", "dcv_poor", "thin_share"),
              mw("l-LNv", "dcv_rich", "thin_share"), mw("l-LNv", "dcv_poor", "thin_share")),
      sprintf("Mann-Whitney, thin processes per 100 um^2: s-LNv vs DCV-rich P = %.2g; l-LNv vs DCV-rich P = %.2g (thin processes are general)",
              mw("s-LNv", "dcv_rich", "thin_per_100um2"), mw("l-LNv", "dcv_rich", "thin_per_100um2")),
      sprintf("Controls at or above the s-LNv median share: %d of %d", sum(pr$thin_share[pr$group %in% c("dcv_rich", "dcv_poor")] >=
              median(pr$thin_share[pr$group == "s-LNv"])), sum(pr$group %in% c("dcv_rich", "dcv_poor")))),
    table = tab)
  pct <- function(g) 100 * pr$thin_share[pr$group == g]
  write_stat_sidecar(file.path("figures", "figure_3", "links", share),
    "Share of NP-DCVs 1-3 um outside the soma that sit in thin processes, per neuron (BANC v888)",
    c(sprintf("n: s-LNv %d, l-LNv %d, DCV-rich controls %d, DCV-poor controls %d neurons", sum(pr$group == "s-LNv"),
              sum(pr$group == "l-LNv"), sum(pr$group == "dcv_rich"), sum(pr$group == "dcv_poor")),
      sprintf("medians (%%): s-LNv %.1f, l-LNv %.1f, DCV-rich %.1f, DCV-poor %.1f", median(pct("s-LNv")), median(pct("l-LNv")),
              median(pct("dcv_rich")), median(pct("dcv_poor"))),
      sprintf("Mann-Whitney vs DCV-rich controls: s-LNv P = %.2g; l-LNv P = %.2g", mw("s-LNv", "dcv_rich", "thin_share"),
              mw("l-LNv", "dcv_rich", "thin_share"))),
    table = tab)
  invisible(NULL)
}
