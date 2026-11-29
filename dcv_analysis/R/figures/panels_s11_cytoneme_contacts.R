# S11: what NP-DCV-filled soma processes ('cytonemes') run against. CB2919's cytoneme runs
# parallel to the soma of a neighbouring neuron without a synaptic connection.
#
# Panels
#   cell_dcv_s11_cb2919_soma_contact_fafb      ~10/24 x 1.8 in. CB2919, right and left (ASB's FlyWire states 4576848520937472 /
#       5910288948264960 + 5528453084872704), same scale and projection rule: FlyWire v783 meshes within 9 um of the CB2919
#       soma centre, CB2919 pink, the neuron(s) ASB highlighted in his states orange / teal, every other neuron whose SOMA lies
#       within 100 nm of a CB2919 process light grey; NP-DCVs of the mesh-confirmed processes gold; dashed circle = survey soma
#       surface. View: the plane holding the CB2919 soma centre, the highlighted soma centre and z.
#       Each neuron is a translucent silhouette with an opaque rim (CSC_ALPHA; ASB 2026-11-29), so processes over or behind a soma show.
#   cell_dcv_s11_cytoneme_apposition_matrix_fafb   ~14/24 x 1.8 in. Source cell types with mesh-confirmed processes (top rows) x
#       cell types whose soma lies within 100 nm of those processes; fill = apposition per source neuron (um, log); dot = the
#       two types are synaptically connected (filled >= 5 synapses in some pair, open fewer); black frame = above the local-soma
#       permutation null (BH q < 0.1); triangle = source neurons on both sides contribute. Full matrix:
#       data/derived/cytoneme_contacts/apposition_matrix_fafb.csv and a standalone PDF there.
# INPUTS  data/derived/cytoneme_contacts/{apposition_matrix_fafb.csv, cb2919_neighbourhood_fafb.csv, O2 file states_summary.json}
#         (python/cytonemes/cytoneme_soma_contact_analysis.py over the O2 run python/cytonemes/cytoneme_soma_contact.py, job 88be3190);
#         meshes data/cache/cytoneme_contacts/mesh/ (gitignored; from that job's `vignette` stage);
#         NP-DCVs + verdicts data/derived/cytoneme_survey/{cytoneme_survey_exemplar_points_fafb.csv.gz, cytoneme_mesh_check_fafb.csv}.
# Run: source("R/startup/load_light.R"); source("R/figures/panels_s11_cytoneme_contacts.R"); build_cytoneme_contact_panels()

CSC_DIR <- "data/derived/cytoneme_contacts"; CSC_MESH <- "data/cache/cytoneme_contacts/mesh"; CSC_SV <- "data/derived/cytoneme_survey"
CSC_SIDES <- list(
  right = list(cb = "720575940643031240", hl = c("720575940630442783"), hl_type = c("CB2280"), state = "4576848520937472"),
  left  = list(cb = "720575940623486090", hl = c("720575940617498324", "720575940612631445"), hl_type = c("LHAV6a3", "CB2532"),
               state = "5910288948264960; 5528453084872704"))

CSC_ALPHA <- c(other = 0.35, hl1 = 0.5, hl2 = 0.5, cb = 0.55)   # silhouette fill alpha by role (rims opaque)

.csc_mesh <- function(cen, id) {
  fv <- file.path(CSC_MESH, sprintf("mesh_%s_%s_v.csv.gz", cen, id))
  if (!file.exists(fv)) return(NULL)
  list(v = as.matrix(utils::read.csv(fv)), f = as.matrix(utils::read.csv(sub("_v.csv", "_f.csv", fv, fixed = TRUE))))
}

# Translucent silhouettes (ASB 2026-11-29 minor fixes: "the somas need a little translucency, it is unclear what is being shown").
# Per-triangle alpha does not work: a projected mesh overlaps itself many times, so the triangles stack back to opaque. Each
# neuron is instead drawn once as a flat silhouette (its triangles filled into a mask on an off-screen device), and the
# silhouettes are composited back to front by the neuron's mean depth: fill at the role's alpha, rim (1 px edge) opaque in
# the same colour, so a process that runs over or behind a soma stays visible and each outline stays legible.
.csc_silhouettes <- function(P, fills, alphas, xlim, ylim, ppu = 40) {
  nx <- round(diff(xlim) * ppu); ny <- round(diff(ylim) * ppu)
  P$nid <- sub(" .*", "", as.character(P$g))
  ord <- stats::aggregate(dep ~ nid + role, P, mean); ord <- ord[order(ord$dep), ]   # back (low depth) to front
  rgb_pm <- array(0, c(ny, nx, 3)); A <- matrix(0, ny, nx)
  tf <- tempfile(fileext = ".png"); on.exit(unlink(tf), add = TRUE)
  for (k in seq_len(nrow(ord))) {
    d <- P[P$nid == ord$nid[k], ]
    grDevices::png(tf, width = nx, height = ny, bg = "transparent", type = "cairo", antialias = "none")
    graphics::par(mar = c(0, 0, 0, 0)); graphics::plot.new(); graphics::plot.window(xlim, ylim, xaxs = "i", yaxs = "i")
    xs <- split(d$x, d$g, drop = TRUE); ys <- split(d$y, d$g, drop = TRUE)
    graphics::polygon(unlist(lapply(xs, function(v) c(v, NA))), unlist(lapply(ys, function(v) c(v, NA))), col = "black", border = "black", lwd = 0.5)
    grDevices::dev.off()
    m <- png::readPNG(tf)[, , 4] > 0.5
    if (!any(m)) next
    inner <- m & rbind(m[-1, ], FALSE) & rbind(FALSE, m[-ny, ]) & cbind(m[, -1], FALSE) & cbind(FALSE, m[, -nx])
    a <- ifelse(m & !inner, 1, ifelse(m, alphas[[ord$role[k]]], 0))
    cc <- grDevices::col2rgb(fills[[ord$role[k]]]) / 255
    for (ch in 1:3) rgb_pm[, , ch] <- a * cc[ch] + (1 - a) * rgb_pm[, , ch]
    A <- a + (1 - a) * A
  }
  sa <- pmax(A, 1e-9)
  ras <- grDevices::rgb(pmin(1, rgb_pm[, , 1] / sa), pmin(1, rgb_pm[, , 2] / sa), pmin(1, rgb_pm[, , 3] / sa), A)
  dim(ras) <- c(ny, nx)
  grDevices::as.raster(ras)
}

.csc_tile <- function(side, L = 9, labels_above = FALSE) {
  # labels_above (S11 cytoneme page, 2026-11-12): the side and partner names in a band above the meshes, not over them
  s <- CSC_SIDES[[side]]
  N <- utils::read.csv(gzfile(file.path(CSC_SV, "cytoneme_survey_neurons_fafb.csv.gz")), colClasses = c(id = "character"))
  sk <- jsonlite::fromJSON(file.path(CSC_SV, "cytoneme_survey_run_fafb.json"))$call$surf_k
  ctr <- as.numeric(N[N$id == s$cb, c("cx", "cy", "cz")]); R <- sk * N$R_um[N$id == s$cb]
  nb <- utils::read.csv(file.path(CSC_DIR, "cb2919_neighbourhood_fafb.csv"), colClasses = c(lab = "character", root = "character"))
  nb <- nb[nb$root == s$cb & nb$soma_um > 0, ]
  # ASB's crosshair stretches (pass 2 'site' probes: own cable within 3 um of the crosshair, >= 0.25 um past the surface)
  sp <- utils::read.csv(gzfile(file.path(CSC_DIR, "o2", "sites_fafb_pairs.csv.gz")), colClasses = c(pid = "character", lab = "character"))
  sp <- sp[startsWith(sp$pid, paste0(s$cb, "_s")) & sp$soma_um > 0, ]
  others <- setdiff(unique(c(nb$lab, sp$lab)), s$hl)
  ss <- utils::read.csv(gzfile(file.path(CSC_DIR, "o2", "sites_fafb_segments.csv.gz")), colClasses = c(pid = "character"))
  ss <- ss[startsWith(ss$pid, paste0(s$cb, "_s")), ]
  # projection: e1 = towards the first highlighted soma, e2 = z orthogonalised, e3 = depth
  hc <- as.numeric(N[N$id == s$hl[1], c("cx", "cy", "cz")])
  u <- (hc - ctr) / 1000; e1 <- u / sqrt(sum(u^2)); t0 <- c(0, 0, 1) - sum(c(0, 0, 1) * e1) * e1; e2 <- t0 / sqrt(sum(t0^2))
  e3 <- c(e1[2] * e2[3] - e1[3] * e2[2], e1[3] * e2[1] - e1[1] * e2[3], e1[1] * e2[2] - e1[2] * e2[1])
  ids <- c(others, s$hl, s$cb)
  role <- c(rep("other", length(others)), c("hl1", "hl2")[seq_along(s$hl)], "cb")
  P <- list(); miss <- character()
  for (k in seq_along(ids)) {
    m <- .csc_mesh(s$cb, ids[k]); if (is.null(m)) { miss <- c(miss, ids[k]); next }
    v <- m$v; f <- m$f
    inwin <- abs(v %*% e1) <= L & abs(v %*% e2) <= L
    keep <- which(rowSums(matrix(inwin[f], ncol = 3)) == 3)
    if (!length(keep)) next
    P[[k]] <- data.frame(g = paste(k, rep(keep, each = 3)), x = as.vector(v %*% e1)[t(f[keep, ])], y = as.vector(v %*% e2)[t(f[keep, ])],
                         dep = rep(rowMeans(matrix((v %*% e3)[f[keep, ]], ncol = 3)), each = 3), role = role[k])
  }
  P <- do.call(rbind, P); og <- stats::aggregate(dep ~ g, P, mean); P$g <- factor(P$g, levels = og$g[order(og$dep)])
  P <- P[order(P$g), ]
  E <- utils::read.csv(gzfile(file.path(CSC_SV, "cytoneme_survey_exemplar_points_fafb.csv.gz")), colClasses = c(id = "character"))
  chk <- utils::read.csv(file.path(CSC_SV, "cytoneme_mesh_check_fafb.csv"), colClasses = c(id = "character"))
  conf <- chk$proc[chk$id == s$cb & chk$verdict == "confirmed"]
  e_all <- E[E$id == s$cb & E$proc != -2, ]; P_all <- as.matrix(e_all[, c("x_um", "y_um", "z_um")])
  in_site <- if (nrow(ss)) { S3 <- sweep(as.matrix(ss[, c("x", "y", "z")]), 2, ctr) / 1000
    apply(P_all, 1, function(p) min(sqrt(colSums((t(S3) - p)^2))) <= 0.35) } else rep(FALSE, nrow(P_all))
  q <- e_all[e_all$proc %in% conf | in_site, ]; Q <- as.matrix(q[, c("x_um", "y_um", "z_um")])
  pts <- data.frame(x = as.vector(Q %*% e1), y = as.vector(Q %*% e2))
  fills <- c(other = house_col("context"), hl1 = paper_col("cyt_partner"), hl2 = paper_col("cyt_partner_b"), cb = paper_col("cyt_source"))
  tt <- seq(0, 2 * pi, length.out = 200); circ <- data.frame(x = R * cos(tt), y = R * sin(tt))
  lab <- data.frame(x = -L + 0.3, y = L + 0.2, t = sprintf("%s CB2919", side))
  hlab <- data.frame(x = -L + 0.3, y = L - 1.5 - 1.5 * (seq_along(s$hl) - 1), t = s$hl_type, role = c("hl1", "hl2")[seq_along(s$hl)])
  YTOP <- L + 1.8
  if (labels_above) {               # one line each, top down: "<side> CB2919", then the partners; same band height on both sides
    nh <- length(s$hl); lab$y <- L + 0.3 + 1.6 * nh; hlab$y <- L + 0.3 + 1.6 * (nh - seq_along(s$hl)); YTOP <- L + 0.3 + 1.6 * 2 + 1.5
  }
  # a highlighted neuron with no mesh in the run: its survey soma sphere as an outline (no fill), in its colour
  mc <- do.call(rbind, lapply(which(s$hl %in% miss), function(k) {
    c2 <- (as.numeric(N[N$id == s$hl[k], c("cx", "cy", "cz")]) - ctr) / 1000; r2 <- sk * N$R_um[N$id == s$hl[k]]
    data.frame(x = sum(c2 * e1) + r2 * cos(tt), y = sum(c2 * e2) + r2 * sin(tt), role = c("hl1", "hl2")[k])
  }))
  if (is.null(mc)) mc <- data.frame(x = numeric(), y = numeric(), role = character())
  p <- ggplot2::ggplot() +
    ggplot2::annotation_raster(.csc_silhouettes(P, fills, CSC_ALPHA, c(-L, L), c(-L, YTOP)), -L, L, -L, YTOP, interpolate = TRUE) +
    ggplot2::geom_path(data = circ, ggplot2::aes(x, y), linetype = "dashed", linewidth = 0.25, colour = house_col("ref")) +
    ggplot2::geom_path(data = mc, ggplot2::aes(x, y, colour = role), linewidth = 0.5) +
    ggplot2::geom_point(data = pts, ggplot2::aes(x, y), colour = paper_col("dcv_em"), size = 0.55, stroke = 0) +
    ggplot2::scale_fill_manual(values = fills, guide = "none") + ggplot2::scale_colour_manual(values = fills, guide = "none") +
    ggplot2::geom_text(data = lab, ggplot2::aes(x, y, label = t), hjust = 0, vjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                       colour = paper_col("cyt_source")) +
    ggplot2::geom_text(data = hlab, ggplot2::aes(x, y, label = t, colour = role), hjust = 0, vjust = 0, size = pt_size(HOUSE_PT$text),
                       family = "Helvetica") +
    ggplot2::annotate("segment", x = L - 2.4, xend = L - 0.4, y = -L + 0.6, yend = -L + 0.6, linewidth = 0.5, colour = house_col("ink")) +
    ggplot2::annotate("text", x = L - 1.4, y = -L + 0.6, label = "2 \u00b5m", vjust = -0.5, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                      colour = house_col("ink")) +
    ggplot2::coord_equal(xlim = c(-L, L), ylim = c(-L, YTOP), expand = FALSE, clip = "on") + ggplot2::theme_void()
  list(p = p, missing = miss, n_other = length(others), conf = conf, n_site_dcv = sum(in_site))
}

panel_cb2919_soma_contact <- function(labels_above = FALSE) {
  r <- .csc_tile("right", labels_above = labels_above); l <- .csc_tile("left", labels_above = labels_above)
  list(p = patchwork::wrap_plots(r$p, l$p, nrow = 1), r = r, l = l)
}

.csc_matrix <- function() {           # pandas writes True/False; as.logical() reads them
  M <- utils::read.csv(file.path(CSC_DIR, "apposition_matrix_fafb.csv"))
  for (k in c("above_null_q10", "lr_reproduced")) M[[k]] <- as.logical(M[[k]])
  stopifnot(!anyNA(M$above_null_q10), !anyNA(M$lr_reproduced))
  M
}

panel_cytoneme_apposition_matrix <- function(n_rows = 8, per_row = 2, max_cols = 18, M = NULL) {
  if (is.null(M)) M <- .csc_matrix()
  M <- M[M$T != "untyped", ]
  if (is.finite(n_rows)) {
    top <- names(sort(tapply(M$app_per_src_um, M$S, sum), decreasing = TRUE))[seq_len(min(n_rows, length(unique(M$S))))]
    M <- M[M$S %in% top, ]
    cols <- unique(unlist(lapply(top, function(s) { m <- M[M$S == s, ]; m$T[order(-m$app_per_src_um)][seq_len(min(per_row, nrow(m)))] })))
    cols <- cols[seq_len(min(max_cols, length(cols)))]
    M <- M[M$T %in% cols, ]
  } else { top <- unique(M$S); cols <- unique(M$T) }
  M$S <- factor(M$S, levels = rev(top)); M$T <- factor(M$T, levels = cols)
  syn <- M[M$synapse_class != "none", ]; syn$filled <- syn$synapse_class == "strong"
  lr <- M[M$lr_reproduced, ]; sig <- M[M$above_null_q10, ]
  ggplot2::ggplot(M, ggplot2::aes(T, S)) +
    ggplot2::geom_tile(ggplot2::aes(fill = app_per_src_um), colour = "white", linewidth = 0.3) +
    ggplot2::geom_tile(data = sig, fill = NA, colour = house_col("ink"), linewidth = 0.5) +
    ggplot2::geom_point(data = syn[syn$filled, ], shape = 16, size = 0.9, colour = house_col("ink")) +
    ggplot2::geom_point(data = syn[!syn$filled, ], shape = 1, size = 0.9, stroke = 0.35, colour = house_col("ink")) +
    ggplot2::geom_point(data = lr, shape = 17, size = 0.7, colour = house_col("mark_dark"), position = ggplot2::position_nudge(x = 0.32, y = 0.3)) +
    ggplot2::scale_fill_gradient(low = paper_col("not_measured"), high = paper_col("cyt_source"), trans = "log10",
                                 name = "\u00b5m per neuron", breaks = c(0.1, 1, 10), labels = c("0.1", "1", "10")) +
    ggplot2::scale_x_discrete(expand = c(0, 0)) + ggplot2::scale_y_discrete(expand = c(0, 0)) +
    ggplot2::labs(x = "apposed soma (cell type)", y = NULL) +
    theme_paper() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid.major = ggplot2::element_blank(),
                   axis.line = ggplot2::element_blank(), legend.position = "right", legend.title = ggplot2::element_text(angle = 90),
                   legend.title.position = "left", legend.key.width = grid::unit(5, "pt"), legend.key.height = grid::unit(20, "pt"))
}

CSC_EM <- "data/cache/cytoneme_contacts/em"
CSC_EM_TILES <- data.frame(
  site = c("720575940643031240_s4576848520937472_720575940630442783_1", "720575940643031240_s4576848520937472_720575940630442783_2",
           "720575940623486090_p2_720575940617498324_0", "720575940623486090_p2_720575940617498324_1",
           "720575940625733351_p0_720575940618694827_0", "720575940625733351_p6_720575940618694827_1"),
  src = c("720575940643031240", "720575940643031240", "720575940623486090", "720575940623486090", "720575940625733351", "720575940625733351"),
  label = c("CB2919 | CB2280 (right)", "", "CB2919 | LHAV6a3 (left)", "", "SIFa | IPC", ""),
  part_col = c("cyt_partner", "cyt_partner", "cyt_partner", "cyt_partner", "cyt_partner", "cyt_partner"))

.csc_png <- function(f) { m <- png::readPNG(f); if (length(dim(m)) == 3) m <- m[, , 1]; m }

panel_cytoneme_contact_em <- function(H = 100, ncol = 6) {   # H = half field in 8 nm px (1.6 um field)
  # ncol = 6: one strip (pairs separated by an extra gap); ncol = 2: one contact (its two tiles) per row, its label
  # above the row (S11 cytoneme page, 2026-11-12: the strip is 3.9 in wide, the page's free column 2.3 in)
  n <- 2 * H; gap <- 8; tiles <- list(); pts <- list(); arr <- list(); labs <- list(); bars <- list()
  LROW <- if (ncol == 6) 0 else 22   # label band above each grid row (8 nm px)
  for (k in seq_len(nrow(CSC_EM_TILES))) {
    t <- CSC_EM_TILES[k, ]
    x0 <- if (ncol == 6) (k - 1) * (n + gap) + (k > 2) * gap + (k > 4) * gap else ((k - 1) %% ncol) * (n + gap)
    y0 <- if (ncol == 6) 0 else -((k - 1) %/% ncol) * (n + gap + LROW)
    em <- .csc_png(file.path(CSC_EM, paste0(t$site, "_em.png"))); c0 <- nrow(em) / 2
    rr <- (c0 - H + 1):(c0 + H); em <- em[rr, rr]
    q <- stats::quantile(em, c(0.005, 0.995)); em[] <- pmin(1, pmax(0, (em - q[1]) / (q[2] - q[1])))
    rgb <- array(rep(em, 3), c(dim(em), 3))
    for (who in c("part", "src")) {            # outlines burnt into the tile (1 px dilated, 16 nm segmentation edge)
      e <- .csc_png(file.path(CSC_EM, paste0(t$site, "_", who, "_edge.png")))[rr, rr] > 0.5
      e <- e | rbind(e[-1, ], FALSE) | cbind(e[, -1], FALSE)
      cc <- grDevices::col2rgb(paper_col(if (who == "src") "cyt_source" else "cyt_partner")) / 255
      for (ch in 1:3) { m <- rgb[, , ch]; m[e] <- cc[ch]; rgb[, , ch] <- m }
    }
    tiles[[k]] <- list(r = grDevices::as.raster(rgb), x0 = x0, y0 = y0)
    d <- utils::read.csv(file.path(CSC_EM, paste0(t$site, "_det.csv")), colClasses = c(root_783 = "character"))
    d <- d[d$root_783 == t$src, ]; d$px <- d$px - (c0 - H); d$py <- d$py - (c0 - H)
    d <- d[d$px > 4 & d$px < n - 4 & d$py > 4 & d$py < n - 4, ]
    if (nrow(d)) arr[[length(arr) + 1]] <- data.frame(x = x0 + d$px + 9, y = y0 - d$py - 9, xend = x0 + d$px + 3, yend = y0 - d$py - 3)
    if (nzchar(t$label)) labs[[length(labs) + 1]] <- data.frame(x = x0 + 2, y = y0 + 5, t = t$label)
  }
  A <- do.call(rbind, arr); L <- do.call(rbind, labs)
  bar <- 500 / 8; xe <- tiles[[length(tiles)]]$x0 + n - 6; yb <- tiles[[length(tiles)]]$y0
  xr <- max(vapply(tiles, function(tt) tt$x0, 0)) + n - 6
  p <- ggplot2::ggplot()
  for (tt in tiles) p <- p + ggplot2::annotation_raster(tt$r, tt$x0 + 0.5, tt$x0 + n + 0.5, tt$y0 - n - 0.5, tt$y0 - 0.5)
  p + ggplot2::geom_segment(data = A, ggplot2::aes(x, y, xend = xend, yend = yend), colour = paper_col("dcv_em"), linewidth = 0.45,
                          arrow = grid::arrow(length = grid::unit(2.5, "pt"), type = "closed")) +
    ggplot2::geom_text(data = L, ggplot2::aes(x, y, label = t), hjust = 0, vjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                       colour = house_col("ink")) +
    ggplot2::annotate("segment", x = xe - bar, xend = xe, y = yb - n + 6, yend = yb - n + 6, colour = "white", linewidth = 0.8, lineend = "butt") +
    ggplot2::coord_equal(xlim = c(0.5, xr + 6.5), ylim = c(yb - n - 0.5, 22), expand = FALSE, clip = "off") + ggplot2::theme_void()
}

build_cytoneme_contact_panels <- function() {
  pe <- panel_cytoneme_contact_em()
  stem_e <- "cell_dcv_s11_cytoneme_contact_em_fafb"
  save_panel(pe, stem_e, house_w(14 / 24 * PAGE_W), 1.0 / 0.625, fig = "figure_3", h_main = 1.0 / 0.625)
  write_stat_sidecar(file.path("figures", "figure_3", "links", stem_e), "EM of NP-DCV-filled soma processes against neighbouring somata (FAFB)",
    c(sprintf("Tiles (left to right): %s.", paste(CSC_EM_TILES$site, collapse = "; ")),
      "Site names: <source root>_<probe>_<apposed root>_<k>; probe s<state> = cable at ASB's crosshair, p<j> = mesh-confirmed process j; k = 20/50/80% along the contact's geodesic span; centre = that soma-contact segment's centroid (FlyWire nm in data/derived/cytoneme_contacts/o2/sites.csv).",
      "EM: FlyWire-aligned FAFB v14 (bossdb flywire/fafbv14, mip 1 = 8 nm), one section (z = round(z_nm / 40)), central 1.6 um of a 2 um crop, contrast 0.5-99.5th percentile. Outlines: FlyWire v783 flat segmentation (16 nm, upsampled x2): source pink, apposed neuron orange. Arrows: NP-DCVs of the source on that section (|z - section| <= 60 nm; final-chain NP table). Bar 500 nm. O2 job f0a6422b.",
      "By eye (report section 2b): right CB2919 | CB2280, the process sits in dark multilamellar glial sheaths and is separated from the CB2280 soma by them over most of its outline; left CB2919 | LHAV6a3, membranes directly apposed along part of the upper edge, a dark sheath on the other side; SIFa | IPC, direct membrane apposition along parts of the contact, thick glial lamellae alongside."))
  v <- panel_cb2919_soma_contact()
  stem_v <- "cell_dcv_s11_cb2919_soma_contact_fafb"
  save_panel(v$p, stem_v, house_w(10 / 24 * PAGE_W), 1.8 / 0.625, fig = "figure_3", h_main = 1.8 / 0.625)
  nb <- utils::read.csv(file.path(CSC_DIR, "cb2919_neighbourhood_fafb.csv"), colClasses = c(lab = "character", root = "character"))
  write_stat_sidecar(file.path("figures", "figure_3", "links", stem_v), "CB2919 soma processes and the somata they run against (FAFB)",
    c("States (ASB 2026-11-11), read on O2 by authenticated GET (o2jump login node): right 4576848520937472 (CB2919 720575940643031240 + CB2280 720575940630442783, which ASB called CB2880; FlyWire 783 meta types it CB2280, SLPal5); left 5910288948264960 and 5528453084872704 (CB2919 720575940623486090 + LHAV6a3 720575940617498324; the third state adds CB2532 720575940612631445; both left states also select KCg-m 720575940603882720, ~160 um away, not drawn). The states carry no segment colours, so the hues are ours.",
      "Meshes: FlyWire v783 (flywire_v141_m783) within 14 um of the CB2919 soma centre (O2 job 88be3190), drawn within a 9 um half-window in the plane of the CB2919 centre, the first highlighted soma centre and z; back to front.",
      sprintf("Grey: every neuron whose soma (survey soma, 1.25 R of its centre) lies within 100 nm of a CB2919 mesh-confirmed process or of the cable at ASB's crosshairs: right %d, left %d. Gold: NP-DCVs of the confirmed processes (right procs %s, left procs %s) and of the crosshair cable (NP-DCVs within 0.35 um of its segments; right %d, left %d).",
              v$r$n_other, v$l$n_other, paste(v$r$conf, collapse = ","), paste(v$l$conf, collapse = ","), v$r$n_site_dcv, v$l$n_site_dcv),
      "Crosshair cable (O2 job 3654b8fb, 'site' probes): own segment within 3 um of each state's crosshair, >= 0.25 um past the survey soma surface; right: 3.4 um long, 0.25-2.1 um past the surface, 2.9-4.6 um from the primary-neurite path, ~0.35 um wide; 2.1 um of it within 100 nm of the CB2280 soma, 31 NP-DCVs there.",
      sprintf("Missing meshes (not fetched in the run: no called process of this CB2919 apposes them): right %s; left %s.",
              paste(v$r$missing, collapse = ",") %||% "none", paste(v$l$missing, collapse = ",") %||% "none"),
      "Per-process contacts, NP-DCVs and synapses: data/derived/cytoneme_contacts/cb2919_neighbourhood_fafb.csv."))
  M <- .csc_matrix()
  stem_m <- "cell_dcv_s11_cytoneme_apposition_matrix_fafb"
  pm <- panel_cytoneme_apposition_matrix(M = M)
  save_panel(pm, stem_m, house_w(14 / 24 * PAGE_W), 1.8 / 0.625, fig = "figure_3", h_main = 1.8 / 0.625)
  full <- panel_cytoneme_apposition_matrix(n_rows = Inf, M = M)
  ggplot2::ggsave(file.path(CSC_DIR, "apposition_matrix_fafb_full.pdf"), full, width = 0.12 * length(unique(M$T)) + 3,
                  height = 0.13 * length(unique(M$S)) + 2.5, limitsize = FALSE)
  write_stat_sidecar(file.path("figures", "figure_3", "links", stem_m), "Which somata NP-DCV-filled soma processes run against (FAFB)",
    c(sprintf("Rows: the %d source types with the most apposition (of %d with a mesh-confirmed process); columns: each row's top 2 apposed-soma types (union, %d). Full matrix (%d cells): data/derived/cytoneme_contacts/apposition_matrix_fafb.csv and apposition_matrix_fafb_full.pdf.",
              8, length(unique(M$S)), length(levels(pm$data$T)), nrow(M)),
      "Fill: soma apposition (process boundary within 100 nm of the other neuron's soma, 0.1 um geodesic segments) summed over the type's cytoneme-bearing neurons / their number, log scale.",
      "Dot: the two types share synapses in FAFB 783 (either direction; filled if some neuron pair has >= 5). Black frame: apposition above a null that replaces each apposed soma by a random soma whose centre lies within 10 um of the source soma surface (2,000 permutations, BH q < 0.1 over all cells). Triangle: source neurons of both hemispheres contribute to the cell.",
      sprintf("Cells above the null: %d of %d; with synapses: %d; both hemispheres: %d.", sum(M$above_null_q10), nrow(M), sum(M$synapse_class != "none"), sum(M$lr_reproduced))))
  invisible(c(stem_e, stem_v, stem_m))
}
