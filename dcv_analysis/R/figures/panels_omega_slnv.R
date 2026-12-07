# Figure S11 (g, h): non-synaptic DCV release in s-LNv clock neurons -- model DCVs, presynapses and
# hand-annotated fusion (omega) and docked DCVs on the same neurons.
#
# Non-synaptic DCV release: DCV distributions relative to presynapses and to fusion ("omega") sites.
# Annotations: Hofbauer et al., Eur J Neurosci, doi 10.1111/ejn.16294; 7 s-LNvs traced in CATMAID.
# Points are moved FAFB14 -> FlyWire and matched to FAFB s-LNv_b neurons by python/presynapse/omega_slnv.py,
# which writes the three data/derived/omega_slnv_* tables read here.
# (g) one neuron, frontal projection: every model DCV (grey), its presynapses (black), and the
#     annotated omega (fusion) and docked DCVs.
#       (h) distance to the neuron's nearest own presynapse: omega and docked DCVs against the model DCVs in
#     the same zones (within 3 um of an annotated site). Dashed: the median spacing between a neuron's own
#     presynapses, for scale.

OM_PTS <- "data/derived/presynapse/omega_slnv_points.csv"
OM_MD <- "data/derived/presynapse/omega_slnv_model_dcv.csv"
OM_EXAMPLE <- "720575940631973089"   # CATMAID 1861, s-LNv_b left: the most fusion sites spread over the terminal

.om_read <- function() {
  a <- readr::read_csv(OM_PTS, show_col_types = FALSE, col_types = readr::cols(root_783 = "c", neuron = "c", nearest_root = "c"))
  md <- readr::read_csv(OM_MD, show_col_types = FALSE, col_types = readr::cols(root_783 = "c"))
  pre <- arrow::open_dataset("data/fafb/fafb_783_presyn_dcv_load.parquet") |>
    dplyr::filter(pre %in% unique(a$root_783)) |> dplyr::select(pre, x, y, z) |> dplyr::collect() |>
    dplyr::distinct() |> dplyr::rename(root_783 = pre)
  list(a = a, md = md, pre = pre)
}

# Fusion = ink circle, docked = mid-grey triangle, in all three panels (red/blue would mean axon/dendrite on
# this page); presynapses are ink.
# Model DCVs on a render take `dcv_em` amber, the paper's DCV-on-mesh colour.
.om_cols <- function() c(omega = unname(house_col("ink")), docked = unname(house_col("mark")),
                         `model DCV` = unname(paper.cols[["dcv_em"]]), presynapse = unname(house_col("mark_dark")))
.OM_SHAPE <- c(omega = 21, docked = 24)
.OM_LABS <- c(omega = "fusion (omega)", docked = "docked DCV")
OM_THIRD_W <- (PAGE_W / 3 - 8 / 72) / 0.625   # S12 row 4 is cut in thirds; the slot less the 8 pt tag gutter

panel_omega_example <- function(x, root = OM_EXAMPLE) {
  cl <- .om_cols()
  md <- x$md[x$md$root_783 == root, ]; pr <- x$pre[x$pre$root_783 == root, ]
  a <- x$a[x$a$root_783 == root & x$a$kind %in% c("omega", "docked"), ]
  um <- function(v) v / 1000
  # One key, in the legend row under the map: the four marks share a shape / colour / fill legend, two lines at most.
  md$k <- "model DCV"; pr$k <- "presynapse"; a$k <- a$kind
  br <- c("model DCV", "presynapse", "docked", "omega")
  kl <- c(`model DCV` = "model DCV", presynapse = "presynapse", .OM_LABS)
  # The neuron under its DCVs: its
  # mesh, decimated, projected frontally in the same (x, -y) frame, light grey and near-opaque, first.
  m <- .om_mesh(root)
  if (ncol(m$it) > 40000) m <- Rvcg::vcgQEdecim(m, tarface = 40000, silent = TRUE)
  v <- t(m$vb[1:3, ])
  tri <- data.frame(f = rep(seq_len(ncol(m$it)), each = 3), X = um(v[as.vector(m$it), 1]), Y = -um(v[as.vector(m$it), 2]))
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = tri, ggplot2::aes(X, Y, group = f), fill = unname(paper.cols[["structural_grey"]]),
                          colour = NA, alpha = 0.95) +
    ggplot2::geom_point(data = md, ggplot2::aes(um(x), -um(y), colour = k, shape = k, fill = k), size = 0.7, alpha = 0.6, stroke = 0) +
    ggplot2::geom_point(data = pr, ggplot2::aes(um(x), -um(y), colour = k, shape = k, fill = k), size = 0.6, stroke = 0.3) +
    ggplot2::geom_point(data = a, ggplot2::aes(um(x_fw), -um(y_fw), fill = k, shape = k, colour = k), size = 1.5, stroke = 0.25) +
    ggplot2::scale_colour_manual(values = c(`model DCV` = cl[["model DCV"]], presynapse = cl[["presynapse"]], omega = house_col("ink"), docked = house_col("ink")),
                                 breaks = br, labels = kl, name = NULL) +
    ggplot2::scale_fill_manual(values = c(`model DCV` = cl[["model DCV"]], presynapse = cl[["presynapse"]], cl[c("omega", "docked")]),
                               breaks = br, labels = kl, name = NULL) +
    ggplot2::scale_shape_manual(values = c(`model DCV` = 16, presynapse = 3, .OM_SHAPE), breaks = br, labels = kl, name = NULL) +
    ggplot2::guides(colour = guide_house_keys(nrow = 2, override.aes = list(size = c(1.2, 1.2, 1.5, 1.5), alpha = 1)),
                    fill = guide_house_keys(nrow = 2), shape = guide_house_keys(nrow = 2)) +
    ggplot2::annotate("segment", x = max(um(md$x)) - 20, xend = max(um(md$x)), y = min(-um(md$y)) , yend = min(-um(md$y)),
                      linewidth = 0.4, colour = house_col("ink")) +
    ggplot2::annotate("text", x = max(um(md$x)) - 10, y = min(-um(md$y)) - 3, label = "20 \u00b5m", size = pt_size(HOUSE_PT$text),
                      family = "Helvetica", colour = house_col("ink")) +
    ggplot2::coord_equal() + ggplot2::labs(x = NULL, y = NULL) + ggplot2::theme_void(base_family = "Helvetica") +
    house_legend("bottom") + ggplot2::theme(legend.text = ggplot2::element_text(size = pt_theme(HOUSE_PT$text)))
}

.om_zone <- function(x) {
  do.call(rbind, lapply(unique(x$a$root_783), function(r) {
    a <- as.matrix(x$a[x$a$root_783 == r, c("x_fw", "y_fw", "z_fw")]); m <- x$md[x$md$root_783 == r, ]
    d <- RANN::nn2(a, as.matrix(m[, c("x", "y", "z")]), k = 1)$nn.dists[, 1]
    m[d <= 3000, ]
  }))
}

panel_omega_distance <- function(x) {
  cl <- .om_cols()
  z <- .om_zone(x)
  d <- rbind(data.frame(grp = "omega", d = x$a$d_presyn_nm[x$a$kind == "omega"]),
             data.frame(grp = "docked", d = x$a$d_presyn_nm[x$a$kind == "docked"]),
             data.frame(grp = "model DCV", d = z$d_presyn_nm))
  d$grp <- factor(d$grp, levels = c("omega", "docked", "model DCV"))
  sp <- do.call(rbind, lapply(split(x$pre, x$pre$root_783), function(p) {
    m <- as.matrix(p[, c("x", "y", "z")]); data.frame(d = RANN::nn2(m, m, k = 2)$nn.dists[, 2]) }))
  spacing_nm <- stats::median(sp$d)
  labs_ <- c(omega = "fusion (omega)", docked = "docked DCV", `model DCV` = "model DCVs, same zones")
  ggplot2::ggplot(d, ggplot2::aes(d / 1000, colour = grp)) +
    ggplot2::geom_vline(xintercept = spacing_nm / 1000, linetype = "dashed", linewidth = 0.3, colour = house_col("ink")) +
    ggplot2::stat_ecdf(linewidth = 0.55, pad = FALSE) +
    ggplot2::annotate("text", x = spacing_nm / 1000, y = 0.95, label = "presynapse\nspacing", hjust = 1.08, vjust = 1,
                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink")) +
    ggplot2::scale_colour_manual(values = cl[levels(d$grp)], labels = labs_, name = NULL) +
    ggplot2::guides(colour = guide_house_keys(nrow = 2, override.aes = list(linewidth = 1))) +
    ggplot2::scale_x_log10(breaks = c(0.1, 0.3, 1, 3, 10), labels = c("0.1", "0.3", "1", "3", "10")) +
    ggplot2::labs(x = "to nearest own presynapse (\u00b5m)", y = "cumulative fraction") +
    theme_house()
}

# ---- (h) insets: one omega site up close: the mesh there with DCVs placed, and the EM image there ------------------
# The site and its EM field come from python/em_panels/omega_slnv_em_inset.py (pic 12 of CATMAID 1861: an omega3 fusion profile
# on the axon, the best-registered of the example's sites). The mesh inset crops the neuron's FlyWire mesh to the same
# 2 um field (and +-1.5 um in depth) around the site's FlyWire-frame position and draws it translucent, because the DCVs
# are inside it; the model DCVs, presynapses and annotated points in that box are drawn as in the main view.
OM_EM_PNG  <- "data/derived/omega_slnv_em_inset.png"
OM_EM_JSON <- "data/derived/omega_slnv_em_inset.json"
OM_MESH    <- "data/cache/omega_slnv_example_mesh.rds"   # gitignored; fafbseg::read_cloudvolume_meshes(OM_EXAMPLE), ~20 s
# Both insets show the central OM_FIELD_UM of the site (the EM cropped from the python script's 2 um field), so
# the fusion profile is large enough to read, and the mesh inset projects only +-OM_DEPTH_UM (still a projection,
# which the legend says, against one section).
OM_FIELD_UM <- 1
OM_DEPTH_UM <- 0.5
OM_BAR_UM   <- 0.25      # inset scale bar, labelled on the inset

.om_mesh <- function(root = OM_EXAMPLE) {
  if (!file.exists(OM_MESH)) {
    m <- fafbseg::read_cloudvolume_meshes(root)
    if (!inherits(m, "mesh3d")) m <- m[[1]]
    saveRDS(m, OM_MESH)
  }
  readRDS(OM_MESH)
}

#' The site box in FlyWire nm: centre, half-width in x/y, half-depth in z.
.om_site <- function() {
  s <- jsonlite::fromJSON(OM_EM_JSON)
  if (OM_FIELD_UM > s$field_um) stop(".om_site: OM_FIELD_UM ", OM_FIELD_UM, " um exceeds the fetched EM field (", s$field_um, " um)")
  list(c = s$flywire_nm, half = OM_FIELD_UM * 1000 / 2, depth = OM_DEPTH_UM * 1000, meta = s)
}

#' A box outline (um, main-panel frame: x, -y) marking the zoomed site on the full neuron.
.om_site_box <- function(st) {
  data.frame(xmin = (st$c[1] - st$half) / 1000, xmax = (st$c[1] + st$half) / 1000,
             ymin = -(st$c[2] + st$half) / 1000, ymax = -(st$c[2] - st$half) / 1000)
}

# Untitled: save_panel() strips titles from the _main asset, insets included, so the legend says which is which. The
# border takes the site box's colour, which is what ties both insets to the box on the full neuron.
# Box, leaders and inset borders are ink: the model DCVs take `dcv_em` amber, and an amber box would be lost
# among amber DCVs at the site it marks.
.om_inset_theme <- function() ggplot2::theme_void(base_family = "Helvetica") +
  ggplot2::theme(panel.border = ggplot2::element_rect(fill = NA, colour = house_col("ink"), linewidth = 0.6),
                 legend.position = "none", plot.margin = ggplot2::margin(0, 0, 0, 0))

#' A labelled scale bar in an inset's bottom corner (field coordinates `lim_x`, `lim_y`, um). `on_em`: white bar and label
#' on a dark plate, because ink on mid-grey EM vanishes at print size. The label is wider than the bar, so
#' the plate is sized to the label.
#' The EM bar is bottom-right (house rule): the plate covers tissue in any corner, so the rule decides.
#' The mesh bar stays bottom-left, nudged to the frame: no bar-plus-label box (0.39 x 0.13 of the field) is free
#' of the mesh anywhere in the 1 um field, and the bottom-left is the only one free of DCV dots and the docked
#' triangle. The label sits on the pale mesh, clear of every dot.
.om_bar <- function(lim_x, lim_y, on_em = FALSE) {
  f <- diff(lim_x)
  if (on_em) { x1 <- lim_x[2] - 0.12 * f; x0 <- x1 - OM_BAR_UM; y <- lim_y[1] + 0.08 * f }
  else       { x0 <- lim_x[1] + 0.075 * f; x1 <- x0 + OM_BAR_UM; y <- lim_y[1] + 0.04 * f }
  xm <- (x0 + x1) / 2
  col <- if (on_em) "white" else house_col("ink")
  lab <- paste0(OM_BAR_UM * 1000, " nm")
  list(
    if (on_em) ggplot2::annotate("rect", xmin = xm - 0.21 * f, xmax = xm + 0.21 * f, ymin = y - 0.05 * f, ymax = y + 0.17 * f,
                                 fill = house_col("ink"), colour = NA, alpha = 0.75),
    ggplot2::annotate("segment", x = x0, xend = x1, y = y, yend = y, linewidth = 0.6, colour = col),
    ggplot2::annotate("text", x = (x0 + x1) / 2, y = y + 0.03 * f, label = lab, vjust = 0, size = pt_size(HOUSE_PT$text),
                      family = "Helvetica", colour = col))
}

#' (h, inset 1) the mesh around the site, translucent, with the DCVs placed.
panel_omega_mesh_inset <- function(x, root = OM_EXAMPLE) {
  st <- .om_site(); cl <- .om_cols()
  inbox <- function(X, Y, Z) abs(X - st$c[1]) < st$half & abs(Y - st$c[2]) < st$half & abs(Z - st$c[3]) < st$depth
  m <- .om_mesh(root); v <- t(m$vb[1:3, ])
  keep <- colSums(matrix(inbox(v[, 1], v[, 2], v[, 3])[m$it], nrow = 3)) == 3
  if (!any(keep)) stop("panel_omega_mesh_inset: no mesh face inside the site box -- the site and the mesh do not share a frame")
  it <- m$it[, keep, drop = FALSE]
  tri <- data.frame(f = rep(seq_len(ncol(it)), each = 3), X = v[as.vector(it), 1] / 1000, Y = -v[as.vector(it), 2] / 1000)
  md <- x$md[x$md$root_783 == root, ]; md <- md[inbox(md$x, md$y, md$z), ]
  pr <- x$pre[x$pre$root_783 == root, ]; pr <- pr[inbox(pr$x, pr$y, pr$z), ]
  a  <- x$a[x$a$root_783 == root & x$a$kind %in% c("omega", "docked"), ]; a <- a[inbox(a$x_fw, a$y_fw, a$z_fw), ]
  lim_x <- (st$c[1] + c(-1, 1) * st$half) / 1000; lim_y <- -(st$c[2] + c(1, -1) * st$half) / 1000
  ggplot2::ggplot() +
    # translucent: the DCVs sit inside the cable, so an opaque mesh would hide what the inset is for;
    # 0.35 keeps the mesh visible, and the DCVs are drawn on top
    ggplot2::geom_polygon(data = tri, ggplot2::aes(X, Y, group = f), fill = unname(paper.cols[["structural_grey"]]),
                          alpha = 0.35, colour = NA) +
    ggplot2::geom_point(data = md, ggplot2::aes(x / 1000, -y / 1000), colour = cl[["model DCV"]], size = 0.9, alpha = 0.8, stroke = 0) +
    ggplot2::geom_point(data = pr, ggplot2::aes(x / 1000, -y / 1000), colour = cl[["presynapse"]], shape = 3, size = 0.8, stroke = 0.3) +
    ggplot2::geom_point(data = a, ggplot2::aes(x_fw / 1000, -y_fw / 1000, shape = kind, fill = kind), colour = house_col("ink"),
                        size = 1.6, stroke = 0.25) +
    ggplot2::scale_shape_manual(values = .OM_SHAPE) + ggplot2::scale_fill_manual(values = cl[c("omega", "docked")]) +
    .om_bar(lim_x, lim_y) +
    ggplot2::coord_equal(xlim = lim_x, ylim = lim_y, expand = FALSE) +
    .om_inset_theme()
}

#' (h, inset 2) the EM at the same site: one FAFB14 section, nothing drawn on the tissue but a ring at the site.
panel_omega_em_inset <- function() {
  st <- .om_site(); f <- OM_FIELD_UM
  img <- png::readPNG(OM_EM_PNG)
  # crop the fetched field (st$meta$field_um, centred on the site) to its central OM_FIELD_UM
  n <- nrow(img); k <- round(n * f / st$meta$field_um); o <- (n - k) %/% 2
  img <- img[o + seq_len(k), o + seq_len(k)]
  ring <- data.frame(t = seq(0, 2 * pi, length.out = 60))
  ggplot2::ggplot() +
    ggplot2::annotation_raster(img, xmin = 0, xmax = f, ymin = 0, ymax = f, interpolate = TRUE) +
    # the annotated site, as a ring 0.3 um across: the hand annotation is not pixel-accurate, so a ring, not a point
    ggplot2::geom_path(data = ring, ggplot2::aes(f / 2 + 0.15 * cos(t), f / 2 + 0.15 * sin(t)),
                       colour = paper_col("dcv_em"), linewidth = 0.5, linetype = "22") +
    .om_bar(c(0, f), c(0, f), on_em = TRUE) +
    ggplot2::coord_equal(xlim = c(0, f), ylim = c(0, f), expand = FALSE) +
    .om_inset_theme()
}

build_omega_slnv <- function(w = OM_THIRD_W, h = 2.9 / 0.625) {   # S11(h): a third of the row, not half
  x <- .om_read()
  # the site box on the full neuron, then the two insets in the empty right half of the frame (the neuron arcs from
  # bottom left to top right; the scale bar and key keep the bottom strip)
  st <- .om_site()
  # The insets are placed in the neuron's own data frame (annotation_custom), not by patchwork npc, so leader
  # lines from the site box can end exactly on their corners. The stack fills the empty right of the frame,
  # between the arching neuron and the scale bar.
  md <- x$md[x$md$root_783 == OM_EXAMPLE, ]
  xr <- range(md$x) / 1000; yr <- range(-md$y) / 1000; dx <- diff(xr); dy <- diff(yr)
  S <- 0.40 * dx; gap <- 0.03 * dy; ix <- c(xr[2] - S, xr[2])
  top <- yr[1] + 0.78 * dy
  i1 <- c(top - S, top); i2 <- c(top - 2 * S - gap, top - S - gap)
  b <- .om_site_box(st)
  lead <- data.frame(x = c(b$xmax, b$xmax), y = c(b$ymax, b$ymin), xend = ix[1], yend = c(i1[2], i2[1]))
  p <- panel_omega_example(x) +
    ggplot2::geom_segment(data = lead, ggplot2::aes(x = x, y = y, xend = xend, yend = yend), colour = house_col("ink"),
                          linewidth = 0.3, inherit.aes = FALSE) +
    ggplot2::geom_rect(data = b, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                       fill = NA, colour = house_col("ink"), linewidth = 0.7, inherit.aes = FALSE) +
    ggplot2::annotation_custom(ggplot2::ggplotGrob(panel_omega_mesh_inset(x)), xmin = ix[1], xmax = ix[2], ymin = i1[1], ymax = i1[2]) +
    ggplot2::annotation_custom(ggplot2::ggplotGrob(panel_omega_em_inset()), xmin = ix[1], xmax = ix[2], ymin = i2[1], ymax = i2[2])
  save_panel(p, "cell_dcv_omega_slnv_example_fafb", w, h, fig = "figure_3", h_main = h)
  # S12(h) is the target-centred profile; no distance ECDF is drawn
  z <- .om_zone(x); a <- x$a
  om <- a$d_presyn_nm[a$kind == "omega"]; dk <- a$d_presyn_nm[a$kind == "docked"]
  m <- jsonlite::fromJSON("data/derived/presynapse/omega_slnv_summary.json")
  write_stat_sidecar(file.path("figures", "figure_3", "links", "cell_dcv_omega_slnv_distance_fafb"),
    "s-LNv fusion (omega) and docked DCVs vs presynapses and model DCVs (FAFB, 7 s-LNv)", c(
      sprintf("Annotated: %d omega, %d docked, %d synapse points; 7 CATMAID skeletons matched to 7 distinct FAFB s-LNv (vote %.2f-%.2f)",
              sum(a$kind == "omega"), sum(a$kind == "docked"), sum(a$kind == "synapse"), min(m$neurons_matched$vote_frac), max(m$neurons_matched$vote_frac)),
      sprintf("FAFB14 -> FlyWire shift: median %.0f nm", m$transform_shift_nm_median),
      sprintf("To nearest own presynapse, median: omega %.0f nm; docked %.0f nm; model DCVs within 3 um of an annotated site %.0f nm (n = %d)",
              stats::median(om), stats::median(dk), stats::median(z$d_presyn_nm), nrow(z)),
      sprintf("Wilcoxon vs same-zone model DCVs: omega p = %.2g; docked p = %.2g",
              stats::wilcox.test(om, z$d_presyn_nm)$p.value, stats::wilcox.test(dk, z$d_presyn_nm)$p.value),
      "Dashed: median distance between a neuron's presynapse and its nearest other presynapse (the 8 s-LNv neurons the meta types s-LNv_b; FlyWire 783, full synapse table)",
      sprintf("Annotated DCVs to nearest model DCV of the same neuron: median %.0f nm (omega), %.0f nm (docked); the FAFB14 -> FlyWire transform is fafbseg's (flywire_v1_inverse, mip 4)",
              stats::median(a$d_own_dcv_nm[a$kind == "omega"]), stats::median(a$d_own_dcv_nm[a$kind == "docked"])),
      "Source annotations: Hofbauer et al., Eur J Neurosci (doi 10.1111/ejn.16294), via T. McKim (thm branch)",
      "producer: python/presynapse/omega_slnv.py (transform, matching, distances); R/figures/panels_omega_slnv.R (panels)"))
  invisible(x)
}


# ---- (h): counting around each site -------------------------------------------------------------------
# Own FAFB-CELL DCVs within r of each fusion site, docked DCV and presynapse in the same scored stretches,
# as a ratio to presynapses; 95% intervals by resampling neurons (7), so one DCV-rich neuron cannot carry it.
# Counts from python/presynapse/omega_slnv_sites.py (data/derived/omega_slnv_site_counts.csv); p from its
# within-neuron label permutation (data/derived/omega_slnv_site_tests.csv). `set` selects all detections or
# one NP class.
OM_COUNTS <- "data/derived/omega_slnv_site_counts.csv"
OM_TESTS <- "data/derived/omega_slnv_site_tests.csv"

omega_site_profile <- function(set = "all", nboot = 2000, seed = 3) {
  C <- readr::read_csv(OM_COUNTS, show_col_types = FALSE, col_types = readr::cols(root_783 = "c"))
  C <- C[C$set == set, ]
  roots <- unique(C$root_783); set.seed(seed)
  ratio <- function(d) {
    m <- stats::aggregate(n ~ site + radius_nm, d, mean)
    p <- m[m$site == "presynapse", c("radius_nm", "n")]; names(p)[2] <- "pre"
    m <- merge(m[m$site != "presynapse", ], p, by = "radius_nm"); m$ratio <- m$n / m$pre; m
  }
  obs <- ratio(C)
  bs <- do.call(rbind, lapply(seq_len(nboot), function(i) {
    pick <- sample(roots, replace = TRUE)
    d <- do.call(rbind, lapply(seq_along(pick), function(j) transform(C[C$root_783 == pick[j], ], root_783 = paste0(pick[j], "_", j))))
    transform(ratio(d), b = i)
  }))
  ci <- stats::aggregate(ratio ~ site + radius_nm, bs, function(v) stats::quantile(v, c(0.025, 0.975), na.rm = TRUE))
  ci <- data.frame(site = ci$site, radius_nm = ci$radius_nm, lo = ci$ratio[, 1], hi = ci$ratio[, 2])
  merge(obs, ci, by = c("site", "radius_nm"))
}

panel_omega_profile <- function(d) {
  cl <- .om_cols()
  t <- readr::read_csv(OM_TESTS, show_col_types = FALSE)
  t <- t[t$set == "all" & t$contrast %in% c("omega - presynapse", "docked - presynapse"), ]
  t$site <- sub(" - presynapse", "", t$contrast)
  d <- merge(d, t[, c("site", "radius_nm", "p_perm")], by = c("site", "radius_nm"))
  d$star <- ifelse(d$p_perm < 0.01, "**", ifelse(d$p_perm < 0.05, "*", ""))
  # a star sits beyond the end of the bar that points away from 1 (below a depletion, above an excess), at half
  # height, so it does not land on the dashed line or leave the panel
  d$star_y <- ifelse(d$ratio < 1, d$lo, d$hi); d$star_vj <- ifelse(d$ratio < 1, 1.1, -0.2)
  pd <- ggplot2::position_dodge(width = 0.06)   # 0.06: each pair straddles its tick
  ggplot2::ggplot(d, ggplot2::aes(radius_nm / 1000, ratio, colour = site, shape = site, fill = site)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, colour = house_col("ink")) +
    ggplot2::geom_line(position = pd, linewidth = 0.45) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.4, position = pd) +
    ggplot2::geom_point(position = pd, size = 1.4, colour = house_col("ink"), stroke = 0.25) +
    house_text(ggplot2::aes(y = star_y, label = star, vjust = star_vj), colour = house_col("ink"), position = pd, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = cl[c("omega", "docked")], name = NULL, labels = .OM_LABS, guide = guide_house_keys(nrow = 1)) +
    ggplot2::scale_fill_manual(values = cl[c("omega", "docked")], name = NULL, labels = .OM_LABS, guide = guide_house_keys(nrow = 1)) +
    ggplot2::scale_shape_manual(values = .OM_SHAPE, name = NULL, labels = .OM_LABS, guide = guide_house_keys(nrow = 1)) +
    ggplot2::scale_x_log10(breaks = c(0.25, 0.5, 1, 2), labels = c("0.25", "0.5", "1", "2")) +
    ggplot2::scale_y_log10(breaks = c(0.25, 0.5, 1, 2), labels = c("0.25", "0.5", "1", "2"),
                           expand = ggplot2::expansion(mult = c(0.12, 0.12))) +   # room for the stars
    logticks_paper() +   # both axes are log
    ggplot2::labs(x = "radius (\u00b5m)", y = "DCV density relative to presynapses") +   # 1 = as dense as at presynapses
    theme_house()
}

# S12(i) and (j) are half the row's height (an insulin-producing cell's clusters are S12 (k, l)): (h) spans the last row and (i, j) sit above (k, l) beside it, so the page stays under 9 in.
build_fig3_omega_profile <- function(w = OM_THIRD_W, h = 1.4 / 0.625) {   # S11(i): a third of the row, not half
  d <- omega_site_profile("all")
  save_panel(panel_omega_profile(d), "cell_dcv_omega_slnv_profile_fafb", w, h, fig = "figure_3", h_main = h)
  t <- readr::read_csv(OM_TESTS, show_col_types = FALSE); t <- t[t$set == "all", ]
  write_stat_sidecar(file.path("figures", "figure_3", "links", "cell_dcv_omega_slnv_profile_fafb"),
    "FAFB-CELL DCVs around fusion (omega) sites, docked DCVs and presynapses in the same scored stretches (7 s-LNv)",
    c(sprintf("Sites: %d omega, %d docked, %d presynapses (within 3 um of an annotated site)", t$n_a[t$contrast == "omega - presynapse"][1],
              t$n_a[t$contrast == "docked - presynapse"][1], t$n_b[1]),
      apply(t, 1, function(r) sprintf("r = %s nm, %s: mean %.2f vs %.2f, permutation p = %.3g", r[["radius_nm"]], r[["contrast"]],
                                      as.numeric(r[["mean_a"]]), as.numeric(r[["mean_b"]]), as.numeric(r[["p_perm"]]))),
      "Intervals: 95%, resampling neurons (2,000); p: target labels permuted within neuron (5,000)",
      "Caveat: at 250 nm, hand-annotated points sit on the membrane while FlyWire presynapse points sit at the T-bar",
      "producer: python/presynapse/omega_slnv_sites.py (counts, tests); R/figures/panels_omega_slnv.R (panel)"))
  invisible(d)
}


# ---- (i) where the model's DCVs sit, relative to fusion sites, pre- and postsynapses, leaf nodes and branch points --
# DCVs on the scored cable within 1 um of each kind of target, per um of that cable, over the neuron's mean DCV
# density on scored cable (axon + trunk, which Hofbauer et al. scored section by section). One point per s-LNv_b
# (6 with skeletons). From python/presynapse/omega_slnv_targets.py -> data/derived/presynapse/omega_slnv_targets_union_density.csv.
OM_DENS <- "data/derived/presynapse/omega_slnv_targets_union_density.csv"

panel_omega_targets <- function(radius = 1) {
  d <- readr::read_csv(OM_DENS, show_col_types = FALSE, col_types = readr::cols(root_783 = "c"))
  d <- d[d$radius_um == radius, ]
  # branch points come from python/presynapse/omega_slnv_targets.py; drawn when the union-density table
  # carries them.
  # Soma is not added: the scored cable is axon + trunk, which excludes the soma by design.
  lv <- c(omega = "fusion sites", presynapse = "presynapses", docked = "docked DCVs", leaf = "branch tips", branch = "branch points",
          postsynapse = "postsynapses")
  lv <- lv[names(lv) %in% d$target]
  d$lab <- factor(lv[d$target], levels = unname(lv))
  m <- stats::aggregate(density_ratio ~ lab, d, stats::median)
  cl <- c(omega = .om_cols()[["omega"]], presynapse = .om_cols()[["presynapse"]], docked = .om_cols()[["docked"]],
          leaf = house_col("context"), branch = house_col("context"), postsynapse = house_col("context"))[names(lv)]
  names(cl) <- unname(lv)
  ggplot2::ggplot(d, ggplot2::aes(lab, density_ratio)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, colour = house_col("ink")) +
    ggplot2::geom_line(ggplot2::aes(group = root_783), colour = house_col("context"), linewidth = 0.2, alpha = 0.6) +
    ggplot2::geom_point(ggplot2::aes(colour = lab, shape = lab), size = 1.1, alpha = 0.8) +
    ggplot2::geom_point(data = m, ggplot2::aes(colour = lab), shape = 95, size = 7) +
    # no per-site fold labels: the median bars show them; the values are in the stats sidecar
    ggplot2::scale_colour_manual(values = cl, guide = "none") +
    # docked DCVs as triangles here too
    ggplot2::scale_shape_manual(values = stats::setNames(ifelse(names(cl) == "docked DCVs", 17, 16), names(cl)), guide = "none") +
    ggplot2::scale_y_log10(breaks = c(0.25, 0.5, 1, 2, 4, 8), labels = c("0.25", "0.5", "1", "2", "4", "8"),
                           # the top is data-driven, so no fusion point is dropped
                           limits = c(min(0.2, 0.9 * min(d$density_ratio)), max(6, 1.1 * max(d$density_ratio)))) +
    logticks_paper(sides = "l") +
    ggplot2::labs(x = "site type", y = "DCV density relative to neuron mean") +
    theme_house(legend = "none") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1))
}

# h: (i)'s height + 0.29 in. The rotated site labels and "site type" take 0.29 in more below the axis than
# (i)'s labels and key, so taller by exactly that difference both plot areas span the same height and the row
# does not grow.
build_fig3_omega_targets <- function(w = (PAGE_W / 3 - 8 / 72) / 0.625, h = 1.4 / 0.625 + 0.29) {
  save_panel(panel_omega_targets(), "cell_dcv_omega_slnv_targets_fafb", w, h, fig = "figure_3", h_main = h)
  d <- readr::read_csv(OM_DENS, show_col_types = FALSE, col_types = readr::cols(root_783 = "c"))
  w1 <- tidyr::pivot_wider(d[d$radius_um == 1, c("root_783", "target", "density_ratio")], names_from = target, values_from = density_ratio)
  lines <- unlist(lapply(c(0.5, 1, 2), function(rr) {
    x <- d[d$radius_um == rr, ]
    vapply(split(x, x$target), function(g) sprintf("r %.1f um  %-11s median %.2f (range %.2f-%.2f); above 1 in %d of %d; cable covered %.1f%%, DCVs %.1f%%",
      rr, g$target[1], stats::median(g$density_ratio), min(g$density_ratio), max(g$density_ratio), sum(g$density_ratio > 1), nrow(g),
      100 * stats::median(g$cable_frac), 100 * stats::median(g$dcv_frac)), "") }))
  write_stat_sidecar(file.path("figures", "figure_3", "links", "cell_dcv_omega_slnv_targets_fafb"),
    "DCV density on cable near each target type, relative to the neuron's mean (s-LNv, scored axon + trunk)", c(lines,
      sprintf("Fusion vs presynapse at 1 um: higher in %d of %d neurons; Wilcoxon signed-rank p = %.2f", sum(w1$omega > w1$presynapse), nrow(w1),
              stats::wilcox.test(w1$omega, w1$presynapse, paired = TRUE)$p.value),
      "720575940642237344 has no cached skeleton and is not used; skeleton labels 2 + 4 carry 98.5% of the annotations.",
      "producer: python/presynapse/omega_slnv_targets.py (density); R/figures/panels_omega_slnv.R (panel)"))
}
