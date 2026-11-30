########################################################################
#### Figure 3d, e -- two neurons whose NP-DCVs gather in packets, as  ####
#### meshes                                                            ####
########################################################################
#
# PACKETS. A packet is a stretch of cable, a geodesic ball of
# 0.5-4 um path radius, holding >= 5 off-synapse NP-DCVs (> 1 um from every own presynapse) and significantly more than
# uniform placement on the neuron's eligible cable predicts (Kulldorff Poisson scan, Monte Carlo over every window and
# scale; python/presynapse/dcv_packets.py). Colors: NP-DCVs at the neuron's own presynapses near-black, away and in a packet olive (paper_col dcv),
# away and scattered amber (dcv_em); own presynapses red dots, drawn over every DCV except those in packets, which stay
# on top. DCVs within 5 um (geodesic) or 10 um (Euclidean) of the soma are left out, as from every share on the page.
#
# THE NEURONS (unchanged by the packet rebuild). 3d VP1m+VP2_lvPN1 720575940626682682 (ASB 2026-11-03: the most
# DCV-rich antennal-lobe PN). 3e FB1A 720575940629229586 (ASB 2026-11-07: "a cell type with obvious cluster packets";
# chosen as the top type of the old voxel ranking, it now ranks in the upper tenth of 3(g)).
#
# Visibility (figure 3 reviews, 2026-11-04): the mesh is opaque mid_grey; scattered DCVs are drawn smaller than those in
# packets, which are drawn largest and last. The colour key is drawn once, as a strip under 3(d). Each asset is one
# neuron: the whole arbour (left) and a zoom on its densest packet window (right, boxed on the left view).
#
# INPUTS. data/derived/presynapse/dcv_packets_exemplar_dcv.csv.gz (every arbour NP-DCV of the exemplars with x, y, z, `off` and
# `packet`) and data/derived/presynapse/dcv_packets_exemplar_pre.csv.gz (own presynapses), from python/presynapse/dcv_packets.py --stage export
# (O2 script dcv_packets.sh); the per-neuron shares from data/derived/presynapse/packet_shares_per_neuron.csv
# (R/process/build_packet_shares.R), or for a neuron outside the cohort, data/derived/presynapse/dcv_packets_exemplar_rows.csv.
# The neuron mesh from data/cache/ (gitignored), else data/fafb/cluster_meshes/<root>.rds, else
# fafbseg::read_cloudvolume_meshes(). All in FlyWire space, so no transform.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_cluster_exemplar_mesh.R")
#   build_cluster_exemplar_mesh_panels(); build_ipc_cluster_panels()

suppressMessages({ library(dplyr); library(ggplot2); library(patchwork); library(nat); library(nat.ggplot) })

# label = cell type, value = root; the stem each is saved under is in CXM_STEMS (the names figure_3() reads)
CXM_EXEMPLARS <- c(
  `VP1m+VP2_lvPN1` = "720575940626682682",   # 3d; see the header
  FB1A = "720575940629229586")                # 3e
CXM_STEMS <- c(`VP1m+VP2_lvPN1` = "cell_dcv_cluster_exemplar_pn_fafb", FB1A = "cell_dcv_cluster_exemplar_fb1a_fafb")
CXM_FACES  <- 30000L
CXM_W      <- (PAGE_W / 2 - 8 / 72) / 0.625
CXM_H      <- 3.2
CXM_ROT    <- local({ m <- diag(4); m[2, 2] <- -1; m })   # frontal view, dorsal up
CXM_ZOOM   <- 0.22   # side of the zoom window, as a fraction of the longer arbour span

.cxm_rot <- function(x, y, z, rot = CXM_ROT) {
  r <- rot[1:3, 1:3] %*% rbind(x, y, z)
  data.frame(X = r[1, ], Y = r[2, ])
}

.cxm_mesh <- function(id) {
  f <- file.path("data/cache", paste0("cluster_exemplar_mesh_", id, ".rds"))
  g <- file.path("data/fafb/cluster_meshes", paste0(id, ".rds"))   # the cluster-gallery cache: same FlyWire meshes
  if (!file.exists(f)) {
    dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
    m <- if (file.exists(g)) readRDS(g) else fafbseg::read_cloudvolume_meshes(id)
    if (inherits(m, "neuronlist") || (is.list(m) && !inherits(m, "mesh3d"))) m <- m[[1]]
    if (ncol(m$it) > CXM_FACES) m <- Rvcg::vcgQEdecim(m, tarface = CXM_FACES, silent = TRUE)
    saveRDS(m, f)
  }
  readRDS(f)
}

CXM_DCV <- "data/derived/presynapse/dcv_packets_exemplar_dcv.csv.gz"
CXM_PRE <- "data/derived/presynapse/dcv_packets_exemplar_pre.csv.gz"
CXM_CLASSES <- c("at its own presynapses", "away, in packets", "away, scattered")

.cxm_read <- function(f, id) {
  if (!file.exists(f)) stop("panels_cluster_exemplar_mesh: ", f, " ABSENT. Produce it with O2 script dcv_packets.sh ",
                            "(python/presynapse/dcv_packets.py --ids ... then --stage export)")
  x <- utils::read.csv(gzfile(f), colClasses = c(root_783 = "character"))
  x <- x[x$root_783 == id, ]
  if (!nrow(x)) stop("panels_cluster_exemplar_mesh: ", id, " has no rows in ", f, "; add it to the --ids of O2 script dcv_packets.sh")
  x
}

.cxm_dcv <- function(id, rot = CXM_ROT) {
  d <- .cxm_read(CXM_DCV, id)
  d$where <- factor(ifelse(!as.logical(d$off), CXM_CLASSES[1], ifelse(d$packet >= 0, CXM_CLASSES[2], CXM_CLASSES[3])),
                    levels = CXM_CLASSES)
  cbind(d, .cxm_rot(d$x, d$y, d$z, rot))
}

.cxm_pre <- function(id, rot = CXM_ROT) {
  p <- .cxm_read(CXM_PRE, id)
  cbind(p, .cxm_rot(p$x, p$y, p$z, rot))
}

#' the neuron's packet shares: its row of data/derived/presynapse/packet_shares_per_neuron.csv (the figure 3(g) cohort), or, for a
#' neuron outside the cohort (the S11 insulin-producing cell), its compartments in data/derived/presynapse/dcv_packets_exemplar_rows.csv.
#' `n_drawn` the off-synapse pool of the drawn table: it must equal the row's n_off, or the dots and the numbers differ and
#' the function warns
.cxm_shares <- function(id, n_drawn = NA) {
  r <- utils::read.csv("data/derived/presynapse/packet_shares_per_neuron.csv", colClasses = c(root_783 = "character"))
  r <- r[r$root_783 == id, ]
  src <- "figure 3(g) cohort, data/derived/presynapse/packet_shares_per_neuron.csv"
  if (!nrow(r)) {
    e <- utils::read.csv("data/derived/presynapse/dcv_packets_exemplar_rows.csv", colClasses = c(root_783 = "character"))
    e <- e[e$root_783 == id & e$pool == "off" & e$status == "ok", ]
    z <- function(x) ifelse(is.na(x), 0, x)
    r <- data.frame(n_off = sum(e$n), share = sum(z(e$uni_share) * e$n) / sum(e$n),
                    share_null = sum(z(e$uni_null_share) * e$n) / sum(e$n), share_cal = sum(z(e$cal_share) * e$n) / sum(e$n),
                    n_packets = sum(z(e$uni_n_packets)))
    src <- "not in the cohort; data/derived/presynapse/dcv_packets_exemplar_rows.csv"
  }
  if (!is.na(n_drawn) && n_drawn != r$n_off)
    warning("panels_cluster_exemplar_mesh: ", id, " draws ", n_drawn, " off-synapse DCVs but the share table has ", r$n_off,
            " -- the render table and the packet run differ; re-run O2 script dcv_packets.sh", call. = FALSE)
  r$line <- sprintf("packets (%s): %.1f%% of %d off-synapse NP-DCVs in %d packets; chance (same rule, uniform placements) %.1f%%; with the calibre-dependent expectation %.1f%%",
                    src, 100 * r$share, as.integer(r$n_off), as.integer(r$n_packets), 100 * r$share_null, 100 * r$share_cal)
  r
}

#' the square window (side = CXM_ZOOM x the longer span) holding the most DCVs in packets in its inner 80%
.cxm_window <- function(d, span) {
  h <- d[d$where == "away, in packets", ]
  if (!nrow(h)) stop("no DCVs in packets to centre a zoom on")
  s <- span * CXM_ZOOM
  g <- expand.grid(cx = seq(min(h$X), max(h$X), length.out = 40),
                   cy = seq(min(h$Y), max(h$Y), length.out = 40))
  # counted in the INNER 80% of the window, so the chosen clusters are not cut by its edge (2026-11-02)
  g$n <- mapply(function(cx, cy) sum(abs(h$X - cx) < 0.4 * s & abs(h$Y - cy) < 0.4 * s), g$cx, g$cy)
  b <- g[which.max(g$n), ]
  list(x = b$cx + c(-1, 1) * s / 2, y = b$cy + c(-1, 1) * s / 2)
}

#' scale bar drawn in a band BELOW the frame [xl, yl] (clip off), so it never lands on the anatomy; `um` is the
#' largest of 1/2/5/10/20/50/100 um that is at most a fifth of the frame width
.cxm_bar <- function(xl, yl, y0 = yl[1] - diff(yl) * 0.05) {
  um <- max(Filter(function(u) u * 1000 <= diff(xl) / 5, c(1, 2, 5, 10, 20, 50, 100)))
  x0 <- xl[1] + diff(xl) * 0.02
  list(annotate("segment", x = x0, xend = x0 + um * 1000, y = y0, yend = y0,
                colour = house_col("ink"), linewidth = 0.6, lineend = "butt"),
       annotate("text", x = x0 + um * 1000 + diff(xl) * 0.02, y = y0, label = paste(um, "µm"),
                hjust = 0, vjust = 0.5, size = pt_size(7), family = "Helvetica",
                colour = house_col("ink")))
}

#' TRUE when the cell type is DCV-rich: median FAFB soma NP-DCV density over its neurons above data/thresholds/peptidergic_threshold.rds
#' (the house marking of a DCV-rich type name is bold black). Needs fafb.meta from load_light.R; warns and returns FALSE
#' without it.
.cxm_dcv_rich <- function(type) {
  if (!exists("fafb.meta")) { warning(".cxm_dcv_rich: fafb.meta absent -- ", type, " drawn plain, not checked", call. = FALSE)
    return(FALSE) }
  rc <- dcv_rich_cut("fafb")
  if (!rc$col %in% names(fafb.meta)) stop(".cxm_dcv_rich: fafb.meta has no `", rc$col, "` (NP-DCV soma density).", call. = FALSE)
  v <- fafb.meta[[rc$col]][fafb.meta$cell_type %in% type]
  isTRUE(stats::median(v, na.rm = TRUE) > rc$cut)
}

# The class key as its own strip, drawn ONCE below 3(d) (figure 3 review, 2026-11-04: inside the render it sat on (e)'s
# descending branch, and it was drawn twice). Two rows of two; dots carry the colour, black words the meaning.
.cxm_key_strip <- function(cols, pre_col, vertical = FALSE) {
  # "NP-DCVs": the drawn DCVs are NP-DCVs only (ASB 2026-11-09: say NP-DCV wherever the data are NP-DCVs)
  lab <- c(`at its own presynapses` = "NP-DCVs at own presynapses", `away, in packets` = "NP-DCVs away, in packets",
           `away, scattered` = "NP-DCVs away, scattered")
  # packets and scattered on the left (the claim), the two presynapse classes on the right
  k <- data.frame(t = c(lab[names(cols)], "own presynapses"), col = c(unname(cols), pre_col))[c(2, 3, 1, 4), ]
  k$x <- c(0.02, 0.02, 0.52, 0.52); k$y <- c(0.72, 0.22, 0.72, 0.22)
  if (vertical) { k$x <- 0.04; k$y <- c(0.68, 0.56, 0.44, 0.32) }   # one column (the S11(k) cell, beside its render)
  ggplot(k) + geom_point(aes(x, y), colour = k$col, size = 1.4, shape = 16) +
    geom_text(aes(x + if (vertical) 0.06 else 0.022, y, label = t), hjust = 0, vjust = 0.5, size = pt_size(HOUSE_PT$text),
              family = "Helvetica", colour = "black") +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    theme_void(base_family = "Helvetica")
}

#' `rot` the 4 x 4 view matrix (frontal by default; the S11 insulin-producing cell lies on its side); `pt_whole` the
#' dot size of the whole-arbour view; `box` FALSE leaves the zoom window unmarked (a panel drawing only `whole`)
panel_cluster_exemplar_mesh <- function(id, label, rot = CXM_ROT, pt_whole = 0.25, box = TRUE) {
  m <- .cxm_mesh(id); d <- .cxm_dcv(id, rot); pre <- .cxm_pre(id, rot)
  mv <- .cxm_rot(m$vb[1, ], m$vb[2, ], m$vb[3, ], rot)
  xr <- range(mv$X); yr <- range(mv$Y); span <- max(diff(xr), diff(yr))
  win <- .cxm_window(d, span)
  # Figure 3 review (2026-11-04): the mesh was structural_grey at alpha 0.22, so at drawn size (e)'s cable vanished and the
  # arbour read as scattered dots. It is now opaque mid_grey. DCVs at own presynapses are near-black (they sit under the
  # red presynapse dots). Scattered DCVs were dark grey, which at drawn size merged with both the mesh and the black
  # class (review 2026-11-04), so they take the saturated dcv_em amber, the house colour for DCVs on a mesh render.
  cols <- setNames(c(house_col("ink"), paper_col("dcv"), paper_col("dcv_em")),
                   levels(d$where))
  mesh_col <- paper_col("mid_grey")
  # sizes relative to `pt`: scattered DCVs smallest, those in packets largest, so the packets read first
  base <- function(pt) ggplot() +
    nat.ggplot::geom_neuron(m, rotation_matrix = rot, cols = c(mesh_col, mesh_col), alpha = 1) +
    # DCVs at presynapses, then scattered, then the neuron's own presynapses (red), then the DCVs in packets on top
    geom_point(data = d[d$where == "at its own presynapses", ], aes(X, Y, colour = where), size = pt, stroke = 0, shape = 16) +
    geom_point(data = d[d$where == "away, scattered", ], aes(X, Y, colour = where), size = 0.8 * pt, stroke = 0, shape = 16) +
    geom_point(data = pre, aes(X, Y), colour = paper_col("presynapse"), size = 0.8 * pt, stroke = 0, shape = 16) +
    geom_point(data = d[d$where == "away, in packets", ], aes(X, Y, colour = where), size = 1.6 * pt, stroke = 0, shape = 16) +
    scale_colour_manual(values = cols, name = NULL, drop = FALSE,
                        guide = guide_legend(override.aes = list(size = 2))) +
    theme_void(base_family = "Helvetica") + theme(legend.position = "none")
  pad <- 0.04 * span
  whole <- base(pt_whole) +
    (if (box) annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[1], ymax = win$y[2],
                       fill = NA, colour = house_col("ink"), linewidth = 0.3)) +
    # the type named on the render, not italic (italic is for gene symbols): bold black if DCV-rich, else plain
    annotate("text", x = xr[1], y = yr[2] + pad, label = label, hjust = 0, vjust = 0,
             size = pt_size(7), family = "Helvetica", fontface = if (.cxm_dcv_rich(label)) "bold" else "plain") +
    .cxm_bar(xr + c(-pad, pad), yr + c(-pad - 0.07 * span, pad), y0 = yr[1] - pad - 0.025 * span) +
    coord_equal(xlim = xr + c(-pad, pad), ylim = yr + c(-pad - 0.07 * span, pad), expand = FALSE, clip = "off")
  # Clipping stays ON (off lets the anatomy run past the frame); the frame is drawn as a rectangle and a white
  # band below it, inside the plotting range, carries the scale bar.
  band <- diff(win$y) * 0.12
  zoom <- base(0.7) +
    annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[1] - band, ymax = win$y[1],
             fill = "white", colour = NA) +
    annotate("rect", xmin = win$x[1], xmax = win$x[2], ymin = win$y[1], ymax = win$y[2],
             fill = NA, colour = house_col("ink"), linewidth = 0.4) +
    .cxm_bar(win$x, win$y, y0 = win$y[1] - band / 2) +
    coord_equal(xlim = win$x, ylim = c(win$y[1] - band, win$y[2]), expand = FALSE)
  tab <- table(d$where)
  sh <- .cxm_shares(id, n_drawn = sum(d$where != "at its own presynapses"))
  attr(whole, "cxm_stats") <- c(
    sprintf("Root %s (%s), FAFB whole-cell NP-DCVs of the figure 3 run; those within 5 um (geodesic) or 10 um (Euclidean) of the soma left out.",
            id, label),
    sprintf("%s: %d (%.1f%%)", names(tab), as.integer(tab), 100 * as.integer(tab) / sum(tab)),
    sprintf("own presynapses (red): %d", nrow(pre)),
    sprintf("drawn share of the off-synapse pool in packets: %.1f%%",
            100 * mean(d$where[d$where != "at its own presynapses"] == "away, in packets")),
    sh$line)
  list(whole = whole, zoom = zoom, key = .cxm_key_strip(cols, paper_col("presynapse")))
}

CXM_KEY_H <- 0.42   # saved inches of the key strip under 3(d)
.cxm_pair <- function(id, lab, key = FALSE) {
  pp <- panel_cluster_exemplar_mesh(id, lab)   # cell-type names keep their underscores (house rule)
  p <- pp$whole + pp$zoom + plot_layout(widths = c(1.35, 1)) & theme(legend.position = "none")
  if (key) p <- (p) / pp$key + plot_layout(heights = c(CXM_H, CXM_KEY_H))
  attr(p, "cxm_stats") <- attr(pp$whole, "cxm_stats")
  p
}

build_cluster_exemplar_mesh_panels <- function() {
  for (lab in names(CXM_EXEMPLARS)) {
    id <- CXM_EXEMPLARS[[lab]]
    stem <- CXM_STEMS[[lab]]
    key <- identical(stem, CXM_STEMS[[1]])   # the key once, under 3(d)
    p <- .cxm_pair(id, lab, key = key); pp <- list(whole = p)
    hh <- CXM_H + if (key) CXM_KEY_H else 0
    save_panel(p, stem, CXM_W, hh, fig = "figure_3", h_main = hh)
    writeLines(c(paste("Date:", Sys.Date()), attr(pp$whole, "cxm_stats")),
               file.path("figures/figure_3/links", paste0(stem, "_stats.txt")))
  }
  invisible(TRUE)
}

########################################################################
#### Figure S11 (k) -- an insulin-producing cell's packets              ####
########################################################################
#
# Wei-Chung Lee (Doc comment) liked an insulin-producing cell (IPC) example; ASB (2026-11-04) added one to S12. The cell,
# 720575940628199802, was CHOSEN POST HOC for the picture under the voxel cluster call (one of the 4 IPCs whose clusters
# did not pile up at the soma edge), and is kept on packets (ASB 2026-11-08: same neurons). It lies on its side (soma
# left, the descending neurite running right), in figure 3(d, e)'s colours, with its own key strip. Its skeleton carries
# only dendrite labels, so it is not in the figure 3(g) cohort; its shares come from the exemplar rows.
#
# No packet-spacing panel is drawn: packets have no placement null (random DCV placements give no packets at all), so
# packet-to-packet distance is reported as one Results/Methods sentence.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_cluster_exemplar_mesh.R"); build_ipc_cluster_panels()

IPC_EXEMPLAR <- "720575940628199802"
# on its side: x' = FlyWire y (dorsal -> ventral runs left -> right), y' = FlyWire x
IPC_ROT <- local({ m <- diag(4); m[1:2, 1:2] <- matrix(c(0, 1, 1, 0), 2); m })
# saved size for S12's last sub-row: (k) 16 of 24 columns since (l) was dropped, less the 8 pt letter gutter
IPC_K_W <- (PAGE_W * 16 / 24 - 8 / 72) / 0.625
IPC_H   <- 2.2

panel_ipc_cluster_exemplar <- function(id = IPC_EXEMPLAR) {
  pp <- panel_cluster_exemplar_mesh(id, "m_NSC_DILP", rot = IPC_ROT, pt_whole = 0.5, box = FALSE)
  # the key as one column at the right (the cell lies on its side, so the render is wide and height-limited; a key strip
  # below it took a fifth of the height); the same four entries and order as the strip under 3(d)
  key <- .cxm_key_strip(setNames(c(house_col("ink"), paper_col("dcv"), paper_col("dcv_em")), CXM_CLASSES),
                        paper_col("presynapse"), vertical = TRUE)
  p <- pp$whole + key + plot_layout(widths = c(2.4, 1)) & theme(legend.position = "none")
  attr(p, "cxm_stats") <- attr(pp$whole, "cxm_stats")
  p
}

build_ipc_cluster_panels <- function() {
  k <- panel_ipc_cluster_exemplar()
  save_panel(k, "cell_dcv_cluster_exemplar_ipc_fafb", IPC_K_W, IPC_H, fig = "figure_3", h_main = IPC_H)
  # THE SOMA EDGE. Under the voxel call most IPCs carried a pile of clustered DCVs just past the 10 um soma exclusion
  # (spill-over from the soma), and this cell had none. On packets it does: the distance of each DCV from the soma centre
  # is read from the voxel run's per-DCV table of the same NP-DCVs (data/derived/presynapse/offsyn_cluster_example_<root>_dcv.csv.gz,
  # soma_um; matched by position), and the sidecar gives the share with and without the first 25 um.
  d <- .cxm_dcv(IPC_EXEMPLAR)
  a5 <- utils::read.csv(gzfile(file.path("data/derived/presynapse", paste0("offsyn_cluster_example_", IPC_EXEMPLAR, "_dcv.csv.gz"))))
  key <- function(x) paste(round(x$x), round(x$y), round(x$z))
  d$soma_um <- a5$soma_um[match(key(d), key(a5))]
  if (anyNA(d$soma_um)) warning("build_ipc_cluster_panels: ", sum(is.na(d$soma_um)), " DCVs not matched to the voxel table", call. = FALSE)
  o <- d[as.logical(d$off), ]; far <- o[o$soma_um > 25, ]
  writeLines(c(paste("Date:", Sys.Date()), attr(k, "cxm_stats"),
               sprintf("Soma edge: %d of %d off-synapse NP-DCVs in packets lie within 25 um (Euclidean) of the soma centre; beyond 25 um, %.1f%% of %d are in packets.",
                       sum(o$where == "away, in packets" & o$soma_um <= 25), sum(o$where == "away, in packets"),
                       100 * mean(far$where == "away, in packets"), nrow(far)),
               "Chosen post hoc, for the picture, under the voxel cluster call (no cluster within 25 um of the soma centre); kept on packets."),
             file.path("figures/figure_3/links", "cell_dcv_cluster_exemplar_ipc_fafb_stats.txt"))
  invisible(TRUE)
}
