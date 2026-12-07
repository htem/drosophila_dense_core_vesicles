# Cytoneme page (S9): what NP-DCV-filled cell body processes ('cytonemes') run against.
#
# Every process these panels draw or count passes the paper's process rule (settings/cytoneme_definition.csv: >= min_length_um
# long, >= min_radius_um equivalent radius, on the census's mesh process; python/cytonemes/cytoneme_soma_contact_analysis.py writes
# the status of each called process to probes_fafb.csv, group "cyt") and is a cytoneme (>= min_np NP-DCVs on that mesh process,
# data/derived/cytoneme_census/census_processes_fafb.csv.gz). .csc_passing() stops the build if a drawn process does not.
#
# Panels
#   cell_dcv_s11_cb2919_soma_contact_fafb      10/24 x 2.0 in. Two neighbourhoods (CSC_TILES), same projection rule, each with its own
#       scale bar: FlyWire v783 meshes about the source cell body centre; source pink, the highlighted neuron(s) orange / teal,
#       every other neuron whose cell body lies within 100 nm of a passing process of the source light grey; NP-DCVs of the passing
#       processes gold; dashed circle = survey cell body surface. View: the plane holding the source cell body centre, the first
#       highlighted cell body centre and z. Each neuron is a translucent silhouette with an opaque rim (CSC_ALPHA), so processes
#       over or behind a cell body show. (The stem keeps "cb2919": stems are not renamed; until 2026-12-06 both tiles were CB2919.)
#   cell_dcv_s11_cytoneme_apposition_matrix_fafb   ~14/24 x 1.8 in. Source cell types with mesh-confirmed processes (top rows) x
#       cell types whose soma lies within 100 nm of those processes; fill = apposition per source neuron (um, log); dot = the
#       two types are synaptically connected (filled >= 5 synapses in some pair, open fewer); black frame = above the local-soma
#       permutation null (BH q < 0.1); triangle = source neurons on both sides contribute. Full matrix:
#       data/derived/cytoneme_contacts/apposition_matrix_fafb.csv and a standalone PDF there.
#   cell_dcv_s11_cytoneme_contact_em_fafb      EM at the contacts of the mesh panel (CSC_EM_PAIRS), two sections each.
# Inputs  data/derived/cytoneme_contacts/{apposition_matrix_fafb.csv, probes_fafb.csv, apposed_pairs_fafb.csv.gz, tests_fafb.json}
#         (python/cytonemes/cytoneme_soma_contact_analysis.py over the O2 run python/cytonemes/cytoneme_soma_contact.py, stage cytcontact);
#         meshes data/cache/cytoneme_contacts/mesh/ and EM tiles data/cache/cytoneme_contacts/em/ (gitignored; that stage's `vignette`);
#         NP-DCVs data/derived/cytoneme_survey/{cytoneme_survey,dnc}_exemplar_points_fafb.csv.gz.
# Run: source("R/startup/load_light.R"); source("R/figures/panels_cytoneme_contacts.R"); build_cytoneme_contact_panels()

CSC_DIR <- "data/derived/cytoneme_contacts"; CSC_MESH <- "data/cache/cytoneme_contacts/mesh"; CSC_SV <- "data/derived/cytoneme_survey"
# The two neighbourhoods of the mesh panel: source neuron, its drawn name, the highlighted neurons (cell bodies within 100 nm of a
# passing process of the source; .csc_tile() stops if one is not), their drawn names, the half-window L (um) and `shift` (um; the
# window centre moved from the source cell body centre towards the first highlighted cell body, for a large cell body).
CSC_TILES <- list(
  cb2919 = list(src = "720575940623486090", name = "CB2919", hl = c("720575940617498324", "720575940620450694"),
                hl_type = c("LHAV6a3", "CB2532"), L = 9, shift = 0),
  sifa   = list(src = "720575940615607207", name = "SIFa (DNc01)", hl = c("720575940625733351"), hl_type = c("SIFa (DNc02)"), L = 10.5, shift = 3.5))

CSC_ALPHA <- c(other = 0.35, hl1 = 0.5, hl2 = 0.5, cb = 0.55)   # silhouette fill alpha by role (rims opaque)

.csc_mesh <- function(cen, id) {
  fv <- file.path(CSC_MESH, sprintf("mesh_%s_%s_v.csv.gz", cen, id))
  if (!file.exists(fv)) return(NULL)
  list(v = as.matrix(utils::read.csv(fv)), f = as.matrix(utils::read.csv(sub("_v.csv", "_f.csv", fv, fixed = TRUE))))
}

# Translucent silhouettes. Per-triangle alpha does not work: a projected mesh overlaps itself many times, so the
# triangles stack back to opaque. Each neuron is instead drawn once as a flat silhouette (its triangles filled into a
# mask on an off-screen device), and the silhouettes are composited back to front by the neuron's mean depth: fill at
# the role's alpha, rim (1 px edge) opaque in the same colour, so a process that runs over or behind a soma stays
# visible and each outline stays legible.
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

#' The called processes of a source neuron that pass the paper's process rule and are cytonemes (>= min_np NP-DCVs on the census
#' mesh process); `pids` (optional) = processes that must be among them (stop if not). One row per process.
.csc_passing <- function(src, pids = NULL) {
  P <- utils::read.csv(file.path(CSC_DIR, "probes_fafb.csv"), colClasses = c(pid = "character", root = "character"))
  d <- utils::read.csv("settings/cytoneme_definition.csv", stringsAsFactors = FALSE)
  min_np <- as.numeric(d$value[d$key == "min_np"]); if (length(min_np) != 1) stop(".csc_passing: settings/cytoneme_definition.csv lacks min_np")
  C <- utils::read.csv(gzfile("data/derived/cytoneme_census/census_processes_fafb.csv.gz"), colClasses = c(id = "character"))
  C <- C[!duplicated(C[, c("id", "proc")]), ]
  x <- P[P$root == src & P$kind == "proc" & P$group == "cyt", c("pid", "rule_mesh_proc", "rule_length_um", "rule_r_eq_um")]
  x$n_np <- C$n_np[match(paste(src, x$rule_mesh_proc), paste(C$id, C$proc))]
  if (anyNA(x$n_np)) stop(".csc_passing: ", src, " has a passing process with no census row (mesh process ", paste(x$rule_mesh_proc[is.na(x$n_np)], collapse = ", "), ")")
  x <- x[x$n_np >= min_np, ]
  bad <- setdiff(pids, x$pid)
  if (length(bad)) stop(".csc_passing: drawn process(es) ", paste(bad, collapse = ", "), " do not pass the process rule with >= ", min_np,
                        " NP-DCVs (settings/cytoneme_definition.csv; status in ", file.path(CSC_DIR, "probes_fafb.csv"), "). Choose another example.")
  x$proc <- as.integer(sub("^.*_p", "", x$pid))
  x
}

.csc_tile <- function(key, labels_above = FALSE) {
  # labels_above: the source and partner names in a band above the meshes, not over them
  s <- CSC_TILES[[key]]; L <- s$L
  N <- utils::read.csv(gzfile(file.path(CSC_SV, "cytoneme_survey_neurons_fafb.csv.gz")), colClasses = c(id = "character"))
  sk <- jsonlite::fromJSON(file.path(CSC_SV, "cytoneme_survey_run_fafb.json"))$call$surf_k
  if (!all(c(s$src, s$hl) %in% N$id)) stop(".csc_tile(", key, "): a drawn neuron is not in the survey neuron table")
  ctr <- as.numeric(N[N$id == s$src, c("cx", "cy", "cz")]); R <- sk * N$R_um[N$id == s$src]
  pass <- .csc_passing(s$src)
  if (!nrow(pass)) stop(".csc_tile(", key, "): ", s$src, " has no process that passes the process rule")
  ap <- utils::read.csv(gzfile(file.path(CSC_DIR, "apposed_pairs_fafb.csv.gz")), colClasses = c(pid = "character", lab = "character"))
  ap <- ap[ap$pid %in% pass$pid & ap$soma_um > 0, ]
  far <- setdiff(s$hl, ap$lab)
  if (length(far)) stop(".csc_tile(", key, "): highlighted neuron(s) ", paste(far, collapse = ", "), " have no cell body within 100 nm of a passing process of ", s$src)
  others <- setdiff(unique(ap$lab), s$hl)
  # projection: e1 = towards the first highlighted soma, e2 = z orthogonalised, e3 = depth
  hc <- as.numeric(N[N$id == s$hl[1], c("cx", "cy", "cz")])
  u <- (hc - ctr) / 1000; e1 <- u / sqrt(sum(u^2)); t0 <- c(0, 0, 1) - sum(c(0, 0, 1) * e1) * e1; e2 <- t0 / sqrt(sum(t0^2))
  e3 <- c(e1[2] * e2[3] - e1[3] * e2[2], e1[3] * e2[1] - e1[1] * e2[3], e1[1] * e2[2] - e1[2] * e2[1])
  ids <- c(others, s$hl, s$src)
  role <- c(rep("other", length(others)), c("hl1", "hl2")[seq_along(s$hl)], "cb")
  P <- list(); miss <- character()
  for (k in seq_along(ids)) {
    m <- .csc_mesh(s$src, ids[k]); if (is.null(m)) { miss <- c(miss, ids[k]); next }
    v <- m$v; f <- m$f
    inwin <- abs(v %*% e1 - s$shift) <= L & v %*% e2 >= -L & v %*% e2 <= L - L / 9   # the top ninth is left clear under the names
    keep <- which(rowSums(matrix(inwin[f], ncol = 3)) == 3)
    if (!length(keep)) next
    P[[k]] <- data.frame(g = paste(k, rep(keep, each = 3)), x = as.vector(v %*% e1 - s$shift)[t(f[keep, ])], y = as.vector(v %*% e2)[t(f[keep, ])],
                         dep = rep(rowMeans(matrix((v %*% e3)[f[keep, ]], ncol = 3)), each = 3), role = role[k])
  }
  if (any(c(s$src, s$hl) %in% miss)) stop(".csc_tile(", key, "): no mesh in ", CSC_MESH, " for ", paste(intersect(c(s$src, s$hl), miss), collapse = ", "),
                                          " -- fetch the meshes of O2 stage cytcontact")
  if (length(miss)) warning(".csc_tile(", key, "): ", length(miss), " apposed neuron(s) have no mesh in ", CSC_MESH, " and are not drawn: ", paste(miss, collapse = ", "), call. = FALSE)
  P <- do.call(rbind, P); og <- stats::aggregate(dep ~ g, P, mean); P$g <- factor(P$g, levels = og$g[order(og$dep)])
  P <- P[order(P$g), ]
  E <- rbind(utils::read.csv(gzfile(file.path(CSC_SV, "cytoneme_survey_exemplar_points_fafb.csv.gz")), colClasses = c(id = "character", cyt = "character")),
             utils::read.csv(gzfile(file.path(CSC_SV, "dnc_exemplar_points_fafb.csv.gz")), colClasses = c(id = "character", cyt = "character")))
  q <- E[E$id == s$src & E$proc %in% pass$proc, ]; q <- q[!duplicated(q[, c("x_um", "y_um", "z_um")]), ]
  Q <- as.matrix(q[, c("x_um", "y_um", "z_um")])
  pts <- data.frame(x = as.vector(Q %*% e1) - s$shift, y = as.vector(Q %*% e2))
  fills <- c(other = house_col("context"), hl1 = paper_col("cyt_partner"), hl2 = paper_col("cyt_partner_b"), cb = paper_col("cyt_source"))
  tt <- seq(0, 2 * pi, length.out = 200); circ <- data.frame(x = R * cos(tt) - s$shift, y = R * sin(tt))
  lab <- data.frame(x = -L + 0.03 * L, y = L + 0.02 * L, t = s$name)
  hlab <- data.frame(x = -L + 0.03 * L, y = L - (1.5 + 1.5 * (seq_along(s$hl) - 1)) * L / 9, t = s$hl_type, role = c("hl1", "hl2")[seq_along(s$hl)])
  YTOP <- L + 0.2 * L
  if (labels_above) {               # one line each, top down: the source, then the partners; same band height in both tiles
    u1 <- L / 9   # the band holds three lines (source and up to two partners), whatever the window
    lab$y <- L + (0.3 + 1.6 * 2) * u1; hlab$y <- L + (0.3 + 1.6 * (2 - seq_along(s$hl))) * u1; YTOP <- L + (0.3 + 1.6 * 2 + 1.5) * u1
  }
  bar <- 2   # um
  p <- ggplot2::ggplot() +
    ggplot2::annotation_raster(.csc_silhouettes(P, fills, CSC_ALPHA, c(-L, L), c(-L, YTOP), ppu = 40 * 9 / L), -L, L, -L, YTOP, interpolate = TRUE) +
    ggplot2::geom_path(data = circ, ggplot2::aes(x, y), linetype = "dashed", linewidth = 0.25, colour = house_col("ref")) +
    ggplot2::geom_point(data = pts, ggplot2::aes(x, y), colour = paper_col("dcv_em"), size = 0.55, stroke = 0) +
    ggplot2::scale_colour_manual(values = fills, guide = "none") +
    ggplot2::geom_text(data = lab, ggplot2::aes(x, y, label = t), hjust = 0, vjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                       colour = paper_col("cyt_source")) +
    ggplot2::geom_text(data = hlab, ggplot2::aes(x, y, label = t, colour = role), hjust = 0, vjust = 0, size = pt_size(HOUSE_PT$text),
                       family = "Helvetica") +
    ggplot2::annotate("segment", x = L - 0.045 * L - bar, xend = L - 0.045 * L, y = -L + 0.067 * L, yend = -L + 0.067 * L, linewidth = 0.5, colour = house_col("ink")) +
    ggplot2::annotate("text", x = L - 0.045 * L - bar / 2, y = -L + 0.067 * L, label = "2 \u00b5m", vjust = -0.5, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                      colour = house_col("ink")) +
    ggplot2::coord_equal(xlim = c(-L, L), ylim = c(-L, YTOP), expand = FALSE, clip = "on") + ggplot2::theme_void()
  list(p = p, missing = miss, n_other = length(others), pass = pass, n_dcv = nrow(pts), ap = ap)
}

panel_cytoneme_soma_contact_meshes <- function(labels_above = FALSE) {
  t <- lapply(stats::setNames(names(CSC_TILES), names(CSC_TILES)), .csc_tile, labels_above = labels_above)
  # a narrow gap between the tiles, so a cell body cut by one window does not read as touching the other tile
  list(p = patchwork::wrap_plots(t[[1]]$p, patchwork::plot_spacer(), t[[2]]$p, nrow = 1, widths = c(1, 0.05, 1)), tiles = t)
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
    ggplot2::labs(x = "apposed cell body (cell type)", y = NULL) +
    theme_paper() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5), panel.grid.major = ggplot2::element_blank(),
                   axis.line = ggplot2::element_blank(), legend.position = "right", legend.title = ggplot2::element_text(angle = 90),
                   legend.title.position = "left", legend.key.width = grid::unit(5, "pt"), legend.key.height = grid::unit(20, "pt"))
}

CSC_EM <- "data/cache/cytoneme_contacts/em"
# The contacts of the EM panel (those of the mesh panel): source neuron, apposed neuron, and the two tiles drawn for each. A tile
# is a site of data/derived/cytoneme_contacts/o2/sites.csv, <source root>_p<j>_<apposed root>_<k> (p<j> = called process j of THIS
# run's survey; k = 20/50/80% along the contact). Process numbers belong to the NP-DCV call the survey ran on, so the tiles are
# checked against sites.csv at every build (.csc_em_tiles), and each source process against the process rule (.csc_passing).
CSC_EM_PAIRS <- list(
  "CB2919 | LHAV6a3" = c("720575940623486090_p2_720575940617498324_0", "720575940623486090_p2_720575940617498324_1"),
  "SIFa (DNc01) | SIFa (DNc02)" = c("720575940615607207_p7_720575940625733351_0", "720575940615607207_p7_720575940625733351_2"))

# What one reader saw at each contact (membranes and glia in the EM; not a measurement, and not a function of the NP-DCV call).
# Re-read the tiles whenever CSC_EM_PAIRS changes.
CSC_EM_BY_EYE <- list(
  "CB2919 | LHAV6a3" = "membranes directly apposed along part of the upper edge, a dark sheath on the other side",
  "SIFa (DNc01) | SIFa (DNc02)" = "the process runs along the DNc02 cell body, the two membranes directly apposed over most of its length in both sections, dark glial lamellae on its other side")

.csc_em_tiles <- function(pairs = names(CSC_EM_PAIRS)) {
  bad <- setdiff(pairs, names(CSC_EM_PAIRS)); if (length(bad)) stop(".csc_em_tiles: unknown contact(s) ", paste(bad, collapse = ", "), "; known: ", paste(names(CSC_EM_PAIRS), collapse = ", "))
  # sites.csv is the run's; sites_extra.csv holds the sites tiled after it (same code, the SIFa pair added to the highlighted
  # neurons: O2 jobs 62038709 and 62039748, 6 December 2026). O2 script npdcv/cyt_contact.sh now tiles that pair, so the next full run
  # places every site in sites.csv and sites_extra.csv is then deleted.
  fs <- file.path(CSC_DIR, "o2", "sites.csv"); fx <- file.path(CSC_DIR, "o2", "sites_extra.csv")
  S <- utils::read.csv(fs, stringsAsFactors = FALSE)$site
  if (file.exists(fx)) S <- union(S, utils::read.csv(fx, stringsAsFactors = FALSE)$site)
  t <- do.call(rbind, lapply(pairs, function(k) data.frame(site = CSC_EM_PAIRS[[k]], src = sub("_.*", "", CSC_EM_PAIRS[[k]]), label = c(k, ""))))
  miss <- setdiff(t$site, S)
  if (length(miss)) stop(".csc_em_tiles: ", length(miss), " tile site(s) are not in ", fs, " (the run's process numbers differ): ", paste(miss, collapse = ", "),
                         ". Sites of the same source and apposed neuron: ",
                         paste(S[sub("^([0-9]+)_[^_]+_([0-9]+)_[0-9]+$", "\\1 \\2", S) %in% sub("^([0-9]+)_[^_]+_([0-9]+)_[0-9]+$", "\\1 \\2", miss)], collapse = ", "),
                         ". Choose the tiles in CSC_EM_PAIRS by eye (Read the *_em.png in ", CSC_EM, ").")
  t$pid <- sub("^([0-9]+_[^_]+)_.*$", "\\1", t$site)
  for (sr in unique(t$src)) .csc_passing(sr, unique(t$pid[t$src == sr]))   # every drawn process passes the process rule, else stop
  for (f in file.path(CSC_EM, paste0(rep(t$site, each = 4), c("_em.png", "_det.csv", "_src_edge.png", "_part_edge.png"))))
    if (!file.exists(f)) stop(".csc_em_tiles: ", f, " ABSENT -- fetch the EM tiles of O2 stage cytcontact (O2 script npdcv/laptop_fetch.py)")
  t
}

.csc_png <- function(f) { m <- png::readPNG(f); if (length(dim(m)) == 3) m <- m[, , 1]; m }

panel_cytoneme_contact_em <- function(H = 100, ncol = NULL, pairs = names(CSC_EM_PAIRS)) {   # H = half field in 8 nm px (1.6 um field)
  # ncol = NULL: one strip of every tile (contacts separated by an extra gap); ncol = 2: one contact (its two tiles) per
  # row, its label above the row (the strip is 3.9 in wide, the page's free column 2.3 in). pairs: the contacts drawn.
  TL <- .csc_em_tiles(pairs); strip <- is.null(ncol); if (strip) ncol <- nrow(TL)
  n <- 2 * H; gap <- 8; tiles <- list(); pts <- list(); arr <- list(); labs <- list(); bars <- list()
  LROW <- if (strip) 0 else 22   # label band above each grid row (8 nm px)
  for (k in seq_len(nrow(TL))) {
    t <- TL[k, ]
    x0 <- if (strip) (k - 1) * (n + gap) + ((k - 1) %/% 2) * gap else ((k - 1) %% ncol) * (n + gap)
    y0 <- if (strip) 0 else -((k - 1) %/% ncol) * (n + gap + LROW)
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

#' The paper's process rule as python/cytonemes/cytoneme_soma_contact_analysis.py applied it (tests_fafb.json process_rule), and
#' the rule status of named processes (probes_fafb.csv group: cyt = passes; below_rule = mesh-confirmed, fails), for the sidecars.
.csc_rule <- function() {
  ft <- file.path(CSC_DIR, "tests_fafb.json")
  r <- jsonlite::fromJSON(gsub("\\bNaN\\b|-?Infinity", "null", paste(readLines(ft, warn = FALSE), collapse = "\n")))$process_rule
  if (is.null(r) || !identical(r$mode, "census")) stop(".csc_rule: ", ft, " has no process_rule of mode census -- rerun python/cytonemes/cytoneme_soma_contact_analysis.py")
  r$line <- sprintf(paste0("Process rule (settings/cytoneme_definition.csv, applied in python/cytonemes/cytoneme_soma_contact_analysis.py): a mesh-confirmed process counts when the mesh process ",
                           "holding most of its NP-DCVs (census geometry, python/cytonemes/cytoneme_contact_process_geometry.py) is >= %s um long with equivalent radius >= %s um: %d of %d ",
                           "mesh-confirmed processes pass (%d lie on no mesh process, %d are shorter, %d thinner)."),
                    format(r$min_length_um), format(r$min_radius_um), r$n_pass, r$n_confirmed, r$n_on_no_mesh_process, r$n_below_length, r$n_below_radius)
  r
}
#' One sidecar line per drawn process: its census geometry and NP-DCV count (rows of .csc_passing()).
.csc_proc_line <- function(x) paste(sprintf("%s (mesh process %s: %.2f um long, equivalent radius %.2f um, %d NP-DCVs)", x$pid, x$rule_mesh_proc,
                                            x$rule_length_um, x$rule_r_eq_um, as.integer(x$n_np)), collapse = "; ")

build_cytoneme_contact_panels <- function(pairs = names(CSC_EM_PAIRS)) {
  rule <- .csc_rule()
  src_line <- paste0("Tables: O2 stage cytcontact of O2 script npdcv/run_all.sh (O2 script npdcv/cyt_contact.sh: exemplar points and mesh check of the roster neurons, ",
                     "python/cytonemes/cytoneme_soma_contact.py) and python/cytonemes/cytoneme_soma_contact_analysis.py, on the active NP-DCV call (settings/np_dcv_source.csv).")
  drawn_line <- "Every drawn process passes the process rule and carries at least the NP-DCVs of a cytoneme (settings/cytoneme_definition.csv min_np); the build stops otherwise."
  pe <- panel_cytoneme_contact_em(pairs = pairs)
  stem_e <- "cell_dcv_s11_cytoneme_contact_em_fafb"
  save_panel(pe, stem_e, house_w(14 / 24 * PAGE_W), 1.0 / 0.625, fig = "figure_3", h_main = 1.0 / 0.625)
  TL <- .csc_em_tiles(pairs)
  AP <- utils::read.csv(gzfile(file.path(CSC_DIR, "apposed_pairs_fafb.csv.gz")), colClasses = c(pid = "character", lab = "character"))
  write_stat_sidecar(file.path("figures", "figure_3", "links", stem_e), "EM of NP-DCV-filled cell body processes against neighbouring cell bodies (FAFB)",
    c(sprintf("Tiles (left to right): %s.", paste(TL$site, collapse = "; ")),
      "Site names: <source root>_p<j>_<apposed root>_<k>; p<j> = called process j; k = 20/50/80% along the contact's geodesic span; centre = that cell-body-contact segment's centroid (FlyWire nm in data/derived/cytoneme_contacts/o2/sites.csv; the SIFa sites, tiled after the run by O2 jobs 62038709 and 62039748, in sites_extra.csv).",
      "EM: FlyWire-aligned FAFB v14 (bossdb flywire/fafbv14, mip 1 = 8 nm), one section (z = round(z_nm / 40)), central 1.6 um of a 2 um crop, contrast 0.5-99.5th percentile. Outlines: FlyWire v783 flat segmentation (16 nm, upsampled x2): source pink, apposed neuron orange. Arrows: NP-DCVs of the source on that section (|z - section| <= 60 nm; the active NP-DCV call). Bar 500 nm.", src_line,
      paste0("Drawn processes: ", paste(vapply(unique(TL$src), function(sr) .csc_proc_line(.csc_passing(sr, unique(TL$pid[TL$src == sr]))[match(unique(TL$pid[TL$src == sr]), .csc_passing(sr)$pid), ]), ""), collapse = "; "), ". ", drawn_line),
      paste0("Contacts (apposed_pairs_fafb.csv.gz): ", paste(vapply(pairs, function(k) { st <- CSC_EM_PAIRS[[k]][1]; pid <- sub("^([0-9]+_[^_]+)_.*$", "\\1", st); lab <- sub("^[0-9]+_[^_]+_([0-9]+)_[0-9]+$", "\\1", st)
        a <- AP[AP$pid == pid & AP$lab == lab, ]; if (nrow(a) != 1) stop("build_cytoneme_contact_panels: ", nrow(a), " rows for ", pid, " x ", lab, " in apposed_pairs_fafb.csv.gz")
        sprintf("%s, %.1f um of the process within 100 nm of the %s cell body (%s), %d of the process's %d apposed NP-DCVs there; synapses between the two neurons %d / %d (source to apposed, apposed to source)", k, a$soma_um, a$lab_type, lab, a$n_dcv_soma, max(AP$n_dcv_any[AP$pid == pid]), a$syn_s2t, a$syn_t2s) }, ""), collapse = "; "), "."),
      rule$line,
      paste0("By eye (one reader, on these tiles): ", paste(sprintf("%s, %s", pairs, unlist(CSC_EM_BY_EYE[pairs])), collapse = "; "), ".")))
  v <- panel_cytoneme_soma_contact_meshes()
  stem_v <- "cell_dcv_s11_cb2919_soma_contact_fafb"
  save_panel(v$p, stem_v, house_w(10 / 24 * PAGE_W), 1.8 / 0.625, fig = "figure_3", h_main = 1.8 / 0.625)
  write_stat_sidecar(file.path("figures", "figure_3", "links", stem_v), "Cell body processes and the cell bodies they run against (FAFB)",
    c(paste0("Tiles: ", paste(vapply(names(CSC_TILES), function(k) { s <- CSC_TILES[[k]]; sprintf("%s %s (pink) with %s; half-window %s um", s$name, s$src,
        paste(sprintf("%s %s", s$hl_type, s$hl), collapse = " and "), format(s$L)) }, ""), collapse = ". "), ". Orange, the first highlighted neuron; teal, the second."),
      "CB2919 720575940623486090 and LHAV6a3 720575940617498324 are the neurons of the FlyWire states 5910288948264960 and 5528453084872704 (ASB, 11 November 2026). The CB2532 drawn is 720575940620450694, whose cell body lies within 100 nm of the process; the CB2532 of the second state (720575940612631445) has no cell body within 100 nm of a process.",
      "Meshes: FlyWire v783 (flywire_v141_m783) within 14 um of the source cell body centre, drawn within the half-window in the plane of the source centre, the first highlighted cell body centre and z; back to front. Each tile has its own 2 um bar.",
      paste0("Grey: every other neuron whose cell body (survey cell body, 1.25 R of its centre) lies within 100 nm of a drawn process: ",
             paste(vapply(names(v$tiles), function(k) sprintf("%s %d", CSC_TILES[[k]]$name, v$tiles[[k]]$n_other), ""), collapse = ", "),
             ". Gold: NP-DCVs of the drawn processes (", paste(vapply(names(v$tiles), function(k) sprintf("%s %d", CSC_TILES[[k]]$name, v$tiles[[k]]$n_dcv), ""), collapse = ", "), ")."),
      paste0("Drawn processes: ", paste(vapply(names(v$tiles), function(k) paste0(CSC_TILES[[k]]$name, ": ", .csc_proc_line(v$tiles[[k]]$pass)), ""), collapse = ". "), ". ", drawn_line),
      src_line, rule$line,
      paste0("Apposed neurons with no mesh in the cache (not drawn): ", paste(vapply(names(v$tiles), function(k) sprintf("%s %s", CSC_TILES[[k]]$name,
             if (length(v$tiles[[k]]$missing)) paste(v$tiles[[k]]$missing, collapse = ",") else "none"), ""), collapse = "; "), "."),
      "Per-process contacts, NP-DCVs and synapses: data/derived/cytoneme_contacts/apposed_pairs_fafb.csv.gz."))
  M <- .csc_matrix()
  stem_m <- "cell_dcv_s11_cytoneme_apposition_matrix_fafb"
  pm <- panel_cytoneme_apposition_matrix(M = M)
  save_panel(pm, stem_m, house_w(14 / 24 * PAGE_W), 1.8 / 0.625, fig = "figure_3", h_main = 1.8 / 0.625)
  full <- panel_cytoneme_apposition_matrix(n_rows = Inf, M = M)
  ggplot2::ggsave(file.path(CSC_DIR, "apposition_matrix_fafb_full.pdf"), full, width = 0.12 * length(unique(M$T)) + 3,
                  height = 0.13 * length(unique(M$S)) + 2.5, limitsize = FALSE)
  write_stat_sidecar(file.path("figures", "figure_3", "links", stem_m), "Which cell bodies NP-DCV-filled cell body processes run against (FAFB)",
    c(sprintf("Rows: the %d source types with the most apposition (of %d with a mesh-confirmed process that passes the process rule); columns: each row's top 2 apposed cell body types (union, %d). Full matrix (%d cells): data/derived/cytoneme_contacts/apposition_matrix_fafb.csv and apposition_matrix_fafb_full.pdf.",
              8, length(unique(M$S)), length(levels(pm$data$T)), nrow(M)),
      "Fill: cell body apposition (process boundary within 100 nm of the other neuron's cell body, 0.1 um geodesic segments) summed over the type's cytoneme-bearing neurons / their number, log scale.",
      "Dot: the two types share synapses in FAFB 783 (either direction; filled if some neuron pair has >= 5). Black frame: apposition above a null that replaces each apposed cell body by a random cell body whose centre lies within 10 um of the source cell body surface (2,000 permutations, BH q < 0.1 over all cells). Triangle: source neurons of both hemispheres contribute to the cell.",
      rule$line,
      sprintf("Cells above the null: %d of %d; with synapses: %d; both hemispheres: %d.", sum(M$above_null_q10), nrow(M), sum(M$synapse_class != "none"), sum(M$lr_reproduced))))
  invisible(c(stem_e, stem_v, stem_m))
}
