# Cytoneme survey for supplement S11 page A:
# which cell types carry NP-DCV-filled soma processes, against a null matched on soma NP-DCV load and soma size, and which
# of those calls survive a mesh check. Builds on the S11d producer (R/figures/panels_lnv_cytoneme.R, the s-LNv mesh
# rule): python/cytonemes/cytoneme_survey.py calls processes from NP-DCV geometry on every neuron of both connectomes (final-chain
# NP tables, run_final_20261107/np), python/cytonemes/cytoneme_mesh_check.py puts the calls of the top types on the neurons' meshes.
#
# Stems:
#   cell_dcv_s11_cytoneme_survey_rank_combined    12/24 x 2.1 in (S11a). Mesh-checked types: share of neurons with >= 1 soma
#                                                 process per dataset (dot, 95% Wilson CI; filled = above the matched null
#                                                 at q < 0.05), matched-null share (open diamond); groups: passed the mesh
#                                                 check / rejected by it / clock neurons
#   cell_dcv_s11_cytoneme_survey_gallery_fafb     8/24 x 2.1 in. FlyWire meshes within 6 um of the soma surface, NP-DCVs,
#                                                 the checked process amber; five passing types and one rejected (T1)
# Statistics (O/E, P, q, L-R, FAFB-BANC, sensitivity, mesh counts) go in the sidecars, never on the panels.
# Inputs: data/derived/cytoneme_survey/cytoneme_survey_{types,run}_{fafb,banc}.*, cytoneme_mesh_check_<ds>.csv,
#         cytoneme_survey_exemplar_points_<ds>.csv.gz; mesh crops data/cache/cytoneme_survey/mesh_<ds>/ (gitignored;
#         python/cytonemes/cytoneme_mesh_check.py writes them on O2).
#
# Run: source("R/startup/load_light.R"); source("R/figures/panels_cytoneme_survey.R"); build_cytoneme_survey_panels()

CYT_DIR <- "data/derived/cytoneme_survey"
source("R/figures/helpers_n_key.R")   # shared reliability key (size = neurons per type; no type floor, ASB 2026-11-11)
CYT_REF <- c("s-LNv_b", "s-LNv_a", "l-LNv", "DN1pA")       # clock neurons, the s-LNv precedent (Klose et al. 2026)

.cyt_read <- function(tag) {
  f <- file.path(CYT_DIR, sprintf("cytoneme_survey_%s_%s.csv", c("types"), tag))
  if (!file.exists(f)) stop(".cyt_read: ", f, " ABSENT -- run python/cytonemes/cytoneme_survey.py --cfg ", tag)
  list(types = read.csv(f, check.names = FALSE),
       run = jsonlite::fromJSON(file.path(CYT_DIR, sprintf("cytoneme_survey_run_%s.json", tag))))
}

CYT_DNC <- c("720575940615607207" = "DNc01", "720575940632991815" = "DNc01", "720575940625733351" = "DNc02", "720575940618203707" = "DNc02")
.cyt_mesh <- function(ds) {
  f <- file.path(CYT_DIR, sprintf("cytoneme_mesh_check_%s.csv", ds))
  if (!file.exists(f)) { warning(".cyt_mesh: ", f, " ABSENT -- no mesh check for ", ds); return(NULL) }
  m <- read.csv(f, colClasses = c(id = "character"))
  # the SIFa (DNc01, DNc02) check, same rule; with no type floor DNc01/DNc02 are in the
  # survey's type table like every other type, and enter the rank panel as a named peptidergic reference block
  fd <- file.path(CYT_DIR, sprintf("dnc_mesh_check_%s.csv", ds))
  if (file.exists(fd)) { d <- read.csv(fd, colClasses = c(id = "character")); d$group <- unname(CYT_DNC[d$id])
    m <- rbind(m[, intersect(names(m), names(d))], d[, intersect(names(m), names(d))]) }
  m <- m[m$group != "random", ]
  per <- aggregate(verdict ~ group + id, m, function(v) any(v == "confirmed"))
  out <- aggregate(verdict ~ group, per, function(v) c(n = length(v), conf = sum(v)))
  data.frame(cell_type = out$group, n_checked = out$verdict[, "n"], n_confirmed = out$verdict[, "conf"], dataset = ds)
}

#' Mesh-checked types, both datasets. A type PASSES when at least half of its checked positive neurons have a process the
#' mesh confirms (thin, soma-attached, where the NP-DCVs are), in at least one dataset where it was checked.
.cyt_rank_table <- function() {
  ds <- c("fafb", "banc"); ds <- ds[file.exists(file.path(CYT_DIR, sprintf("cytoneme_survey_types_%s.csv", ds)))]
  M <- do.call(rbind, lapply(ds, .cyt_mesh))
  T <- do.call(rbind, lapply(ds, function(d) cbind(.cyt_read(d)$types[, c("cell_type", "n", "pos_k2_n", "pos_k2_prev", "pos_k2_lo",
                                                     "pos_k2_hi", "pos_k2_exp", "pos_k2_q", "pos_k2_q_reg")], dataset = d)))
  M$pass <- M$n_confirmed >= M$n_checked / 2
  st <- aggregate(pass ~ cell_type, M, any)
  st$grp <- ifelse(st$cell_type %in% CYT_REF, "clock", ifelse(st$cell_type %in% CYT_DNC, "SIFa", ifelse(st$pass, "passed", "rejected")))
  x <- merge(T[T$cell_type %in% st$cell_type, ], st, by = "cell_type")
  x <- merge(x, M[, c("cell_type", "dataset", "n_checked", "n_confirmed")], by = c("cell_type", "dataset"), all.x = TRUE)
  list(x = x, M = M)
}

panel_cytoneme_survey_rank <- function() {
  # ASB 2026-11-11 ("If T1 was rejected do not show"): only mesh-check-passed types and the clock block are drawn; the
  # rejected types and their reasons are stated in the sidecar.
  x <- .cyt_rank_table()$x
  x <- x[x$grp != "rejected", ]
  ordr <- aggregate(pos_k2_q ~ cell_type + grp, x, min); ordr <- ordr[order(match(ordr$grp, c("passed", "SIFa", "clock")), ordr$pos_k2_q), ]
  x$cell_type <- factor(x$cell_type, levels = rev(ordr$cell_type))
  x$grp <- factor(x$grp, levels = c("passed", "SIFa", "clock"), labels = c("mesh-confirmed", "SIFa", "clock"))
  x$y <- as.numeric(x$cell_type) + ifelse(x$dataset == "fafb", 0.17, -0.17)
  x$ds <- factor(toupper(x$dataset), levels = c("FAFB", "BANC"))
  x$fill <- ifelse(x$pos_k2_q < 0.05, as.character(x$ds), "none")
  cols <- c(FAFB = paper_col("fafb"), BANC = paper_col("banc"))
  ggplot2::ggplot(x) +
    ggplot2::geom_segment(ggplot2::aes(x = 100 * pos_k2_lo, xend = 100 * pos_k2_hi, y = y, yend = y, colour = ds), linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(100 * pos_k2_exp, y), shape = 23, size = 1.0, colour = house_col("ref"), fill = "white", stroke = 0.4) +
    ggplot2::geom_point(ggplot2::aes(100 * pos_k2_prev, y, colour = ds, fill = fill, size = n), shape = 21, stroke = 0.5) +
    scale_size_n(range = c(0.6, 1.9)) +       # shared key (helpers_n_key.R): neurons of the type in that dataset
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_fill_manual(values = c(cols, none = "white"), guide = "none") +
    ggplot2::scale_y_continuous(breaks = seq_along(levels(x$cell_type)), labels = levels(x$cell_type),
                                expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = ggplot2::expansion(add = c(2, 6))) +
    ggplot2::facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(fill = cols, shape = 21, linewidth = 0, size = 1.3)),
                    size = ggplot2::guide_legend(override.aes = list(colour = house_col("mark_dark"), fill = "white", shape = 21))) +
    ggplot2::labs(x = "neurons with process (%)", y = NULL) +
    theme_house() +
    ggplot2::theme(legend.position = "bottom", panel.spacing.y = grid::unit(5, "pt"),
                   strip.text.y.right = ggplot2::element_text(angle = -90, face = "plain"))
}

#' Rejected types and why (mesh verdicts of their called processes), for sidecars and the legend draft.
.cyt_rejected <- function() {
  m <- read.csv(file.path(CYT_DIR, "cytoneme_mesh_check_fafb.csv"), colClasses = c(id = "character"))
  m <- m[m$group != "random", ]
  per <- aggregate(verdict ~ group + id, m, function(v) any(v == "confirmed"))
  st <- aggregate(verdict ~ group, per, function(v) mean(v) >= 0.5)
  rej <- setdiff(st$group[!st$verdict], CYT_REF)
  v <- table(factor(m$verdict[m$group %in% rej], c("broad", "primary", "not_attached", "off_mesh", "confirmed")))
  list(types = sort(rej), n_checked_types = length(setdiff(st$group, CYT_REF)), verdicts = v,
       per_type = vapply(sort(rej), function(t) { w <- table(m$verdict[m$group == t])
         paste(sprintf("%s %d", names(w), as.integer(w)), collapse = ", ") }, ""))
}

#' MAIN row-2 survey (ASB 2026-11-11): every surveyed type's excess over its matched null (share of neurons with >= 1
#' soma process minus the matched-null share, percentage points) against the type's rank within its dataset (light grey);
#' mesh-confirmed types (incl. the clock neurons that passed) in the dataset colours and named once; rejected types
#' are neither highlighted nor named.
panel_cytoneme_survey_main <- function() {
  rt <- .cyt_rank_table(); x <- rt$x
  conf <- unique(x$cell_type[x$grp %in% c("passed", "clock")])
  A <- do.call(rbind, lapply(c("fafb", "banc"), function(d) {
    t <- .cyt_read(d)$types[, c("cell_type", "n", "pos_k2_prev", "pos_k2_exp", "pos_k2_q")]
    t <- t[t$n >= 4, ]; t$exc <- 100 * (t$pos_k2_prev - t$pos_k2_exp)
    t$rank <- 100 * (rank(t$exc, ties.method = "first") - 0.5) / nrow(t); t$ds <- toupper(d); t }))
  A$ds <- factor(A$ds, c("FAFB", "BANC"))
  H <- A[A$cell_type %in% conf, ]
  L <- H[H$ds == "FAFB", ]; L$lab <- L$cell_type
  cols <- c(FAFB = paper_col("fafb"), BANC = paper_col("banc"))
  ggplot2::ggplot(A, ggplot2::aes(rank, exc)) +
    ggplot2::geom_hline(yintercept = 0, linewidth = 0.25, colour = house_col("ref"), linetype = "dashed") +
    ggplot2::geom_point(colour = house_col("context"), size = 0.25, stroke = 0, alpha = 0.6) +
    ggplot2::geom_point(data = H, ggplot2::aes(colour = ds), size = 1.0, stroke = 0) +
    ggrepel::geom_text_repel(data = L, ggplot2::aes(label = lab), size = pt_size(HOUSE_PT$text) * 0.85, family = "Helvetica",
                             colour = house_col("ink"), segment.size = 0.15, segment.colour = house_col("mark"), min.segment.length = 0,
                             box.padding = 0.22, point.padding = 0.05, max.overlaps = Inf, seed = 3, xlim = c(NA, 94),
                             direction = "y", nudge_x = -24, hjust = 1, force = 3) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_x_continuous("cell types, ranked (%)", breaks = c(0, 50, 100), limits = c(0, 100),
                                expand = ggplot2::expansion(add = c(1, 5))) +
    ggplot2::scale_y_continuous("process excess over null (% pts)") +
    theme_house() +
    ggplot2::theme(legend.position = c(0.98, 0.02), legend.justification = c(1, 0), legend.direction = "vertical",
                   legend.background = ggplot2::element_blank(), legend.key.size = grid::unit(6, "pt"))
}

#' S11: per-NEURON graded score (python/cytonemes/cytoneme_neuron_score.py): distribution over all surveyed neurons per dataset
#' (bars; counts on a log axis), the matched-neighbour null (line), the cut-off (99th percentile of the null, dashed),
#' and the neurons of the named small types as labelled rug ticks; mesh-confirmed types as their median score (open
#' triangles, named).
panel_cytoneme_neuron_score <- function(dss = c("fafb", "banc"), compact = FALSE, named = c("DNc01", "DNc02", "s-LNv_b", "l-LNv")) {
  # compact = the Figure 3c version (one dataset, no null line, shorter labels); the S11 version carries both datasets + null.
  S <- do.call(rbind, lapply(dss, function(d) {
    z <- read.csv(file.path(CYT_DIR, sprintf("cytoneme_neuron_score_%s.csv.gz", d)), colClasses = c(id = "character"))
    z$ds <- toupper(d); z }))
  S$ds <- factor(S$ds, toupper(dss))
  br <- seq(-8, 9, by = 0.25)
  H <- do.call(rbind, lapply(split(S, S$ds), function(z) rbind(
    data.frame(ds = z$ds[1], what = "neurons", x = head(br, -1) + 0.125, n = as.vector(table(cut(pmin(pmax(z$score_dcv, -7.99), 8.99), br)))),
    data.frame(ds = z$ds[1], what = "null", x = head(br, -1) + 0.125, n = as.vector(table(cut(pmin(pmax(z$score_null, -7.99), 8.99), br)))))))
  H$ds <- factor(H$ds, levels(S$ds))
  C <- do.call(rbind, lapply(split(S, S$ds), function(z) data.frame(ds = z$ds[1], cut = stats::quantile(z$score_null, 0.99),
                                                                     share = mean(z$score_dcv > stats::quantile(z$score_null, 0.99)))))
  C$ds <- factor(C$ds, levels(S$ds))
  R <- S[S$cell_type %in% named, ]; R$cell_type <- factor(R$cell_type, named)
  RL <- stats::aggregate(score_dcv ~ cell_type + ds, R, stats::median)
  rk <- .cyt_rank_table()$x; conf <- setdiff(unique(rk$cell_type[rk$grp == "passed"]), named)
  M <- stats::aggregate(score_dcv ~ cell_type + ds, S[S$cell_type %in% conf, ], stats::median)
  ytop <- max(H$n) * 3
  rc <- c(DNc01 = paper_col("dcv_em"), DNc02 = paper_col("dcv_em"), `s-LNv_b` = paper_col("clock"), `l-LNv` = paper_col("clock"))
  ggplot2::ggplot() +
    ggplot2::geom_col(data = H[H$what == "neurons" & H$n > 0, ], ggplot2::aes(x, n), width = 0.25, fill = house_col("context")) +
    ggplot2::geom_step(data = H[H$what == "null" & !compact, ], ggplot2::aes(x - 0.125, pmax(n, 0.8)), linewidth = 0.3, colour = house_col("mark_dark")) +
    ggplot2::geom_vline(data = C, ggplot2::aes(xintercept = cut), linetype = "dashed", linewidth = 0.3, colour = house_col("ink")) +
    # S11 (final aesthetic pass 2026-11-14): no statistic on the panel -- the share beyond the cut-off is in the sidecar and
    # the legend; the one-line label sits above the null step line (it overprinted it and the dashed line at y = 2000)
    ggplot2::geom_text(data = C, ggplot2::aes(x = cut + 0.15, y = if (compact) 2000 else 8000, label = if (compact) sprintf("cut-off\n%.1f%%\nbeyond", 100 * share) else "cut-off (null 99th percentile)"),
                       hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$text) * 0.85, family = "Helvetica", lineheight = 0.9, colour = house_col("ink")) +
    ggplot2::geom_segment(data = R, ggplot2::aes(x = score_dcv, xend = score_dcv, y = 0.5, yend = 0.9, colour = cell_type), linewidth = 0.5) +
    ggrepel::geom_text_repel(data = RL, ggplot2::aes(x = score_dcv, y = 0.3, label = cell_type, colour = cell_type),
                             size = pt_size(HOUSE_PT$text) * 0.8, family = "Helvetica", direction = "x", segment.size = 0.1,
                             min.segment.length = 0, seed = 2, show.legend = FALSE) +
    ggplot2::geom_point(data = M, ggplot2::aes(score_dcv, ytop), shape = 25, size = 1.1, stroke = 0.3, colour = house_col("mark_dark"), fill = NA) +
    ggrepel::geom_text_repel(data = M, ggplot2::aes(score_dcv, ytop, label = cell_type), size = pt_size(HOUSE_PT$text) * 0.7,
                             family = "Helvetica", colour = house_col("mark_dark"), nudge_y = 0.6, direction = "both", segment.size = 0.1,
                             min.segment.length = 0, seed = 4) +
    ggplot2::scale_colour_manual(values = rc, guide = "none") +
    ggplot2::scale_y_log10("neurons", limits = c(0.2, ytop * 60), breaks = c(1, 10, 100, 1000, 10000),
                           labels = c("1", "10", "100", "1,000", "10,000")) +
    ggplot2::scale_x_continuous(if (compact) "soma-process score (log2 vs matched)" else
                                  "soma-process score (log2 DCVs in processes vs matched neurons)", breaks = seq(-8, 8, if (compact) 4 else 2)) +
    (if (length(dss) > 1) ggplot2::facet_grid(ds ~ .) else NULL) +
    theme_house() + ggplot2::theme(strip.text.y.right = ggplot2::element_text(angle = -90))
}

#' Figure 3c (compact, FAFB): distribution of the per-neuron score (log counts) with the cut-off, and below it one row of
#' ticks per named type (every neuron of the type): DNc01, DNc02, the clock neurons s-LNv_b and l-LNv, and the three
#' mesh-confirmed types with the highest median score.
#' Types that failed the S11 EM-proof check (data/derived/cytoneme_em_proof/em_proof_scores.csv, junction == "STOPPED":
#' the EM shows a membrane across the soma-process junction / a possible false merge). Marked with a dagger in 3d's named
#' rows; not drawn in the 3e gallery.
.cyt_em_failed <- function() {
  f <- "data/derived/cytoneme_em_proof/em_proof_scores.csv"
  if (!file.exists(f)) stop(".cyt_em_failed: ", f, " ABSENT -- run the S11 EM proof (R/figures/panels_cytoneme_em_proof.R)")
  x <- read.csv(f); unique(x$row[x$junction == "STOPPED"])
}

panel_cytoneme_score_main <- function(ds = "fafb", n_top = 3) {
  S <- read.csv(file.path(CYT_DIR, sprintf("cytoneme_neuron_score_%s.csv.gz", ds)), colClasses = c(id = "character"))
  cut <- stats::quantile(S$score_null, 0.99); share <- mean(S$score_dcv > cut)
  br <- seq(-8, 9, by = 0.5)
  H <- data.frame(x = head(br, -1) + 0.25, n = as.vector(table(cut(pmin(pmax(S$score_dcv, -7.99), 8.99), br)))); H <- H[H$n > 0, ]
  rk <- .cyt_rank_table()$x; conf <- unique(rk$cell_type[rk$grp == "passed"])
  med <- stats::aggregate(score_dcv ~ cell_type, S[S$cell_type %in% conf, ], stats::median)
  top <- head(med$cell_type[order(-med$score_dcv)], n_top)
  rows <- c("DNc01", "DNc02", "s-LNv_b", "l-LNv", top)
  # a named type that failed the S11 EM-proof check stays, marked with a dagger (ASB 2026-11-12, "maybe we should keep":
  # legend "dagger, unresolved at EM; possible merge (Figure S11)"); it is not drawn in the 3e gallery
  lab <- ifelse(rows %in% .cyt_em_failed(), paste0(rows, "\u2020"), rows)
  R <- S[S$cell_type %in% rows, ]; R$row <- factor(lab[match(R$cell_type, rows)], rev(lab))
  R$col <- ifelse(R$cell_type %in% c("DNc01", "DNc02"), "dnc", ifelse(R$cell_type %in% CYT_REF, "clock", "mesh"))
  xl <- c(-7, 7)
  a <- ggplot2::ggplot(H, ggplot2::aes(x, n)) +
    ggplot2::geom_col(width = 0.5, fill = house_col("context")) +
    ggplot2::geom_vline(xintercept = cut, linetype = "dashed", linewidth = 0.3, colour = house_col("ink")) +
    ggplot2::annotate("text", x = cut + 0.3, y = max(H$n), label = "cut-off", hjust = 0, vjust = 1,   # no statistic on the panel (2026-11-12): the share beyond is in the legend
                      size = pt_size(HOUSE_PT$text) * 0.85, family = "Helvetica", lineheight = 0.9, colour = house_col("ink")) +
    ggplot2::scale_y_log10("neurons", breaks = c(1, 100, 10000), labels = c("1", "100", "10,000")) +
    ggplot2::scale_x_continuous(NULL, limits = xl, breaks = NULL) + ggplot2::coord_cartesian(clip = "off") +
    theme_house() + ggplot2::theme(axis.line.x = ggplot2::element_blank(), plot.margin = ggplot2::margin(2, 16, 2, 2))   # right margin: the cut-off note (6/28)
  b <- ggplot2::ggplot(R, ggplot2::aes(pmin(pmax(score_dcv, xl[1]), xl[2]), row, colour = col)) +
    ggplot2::geom_vline(xintercept = cut, linetype = "dashed", linewidth = 0.3, colour = house_col("ink")) +
    ggplot2::geom_point(shape = 124, size = 2.2, alpha = 0.9) +
    ggplot2::scale_colour_manual(values = c(dnc = paper_col("dcv_em"), clock = paper_col("clock"), mesh = house_col("mark_dark")), guide = "none") +
    ggplot2::scale_x_continuous("process score (log2)", limits = xl, breaks = c(-6, 0, 6),   # three ticks: five ran together at 6/28
                                labels = function(b) gsub("-", "\u2212", format(b, trim = TRUE))) +   # true minus (house notation)
    ggplot2::scale_y_discrete(NULL) +
    theme_house() + ggplot2::theme(plot.margin = ggplot2::margin(2, 16, 2, 2))   # right margin: the x title clipped at 6/28
  patchwork::wrap_plots(a, b, ncol = 1, heights = c(1, 1.05))
}

#' Gallery in the style of S11b (cell_dcv_s12v3_slnv_soma_processes_banc; ASB 2026-11-11 "h should include, and be
#' plotted akin to, the sample in b"): per tile the mesh within R_surf + 6 um of the soma centre (light grey, faces back
#' to front), the NUCLEUS (near-black; BANC: nucleus segmentation mesh; FAFB: the nuclei_v1 bounding-box ellipsoid at
#' 783 -- the FlyWire nucleus mesh layer has no public info file), NP-DCVs dark grey, NP-DCVs of the mesh-confirmed
#' processes amber, 2-um bar per tile. Tile 1 = the S11b s-LNv_b neuron (BANC), drawn exactly as b (y-z view, amber =
#' NP-DCVs > 1 um outside the soma surface).
#' picks: data.frame(id, label, mesh_dir, points, check) for FAFB tiles.
.cyt_ellipsoid_poly <- function(bb0, bb1, ctr, b) {
  cc <- (bb0 + bb1) / 2 - ctr; ax <- (bb1 - bb0) / 2
  g <- expand.grid(th = seq(0, pi, length.out = 25), ph = seq(0, 2 * pi, length.out = 49))
  P <- cbind(cc[1] + ax[1] * sin(g$th) * cos(g$ph), cc[2] + ax[2] * sin(g$th) * sin(g$ph), cc[3] + ax[3] * cos(g$th)) / 1000
  xy <- cbind(P %*% b$e2, P %*% b$e1); h <- grDevices::chull(xy)
  data.frame(x = xy[h, 1], y = xy[h, 2])
}

.cyt_tile_fafb <- function(id, label, mesh_dir, E, chk, NU, SV, show_nuc_label = FALSE, lab_col = paper_col("fafb"), bar_at = "bottom") {
  e <- E[E$id == id, ]; R <- e$R_surf_um[1]
  conf <- chk$proc[chk$id == id & chk$verdict == "confirmed"]
  pr <- as.integer(names(which.max(table(e$proc[e$proc %in% conf]))))
  b <- .cyt_plane(e, pr); L <- R + 6
  v <- as.matrix(read.csv(file.path(mesh_dir, sprintf("mesh_%s_v.csv.gz", id))))
  f <- as.matrix(read.csv(file.path(mesh_dir, sprintf("mesh_%s_f.csv.gz", id))))
  keep <- which(rowSums(matrix(sqrt(rowSums(v^2))[f] <= L, ncol = 3)) == 3)
  dep <- rowMeans(matrix((v %*% b$e3)[f[keep, ]], ncol = 3)); keep <- keep[order(dep)]
  poly <- data.frame(g = rep(seq_along(keep), each = 3), x = as.vector(v %*% b$e2)[t(f[keep, ])], y = as.vector(v %*% b$e1)[t(f[keep, ])])
  q <- e[e$proc != -2, ]; P <- as.matrix(q[, c("x_um", "y_um", "z_um")])
  pts <- data.frame(x = as.vector(P %*% b$e2), y = as.vector(P %*% b$e1), gold = q$proc %in% conf)
  pts <- pts[order(pts$gold), ]
  nu <- NU[NU$id == id, ]; ctr <- as.numeric(SV[SV$id == id, c("cx", "cy", "cz")])
  npoly <- if (nrow(nu) == 1) .cyt_ellipsoid_poly(as.numeric(nu[, c("bb0_x", "bb0_y", "bb0_z")]), as.numeric(nu[, c("bb1_x", "bb1_y", "bb1_z")]), ctr, b) else NULL
  .cyt_tile(poly, npoly, pts, label, L, show_nuc_label, lab_col, bar_at = bar_at)
}

# Figure 3 aesthetic pass (2026-11-11): the tile name sits in a band ABOVE the mesh (it was printed over the s-LNv_b processes),
# in the dataset colour (FAFB vermillion, BANC slate, as everywhere on the page; "(BANC)" no longer fits a 6/28 tile); scale
# bar label and the nucleus label at the house text size (were 5.5 pt).
.cyt_tile <- function(poly, npoly, pts, label, L, show_nuc_label, lab_col = house_col("ink"), bar_at = "bottom") {
  TOP <- 1.28 * L                                                   # window top: the mesh runs to L, the name band above it
  # bar_at = "boxed": the bar and its label on a white patch (a tile whose foot carries a passing neurite: DNc01, 2026-11-12;
  # the name band above the mesh is too shallow to hold the bar)
  bar <- data.frame(x = L - 0.22 * L - 2, xend = L - 0.22 * L, y = -L + 0.6)
  p <- ggplot2::ggplot() +
    ggplot2::geom_polygon(data = poly, ggplot2::aes(x, y, group = g), fill = house_col("context"), colour = house_col("context"), linewidth = 0.02)
  # soma NP-DCVs first, then the nucleus over them (a projection: the soma-body DCVs in front of / behind the nucleus would
  # otherwise hide it), then the process NP-DCVs on top
  p <- p + ggplot2::geom_point(data = pts[!pts$gold, ], ggplot2::aes(x, y), colour = house_col("mark_dark"), size = 0.1, alpha = 0.5)
  if (!is.null(npoly))
    p <- p + ggplot2::geom_polygon(data = npoly, ggplot2::aes(x, y), fill = paper_col("nucleus"), colour = paper_col("nucleus"), linewidth = 0.02)
  p <- p + ggplot2::geom_point(data = pts[pts$gold, ], ggplot2::aes(x, y), colour = paper_col("dcv_em"), size = 0.35)
  if (!is.null(npoly) && show_nuc_label) p <- p + ggplot2::annotate("text", x = mean(range(npoly$x)), y = mean(range(npoly$y)),
                                                                    label = "nucleus", size = pt_size(HOUSE_PT$text), colour = "white", fontface = "bold",
                                                                    family = "Helvetica")
  if (bar_at == "boxed") p <- p + ggplot2::annotate("rect", xmin = bar$x - 0.35, xmax = bar$xend + 0.35, ymin = bar$y - 0.35, ymax = bar$y + 1.9,
                                                    fill = "white", colour = NA)
  p +
    ggplot2::geom_segment(data = bar, ggplot2::aes(x, y, xend = xend, yend = y), linewidth = 0.5, colour = house_col("ink")) +
    ggplot2::annotate("text", x = mean(c(bar$x, bar$xend)), y = bar$y, label = "2 \u00b5m", vjust = -0.5, size = pt_size(HOUSE_PT$text),
                      family = "Helvetica", colour = house_col("ink")) +
    ggplot2::annotate("text", x = -L + 0.2, y = TOP - 0.05 * L, label = label, hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                      colour = lab_col) +
    ggplot2::coord_equal(xlim = c(-L, L), ylim = c(-L, TOP), expand = FALSE, clip = "on") +
    theme_house() + ggplot2::theme_void()
}

.cyt_tile_slnv <- function(id = "720575941505232578") {
  source("R/figures/panels_lnv_cytoneme.R", local = TRUE)
  m <- readRDS(file.path("data/cache_banc_mesh", paste0(id, ".rds"))); if (inherits(m, "neuronlist")) m <- m[[1]]
  nu <- read.csv("data/banc/banc_888_nuclei.csv.gz", colClasses = c(pt_root_id = "character"))
  ctr <- as.numeric(nu[nu$pt_root_id == id & nu$n_nuclei_on_root == 1, c("x_nm", "y_nm", "z_nm")])
  pr <- read.csv("data/derived/presynapse/lnv_cytoneme_processes.csv", colClasses = c(root_id = "character"))
  R <- pr$soma_r_um[pr$root_id == id]; L <- R + 5
  v <- sweep(t(m$vb[1:3, ]), 2, ctr) / 1000; d <- sqrt(rowSums(v^2)); tri <- t(m$it)
  keep <- which(rowSums(matrix(d[tri] < L * sqrt(2), ncol = 3)) == 3)
  depth <- rowMeans(matrix(v[tri[keep, ], 1], ncol = 3)); keep <- keep[order(depth)]
  poly <- data.frame(g = rep(seq_along(keep), each = 3), x = v[t(tri[keep, ]), 2], y = v[t(tri[keep, ]), 3])
  p <- read.csv("data/derived/presynapse/lnv_cytoneme_points_exemplar.csv.gz")
  pts <- data.frame(x = p$dy_nm / 1000, y = p$dz_nm / 1000, gold = p$d_minus_r_um > 1); pts <- pts[order(pts$gold), ]
  nuc <- .cyt_nucleus(id); nvv <- sweep(nuc$vb, 2, ctr) / 1000
  xy <- cbind(nvv[, 2], nvv[, 3]); h <- grDevices::chull(xy)
  # no "nucleus" label on the Figure 3 tile (aesthetic pass 2026-11-11): at the house size it ran off the nucleus onto the mesh;
  # the nucleus is named in 3a and drawn in the same near-black
  .cyt_tile(poly, data.frame(x = xy[h, 1], y = xy[h, 2]), pts, "s-LNv_b", L, FALSE, lab_col = paper_col("banc"))   # BANC: the name in the BANC colour
}

panel_cytoneme_gallery_b <- function(fafb = list(list(id = "720575940606967730", label = "KCg-m"),
                                                 list(id = "720575940632231193", label = "OCC02b")),
                                     extra = NULL, ncol = 2) {
  E <- .cyt_points("fafb"); chk <- read.csv(file.path(CYT_DIR, "cytoneme_mesh_check_fafb.csv"), colClasses = c(id = "character"))
  if (!is.null(extra)) { E <- rbind(E, extra$E); chk <- rbind(chk[, names(extra$chk)], extra$chk) }
  NU <- read.csv("data/derived/cytoneme_survey/fafb_nuclei_gallery.csv", colClasses = c(id = "character"))
  SV <- read.csv(file.path(CYT_DIR, "cytoneme_survey_neurons_fafb.csv.gz"), colClasses = c(id = "character"))[, c("id", "cx", "cy", "cz")]
  tiles <- c(list(.cyt_tile_slnv()), lapply(fafb, function(p) .cyt_tile_fafb(p$id, p$label, if (is.null(p$mesh_dir)) "data/cache/cytoneme_survey/mesh_fafb" else p$mesh_dir,
                                                                              E, chk, NU, SV, bar_at = if (is.null(p$bar_at)) "bottom" else p$bar_at)))
  patchwork::wrap_plots(tiles, ncol = ncol)
}

.cyt_points <- function(tag) {
  E <- read.csv(file.path(CYT_DIR, sprintf("cytoneme_survey_exemplar_points_%s.csv.gz", tag)),
                colClasses = c(id = "character", cyt = "character"))
  stopifnot(all(E$cyt %in% c("True", "False")))                    # python writes True / False
  E$cyt <- E$cyt == "True"
  E
}

.cyt_plane <- function(e, proc) {
  # basis: e1 = direction of the shown process (centroid of its NP-DCVs), e2 = primary-neurite direction (path point
  # nearest 3 um past the surface) orthogonalised against e1, e3 = depth
  c1 <- colMeans(e[e$proc == proc, c("x_um", "y_um", "z_um")]); e1 <- c1 / sqrt(sum(c1^2))
  pn <- e[e$proc == -2, c("x_um", "y_um", "z_um")]; r <- sqrt(rowSums(pn^2))
  v <- unlist(pn[which.min(abs(r - (e$R_surf_um[1] + 3))), ]); v <- v - sum(v * e1) * e1
  if (sqrt(sum(v^2)) < 1e-6) v <- c(e1[2], -e1[1], 0)
  e2 <- v / sqrt(sum(v^2))
  e3 <- c(e1[2] * e2[3] - e1[3] * e2[2], e1[3] * e2[1] - e1[1] * e2[3], e1[1] * e2[2] - e1[2] * e2[1])
  list(e1 = e1, e2 = e2, e3 = e3)
}

#' Mesh gallery: one checked neuron per type, its FlyWire / BANC mesh within 6 um of the soma surface (grey, faces back to
#' front), its NP-DCVs (dark grey) and the NP-DCVs of the shown, mesh-checked process (amber); dashed circle = calibrated
#' soma surface. `picks`: data.frame(id, proc, label). Mesh crops from python/cytonemes/cytoneme_mesh_check.py (gitignored cache).
panel_cytoneme_survey_gallery <- function(tag, picks, mesh_dir = file.path("data/cache/cytoneme_survey", paste0("mesh_", tag))) {
  E <- .cyt_points(tag)
  lim <- 0; tiles <- list(); dots <- list(); circ <- list()
  for (k in seq_len(nrow(picks))) {
    id <- picks$id[k]; pr <- picks$proc[k]; e <- E[E$id == id, ]; R <- e$R_surf_um[1]
    fv <- file.path(mesh_dir, sprintf("mesh_%s_v.csv.gz", id)); ff <- file.path(mesh_dir, sprintf("mesh_%s_f.csv.gz", id))
    if (!all(file.exists(c(fv, ff)))) stop("panel_cytoneme_survey_gallery: mesh crop ABSENT for ", id, " in ", mesh_dir,
                                           " -- run python/cytonemes/cytoneme_mesh_check.py on O2 and copy mesh_<id>_{v,f}.csv.gz")
    v <- as.matrix(read.csv(fv)); f <- as.matrix(read.csv(ff))
    b <- .cyt_plane(e, pr); L <- R + 6; lim <- max(lim, L)
    keep <- which(rowSums(matrix(sqrt(rowSums(v^2))[f] <= L, ncol = 3)) == 3)
    dep <- rowMeans(matrix((v %*% b$e3)[f[keep, ]], ncol = 3)); keep <- keep[order(dep)]
    h <- as.vector(v %*% b$e2); w <- as.vector(v %*% b$e1)
    tiles[[k]] <- data.frame(label = picks$label[k], g = rep(seq_along(keep), each = 3), x = h[t(f[keep, ])], y = w[t(f[keep, ])])
    q <- e[e$proc != -2, ]; P <- as.matrix(q[, c("x_um", "y_um", "z_um")])
    dots[[k]] <- data.frame(label = picks$label[k], x = as.vector(P %*% b$e2), y = as.vector(P %*% b$e1),
                            shown = q$proc == pr)
    t <- seq(0, 2 * pi, length.out = 200); circ[[k]] <- data.frame(label = picks$label[k], x = R * cos(t), y = R * sin(t))
  }
  lv <- picks$label
  m <- do.call(rbind, tiles); m$label <- factor(m$label, lv)
  d <- do.call(rbind, dots); d$label <- factor(d$label, lv); d <- d[abs(d$x) <= lim & abs(d$y) <= lim, ]
  cc <- do.call(rbind, circ); cc$label <- factor(cc$label, lv)
  bar <- data.frame(label = factor(lv[length(lv)], lv), x = lim - 4, xend = lim - 2, y = -lim + 0.8)
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = m, ggplot2::aes(x, y, group = g), fill = house_col("context"), colour = house_col("context"),
                          linewidth = 0.02) +
    ggplot2::geom_path(data = cc, ggplot2::aes(x, y), linetype = "dashed", linewidth = 0.25, colour = house_col("ref")) +
    ggplot2::geom_point(data = d[!d$shown, ], ggplot2::aes(x, y), size = 0.12, alpha = 0.6, colour = house_col("mark_dark")) +
    ggplot2::geom_point(data = d[d$shown, ], ggplot2::aes(x, y), size = 0.5, colour = paper_col("dcv_em")) +
    ggplot2::geom_segment(data = bar, ggplot2::aes(x = x, xend = xend, y = y, yend = y), linewidth = 0.5, colour = house_col("ink")) +
    ggplot2::geom_text(data = bar, ggplot2::aes(x = (x + xend) / 2, y = y, label = "2 \u00b5m"), vjust = -0.6,
                       size = pt_size(HOUSE_PT$text), colour = house_col("ink")) +
    ggplot2::facet_wrap(~ label, nrow = 2) +
    ggplot2::coord_equal(xlim = c(-lim, lim), ylim = c(-lim, lim), expand = FALSE, clip = "off") +
    theme_house() + ggplot2::theme_void() +
    ggplot2::theme(strip.text = ggplot2::element_text(size = HOUSE_PT$title, face = "bold", family = "Helvetica",
                                                      hjust = 0, margin = ggplot2::margin(b = 1)),
                   panel.spacing = grid::unit(4, "pt"))
}

#' Gallery picks: per type, the checked neuron whose verdict-matching process carries the most NP-DCVs.
.cyt_picks <- function(ds, types, verdict = "confirmed") {
  m <- read.csv(file.path(CYT_DIR, sprintf("cytoneme_mesh_check_%s.csv", ds)), colClasses = c(id = "character"))
  do.call(rbind, lapply(names(types), function(t) {
    r <- m[m$group == t & m$verdict == types[[t]], ]
    if (!nrow(r)) stop(".cyt_picks: no ", types[[t]], " process for ", t, " in ", ds)
    r <- r[which.max(r$n_shell_dcv), ]
    data.frame(id = r$id, proc = r$proc, label = if (types[[t]] == "confirmed") t else sprintf("%s (rejected)", t))
  }))
}

CYT_GALLERY <- list(TmY15 = "confirmed", `KCg-m` = "confirmed", OCC02b = "confirmed", Dm20 = "confirmed",
                    `s-LNv_b` = "confirmed", T1 = "broad")

build_cytoneme_survey_panels <- function() {
  rk <- "cell_dcv_s11_cytoneme_survey_rank_combined"; ga <- "cell_dcv_s11_cytoneme_survey_gallery_fafb"
  save_panel(panel_cytoneme_survey_rank(), rk, house_w(13 / 24 * PAGE_W), 2.1 / 0.625, fig = "figure_3", h_main = 2.1 / 0.625)
  picks <- .cyt_picks("fafb", CYT_GALLERY)
  build_cytoneme_s11_gallery_proc()       # 2026-11-12: processes coloured, as 3e (was panel_cytoneme_survey_gallery)
  rt <- .cyt_rank_table(); x <- rt$x; M <- rt$M
  ln <- character()
  for (d in c("fafb", "banc")) {
    f <- file.path(CYT_DIR, sprintf("cytoneme_survey_run_%s.json", d)); if (!file.exists(f)) next
    r <- jsonlite::fromJSON(f); ty <- r$types
    ln <- c(ln, sprintf(paste("%s: %s neurons typed (afferents dropped), %d cell types with >= %d neurons; surface %.2f x R; neurons with >= 1",
                              "process %.1f%% (K = 1 %.1f%%, K = 5 %.1f%%, reach 3 um %.1f%%); by soma NP-DCV density decile %s %%;",
                              "optic lobe %.1f%%, rest %.1f%%; types above the matched null (q < 0.05) %d, %d of them also with the",
                              "region-stratified null; L-R rho of the excess over the null %.2f over %d types (P = %.2g)."),
                        toupper(d), format(ty$n_neurons_typed, big.mark = ","), ty$n_types, r$params$MIN_TYPE_N, r$call$surf_k,
                        100 * ty$prev_k2_all, 100 * ty$prev_k1_all, 100 * ty$prev_k5_all, 100 * ty$prev_k2_reach3_all,
                        paste(round(100 * ty$prev_k2_by_soma_density_decile), collapse = ", "), 100 * ty$prev_k2_optic_lobe,
                        100 * ty$prev_k2_other, ty$n_types_q05, ty$top_also_q05_reg, ty$lr_rho_resid, ty$lr_n_types, ty$lr_p_resid))
  }
  TF <- .cyt_read("fafb")$types; TB <- .cyt_read("banc")$types
  mm <- merge(TF, TB, by = "cell_type", suffixes = c("_f", "_b"))          # every shared type (no floor, 2026-11-11)
  rr <- stats::cor.test(mm$pos_k2_prev_f - mm$pos_k2_exp_f, mm$pos_k2_prev_b - mm$pos_k2_exp_b, method = "spearman", exact = FALSE)
  m4 <- mm[mm$n_f >= 4 & mm$n_b >= 4, ]
  rr4 <- stats::cor(m4$pos_k2_prev_f - m4$pos_k2_exp_f, m4$pos_k2_prev_b - m4$pos_k2_exp_b, method = "spearman")
  ex_f <- mm$pos_k2_prev_f - mm$pos_k2_exp_f; ex_b <- mm$pos_k2_prev_b - mm$pos_k2_exp_b; wmin <- pmin(mm$n_f, mm$n_b)
  rrw <- stats::cov.wt(cbind(rank(ex_f), rank(ex_b)), wt = wmin / sum(wmin), cor = TRUE)$cor[1, 2]
  both <- mm$cell_type[mm$pos_k2_q_f < 0.05 & mm$pos_k2_q_b < 0.05]
  mc <- read.csv(file.path(CYT_DIR, "cytoneme_mesh_check_fafb.csv"), colClasses = c(id = "character"))
  rnd <- mc[mc$group == "random", ]; rndn <- aggregate(verdict ~ id, rnd, function(v) any(v == "confirmed"))
  tab <- x[, c("cell_type", "grp", "dataset", "n", "pos_k2_n", "pos_k2_prev", "pos_k2_lo", "pos_k2_hi", "pos_k2_exp", "pos_k2_q",
               "pos_k2_q_reg", "n_checked", "n_confirmed")]
  tab <- tab[order(tab$grp, tab$cell_type, tab$dataset), ]
  num <- vapply(tab, is.numeric, logical(1)); tab[num] <- lapply(tab[num], signif, 3)
  write_stat_sidecar(file.path("figures", "figure_3", "links", rk),
    "Soma processes carrying NP-DCVs: mesh-checked cell types, both connectomes, against a soma-load-matched null",
    c("Producers: python/cytonemes/cytoneme_survey.py --cfg fafb / banc (O2 jobs d11d24f2, cadc581f; final-chain NP tables run_final_20261107/np, fafbcellcore3 / banccellcore3 cut033), python/cytonemes/cytoneme_mesh_check.py (FAFB O2 job 1cf02a57, re-checked with vertex welding from its crops).",
      "Rule: a process = >= 2 NP-DCVs 2-3 um past the calibrated soma surface, > 1.5 um from the skeleton main path, in a group < 1 um wide (DCV geometry); the skeleton is used only to exclude the primary neurite, never to call a process.",
      ln,
      sprintf("FAFB-BANC: %d types in both (any n; BANC typed by fafb_cell_type, 'auto:' names pooled); Spearman rho of the excess over the null %.2f (P = %.2g), weighted by min(n) %.2f; old floor (>= 4 in both, %d types) %.2f; above the null in both: %d (%s).",
              nrow(mm), rr$estimate, rr$p.value, rrw, nrow(m4), rr4, length(both), paste(both, collapse = ", ")),
      "Family (no type floor, ASB 2026-11-11): every typed neuron surveyed; per-type exact Poisson-binomial P against the matched null, each neuron's null expectation floored at 0.5 / 50 (a matched set with no positive neuron otherwise gives P = 0); BH within n strata (1, 2-3, >= 4 neurons). No type with < 4 neurons reaches q < 0.05 in either connectome; the mesh-check set (above the null in both connectomes) is therefore unchanged and drawn from all types.",
      N_KEY_TXT,
      sprintf("Mesh check (FAFB): up to 8 random positive neurons per type; verdict per called process: confirmed (a thin, soma-attached mesh process where the NP-DCVs are), broad (soma bulge / thick neurite), primary (primary neurite), not_attached. A type passes when >= half of its checked neurons have a confirmed process. Random positive neurons of other types: %d of %d confirmed (the screen's base rate).",
              sum(rndn$verdict), nrow(rndn)),
      "BANC mesh check: NOT RUN (the BANC graphene mesh fetch failed on O2, job df933e76); BANC rows show the DCV screen only, their group is the FAFB verdict.",
      "Each connectome is one animal fixed at an unknown time of day; clock-neuron ultrastructure changes across the day (Ispizua et al. 2025), so clock-neuron counts are one phase. s-LNv soma cytonemes: Klose et al. 2026 (openRxiv, doi 10.64898/2026.07.27.741016).",
      "Panel: dot = observed share per dataset (filled if above the matched null at q < 0.05; size = neurons of the type in that dataset), bar = 95% Wilson CI, open diamond = matched-null share. Groups: mesh-confirmed types; SIFa (DNc01, DNc02: processes mesh-confirmed, O2 job 77f99d6b; not above the soma-load-matched null); clock neurons."),
    table = tab)
  # the gallery sidecar is written by build_cytoneme_s11_gallery_proc (2026-11-12)
  invisible(c(rk, ga))
}

#' Figure 3 row 1 (2026-11-11 layout: a | b | c score 7/28 | d gallery 7/28) and the S11 cytoneme panels, with sidecars.
build_cytoneme_v4_panels <- function() {
  L <- file.path("figures", "figure_3", "links"); H <- 1.75 / 0.625
  rj <- .cyt_rejected()
  rej_txt <- sprintf(paste("Mesh check (FAFB, python/cytonemes/cytoneme_mesh_check.py, O2 job 1cf02a57): %d of the %d top non-clock types checked were rejected",
                           "(< half of their checked neurons with a confirmed thin soma-attached process): %s. Verdicts of their called processes: soma bulge",
                           "or thick neurite (broad) %d, primary neurite %d, not soma-attached %d. Rejected types are not drawn. Per type: %s."),
                     length(rj$types), rj$n_checked_types, paste(rj$types, collapse = ", "), rj$verdicts[["broad"]], rj$verdicts[["primary"]],
                     rj$verdicts[["not_attached"]], paste(sprintf("%s (%s)", names(rj$per_type), rj$per_type), collapse = "; "))
  dnc <- read.csv(file.path(CYT_DIR, "dnc_mesh_check_fafb.csv"), colClasses = c(id = "character"))
  dnc_txt <- sprintf(paste("DNc01 / DNc02 (2 neurons per type in FAFB; in the survey's type table since the type floor was removed, 2026-11-11, but not above the",
                           "soma-load-matched null in either connectome: their somata are as loaded as their matched neighbours) mesh-checked (O2 job 77f99d6b, same rule):",
                           "every one of the 4 neurons has >= 1 confirmed process (%s) -> both types pass."),
                     paste(sprintf("%s %d/%d", names(table(dnc$id)), tapply(dnc$verdict == "confirmed", dnc$id, sum), as.integer(table(dnc$id))), collapse = ", "))
  sc <- readLines(file.path(CYT_DIR, "cytoneme_neuron_score_stats.txt"))
  sdef <- c("Score (python/cytonemes/cytoneme_neuron_score.py): per neuron, log2((NP-DCVs in its K = 2 soma processes + 1) / (mean over its 50 matched neurons + 1));",
            "matched neurons = the survey's null, the 50 nearest neurons of OTHER types in standardised (log soma NP-DCV density, log soma volume).",
            "Cut-off = the 99th percentile of the matched-neighbour null (each neuron's place taken by one random member of its own matched set);",
            "the share beyond the cut-off is ~1% in the real data as in the null: at the level of single neurons the score ranks, it does not",
            "separate a population; type-level excess is in the S11 rank panel.")
  # taller than the gallery (2.2 in printed, was 1.75): with row 1's x axes aligned, the shorter score panel sat 0.5 in below the
  # row top beside c (aesthetic pass 2026-11-11; lesson 18 of the aesthetic review)
  H_SC <- 2.2 / 0.625
  save_panel(panel_cytoneme_score_main(), "cell_dcv_v4_cytoneme_score_combined", house_w(6 / 28 * PAGE_W), H_SC + 0.9, fig = "figure_3", h_main = H_SC)   # 6/28 (aesthetic pass 2026-11-11)
  write_stat_sidecar(file.path(L, "cell_dcv_v4_cytoneme_score_combined"), "Graded per-neuron soma-process score with the cut-off (FAFB)",
    c("Producer: R/figures/panels_cytoneme_survey.R panel_cytoneme_score_main (Figure 3d, 6/28).", sdef,
      "Top: all surveyed FAFB neurons (histogram, log count); dashed line = cut-off. Bottom: every neuron of DNc01, DNc02, s-LNv_b, l-LNv and of",
      "the 3 mesh-confirmed types with the highest median score (one tick per neuron). FAFB s-LNv_b neurons score low (0-2 processes vs heavy",
      "matched somata); the s-LNv_b processes are shown in BANC (S11b, 3d).",
      sprintf(paste("EM-proof rule (ASB 2026-11-12): a named type whose S11 EM-proof check failed (data/derived/cytoneme_em_proof/em_proof_scores.csv,",
                    "junction = STOPPED: a membrane across the soma-process junction, possible false merge) stays among the named rows, marked with a",
                    "dagger; legend: \"dagger, unresolved at EM; possible merge (Figure S11)\"; it is not drawn in the 3e gallery. Marked: %s."),
              paste(.cyt_em_failed(), collapse = ", ")),
      dnc_txt, rej_txt, sc))
  save_panel(panel_cytoneme_neuron_score(), "cell_dcv_s11_cytoneme_neuron_score_combined", house_w(12 / 24 * PAGE_W), 2.1 / 0.625, fig = "figure_3",
             h_main = 2.1 / 0.625)
  write_stat_sidecar(file.path(L, "cell_dcv_s11_cytoneme_neuron_score_combined"), "Per-neuron soma-process score, FAFB and BANC",
    c("Producer: R/figures/panels_cytoneme_survey.R panel_cytoneme_neuron_score.", sdef,
      "Bars: real neurons; line: null; dashed: cut-off; ticks: neurons of DNc01, DNc02, s-LNv_b, l-LNv; open triangles: median score of each",
      "mesh-confirmed type.", dnc_txt, sc))
  save_panel(panel_cytoneme_survey_rank(), "cell_dcv_s11_cytoneme_survey_rank_combined", house_w(13 / 24 * PAGE_W), 2.1 / 0.625, fig = "figure_3",
             h_main = 2.1 / 0.625)
  write_stat_sidecar(file.path(L, "cell_dcv_s11_cytoneme_survey_rank_combined"),
    "Soma processes carrying NP-DCVs: mesh-confirmed types and clock neurons, both connectomes, against a soma-load-matched null",
    c("Producer: R/figures/panels_cytoneme_survey.R panel_cytoneme_survey_rank (ASB 2026-11-11: rejected types not shown).",
      "Dot = share of neurons with >= 1 process per dataset (filled if above the matched null at q < 0.05), bar = 95% Wilson CI, open diamond = matched-null share.",
      rej_txt, dnc_txt))
  ex <- list(E = read.csv(file.path(CYT_DIR, "dnc_exemplar_points_fafb.csv.gz"), colClasses = c(id = "character", cyt = "character")),
             chk = read.csv(file.path(CYT_DIR, "dnc_mesh_check_fafb.csv"), colClasses = c(id = "character")))
  ex$E$cyt <- ex$E$cyt == "True"; ex$chk$group <- "DNc"; ex$chk$cell_type <- "DNc02"
  picks <- list(list(id = "720575940625733351", label = "DNc02", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb_dnc"),
                list(id = "720575940606967730", label = "KCg-m"), list(id = "720575940632231193", label = "OCC02b"),
                # third row (ASB 2026-11-11: "we can fit another row of soma exemplars"): the two remaining types mesh-confirmed
                # in both connectomes
                list(id = "720575940618322833", label = "Dm20"), list(id = "720575940625213898", label = "IbSpsP"))
  HG <- 2.25 / 0.625                  # 3 x 2 tiles at 6/28; row 1 stays 2.18 in (page 8.68 in)
  save_panel(panel_cytoneme_gallery_b(fafb = picks, extra = ex), "cell_dcv_v4_cytoneme_gallery", house_w(6 / 28 * PAGE_W), HG + 0.9,   # 6/28 (aesthetic pass 2026-11-11)
             fig = "figure_3", h_main = HG)
  write_stat_sidecar(file.path(L, "cell_dcv_v4_cytoneme_gallery"), "Soma processes carrying NP-DCVs, mesh-confirmed (S11b style)",
    c("Producer: R/figures/panels_cytoneme_survey.R panel_cytoneme_gallery_b (Figure 3e, 6/28). Tile names in the dataset colour (BANC slate, FAFB vermillion).",
      "Tile 1: the S11b s-LNv_b neuron (BANC 720575941505232578; mesh within soma radius + 5 um of the nucleus, y-z view; nucleus from the BANC",
      "nucleus segmentation; amber = NP-DCVs > 1 um outside the soma surface, exactly as S11b).",
      "Tiles 2-4 (FAFB v783 meshes within R_surf + 6 um of the soma centre, projected on the plane of the most DCV-rich confirmed process and the",
      "primary neurite): DNc02 720575940625733351 (9 of 11 called processes mesh-confirmed), KCg-m 720575940606967730, OCC02b 720575940632231193,",
      "Dm20 720575940618322833, IbSpsP 720575940625213898 (mesh check job 1cf02a57: KCg-m 8/8, OCC02b 8/8, Dm20 5/8, IbSpsP 6/8 neurons confirmed;",
      "Dm20 and IbSpsP are the remaining types above the matched null in both connectomes). Amber = NP-DCVs of the mesh-confirmed processes; dark grey = other NP-DCVs.",
      "FAFB nucleus = the ellipsoid inscribed in the CAVE nuclei_v1 (materialization 783) bounding box, projected (the FlyWire nucleus mesh layer",
      "has no public info file from O2). Scale bar 2 um per tile (tiles differ in scale).", dnc_txt))
  invisible(TRUE)
}

#' Figure 3e VARIANT: IbSpsP fails the S11 EM merge check (two early roots, a straight-edged
#' junction block across a membrane), so this variant
#' replaces it with the next mesh- AND EM-confirmed FAFB hit not already shown: DNc01 720575940632991815 (the SIFa
#' neuron of the S11 EM proof, one continuous root; 3 of 6 called processes mesh-confirmed). Same size and layout as
#' cell_dcv_v4_cytoneme_gallery.
build_cytoneme_gallery_alt <- function() {
  L <- file.path("figures", "figure_3", "links")
  HG <- 2.25 / 0.625
  save_panel(panel_cytoneme_gallery_proc(CYT_GAL_3E, gallery = "fig3e"), "cell_dcv_v4_cytoneme_gallery_alt", house_w(6 / 28 * PAGE_W), HG + 0.9,
             fig = "figure_3", h_main = HG)
  write_stat_sidecar(file.path(L, "cell_dcv_v4_cytoneme_gallery_alt"), "Soma processes segmented from the mesh, with every NP-DCV (Figure 3d)",
    c("Producer: R/figures/panels_cytoneme_survey.R build_cytoneme_gallery_alt (Figure 3d, 6/28); processes python/cytonemes/cytoneme_mesh_processes.py.",
      .cyt_gal_rule_txt(),
      "Tiles: s-LNv_b (BANC 720575941505232578; CAVE mesh and exemplar points of the recall-audit O2 job 9b007358), DNc02 720575940625733351,",
      "KCg-m 720575940606967730, OCC02b 720575940632231193, Dm20 720575940618322833, DNc01 720575940632991815 (FAFB v783). IbSpsP is not",
      "drawn: it failed the S11 EM merge check (two automated roots, a junction block across a membrane; possible false merge).",
      "FAFB nucleus = CAVE nuclei_v1 (783) bounding-box ellipsoid; BANC nucleus = the nucleus segmentation mesh. Scale bar 2 um per tile.",
      .cyt_gal_recall_txt("fig3e")))
  invisible(TRUE)
}

.cyt_gal_rule_txt <- function() c(
  "Rule (one for every tile, ASB 2026-11-12 'colour the processes themselves'): mesh = the neuron's mesh within R_surf + 6 um of the soma centre",
  "(survey centre and calibrated surface R_surf, as the NP-DCV screen), light grey, faces back to front. Soma processes from the MESH, not from",
  "NP-DCVs: the soma-connected mesh is voxelised (0.08 um) and opened with a 0.5-um-radius ball (what remains is soma-scale tissue); a",
  "soma process is a removed (thin) piece that touches the soma (or the primary neurite within 1 um of the surface), stands >= 0.5 um off",
  "the soma tissue (nat::prune_twigs, 0.5 um), has an equivalent cross-section radius < 0.5 um, is not a flat lamella (local planarity",
  "< 2.5), leaves through a NECK (widest soma contact <= 1.2 um) and is ELONGATED (length >= 2 x its diameter): tubes, not the broad lobes",
  "and ruffles of large somata (ASB 2026-11-13); a tube that leaves a lobe is cut from it at 0.5-2 um off the soma and kept if it runs",
  ">= 1 um past the cut with its own neck. The primary neurite (mesh within its radius + 0.4 um of the survey's skeleton main path) is excluded. Processes sky blue (Okabe-Ito",
  "#56B4E9); every NP-DCV within 6 um of the surface in the NP-DCV colour of 3a, on top (those inside the soma surface beneath the nucleus).",
  "Plane: up = the mesh process with the most NP-DCVs, right = the primary neurite.")

.cyt_gal_recall_txt <- function(gal) {
  f <- file.path(CYT_DIR, "gallery_mesh_recall.csv"); if (!file.exists(f)) return("Recall table ABSENT.")
  r <- read.csv(f, colClasses = c(id = "character")); r <- r[r$gallery == gal, ]
  c("Screen recall on these tiles (mesh-rule processes reaching the 2-3 um shell that the NP-DCV screen called; gallery_mesh_recall.csv):",
    paste(sprintf("%s %d of %d (processes found by the mesh rule %d; called by the screen %d, mesh-confirmed %d; without NP-DCVs: %s)",
                  r$label, r$n_mesh_found, r$n_mesh_reach2, r$n_mesh, r$n_called, r$n_confirmed,
                  ifelse(is.na(r$no_np) | r$no_np == "", "none", r$no_np)), collapse = "; "))
}

#' S11 survey gallery (cell_dcv_s11_cytoneme_survey_gallery_fafb, 8/24 x 2.1 in), drawn as 3e.
build_cytoneme_s11_gallery_proc <- function() {
  ga <- "cell_dcv_s11_cytoneme_survey_gallery_fafb"
  save_panel(panel_cytoneme_gallery_proc(CYT_GAL_S11, gallery = "s11", ncol = 3, key_frac = 0.06, key_span = 7.6 * (8 / 24) / (6 / 28)), ga, house_w(8 / 24 * PAGE_W), 2.1 / 0.625,
             fig = "figure_3", h_main = 2.1 / 0.625)
  write_stat_sidecar(file.path("figures", "figure_3", "links", ga), "Soma processes segmented from the mesh (FAFB, FlyWire v783), with every NP-DCV",
    c("Producer: R/figures/panels_cytoneme_survey.R build_cytoneme_s11_gallery_proc; processes python/cytonemes/cytoneme_mesh_processes.py.",
      "Per type the checked neuron whose mesh-confirmed process (T1: rejected, soma bulge) has the most NP-DCVs in the 2-3 um shell.",
      .cyt_gal_rule_txt(), .cyt_gal_recall_txt("s11")))
  invisible(ga)
}

# ---------------------------------------------------------------------------------------------------------------------
# Galleries with the PROCESSES coloured (ASB 2026-11-12: "What does yellow in e mean? Some cytonemes appear missed" ->
# colour the processes themselves). One rule for every tile (3e and the S11 survey gallery):
#   mesh         the soma-connected piece of the neuron's mesh within L = R_surf + 6 um of the soma centre (survey centre,
#                calibrated surface R_surf), light grey, faces back to front
#   soma process python/cytonemes/cytoneme_mesh_processes.py segment(): from the MESH, not from NP-DCVs (voxel solid opened with a
#                0.5-um ball; thin pieces leaving the soma, standing >= 0.5 um off it, equivalent radius < 0.5 um; the
#                primary neurite, from the skeleton main path, excluded) -- one tint, colour-blind safe, distinct from the
#                NP-DCV colour
#   NP-DCVs      ALL of them (screen exemplar points, d <= 6 um), in the paper's NP-DCV colour, on top; the ones inside
#                the soma surface first, then the nucleus as before, then the rest
#   plane        e1 = the mesh process with the most NP-DCVs (up), e2 = primary neurite (right)
# Inputs: data/derived/cytoneme_survey/gallery_tile_planes.csv, data/cache/cytoneme_survey/mesh_gallery_labels/<id>_vlab.csv.gz
# (python python/cytonemes/cytoneme_mesh_processes.py), the mesh crops, exemplar points, nuclei.
CYT_PROC_COL <- "#56B4E9"     # Okabe-Ito sky blue: distinct from the NP-DCV gold-brown and from the BANC name slate under CVD
CYT_NP_COL <- function() paper_col("dcv_detection")     # the NP-DCV colour of 3a

.cyt_gal_points <- function(ds) {
  if (ds == "banc") {
    E <- read.csv(file.path(CYT_DIR, "audit", "audit_exemplar_points_banc.csv.gz"), colClasses = c(id = "character", cyt = "character"))
  } else {
    E <- rbind(read.csv(file.path(CYT_DIR, "cytoneme_survey_exemplar_points_fafb.csv.gz"), colClasses = c(id = "character", cyt = "character")),
               read.csv(file.path(CYT_DIR, "dnc_exemplar_points_fafb.csv.gz"), colClasses = c(id = "character", cyt = "character")))
  }
  E[!duplicated(E[, c("id", "x_um", "y_um", "z_um", "proc")]), ]
}

.cyt_gal_tile <- function(ds, id, label, mesh_dir, gallery = "fig3e", lab_col = paper_col(ds), bar_at = "bottom") {
  PL <- read.csv(file.path(CYT_DIR, "gallery_tile_planes.csv"), colClasses = c(id = "character"))
  pl <- PL[PL$id == id & PL$gallery == gallery, ][1, ]
  if (is.na(pl$id)) stop(".cyt_gal_tile: no plane for ", id, " -- run python python/cytonemes/cytoneme_mesh_processes.py")
  b <- list(e1 = as.numeric(pl[, c("e1_x", "e1_y", "e1_z")]), e2 = as.numeric(pl[, c("e2_x", "e2_y", "e2_z")]),
            e3 = as.numeric(pl[, c("e3_x", "e3_y", "e3_z")]))
  L <- pl$L_um; R <- pl$R_surf_um
  v <- as.matrix(read.csv(file.path(mesh_dir, sprintf("mesh_%s_v.csv.gz", id))))
  f <- as.matrix(read.csv(file.path(mesh_dir, sprintf("mesh_%s_f.csv.gz", id))))
  vl <- read.csv(file.path("data/cache/cytoneme_survey/mesh_gallery_labels", sprintf("%s_vlab.csv.gz", id)))$lab
  stopifnot(length(vl) == nrow(v))
  fl <- matrix(vl[f], ncol = 3); rr <- sqrt(rowSums(v^2))
  # every face inside the window is drawn (own neurites that join the soma only outside the window too, grey); processes
  # are segmented on the soma-connected piece only
  keep <- which(rowSums(matrix(rr[f] <= L, ncol = 3)) == 3)
  isp <- rowSums(fl[keep, , drop = FALSE] >= 0) >= 2                     # process face: >= 2 of its vertices on a process
  dep <- rowMeans(matrix((v %*% b$e3)[f[keep, ]], ncol = 3)); o <- order(dep); keep <- keep[o]; isp <- isp[o]
  poly <- data.frame(g = rep(seq_along(keep), each = 3), x = as.vector(v %*% b$e2)[t(f[keep, ])], y = as.vector(v %*% b$e1)[t(f[keep, ])],
                     fill = rep(ifelse(isp, CYT_PROC_COL, house_col("context")), each = 3))
  E <- .cyt_gal_points(ds); e <- E[E$id == id & E$proc != -2, ]
  P <- as.matrix(e[, c("x_um", "y_um", "z_um")])
  pts <- data.frame(x = as.vector(P %*% b$e2), y = as.vector(P %*% b$e1), inside = e$d_um < 0)
  # nucleus
  if (ds == "fafb") {
    NU <- read.csv("data/derived/cytoneme_survey/fafb_nuclei_gallery.csv", colClasses = c(id = "character"))
    SV <- read.csv(file.path(CYT_DIR, "cytoneme_survey_neurons_fafb.csv.gz"), colClasses = c(id = "character"))
    nu <- NU[NU$id == id, ]; ctr <- as.numeric(SV[SV$id == id, c("cx", "cy", "cz")])
    npoly <- if (nrow(nu) == 1) .cyt_ellipsoid_poly(as.numeric(nu[, c("bb0_x", "bb0_y", "bb0_z")]), as.numeric(nu[, c("bb1_x", "bb1_y", "bb1_z")]), ctr, b) else NULL
  } else {
    source("R/figures/panels_lnv_cytoneme.R", local = TRUE)
    SV <- read.csv(file.path(CYT_DIR, "cytoneme_survey_neurons_banc.csv.gz"), colClasses = c(id = "character"))
    ctr <- as.numeric(SV[SV$id == id, c("cx", "cy", "cz")])
    nuc <- .cyt_nucleus(id); nvv <- sweep(nuc$vb, 2, ctr) / 1000
    xy <- cbind(nvv %*% b$e2, nvv %*% b$e1); h <- grDevices::chull(xy); npoly <- data.frame(x = xy[h, 1], y = xy[h, 2])
  }
  TOP <- 1.28 * L
  bar <- data.frame(x = L - 0.22 * L - 2, xend = L - 0.22 * L, y = -L + 0.6)
  p <- ggplot2::ggplot() +
    ggplot2::geom_polygon(data = poly, ggplot2::aes(x, y, group = g, fill = fill, colour = fill), linewidth = 0.02) +
    ggplot2::scale_fill_identity() + ggplot2::scale_colour_identity() +
    ggplot2::geom_point(data = pts[pts$inside, ], ggplot2::aes(x, y), colour = CYT_NP_COL(), size = 0.12, alpha = 0.35, stroke = 0)
  if (!is.null(npoly))
    p <- p + ggplot2::geom_polygon(data = npoly, ggplot2::aes(x, y), fill = paper_col("nucleus"), colour = paper_col("nucleus"), linewidth = 0.02)
  p <- p + ggplot2::geom_point(data = pts[!pts$inside, ], ggplot2::aes(x, y), colour = CYT_NP_COL(), size = 0.28, alpha = 0.85, stroke = 0)
  if (bar_at == "boxed") p <- p + ggplot2::annotate("rect", xmin = bar$x - 0.35, xmax = bar$xend + 0.35, ymin = bar$y - 0.35, ymax = bar$y + 1.9,
                                                    fill = "white", colour = NA)
  p +
    ggplot2::geom_segment(data = bar, ggplot2::aes(x, y, xend = xend, yend = y), linewidth = 0.5, colour = house_col("ink")) +
    ggplot2::annotate("text", x = mean(c(bar$x, bar$xend)), y = bar$y, label = "2 \u00b5m", vjust = -0.5, size = pt_size(HOUSE_PT$text),
                      family = "Helvetica", colour = house_col("ink")) +
    ggplot2::annotate("text", x = -L + 0.2, y = TOP - 0.05 * L, label = label, hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$text),
                      family = "Helvetica", colour = lab_col) +
    ggplot2::coord_equal(xlim = c(-L, L), ylim = c(-L, TOP), expand = FALSE, clip = "on") +
    theme_house() + ggplot2::theme_void()
}

#' One-line key: "soma process" swatch, "DCV" dot.
.cyt_gal_key <- function(span = 7.6) {
  ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = 0, xmax = 0.5, ymin = -0.22, ymax = 0.22, fill = CYT_PROC_COL) +
    ggplot2::annotate("text", x = 0.65, y = 0, label = "soma process", hjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                      colour = house_col("ink")) +
    ggplot2::annotate("point", x = 4.6, y = 0, colour = CYT_NP_COL(), size = 1.1, stroke = 0) +
    ggplot2::annotate("text", x = 4.85, y = 0, label = "DCV", hjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
                      colour = house_col("ink")) +
    ggplot2::coord_cartesian(xlim = c(0, span), ylim = c(-0.5, 0.5), expand = FALSE, clip = "off") +
    ggplot2::theme_void()
}

#' tiles: list of list(ds, id, label, mesh_dir[, bar_at]); key row at the bottom (one line).
panel_cytoneme_gallery_proc <- function(tiles, gallery = "fig3e", ncol = 2, key_frac = 0.06, key_span = 7.6) {
  tl <- lapply(tiles, function(t) .cyt_gal_tile(t$ds, t$id, t$label, t$mesh_dir, gallery = gallery,
                                                bar_at = if (is.null(t$bar_at)) "bottom" else t$bar_at,
                                                lab_col = if (is.null(t$lab_col)) paper_col(t$ds) else t$lab_col))
  g <- patchwork::wrap_plots(tl, ncol = ncol)
  patchwork::wrap_plots(g, .cyt_gal_key(key_span), ncol = 1, heights = c(1 - key_frac, key_frac))
}

# tile names in house ink (2026-11-29 verification pass: the dataset colours clashed with 3c's clock / SIFa class colours;
# the page's dataset tag carries 'FAFB; s-LNv_b BANC')
CYT_GAL_3E <- list(
  list(ds = "banc", id = "720575941505232578", label = "s-LNv_b", mesh_dir = "data/cache/cytoneme_survey/audit/mesh_banc", lab_col = house_col("ink")),
  list(ds = "fafb", id = "720575940625733351", label = "DNc02", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb_dnc", lab_col = house_col("ink")),
  list(ds = "fafb", id = "720575940606967730", label = "KCg-m", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb", lab_col = house_col("ink")),
  list(ds = "fafb", id = "720575940632231193", label = "OCC02b", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb", lab_col = house_col("ink")),
  list(ds = "fafb", id = "720575940618322833", label = "Dm20", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb", lab_col = house_col("ink")),
  list(ds = "fafb", id = "720575940632991815", label = "DNc01", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb_dnc", lab_col = house_col("ink")))
CYT_GAL_S11 <- list(
  list(ds = "fafb", id = "720575940629970704", label = "TmY15", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb"),
  list(ds = "fafb", id = "720575940606967730", label = "KCg-m", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb"),
  list(ds = "fafb", id = "720575940632231193", label = "OCC02b", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb"),
  list(ds = "fafb", id = "720575940618322833", label = "Dm20", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb"),
  list(ds = "fafb", id = "720575940631973089", label = "s-LNv_b", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb"),
  list(ds = "fafb", id = "720575940627669912", label = "T1 (rejected)", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb"))

# ---------------------------------------------------------------------------------------------------------------------
# Mesh-based soma-process census (ASB 2026-11-13: replace 3d's matched-neighbour score with a MESH-BASED PROCESS COUNT;
# describe, not test). python/cytonemes/cytoneme_mesh_census.py (O2) -> python/cytonemes/cytoneme_census_summary.py ->
# data/derived/cytoneme_census/census_{types,neurons}_<ds>.csv(.gz), census_summary.json, census_types_fafb_banc.csv.
CEN_DIR <- "data/derived/cytoneme_census"
# CYTONEME CUTOFF (ASB 2026-11-29): a cytoneme is a soma process carrying >= CYT_MIN_NP NP-DCVs (was 1); CYT_ROBUST_NP is the
# stricter cut of the Methods robustness line. Set ONLY in settings/cytoneme_definition.csv (also read by
# python/cytonemes/cytoneme_census_summary.py, which writes census_types / census_summary.json at the same cut).
CYT_DEF <- local({ x <- utils::read.csv("settings/cytoneme_definition.csv", stringsAsFactors = FALSE); stats::setNames(as.integer(x$value), x$key) })
CYT_MIN_NP <- CYT_DEF[["min_np"]]; CYT_ROBUST_NP <- CYT_DEF[["robust_np"]]
#' Census neurons (status ok) with the cytoneme flag at cut k: pos = >= 1 soma process carrying >= k NP-DCVs, from the process
#' table de-duplicated on (id, proc) (neurons measured in two parts appear twice there; FAFB 1,035, BANC 1,103 rows).
.cen_neurons <- function(ds, k = CYT_MIN_NP) {
  d <- utils::read.csv(file.path(CEN_DIR, sprintf("census_neurons_%s.csv.gz", ds)), colClasses = c(id = "character"))
  p <- utils::read.csv(file.path(CEN_DIR, sprintf("census_processes_%s.csv.gz", ds)), colClasses = c(id = "character"))
  p <- p[!duplicated(p[, c("id", "proc")]), ]
  mx <- tapply(p$n_np, p$id, max)
  d <- d[d$status == "ok", ]; d$max_np <- as.numeric(mx[d$id]); d$max_np[is.na(d$max_np)] <- 0
  agree <- mean((d$max_np >= 1) == (d$n_proc_np >= 1))
  if (agree < 0.99) warning(".cen_neurons(", ds, "): process and neuron tables disagree on the >= 1 NP-DCV flag for ",
                            sprintf("%.1f%%", 100 * (1 - agree)), " of neurons -- check the census inputs")
  d$pos <- d$max_np >= k; d$any <- d$n_proc >= 1
  d
}
# Named on 3d (2026-11-19, ASB 'independent families'): the ONE Figure 3 call-out list (data/derived/kind_placement/placement_callout_types.csv) with
# its 3d / 3e cytoneme tiles; the census holds connectivity types, so s-LNv = s-LNv_a + s-LNv_b and SIFa = DNc01 + DNc02 each
# take one point and label (at the members' pooled share, .cen_named_pooled). The census does not use presynapses: efferents are kept.
source("R/figures/helpers_placement_callouts.R")
CEN_NAMED <- local({ co <- utils::read.csv("data/derived/kind_placement/placement_callout_types.csv", comment.char = "#", stringsAsFactors = FALSE)
  co <- co$cell_type[co$include %in% TRUE & (co$scope == "all" | grepl("3d", co$scope))]
  unique(c(setdiff(co, "s-LNv"), if ("s-LNv" %in% co) c("s-LNv_a", "s-LNv_b"))) })
.cen_types <- function(ds) {
  f <- file.path(CEN_DIR, sprintf("census_types_%s.csv", ds))
  if (!file.exists(f)) stop(".cen_types: ", f, " ABSENT -- run python/cytonemes/cytoneme_mesh_census.py on O2, then python/cytonemes/cytoneme_census_summary.py")
  read.csv(f)
}
.cen_summary <- function() jsonlite::fromJSON(file.path(CEN_DIR, "census_summary.json"))
.cen_lab <- function(x) ifelse(x %in% .cyt_em_failed(), paste0(x, "\u2020"), x)

# CARGO-MATCHED EXPECTATION (review 870d1c77b 2.1; ASB 2026-11-20 "Inc. a cargo-matched expectation line on 3d"): the share
# of a type's neurons expected positive if each behaved like a non-DCV-rich REFERENCE neuron with the same soma-window NP-DCV
# count (n_np_window) and process length. Fitted on reference neurons only (status ok):
#   P(any process)       = reference share with >= 1 soma process in the neuron's n_np_window quintile (quintile breaks from
#                          the reference; counts above the reference maximum fall in the top quintile)
#   P(positive | process) = logistic fit on reference neurons with >= 1 process, logit ~ log1p(n_np_window) + log(len_total_um);
#                          a neuron with no process is given the reference median process length of its quintile
#   expected_i = P(any | q_i) x P(positive | process, n_np_i, len_i)
# Every rich-type and named neuron gets expected_i; a type's expectation is the mean over its measured neurons. Rich neurons
# carry far more soma NP-DCVs (FAFB median ~300 vs ~20), so the logistic part extrapolates above most of the reference range.
CEN_EXP_COL <- "grey45"; CEN_EXP_LAB <- "expected from soma DCVs"
CEN_EXP_KEY <- c(0.70, 0.33)   # npc of the 3c key (left end of its line sample): lower right, above the curve's flat tail (2026-11-29, >= 5 NP-DCV cut: the curve's left end rose through the old lower-left spot)
.cen_expected <- function(ds, k = CYT_MIN_NP) {
  d <- .cen_neurons(ds, k)   # pos = >= 1 cytoneme at cut k; the model below is refitted on the reference neurons at that k
  R <- d[d$group == "reference", ]
  br <- unique(stats::quantile(R$n_np_window, seq(0, 1, 0.2))); br[1] <- -Inf; br[length(br)] <- Inf
  qf <- function(v) cut(v, br, labels = FALSE, include.lowest = TRUE)
  R$q <- qf(R$n_np_window)
  p_any <- tapply(R$any, R$q, mean); len_q <- tapply(R$len_total_um[R$any], R$q[R$any], stats::median)
  m <- stats::glm(pos ~ log1p(n_np_window) + log(len_total_um), stats::binomial, R[R$any, ])
  X <- d[d$group != "reference", ]; X$q <- qf(X$n_np_window)
  len <- ifelse(X$any, X$len_total_um, len_q[as.character(X$q)])
  X$exp <- as.numeric(p_any[as.character(X$q)]) * stats::predict(m, data.frame(n_np_window = X$n_np_window, len_total_um = len), type = "response")
  if (anyNA(X$exp)) warning(".cen_expected(", ds, "): ", sum(is.na(X$exp)), " neurons have NO expectation (a soma-window quintile ",
                            "with no reference neuron carrying a process, or a missing process length); their types drop out of the 3d curve and S10a ticks")
  # check: the same expectation applied back to the reference reproduces its observed share
  R$exp <- as.numeric(p_any[as.character(R$q)]) * stats::predict(m, data.frame(n_np_window = R$n_np_window,
                                                   len_total_um = ifelse(R$any, R$len_total_um, len_q[as.character(R$q)])), type = "response")
  ty <- stats::aggregate(cbind(exp = exp, obs = pos) ~ cell_type, X, mean); ty$n_exp <- as.vector(table(X$cell_type)[ty$cell_type])
  list(neurons = X, types = ty, model = m, p_any = p_any, len_q = len_q, breaks = br, ref_obs = mean(R$pos), ref_exp = mean(R$exp))
}
# pooled observed vs expected for the sidecars (rich types; each named label)
.cen_expected_lines <- function(ds, k = CYT_MIN_NP) {
  E <- .cen_expected(ds, k); X <- E$neurons; f1 <- function(v) sprintf("%.0f%%", 100 * v)
  rich <- X[X$group == "rich", ]
  nm <- X[X$cell_type %in% CEN_NAMED, ]; nm$g <- fig3_label(nm$cell_type)
  g <- do.call(rbind, lapply(split(nm, nm$g), function(z) data.frame(g = z$g[1], n = nrow(z), obs = mean(z$pos), exp = mean(z$exp))))
  co <- stats::coef(E$model)
  c(sprintf("%s%s cargo-matched expectation: rich-type neurons observed %s positive vs expected %s (%s neurons); reference check: observed %s, model %s. Reference fit: P(any process) by soma-window NP-DCV quintile %s; logit P(positive | process) = %.2f + %.2f log1p(n_np_window) + %.2f log(process length, um).",
            toupper(ds), if (k == CYT_MIN_NP) "" else sprintf(" [robustness, >= %d NP-DCVs]", k), f1(mean(rich$pos)), f1(mean(rich$exp)), format(nrow(rich), big.mark = ","), f1(E$ref_obs), f1(E$ref_exp),
            paste(f1(E$p_any), collapse = " / "), co[1], co[2], co[3]),
    sprintf("  %s%s named (observed vs expected, n): %s.", toupper(ds), if (k == CYT_MIN_NP) "" else sprintf(" [robustness, >= %d NP-DCVs]", k), paste(sprintf("%s %s vs %s (%d)", g$g, f1(g$obs), f1(g$exp), g$n), collapse = "; ")))
}

#' Pool the named types of each call-out label: share = sum(n_pos) / sum(n) over the members' neurons; rank = where that
#' share falls in the type ranking T (ties share the middle rank). A single type keeps its own share and rank.
.cen_named_pooled <- function(nm, T) {
  do.call(rbind, lapply(split(nm, nm$g), function(d) {
    p <- sum(d$n_pos) / sum(d$n)
    data.frame(g = d$g[1], members = paste(d$cell_type, collapse = " + "), n_pos = sum(d$n_pos), n = sum(d$n),
               rank = if (nrow(d) == 1) d$rank else sum(T$share > p) + (sum(T$share == p) + 1) / 2, share = p, col = d$col[1],
               lab = ifelse(any(d$cell_type %in% .cyt_em_failed()) & !grepl("\u2020", d$g[1]), paste0(d$g[1], "\u2020"), d$g[1]))
  }))
}
#' 3c (11/28): every measured type (DCV-rich types and the named ones), ranked by the share of its neurons with >= 1 cytoneme
#' (soma process carrying >= CYT_MIN_NP NP-DCVs); size / opacity = neurons (shared key); the non-DCV-rich reference sample as a band (95% Wilson
#' CI of its pooled share) and a line; positive controls and the 3d tiles named.
panel_census_rank_main <- function(ds = "fafb") {
  T <- .cen_types(ds); S <- .cen_summary()[[ds]]
  T <- T[order(-T$share, -T$n), ]; T$rank <- seq_len(nrow(T))
  rf <- 100 * unlist(S$ref_share)
  nm <- T[T$cell_type %in% CEN_NAMED, ]; nm$g <- fig3_label(nm$cell_type)
  nm$col <- ifelse(nm$cell_type %in% c("DNc01", "DNc02"), "dnc", ifelse(nm$g %in% FIG3_CALLOUT_CLOCK, "clock", "mesh"))
  # one point and label per call-out label: a joined label (s-LNv = s-LNv_a + s-LNv_b, SIFa = DNc01 + DNc02) sits at the POOLED
  # share of its members' neurons (sum positive / sum measured, the share the text cites; 2026-11-29, was the members' mean),
  # placed in the ranking where that share falls; single types unchanged. Dagger from the EM proof.
  nl <- .cen_named_pooled(nm, T)
  # cargo-matched expectation along the rank (2026-11-20): per-type expectations, a running mean (below), drawn as one grey curve. Per-type ticks were tried first: ~1,900 ticks at 6/28 print as a grey band.
  E <- .cen_expected(ds)$types; T$exp <- E$exp[match(T$cell_type, E$cell_type)]
  # the curve runs over the types of >= 3 neurons only (the dark points; neuron-weighting let KCg-m, 150 neurons, kink it, and
  # windows of mostly 1-2-neuron types spiked), a centred running mean over 10% of them (half windows at the ends)
  D3 <- T[T$n >= 3 & !is.na(T$exp), ]; k <- max(9, 2 * (round(0.10 * nrow(D3)) %/% 2) + 1)
  ii <- seq_len(nrow(D3)); lo <- pmax(1, ii - k %/% 2); hi <- pmin(nrow(D3), ii + k %/% 2); cs <- c(0, cumsum(D3$exp))
  EC <- data.frame(rank = D3$rank, e = (cs[hi + 1] - cs[lo]) / (hi - lo + 1))   # windows shrink to half width at the ends
  ggplot2::ggplot(T, ggplot2::aes(rank, 100 * share)) +
    ggplot2::annotate("rect", xmin = -Inf, xmax = Inf, ymin = rf[2], ymax = rf[3], fill = house_col("context"), alpha = 0.5) +
    ggplot2::geom_line(data = EC, ggplot2::aes(rank, 100 * e), colour = CEN_EXP_COL, linewidth = 0.45, inherit.aes = FALSE) +
    # key in the empty lower left, between the non-DCV-rich band and the curve (aesthetic review 2026-11-20: beside the curve
    # it collided with the type names; the n key moved off the curve)
    ggplot2::annotate("segment", x = I(CEN_EXP_KEY[1]), xend = I(CEN_EXP_KEY[1] + 0.06), y = I(CEN_EXP_KEY[2]), yend = I(CEN_EXP_KEY[2]),
                      colour = CEN_EXP_COL, linewidth = 0.45) +
    ggplot2::annotate("text", x = I(CEN_EXP_KEY[1] + 0.075), y = I(CEN_EXP_KEY[2]), label = "expected\nfrom soma\nDCVs", hjust = 0, vjust = 0.5,
                      lineheight = 0.9, size = pt_size(HOUSE_PT$text) * 0.85, family = "Helvetica", colour = CEN_EXP_COL) +

    ggplot2::geom_hline(yintercept = rf[1], linewidth = 0.3, linetype = "dashed", colour = house_col("ref")) +
    ggplot2::annotate("text", x = 1, y = rf[3], label = "non-DCV-rich", hjust = 0, vjust = -0.4, size = pt_size(HOUSE_PT$text) * 0.85,
                      family = "Helvetica", colour = house_col("ref")) +
    # FINAL AESTHETIC PASS (2026-11-14): types of 1-2 neurons can only score 0, 50 or 100%, and ~960 of the ~1,900 FAFB
    # types do, so at full ink they drew three flat stair-steps that read as data. Every type is still drawn (ASB: no
    # inclusion threshold), but types with < 3 neurons go pale and small underneath, and types with >= 3 neurons carry the
    # curve with the shared size / opacity key.
    ggplot2::geom_point(data = T[T$n < 3, ], size = 0.35, shape = 16, stroke = 0, colour = house_col("context"), alpha = 0.6) +
    ggplot2::geom_point(data = T[T$n >= 3, ], ggplot2::aes(size = n, alpha = n), shape = 16, stroke = 0, colour = house_col("mark_dark")) +
    scale_size_n() + scale_alpha_n() +
    ggplot2::geom_point(data = nl, ggplot2::aes(colour = col), size = 1.1, shape = 16) +
    ggrepel::geom_text_repel(data = nl, ggplot2::aes(label = lab, colour = col), size = pt_size(HOUSE_PT$text) * 0.85, family = "Helvetica",
                             segment.size = 0.15, box.padding = 0.15, point.padding = 0.05, min.segment.length = 0, max.overlaps = Inf,
                             nudge_x = nrow(T) * ifelse(nl$lab %in% c("OCC02b", "EL"), 0.34, 0.12), direction = "y", hjust = 0, seed = 1,   # OCC02b, EL set further right (2026-11-29: EL's label sat on DN1a's leader)
                             nudge_y = ifelse(nl$lab %in% "EPG", 8.5, 0),   # EPG (0%) lifted off the row of 0% types
                             ylim = c(-Inf, 107)) +   # labels may rise just above 100% (2026-11-28: DN1pA and OCC02b stacked on the 100% row)
    ggplot2::scale_colour_manual(values = c(dnc = paper_col("dcv_em"), clock = paper_col("clock"), mesh = house_col("mark_dark")), guide = "none") +
    ggplot2::scale_x_continuous("cell types, ranked", breaks = NULL, expand = ggplot2::expansion(mult = c(0.02, 0.02))) +
    ggplot2::scale_y_continuous("neurons with cytoneme (%)", limits = c(0, 100), breaks = c(0, 50, 100)) +
    ggplot2::coord_cartesian(clip = "off") +
    theme_house() + n_key(pos = c(0.98, 0.64), compact = TRUE, tight = TRUE) +     # above the expectation curve (at 0.42 the curve runs through it)
    ggplot2::theme(legend.justification.inside = c(1, 1), plot.margin = ggplot2::margin(6, 4, 2, 2))
}

#' S11 rank panel on the census: the mesh-checked types (passed, SIFa, clock) per dataset, share of neurons with >= 1
#' cytoneme (a soma process carrying at least CYT_MIN_NP DCVs) (dot, 95% Wilson CI; size = neurons), the non-DCV-rich reference share per dataset (dashed).
panel_census_rank_s11 <- function() {
  x <- .cyt_rank_table()$x; x <- x[x$grp != "rejected", ]
  grp <- unique(x[, c("cell_type", "grp")])
  C <- do.call(rbind, lapply(c("fafb", "banc"), function(d) { t <- .cen_types(d); t$dataset <- d; t }))
  y <- merge(grp, C, by = "cell_type")
  ordr <- aggregate(share ~ cell_type + grp, y, max); ordr <- ordr[order(match(ordr$grp, c("passed", "SIFa", "clock")), -ordr$share), ]
  y$cell_type <- factor(y$cell_type, levels = rev(ordr$cell_type))
  y$grp <- factor(y$grp, levels = c("passed", "SIFa", "clock"), labels = c("mesh-confirmed", "SIFa", "clock"))
  y$yy <- as.numeric(y$cell_type) + ifelse(y$dataset == "fafb", 0.17, -0.17)
  y$ds <- factor(toupper(y$dataset), levels = c("FAFB", "BANC"))
  S <- .cen_summary(); ref <- data.frame(ds = factor(c("FAFB", "BANC"), levels = c("FAFB", "BANC")),
                                         r = 100 * c(S$fafb$ref_share[1], S$banc$ref_share[1]))
  cols <- c(FAFB = paper_col("fafb"), BANC = paper_col("banc"))
  # types with 1-2 neurons in a dataset drawn pale, as in 3d (2026-11-14; ASB: S11a = this panel, matching 3d); none dropped
  y$a <- ifelse(y$n < 3, 0.35, 1)
  # cargo-matched expectation per type and dataset (2026-11-20; .cen_expected): a short grey tick on each row
  EX <- do.call(rbind, lapply(c("fafb", "banc"), function(d) { e <- .cen_expected(d)$types; e$dataset <- d; e }))
  y$exp <- EX$exp[match(paste(y$cell_type, y$dataset), paste(EX$cell_type, EX$dataset))]
  ggplot2::ggplot(y) +
    ggplot2::geom_segment(data = y[!is.na(y$exp), ], ggplot2::aes(x = 100 * exp, xend = 100 * exp, y = yy - 0.2, yend = yy + 0.2, linetype = CEN_EXP_LAB),
                          colour = CEN_EXP_COL, linewidth = 0.5, key_glyph = "vline") +
    ggplot2::scale_linetype_manual(values = stats::setNames("solid", CEN_EXP_LAB), name = NULL) +
    ggplot2::geom_vline(data = ref, ggplot2::aes(xintercept = r, colour = ds), linetype = "dashed", linewidth = 0.3, show.legend = FALSE) +
    ggplot2::geom_segment(ggplot2::aes(x = 100 * lo, xend = 100 * hi, y = yy, yend = yy, colour = ds, alpha = a), linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(100 * share, yy, colour = ds, size = n, alpha = a), shape = 16) +
    ggplot2::scale_alpha_identity() +
    scale_size_n(range = c(0.6, 1.9)) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_y_continuous(breaks = seq_along(levels(y$cell_type)), labels = .cen_lab(levels(y$cell_type)), expand = ggplot2::expansion(add = 0.5)) +
    ggplot2::scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = ggplot2::expansion(add = c(2, 6))) +
    ggplot2::facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1, override.aes = list(shape = 16, linewidth = 0, size = 1.3)),
                    size = ggplot2::guide_legend(order = 2, override.aes = list(colour = house_col("mark_dark"), shape = 16)),
                    linetype = ggplot2::guide_legend(order = 3)) +
    ggplot2::labs(x = "neurons with cytoneme (%)", y = NULL) +
    theme_house() +
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical", legend.spacing.y = grid::unit(0, "pt"), legend.margin = ggplot2::margin(0, 0, 0, 0), panel.spacing.y = grid::unit(5, "pt"), strip.text.y.right = ggplot2::element_text(angle = -90, face = "plain"))
}


#' Build the census panels: 3d (same stem and slot as the score panel it replaces, cell_dcv_v4_cytoneme_score_combined, 6/28)
#' and the S11 rank panel (cell_dcv_s11_cytoneme_survey_rank_combined, 13/24), with sidecars.
# cargo-matched comparison (review 870d1c77b 2.1, ASB via the coordinator 2026-11-20): among neurons with >= 1 soma process,
# DCV-rich-type vs non-DCV-rich reference (named types out), logistic pos ~ rich + log1p(soma-window NP-DCVs) + log(process length)
.cen_cargo_or <- function(ds) {
  d <- .cen_neurons(ds)
  d <- d[d$n_proc >= 1 & d$group %in% c("rich", "reference"), ]
  d$rich <- d$group == "rich"
  m0 <- stats::glm(pos ~ rich, stats::binomial, d)
  m <- stats::glm(pos ~ rich + log1p(n_np_window) + log(len_total_um), stats::binomial, d)
  ci <- exp(stats::confint.default(m)["richTRUE", ])
  sprintf("%s %s neurons (%s rich, %s reference): raw OR %.2f; adjusted OR %.2f [%.2f, %.2f], P = %.2g", toupper(ds),
          format(nrow(d), big.mark = ","), format(sum(d$rich), big.mark = ","), format(sum(!d$rich), big.mark = ","),
          exp(stats::coef(m0)[["richTRUE"]]), exp(stats::coef(m)[["richTRUE"]]), ci[1], ci[2], summary(m)$coefficients["richTRUE", 4])
}
build_census_panels <- function() {
  L <- file.path("figures", "figure_3", "links"); H_SC <- 2.2 / 0.625
  S <- .cen_summary(); TF <- .cen_types("fafb"); TB <- .cen_types("banc")
  f1 <- function(x) sprintf("%.0f%%", 100 * x)
  ci <- function(v) sprintf("%s (95%% CI %s-%s)", f1(v[1]), f1(v[2]), f1(v[3]))
  rule <- paste(.cyt_gal_rule_txt()[2:8], collapse = " ")
  rule <- sub("^.*Soma processes from the MESH", "Soma processes from the MESH", rule)
  rule <- sub("(is excluded\\.).*$", "\\1", rule)
  nm <- function(T, ds) { x <- T[T$cell_type %in% CEN_NAMED, ]; x <- x[order(-x$share), ]
    paste(sprintf("%s %s %d/%d (%s-%s; median processes %g)", toupper(ds), .cen_lab(x$cell_type), x$n_pos, x$n, f1(x$lo), f1(x$hi), x$med_proc), collapse = "; ") }
  ab <- S$fafb_banc
  common <- c(
    "Census (ASB 2026-11-13: describe, not test; replaces the matched-neighbour score): python/cytonemes/cytoneme_mesh_census.py on O2 (16 parts, short; neurons new to the cohort after the NP-DCV threshold switch measured 2026-11-28, SLURM 61073648 / 61073650 / 61075273), meshes FAFB FlyWire v783 precomputed / BANC graphene (CAVE token); cohort R/analysis/cytoneme_census_cohort.R: every neuron of the DCV-rich types the survey scored (paper rule: type median soma NP-DCV density > the dataset threshold), a non-DCV-rich reference sample of the same size (random neurons of the other types, seed 20261113), and up to 150 neurons of each named non-rich type.",
    paste("Mesh rule (python/cytonemes/cytoneme_mesh_processes.py):", paste(rule, collapse = " ")),
    sprintf("NP-DCVs: the survey's final-chain NP table (d <= 6 um past R_surf), each on the nearest neuron mesh vertex (<= 1 um). A cytoneme is a soma process carrying >= %d NP-DCVs (ASB 2026-11-29; settings/cytoneme_definition.csv; was >= 1); a neuron is positive when >= 1 of its soma processes is a cytoneme. Process rows de-duplicated on (id, proc) (neurons measured in two parts; FAFB %s, BANC %s duplicate rows). Share per type with 95%% Wilson CI.",
            CYT_MIN_NP, format(S$fafb$n_proc_dup_dropped, big.mark = ","), format(S$banc$n_proc_dup_dropped, big.mark = ",")),
    sprintf("Robustness (>= %d NP-DCVs on one soma process): DCV-rich-type neurons %s positive, non-DCV-rich reference %s (FAFB); %s vs %s (BANC).",
            CYT_ROBUST_NP, ci(unlist(S$fafb$rich_share_robust)), ci(unlist(S$fafb$ref_share_robust)), ci(unlist(S$banc$rich_share_robust)), ci(unlist(S$banc$ref_share_robust))),
    sprintf("FAFB: %s neurons measured (%s); DCV-rich-type neurons %s positive; non-DCV-rich reference %s positive (%s neurons); median soma processes per neuron %g (rich) vs %g (reference); median process length %.2f um.",
            format(S$fafb$n_ok, big.mark = ","), paste(names(S$fafb$status), unlist(S$fafb$status), collapse = ", "), ci(unlist(S$fafb$rich_share)),
            ci(unlist(S$fafb$ref_share)), format(S$fafb$ref_neurons, big.mark = ","), S$fafb$rich_med_proc, S$fafb$ref_med_proc, S$fafb$proc_len_median_um),
    sprintf("BANC: %s neurons measured (%s); DCV-rich-type neurons %s positive; non-DCV-rich reference %s positive (%s neurons); median soma processes per neuron %g (rich) vs %g (reference); median process length %.2f um.",
            format(S$banc$n_ok, big.mark = ","), paste(names(S$banc$status), unlist(S$banc$status), collapse = ", "), ci(unlist(S$banc$rich_share)),
            ci(unlist(S$banc$ref_share)), format(S$banc$ref_neurons, big.mark = ","), S$banc$rich_med_proc, S$banc$ref_med_proc, S$banc$proc_len_median_um),
    if (!is.null(ab)) sprintf("FAFB-BANC: %d types measured in both; Spearman rho of the positive share %.2f (P = %.2g), weighted by min(n) %.2f; types with >= 4 neurons in both: %d, rho %.2f.",
                              ab$n_types, ab$rho, ab$p, ab$rho_w, ab$n_types_ge4, ab$rho_ge4) else "FAFB-BANC: not available.",
    paste("Named types:", nm(TF, "fafb"), "|", nm(TB, "banc")),
    paste("Joined labels on 3c (FAFB) drawn at the pooled share of the members' neurons (sum positive / sum measured), placed in the ranking where that share falls; the expected share of a label pools the same way (neuron-weighted mean of the members' neuron expectations, lines below):",
          local({ x <- TF[TF$cell_type %in% CEN_NAMED, ]; x$g <- fig3_label(x$cell_type); x <- x[order(-x$share, -x$n), ]; x$rank <- NA; x$col <- NA
            P <- .cen_named_pooled(x, TF[order(-TF$share, -TF$n), ]); P <- P[grepl("\\+", P$members), ]
            paste(sprintf("%s (%s) %d/%d = %s", P$g, P$members, P$n_pos, P$n, f1(P$share)), collapse = "; ") })),
    paste0("Cargo-matched expectation (review 2026-11-20, 2.1): among neurons with >= 1 soma process, odds of a cytoneme (>= ", CYT_MIN_NP, " NP-DCVs), DCV-rich-type vs non-DCV-rich reference, ",
           "logistic pos ~ rich + log1p(soma-window NP-DCVs, n_np_window) + log(total process length): ", .cen_cargo_or("fafb"), "; ", .cen_cargo_or("banc"),
           ". Most of the raw rich-vs-reference difference is the soma-window NP-DCV count."),
    "Cargo-matched expectation (drawn: 3c grey curve = centred running mean of the per-type expectation over the types of >= 3 neurons, window 10% of those types (half windows at the two ends); S10a grey tick per type and dataset): each rich-type / named neuron's chance of a positive soma process if it behaved like a non-DCV-rich reference neuron with the same soma-window NP-DCV count and process length (R/figures/panels_cytoneme_survey.R .cen_expected).",
    .cen_expected_lines("fafb"), .cen_expected_lines("banc"),
    .cen_expected_lines("fafb", CYT_ROBUST_NP), .cen_expected_lines("banc", CYT_ROBUST_NP),
    sprintf("EM-proof rule: a named type whose S11 EM-proof check failed (data/derived/cytoneme_em_proof/em_proof_scores.csv, junction STOPPED) keeps its row, marked with a dagger; legend \"dagger, unresolved at EM; possible merge (Figure S11)\". Marked: %s.", paste(.cyt_em_failed(), collapse = ", ")),
    N_KEY_TXT)
  save_panel(panel_census_rank_main("fafb"), "cell_dcv_v4_cytoneme_score_combined", house_w(11 / 28 * PAGE_W), H_SC + 0.9, fig = "figure_3", h_main = H_SC)   # 11/28 (2026-11-29 soma-to-synapse re-letter: Figure 3c, row 1 = a 5.5 | b 5.5 | c 11 | d 6)
  write_stat_sidecar(file.path(L, "cell_dcv_v4_cytoneme_score_combined"),
    "Soma processes carrying NP-DCVs, by cell type: mesh-based census (FAFB)",
    c("Producer: R/figures/panels_cytoneme_survey.R panel_census_rank_main (Figure 3c, 11/28; the stem is the old score panel's).",
      sprintf("Panel: every measured FAFB type (DCV-rich types and the named ones), ranked by its share of neurons with >= 1 cytoneme (soma process carrying >= %d NP-DCVs); size / opacity = neurons (types with >= 3 neurons); types with 1-2 neurons small and pale (they can only sit at 0, 50 or 100%%; all drawn, no inclusion floor); band = non-DCV-rich reference (95%% CI of its pooled share), dashed line = its share; named: positive controls (SIFa = DNc01 + DNc02, s-LNv = s-LNv_a + s-LNv_b, each one point at the pooled share of its members' neurons) and the 3d tiles (KCg-m, OCC02b, Dm20), IbSpsP with its dagger.", CYT_MIN_NP),
      common), table = TF[order(-TF$share), ])
  # S11(a), 12/24 x 2.1 in slot
  save_panel(panel_census_rank_s11(), "cell_dcv_s11_cytoneme_survey_rank_combined", house_w(12 / 24 * PAGE_W), 2.1 / 0.625, fig = "figure_3", h_main = 2.1 / 0.625)
  write_stat_sidecar(file.path(L, "cell_dcv_s11_cytoneme_survey_rank_combined"),
    "Soma processes carrying NP-DCVs: mesh-confirmed types, SIFa and clock neurons, both connectomes (mesh-based census)",
    c("Producer: R/figures/panels_cytoneme_survey.R panel_census_rank_s11 (ASB 2026-11-13: matches the new 3d; the matched-null diamonds are gone).",
      sprintf("Dot = share of the type's measured neurons with >= 1 cytoneme (soma process carrying >= %d NP-DCVs; 95%% Wilson CI; size = neurons) per dataset; dashed = the dataset's non-DCV-rich reference share. Groups as before (mesh-check verdicts of the DCV screen). Types with 1-2 neurons in a dataset drawn pale (as in 3d); none dropped. Dagger: failed the S11 EM-proof check (IbSpsP).", CYT_MIN_NP),
      common), table = rbind(transform(TF, dataset = "fafb"), transform(TB, dataset = "banc")))
  invisible(TRUE)
}
