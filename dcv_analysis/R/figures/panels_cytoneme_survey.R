# Cytoneme survey for supplement S11 page A:
# which cell types carry NP-DCV-filled soma processes, against a null matched on soma NP-DCV load and soma size, and which
# of those calls survive a mesh check. Builds on the S11d producer (R/figures/panels_lnv_cytoneme.R, the s-LNv mesh
# rule): python/cytonemes/cytoneme_survey.py calls processes from NP-DCV geometry on every neuron of both connectomes (final-chain
# NP tables, run_final_20261107/np), python/cytonemes/cytoneme_mesh_check.py puts the calls of the top types on the neurons' meshes.
#
# Stems:
#   cell_dcv_v4_cytoneme_density_banc   11/28 x 2.2 in (Figure 3C). Share of neurons with a cytoneme against cell body NP-DCV
#                                       density, 5-percentile bins, weighted to the whole survey population (build_census_panels)
#   cell_dcv_s11_cytoneme_density_fafb  12/24 x 2.1 in (Figure S9A), its FAFB twin
#   cell_dcv_v4_cytoneme_gallery_alt    6/28 (Figure 3D), mesh tiles of cytonemes (build_cytoneme_gallery_alt)
# Statistics (O/E, P, q, L-R, FAFB-BANC, sensitivity, mesh counts) go in the sidecars, never on the panels.
# Inputs: data/derived/cytoneme_survey/cytoneme_survey_{types,run}_{fafb,banc}.*, cytoneme_mesh_check_<ds>.csv,
#         cytoneme_survey_exemplar_points_<ds>.csv.gz; mesh crops data/cache/cytoneme_survey/mesh_<ds>/ (gitignored;
#         python/cytonemes/cytoneme_mesh_check.py writes them on O2).
#
# Run: source("R/startup/load_light.R"); source("R/figures/panels_cytoneme_survey.R"); build_census_panels()

CYT_DIR <- "data/derived/cytoneme_survey"
source("R/analysis/cytoneme_density.R")   # cyt_census_processes(): the one process rule, used by the gallery and the census panels
source("R/figures/helpers_n_key.R")   # shared reliability key (size = neurons per type; no type floor)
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
  # The mesh check is FAFB only by design: stage cytcontact (O2 script npdcv/cyt_contact.sh) checks the called processes of its roster on
  # FlyWire v783 meshes, and in BANC it writes exemplar points only. The one BANC check that exists is the audit of 12 November
  # (data/derived/cytoneme_survey/audit/audit_mesh_check_banc.csv, an earlier call), read by the 3d gallery step alone and never here.
  if (ds == "banc" && !file.exists(f)) { message(".cyt_mesh: no BANC mesh check in this run (FAFB only by design, stage cytcontact); BANC types take their verdict from FAFB"); return(NULL) }
  if (!file.exists(f)) stop(".cyt_mesh: ", f, " ABSENT -- O2 stage cytcontact did not deliver the FAFB mesh check (O2 script npdcv/collect.sh lists it in MISSING.txt); ",
                            "the mesh-checked types cannot be ranked without it")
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

#' Mesh-checked types, both datasets. A type passes when at least half of its checked positive neurons have a process the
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

#' S11: per-neuron graded score (python/cytonemes/cytoneme_neuron_score.py): distribution over all surveyed neurons per dataset
#' (bars; counts on a log axis), the matched-neighbour null (line), the cut-off (99th percentile of the null, dashed),
#' and the neurons of the named small types as labelled rug ticks; mesh-confirmed types as their median score (open
#' triangles, named).
panel_cytoneme_neuron_score <- function(dss = c("fafb", "banc"), compact = FALSE, named = c("DNc01", "DNc02", "s-LNv", "l-LNv")) {
  # named ticks are per CELL type: the score table holds connectivity types, so s-LNv = every s-LNv_a and s-LNv_b neuron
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
  R <- S; R$cell_type <- sub("_[a-z]$", "", R$cell_type); R <- R[R$cell_type %in% named, ]; R$cell_type <- factor(R$cell_type, named)
  RL <- stats::aggregate(score_dcv ~ cell_type + ds, R, stats::median)
  rk <- .cyt_rank_table()$x; conf <- setdiff(unique(rk$cell_type[rk$grp == "passed"]), named)
  M <- stats::aggregate(score_dcv ~ cell_type + ds, S[S$cell_type %in% conf, ], stats::median)
  ytop <- max(H$n) * 3
  rc <- c(DNc01 = paper_col("dcv_em"), DNc02 = paper_col("dcv_em"), `s-LNv` = paper_col("clock"), `l-LNv` = paper_col("clock"))
  ggplot2::ggplot() +
    ggplot2::geom_col(data = H[H$what == "neurons" & H$n > 0, ], ggplot2::aes(x, n), width = 0.25, fill = house_col("context")) +
    ggplot2::geom_step(data = H[H$what == "null" & !compact, ], ggplot2::aes(x - 0.125, pmax(n, 0.8)), linewidth = 0.3, colour = house_col("mark_dark")) +
    ggplot2::geom_vline(data = C, ggplot2::aes(xintercept = cut), linetype = "dashed", linewidth = 0.3, colour = house_col("ink")) +
    # S11: no statistic on the panel (the share beyond the cut-off is in the sidecar and
    # the legend); the one-line label sits above the null step line, clear of it and of the dashed line at y = 2000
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
    ggplot2::scale_x_continuous(if (compact) "cell-body-process score (log2 vs matched)" else
                                  "cell-body-process score (log2 NP-DCVs in processes vs matched neurons)", breaks = seq(-8, 8, if (compact) 4 else 2)) +
    (if (length(dss) > 1) ggplot2::facet_grid(ds ~ .) else NULL) +
    theme_house() + ggplot2::theme(strip.text.y.right = ggplot2::element_text(angle = -90))
}

#' Figure 3c (compact, FAFB): distribution of the per-neuron score (log counts) with the cut-off, and below it one row of
#' ticks per named type (every neuron of the type): DNc01, DNc02, the clock neurons s-LNv and l-LNv, and the three
#' mesh-confirmed types with the highest median score.
#' Types that failed the S11 EM-proof check (data/derived/cytoneme_em_proof/em_proof_scores.csv, junction == "STOPPED":
#' the EM shows a membrane across the soma-process junction, a possible false merge). Marked with a dagger in 3d's named
#' rows; not drawn in the 3e gallery.
.cyt_em_failed <- function() {
  f <- "data/derived/cytoneme_em_proof/em_proof_scores.csv"
  if (!file.exists(f)) stop(".cyt_em_failed: ", f, " ABSENT -- run the S11 EM proof (R/figures/panels_cytoneme_em_proof.R)")
  x <- read.csv(f); unique(x$row[x$junction == "STOPPED"])
}

#' Gallery in the style of S11b (cell_dcv_s12v3_slnv_soma_processes_banc): per tile the mesh within R_surf + 6 um
#' of the soma centre (light grey, faces back to front), the nucleus (near-black; BANC: nucleus segmentation mesh;
#' FAFB: the nuclei_v1 bounding-box ellipsoid at 783, as the FlyWire nucleus mesh layer has no public info file),
#' NP-DCVs dark grey, NP-DCVs of the mesh-confirmed processes amber, 2-um bar per tile. Tile 1 = the S11b s-LNv_b
#' neuron (BANC), drawn exactly as b (y-z view, amber = NP-DCVs > 1 um outside the soma surface).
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

# The tile name sits in a band above the mesh, clear of the s-LNv_b processes, in the dataset colour (FAFB
# vermillion, BANC slate, as everywhere on the page; "(BANC)" does not fit a 6/28 tile); scale bar label and the
# nucleus label at the house text size.
.cyt_tile <- function(poly, npoly, pts, label, L, show_nuc_label, lab_col = house_col("ink"), bar_at = "bottom") {
  TOP <- 1.28 * L                                                   # window top: the mesh runs to L, the name band above it
  # bar_at = "boxed": the bar and its label on a white patch (for a tile whose foot carries a passing neurite,
  # e.g. DNc01; the name band above the mesh is too shallow to hold the bar)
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

#' Figure 3e variant: IbSpsP fails the S11 EM merge check (two early roots, a straight-edged
#' junction block across a membrane), so this variant
#' replaces it with the next mesh- and EM-confirmed FAFB hit not already shown: DNc01 720575940632991815 (the SIFa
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
      local({ x <- utils::read.csv("settings/cytoneme_definition.csv", stringsAsFactors = FALSE)
        sprintf("Process rule (2026-12-06): a mesh process is coloured only if it is >= %s um long and >= %s um in equivalent radius (census length_um, r_eq_um; settings/cytoneme_definition.csv, set on s-LNv, DNc01 and DNc02); shorter or thinner processes are grey.",
                x$value[x$key == "min_length_um"], x$value[x$key == "min_radius_um"]) }),
      "Tiles: s-LNv (BANC 720575941505232578; CAVE mesh and exemplar points of the recall-audit O2 job 9b007358), DNc02 720575940625733351,",
      "KCg-m 720575940606967730, OCC02b 720575940632231193, Dm20 720575940618322833, DNc01 720575940632991815 (FAFB v783). IbSpsP is not",
      "drawn: it failed the S11 EM merge check (two automated roots, a junction block across a membrane; possible false merge).",
      "FAFB nucleus = CAVE nuclei_v1 (783) bounding-box ellipsoid; BANC nucleus = the nucleus segmentation mesh. Scale bar 2 um per tile.",
      .cyt_gal_recall_txt("fig3e")))
  invisible(TRUE)
}

.cyt_gal_rule_txt <- function() c(
  "Rule (one for every tile, ASB 2026-11-12 'colour the processes themselves'): mesh = the neuron's mesh within R_surf + 6 um of the cell body centre",
  "(survey centre and calibrated surface R_surf, as the NP-DCV screen), light grey, faces back to front. Cell body processes from the MESH, not from",
  "NP-DCVs: the cell-body-connected mesh is voxelised (0.08 um) and opened with a 0.5-um-radius ball (what remains is cell-body-scale tissue); a",
  "cell body process is a removed (thin) piece that touches the cell body (or the primary neurite within 1 um of the surface), stands >= 0.5 um off",
  "the cell body tissue (nat::prune_twigs, 0.5 um), has an equivalent cross-section radius < 0.5 um, is not a flat lamella (local planarity",
  "< 2.5), leaves through a NECK (widest cell body contact <= 1.2 um) and is ELONGATED (length >= 2 x its diameter): tubes, not the broad lobes",
  "and ruffles of large cell bodies (ASB 2026-11-13); a tube that leaves a lobe is cut from it at 0.5-2 um off the cell body and kept if it runs",
  ">= 1 um past the cut with its own neck. The primary neurite (mesh within its radius + 0.4 um of the survey's skeleton main path) is excluded. Processes sky blue (Okabe-Ito",
  "#56B4E9); every NP-DCV within 6 um of the surface in the NP-DCV colour of 3a, on top (those inside the cell body surface beneath the nucleus).",
  "Plane: up = the mesh process with the most NP-DCVs, right = the primary neurite.")

.cyt_gal_recall_txt <- function(gal) {
  f <- file.path(CYT_DIR, "gallery_mesh_recall.csv"); if (!file.exists(f)) return("Recall table ABSENT.")
  r <- read.csv(f, colClasses = c(id = "character")); r <- r[r$gallery == gal, ]
  c("Screen recall on these tiles (mesh-rule processes reaching the 2-3 um shell that the NP-DCV screen called; gallery_mesh_recall.csv):",
    paste(sprintf("%s %d of %d (processes found by the mesh rule %d; called by the screen %d, mesh-confirmed %d; without NP-DCVs: %s)",
                  sub("_[a-z]$", "", r$label), r$n_mesh_found, r$n_mesh_reach2, r$n_mesh, r$n_called, r$n_confirmed,
                  ifelse(is.na(r$no_np) | r$no_np == "", "none", r$no_np)), collapse = "; "))
}

# ---------------------------------------------------------------------------------------------------------------------
# Galleries with the processes themselves coloured, so what each colour means is clear and no cytoneme is
# missed. One rule for every tile (3e and the S11 survey gallery):
#   mesh         the soma-connected piece of the neuron's mesh within L = R_surf + 6 um of the soma centre (survey centre,
#                calibrated surface R_surf), light grey, faces back to front
#   soma process python/cytonemes/cytoneme_mesh_processes.py segment(): from the mesh, not from NP-DCVs (voxel solid opened with a
#                0.5-um ball; thin pieces leaving the soma, standing >= 0.5 um off it, equivalent radius < 0.5 um; the
#                primary neurite, from the skeleton main path, excluded) -- one tint, colour-blind safe, distinct from the
#                NP-DCV colour
#   NP-DCVs      all of them (screen exemplar points, d <= 6 um), in the paper's NP-DCV colour, on top; the ones inside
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
  # the paper's process rule (R/analysis/cytoneme_density.R cyt_census_processes: length and equivalent radius cuts of
  # settings/cytoneme_definition.csv): mesh processes the rule drops are drawn grey with the rest of the neuron. The vertex labels
  # number processes as the census does (proc), so the census row of each label decides.
  cp <- cyt_census_processes(ds); okp <- cp$proc[cp$id == id]
  if (!any(cyt_census_processes(ds, strict = FALSE)$id == id)) warning(".cyt_gal_tile: ", label, " (", id, ") is not in the census process table -- no process passes the rule, so none is coloured")
  vl[vl >= 0 & !(vl %in% okp)] <- -1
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

#' One-line key: "cell body process" swatch, "NP-DCV" dot.
.cyt_gal_key <- function(span = 7.6) {
  ggplot2::ggplot() +
    ggplot2::annotate("rect", xmin = 0, xmax = 0.5, ymin = -0.22, ymax = 0.22, fill = CYT_PROC_COL) +
    ggplot2::annotate("text", x = 0.65, y = 0, label = "cell body process", hjust = 0, size = pt_size(HOUSE_PT$dense), family = "Helvetica",   # dense size: at the text size the two entries are wider than the 6/28 panel
                      colour = house_col("ink")) +
    ggplot2::annotate("point", x = 4.95, y = 0, colour = CYT_NP_COL(), size = 1.1, stroke = 0) +
    ggplot2::annotate("text", x = 5.2, y = 0, label = "NP-DCV", hjust = 0, size = pt_size(HOUSE_PT$dense), family = "Helvetica",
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

# tile names in house ink (the dataset colours would clash with 3c's clock / SIFa class colours;
# the page's dataset tag carries 'FAFB; s-LNv BANC'). A tile is one neuron, named by its CELL type (the s-LNv tiles are
# s-LNv_b neurons in the meta, a connectivity type)
CYT_GAL_3E <- list(
  list(ds = "banc", id = "720575941505232578", label = "s-LNv", mesh_dir = "data/cache/cytoneme_survey/audit/mesh_banc", lab_col = house_col("ink")),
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
  list(ds = "fafb", id = "720575940631973089", label = "s-LNv", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb"),
  list(ds = "fafb", id = "720575940627669912", label = "T1 (rejected)", mesh_dir = "data/cache/cytoneme_survey/mesh_fafb"))

# ---------------------------------------------------------------------------------------------------------------------
# Mesh-based soma-process census (describe, not test): a mesh-based process count.
# python/cytonemes/cytoneme_mesh_census.py (O2) -> python/cytonemes/cytoneme_census_summary.py ->
# data/derived/cytoneme_census/census_{types,neurons}_<ds>.csv(.gz), census_summary.json, census_types_fafb_banc.csv.
CEN_DIR <- "data/derived/cytoneme_census"
# Cytoneme cutoff: a cytoneme is a soma process carrying >= CYT_MIN_NP NP-DCVs; CYT_ROBUST_NP is the
# stricter cut of the Methods robustness line. Set only in settings/cytoneme_definition.csv (also read by
# python/cytonemes/cytoneme_census_summary.py, which writes census_types / census_summary.json at the same cut).
CYT_DEF <- local({ x <- utils::read.csv("settings/cytoneme_definition.csv", stringsAsFactors = FALSE); stats::setNames(as.integer(x$value), x$key) })
CYT_MIN_NP <- CYT_DEF[["min_np"]]; CYT_ROBUST_NP <- CYT_DEF[["robust_np"]]
# ---------------------------------------------------------------------------------------------------------------------
# How common cytonemes are, and how that rises with cell body NP-DCV density (ASB 2026-12-06: describe prevalence and its
# relationship with density; no DCV-rich vs non-DCV-rich comparison, no matched expectation). The computation is
# R/analysis/cytoneme_density.R (population weights, bins, weighted logistic fit [sidecar and numbers only, not drawn], top types), shared with
# R/text/numbers_cytoneme_census.R.
#   cell_dcv_v4_cytoneme_density_banc   Figure 3C, 11/28 x 2.2 in (BANC)
#   cell_dcv_s11_cytoneme_density_fafb  Figure S9A, 12/24 x 2.1 in (FAFB twin)
source("R/analysis/cytoneme_density.R")
if (!exists(".hx_logticks")) source("R/figures/house_soma_dcv_helpers.R")

#' Share of neurons with a cytoneme against cell body NP-DCV density: one point per 5-percentile bin of the dataset's
#' population (x at the bin's middle density, colour its percentile on the paper's magma scale), 95% interval, and the share
#' over all neurons (dashed). The weighted logistic fit is not drawn (its curve runs above the top bin); its odds ratio is in
#' the sidecar, the legend and numbers.csv.
panel_cytoneme_density <- function(A) {
  B <- A$bins
  # percentile marks along the top: dotted lines at the population's 5th-99th percentiles (labels grey: the ramp's top end is
  # too pale for type on white); the points take the ramp colour of their bin's percentile, so the marks read as the key
  pm <- data.frame(pct = as.numeric(names(A$pop_pct_dens)), dens = unname(A$pop_pct_dens))
  pm$lab <- paste0(pm$pct, "th")
  ytop <- 1.04 * max(100 * B$hi)   # the highest interval, with room for its cap only (the percentile labels sit above the panel)
  lab_all <- sprintf("all neurons %s%%", formatC(100 * A$all[["share"]], digits = 2, format = "fg"))
  # the DCV-rich threshold (a cut on type medians of the same density; criterion 14: drawn wherever the axis is cell body density)
  thr <- readRDS("data/thresholds/peptidergic_threshold.rds"); th <- if (A$ds == "fafb") thr$threshold else thr$banc_threshold
  ggplot2::ggplot(B, ggplot2::aes(dens_mid, 100 * share)) +
    ggplot2::geom_vline(data = pm, ggplot2::aes(xintercept = dens), linetype = "dotted", linewidth = 0.25, colour = "grey70") +
    ggplot2::geom_text(data = pm, ggplot2::aes(x = dens, label = lab), y = ytop, colour = house_col("ref"), vjust = 0, size = pt_size(HOUSE_PT$text) * 0.85,
                       family = "Helvetica", inherit.aes = FALSE) +
    threshold_vline(th) +
    ggplot2::geom_hline(yintercept = 100 * A$all[["share"]], linetype = "dashed", linewidth = 0.3, colour = house_col("ref")) +
    ggplot2::annotate("text", x = min(B$dens_mid), y = 100 * A$all[["share"]], label = lab_all, hjust = 0, vjust = -0.5,
                      size = pt_size(HOUSE_PT$text) * 0.85, family = "Helvetica", colour = house_col("ref")) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = 100 * lo, ymax = 100 * hi, colour = pct_mid), linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(colour = pct_mid), size = 1.6, shape = 16) +
    dcv_pct_colour(guide = "none") +
    ggplot2::scale_x_log10("cell body NP-DCV density\n(NP-DCV / cell body volume)", labels = .hx_log_labels) +
    .hx_logticks("b") +
    ggplot2::scale_y_continuous("neurons with a cytoneme (%)", limits = c(0, ytop), breaks = seq(0, 100, 5), expand = ggplot2::expansion(mult = c(0, 0))) +
    ggplot2::coord_cartesian(clip = "off") +
    theme_house() +
    ggplot2::theme(plot.margin = ggplot2::margin(14, 6, 2, 2))
}

.cyt_density_lines <- function(A, top) {
  f1 <- function(x) sprintf("%.1f%%", 100 * x); big <- function(v) format(v, big.mark = ",", trim = TRUE); I <- A$info; D <- toupper(A$ds)
  c(sprintf("%s population: %s neurons of the cytoneme survey (primary neurite found, typed, not afferent). Census measured %s (%s); %s named-type neurons carry weight 0 (chosen, not sampled).",
            D, big(I$population), big(sum(I$status[names(I$status) == "ok"])), paste(names(I$status), I$status, collapse = ", "), big(I$n_named)),
    sprintf("%s weights: all-of-rich-types stratum %s neurons in the cohort, weight %.2f per measured neuron; random stratum %s neurons in the population, weight %.2f. %s neurons in the share; %s with a positive cell body NP-DCV density in the bins and the fit (%s without one).",
            D, big(I$n_rich_pop), I$w_rich, big(I$n_pool), I$w_ref, big(A$n_used), big(A$n_used_dens), big(A$n_no_dens)),
    sprintf("%s share of all neurons with a cytoneme (>= %d NP-DCVs on one cell body process): %s (95%% CI %s-%s).", D, A$k, f1(A$all[["share"]]), f1(A$all[["lo"]]), f1(A$all[["hi"]])),
    sprintf("%s lowest tenth of cell body NP-DCV density %s (%s-%s); lower half %s (%s-%s); highest tenth %s (%s-%s).", D, f1(A$low[["share"]]), f1(A$low[["lo"]]), f1(A$low[["hi"]]),
            f1(A$half[["share"]]), f1(A$half[["lo"]]), f1(A$half[["hi"]]), f1(A$high[["share"]]), f1(A$high[["lo"]]), f1(A$high[["hi"]])),
    sprintf("%s the cytoneme call counts NP-DCVs, so a denser cell body passes it more easily. Any cell body process (no NP-DCV condition): %s of neurons (weighted; 95%% CI %s-%s), Spearman with the density percentile %.2f (sampled neurons). Among %s neurons with a process, NP-DCVs per um of process against cell body NP-DCV density, Spearman %.2f. (Any-process shares are not compared across connectomes: mesh and segmentation differ.)",
            D, f1(A$any_proc[["share"]]), f1(A$any_proc[["lo"]]), f1(A$any_proc[["hi"]]), A$any_proc_rho, big(A$load_n), A$load_rho),
    sprintf("%s weighted logistic fit, cytoneme ~ log10(cell body NP-DCV density): odds ratio per 10-fold density %.1f (95%% CI %.1f-%.1f; sandwich SE), P = %.2g, n = %s neurons.",
            D, A$or, A$or_lo, A$or_hi, A$or_p, big(A$n_used_dens)),
    sprintf("%s cell types with >= %d measured neurons (pooled to cell types): Spearman rho of the share with a cytoneme against the type's median cell body NP-DCV density %.2f (P = %.2g, n = %d types). Types sampled in depth are DCV-rich or named, so this range is narrower than the neuron-level one.",
            D, CYT_TOP_MIN_N, A$type_rho, A$type_rho_p, A$type_rho_n),
    sprintf("Top types (>= %d measured neurons and >= %.0f%% with a cytoneme in BOTH connectomes): %s.", CYT_TOP_MIN_N, 100 * CYT_TOP_MIN_SHARE,
            paste(sprintf("%s BANC %d/%d, FAFB %d/%d", top$cell_type, top$n_pos_banc, top$n_banc, top$n_pos_fafb, top$n_fafb), collapse = "; ")))
}

#' Build Figure 3C (BANC) and its FAFB twin on S9A, with sidecars. Old stems retired 2026-12-06:
#' the type rankings against an expectation from cell body NP-DCVs (Figure 3C and S9A until then).
build_census_panels <- function() {
  L <- file.path("figures", "figure_3", "links")
  A <- list(banc = cyt_density_analysis("banc"), fafb = cyt_density_analysis("fafb"))
  # threshold robustness: the same trend at >= 1 and at the stricter cut (settings/cytoneme_definition.csv robust_np)
  K <- lapply(c(banc = "banc", fafb = "fafb"), function(d) lapply(c(k1 = 1, kr = CYT_ROBUST_NP), function(k) cyt_density_analysis(d, k)))
  f1 <- function(x) sprintf("%.1f%%", 100 * x)
  krob <- unlist(lapply(names(K), function(d) sprintf("%s threshold robustness (lower half / highest tenth / all neurons): >= 1 NP-DCV %s / %s / %s; >= %d (definition) %s / %s / %s; >= %d %s / %s / %s; odds ratio per 10-fold density %.1f / %.1f / %.1f.",
    toupper(d), f1(K[[d]]$k1$half[["share"]]), f1(K[[d]]$k1$high[["share"]]), f1(K[[d]]$k1$all[["share"]]), CYT_MIN_NP,
    f1(A[[d]]$half[["share"]]), f1(A[[d]]$high[["share"]]), f1(A[[d]]$all[["share"]]), CYT_ROBUST_NP,
    f1(K[[d]]$kr$half[["share"]]), f1(K[[d]]$kr$high[["share"]]), f1(K[[d]]$kr$all[["share"]]), K[[d]]$k1$or, A[[d]]$or, K[[d]]$kr$or)))
  top <- cyt_top_types(A$banc, A$fafb)
  rule <- paste(.cyt_gal_rule_txt()[2:8], collapse = " ")
  if (!grepl("Cell body processes from the MESH", rule, fixed = TRUE)) stop("build_census_panels: .cyt_gal_rule_txt() no longer says 'Cell body processes from the MESH'")
  rule <- sub("^.*Cell body processes from the MESH", "Cell body processes from the MESH", rule); rule <- sub("(is excluded\\.).*$", "\\1", rule)
  common <- c(
    "Census: python/cytonemes/cytoneme_mesh_census.py on O2 (meshes FAFB FlyWire v783 / BANC v888); cohort R/analysis/cytoneme_census_cohort.R. Analysis: R/analysis/cytoneme_density.R.",
    paste("Mesh rule (python/cytonemes/cytoneme_mesh_processes.py):", rule),
    sprintf("A cytoneme is a cell body process carrying >= %d NP-DCVs (settings/cytoneme_definition.csv); a neuron has one when >= 1 of its processes is a cytoneme. Process rows de-duplicated on (id, proc).", CYT_MIN_NP),
    "Density: cell body NP-DCV density (survey cell body DCV density x the neuron's NP share, R/startup/np_dcv_density.R); bins = 20 equal-percentile bins of the dataset's population; point x = the population's density at the bin's middle percentile; interval = 95% linearised (ratio estimator over the strata weights).",
    "BANC meshes yield more processes than FAFB meshes, so shares compare within a connectome; the two connectomes agree in direction.",
    .cyt_density_lines(A$banc, top), .cyt_density_lines(A$fafb, top), krob)
  H3 <- 2.2 / 0.625; HS <- 2.1 / 0.625
  save_panel(panel_cytoneme_density(A$banc), "cell_dcv_v4_cytoneme_density_banc", house_w(11 / 28 * PAGE_W), H3 + 0.9, fig = "figure_3", h_main = H3)
  write_stat_sidecar(file.path(L, "cell_dcv_v4_cytoneme_density_banc"),
    "Neurons with a cytoneme against cell body NP-DCV density (BANC)",
    c("Producer: R/figures/panels_cytoneme_survey.R panel_cytoneme_density / build_census_panels (Figure 3C, 11/28).", common), table = A$banc$bins)
  save_panel(panel_cytoneme_density(A$fafb), "cell_dcv_s11_cytoneme_density_fafb", house_w(12 / 24 * PAGE_W), HS + 0.9, fig = "figure_3", h_main = HS)
  write_stat_sidecar(file.path(L, "cell_dcv_s11_cytoneme_density_fafb"),
    "Neurons with a cytoneme against cell body NP-DCV density (FAFB)",
    c("Producer: R/figures/panels_cytoneme_survey.R panel_cytoneme_density / build_census_panels (Figure S9A, 12/24; FAFB twin of Figure 3C).", common), table = A$fafb$bins)
  invisible(A)
}
