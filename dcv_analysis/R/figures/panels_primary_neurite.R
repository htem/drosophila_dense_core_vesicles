########################################################################
#### Figure 3 v4 row 2: NP-DCVs on the PRIMARY NEURITE                ####
########################################################################
# Static EM: positions along the primary neurite, never motion. "Packet" is a spatial clump. NP-DCVs only.
# Panels (row of 28 units on PAGE_W; e 10 | f 6 | g 6 | h 6), plus one supplement candidate:
#   cell_dcv_v4_pn_strips_fafb          e  mesh thumbnail + NP-DCV strip of four exemplar neurons at the ends and centre of the
#                                          continuum in g (R/analysis/primary_neurite_continuum_exemplars.R), packet spans
#                                          (waves primary rule) and the SWC radius profile
#   cell_dcv_v4_pn_transit_combined     f  per cell type: primary-neurite NP-DCV density vs arbour NP-DCV density
#   cell_dcv_v4_pn_continuum_fafb       g  type profiles on the first two principal components (FAFB), named types marked
#   cell_dcv_v4_pn_packet_features_combined  h  whole-cell packets at cable features, observed / shuffled NP-DCVs (panel_wc_features)
#   cell_dcv_v4_pn_packet_geometry_combined  (supplement) within-neuron change of packet extent, size and spacing with distance
# Inputs: data/derived/neurite_trunk/ (R/analysis/primary_neurite_stats.R, primary_neurite_groups.R, neurite_trunk_waves.R,
#   neurite_trunk_exemplars.R outputs). No statistics on panels: they are in each panel's _stats.txt.
#
#   Rscript R/figures/panels_primary_neurite.R        (from the repo root)
suppressPackageStartupMessages({ library(ggplot2); library(data.table) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
source("R/startup/stats_sidecar.R")

FIG <- "figure_3"; DER <- "data/derived/neurite_trunk"; ROW_H <- 1.75
SLOT <- function(u) u / 28 * PAGE_W
DSC <- c(FAFB = paper_col("fafb"), BANC = paper_col("banc"))
MINUS <- "\u2212"
rd <- function(f, ...) fread(file.path(DER, f), ...)
stub <- function(stem) file.path("figures", FIG, "links", stem)
pl <- function(x) gsub("-", MINUS, format(x, trim = TRUE, drop0trailing = TRUE))
log_breaks <- function(lims) { b <- 10^(floor(log10(lims[1])):ceiling(log10(lims[2]))); b[b >= lims[1] / 1.01 & b <= lims[2] * 1.01] }

US <- function(x) {                                      # the Doc is US English; identifiers (x_calibre_y) untouched
  for (p in list(c("calibre", "caliber"), c("Calibre", "Caliber"), c("centre", "center"), c("Centre", "Center"),
                 c("arbour", "arbor"), c("Arbour", "Arbor"), c("ARBOUR", "ARBOR"), c("colour", "color")))
    x <- gsub(sprintf("(?<![_A-Za-z])%s", p[1]), p[2], x, perl = TRUE)
  x
}

# ------------------------------------------------------------------------------------------------ e strips
panel_pn_strips <- function(stem = "cell_dcv_v4_pn_strips_fafb", w = house_w(SLOT(9))) {   # 9/28 (2026-11-29 soma-to-synapse re-letter: row 2 = e strips 9 | f packets 6 | g volume 5 | h decay 8)
  # Exemplars by their place on the continuum of g (R/analysis/primary_neurite_continuum_exemplars.R): packet end (lowest
  # PC1), centre, dense end (highest PC2), stream end (highest PC1); each the type's exemplar neuron. Left: v783 mesh,
  # frontal view (FlyWire x right, y down), primary neurite in its compartment colour; right: the NP-DCV strip.
  E <- rd("pn_exemplars_e_fafb.csv", colClasses = c(id = "character"))       # four continuum exemplars + DNg26
  d <- as.data.table(arrow::read_parquet(file.path(DER, "trunk_dcv_pn_fafb_continuum_exemplars.parquet"))); d[, id := as.character(id)]
  cb <- as.data.table(arrow::read_parquet(file.path(DER, "trunk_cable_pn_fafb_continuum_exemplars.parquet"))); cb[, id := as.character(id)]
  pk <- rd("trunk_waves_packets_pn_fafb.csv.gz", colClasses = c(id = "character"))[id %in% E$id]
  E[, row := rev(seq_len(.N))]
  # rows labelled by cell type only (review 2026-11-11: the role words came from the continuum built on the withdrawn caller)
  E[, lab := gsub(",", ", ", cell_type, fixed = TRUE)]
  key <- E[, .(id, row, lab, L)]
  d <- merge(d[in_cohort == TRUE], key, by = "id"); pk <- merge(pk, key, by = "id"); cb <- merge(cb, key, by = "id")
  cb[, rz := (radius_swc - min(radius_swc)) / max(diff(range(radius_swc)), 1), by = id]
  # Thumbnails (ASB 2026-11-10): SOMA + PRIMARY NEURITE ONLY, each neuron scaled independently with its own scale bar.
  # Frame: 3-D PCA of the primary-neurite cable points -> x = first axis (soma on the left), y = second, depth = third.
  # Soma: v783 mesh (250-nm vertex clustering) cropped to the sphere around the soma centre that reaches the primary
  # neurite's start (s = 0, soma-zone edge), grey, depth-shaded. Primary neurite: the neurite_trunk cable centreline, grey, at
  # a fixed drawn width (true calibre 0.2-0.6 um is below a line width at this scale). NP-DCVs: magenta points on the
  # centreline at their s; packets: black bars beside the cable (offset along the local normal), as in the strip.
  # STRIPS CUT AT XCUT um (figure 3 aesthetic pass 2026-11-11): four of the five primary neurites end at 61-80 um, so an axis to
  # SMP592's 190 um left two thirds of every other row empty; SMP592 is cut at XCUT with a break mark and its length printed.
  # The thumbnails take the room (BW 64 of 269 x units -> 48 of 158).
  XCUT <- 84; XL <- c(-58, 107); BW <- 48; BX <- -31; BH <- 0.80
  ASPECT <- (3.5 / diff(XL)) / (2.3 / (nrow(E) + 0.3))
  MESH <- "data/cache/primary_neurite/mesh"
  SC <- fread(file.path(DER, "fafb_soma_centre.csv.gz"), colClasses = c(id = "character"))
  tri <- list(); pnl <- list(); pts <- list(); bars <- list(); sbar <- list(); have <- character(0); skel <- character(0)
  for (k in seq_len(nrow(E))) {
    c1 <- cb[id == E$id[k]][order(s_um)]
    P <- as.matrix(c1[, .(x, y, z)]) / 1000
    pc <- prcomp(P, center = TRUE); R3 <- pc$rotation
    if (sum((P[1, ] - pc$center) * R3[, 1]) > 0) R3[, 1] <- -R3[, 1]            # soma end on the left
    if (det(R3) < 0) R3[, 3] <- -R3[, 3]
    rot <- function(M) sweep(M, 2, pc$center) %*% R3
    Q <- rot(P)
    sc0 <- unlist(SC[id == E$id[k], .(soma_x, soma_y, soma_z)]) / 1000
    TRk <- NULL; ext <- Q[, 1:2]
    fv <- file.path(MESH, sprintf("mesh_%s_v.parquet", E$id[k])); ff <- file.path(MESH, sprintf("mesh_%s_f.parquet", E$id[k]))
    if (length(sc0) == 3 && all(file.exists(c(fv, ff)))) {
      V <- as.matrix(as.data.table(arrow::read_parquet(fv))[, .(x, y, z)]) / 1000; Fc <- as.matrix(arrow::read_parquet(ff)) + 1L
      r0 <- sqrt(sum((P[1, ] - sc0)^2))
      inside <- sqrt(rowSums(sweep(V, 2, sc0)^2)) <= r0
      Fk <- Fc[inside[Fc[, 1]] & inside[Fc[, 2]] & inside[Fc[, 3]], , drop = FALSE]
      if (nrow(Fk)) {
        VQ <- rot(V); dep <- (VQ[Fk[, 1], 3] + VQ[Fk[, 2], 3] + VQ[Fk[, 3], 3]) / 3
        o <- order(-dep); Fo <- Fk[o, , drop = FALSE]
        TRk <- data.table(g = paste(k, rep(seq_len(nrow(Fo)), each = 3)), qx = VQ[t(Fo), 1], qy = VQ[t(Fo), 2],
                          shade = rep(scales::rescale(-dep[o], to = c(0, 1)), each = 3), ord = rep(seq_len(nrow(Fo)), each = 3) + k * 1e7)
        ext <- rbind(ext, VQ[unique(as.vector(Fo)), 1:2])
        have <- c(have, E$id[k])
      }
    } else if (length(sc0) == 3 && file.exists(fs <- file.path("data/fafb/swc_cache", sprintf("%s.swc", E$id[k])))) {
      # no mesh yet (DNg26; owed O2 job): soma from the SKELETON -- SWC nodes within the same sphere, each drawn as a disc
      # of its SWC radius (projected), grey; recorded as "skeleton" in the sidecar
      sw <- as.matrix(fread(fs, skip = "#", header = FALSE)[, 3:6]) / 1000
      if (ncol(sw) < 4) sw <- as.matrix(read.table(fs, comment.char = "#")[, 3:6]) / 1000
      r0 <- sqrt(sum((P[1, ] - sc0)^2))
      nd <- sw[sqrt(rowSums(sweep(sw[, 1:3, drop = FALSE], 2, sc0)^2)) <= r0, , drop = FALSE]
      if (nrow(nd)) {
        NQ <- rot(nd[, 1:3, drop = FALSE]); th <- seq(0, 2 * pi, length.out = 25)
        o <- order(-NQ[, 3])
        TRk <- rbindlist(lapply(seq_along(o), function(m) { q <- o[m]; rr <- max(nd[q, 4], 0.05)
          data.table(g = paste(k, "s", m), qx = NQ[q, 1] + rr * cos(th), qy = NQ[q, 2] + rr * sin(th),
                     shade = scales::rescale(-NQ[, 3], to = c(0, 1))[q], ord = m + k * 1e7) }))
        ext <- rbind(ext, as.matrix(TRk[, .(qx, qy)]))
        skel <- c(skel, E$id[k])
      }
    } else warning("panel_pn_strips: soma mesh or centre of ", E$id[k], " ABSENT -- soma not drawn", call. = FALSE)
    s <- min(BW / diff(range(ext[, 1])), BH / (diff(range(ext[, 2])) * ASPECT))
    cx <- mean(range(ext[, 1])); cy <- mean(range(ext[, 2]))
    tx <- function(x) BX + (x - cx) * s; ty <- function(y) E$row[k] + 0.04 + (y - cy) * s * ASPECT
    if (!is.null(TRk)) tri[[k]] <- TRk[, `:=`(x = tx(qx), y = ty(qy))]
    X2 <- tx(Q[, 1]); Y2 <- ty(Q[, 2])
    pnl[[k]] <- data.table(id = E$id[k], x = X2, y = Y2)
    dk <- d[id == E$id[k]]
    pts[[k]] <- data.table(x = approx(c1$s_um, X2, dk$s_um, rule = 2)$y, y = approx(c1$s_um, Y2, dk$s_um, rule = 2)$y)
    # every NP-DCV on the cable (as the strip ticks); no packet marks (caller under replacement, 2026-11-10)
    pkk <- pk[id == E$id[k]]
    if (nrow(pkk)) bars[[length(bars) + 1]] <- data.table(x = approx(c1$s_um, X2, pkk$centre_um, rule = 2)$y,
                                                         y = approx(c1$s_um, Y2, pkk$centre_um, rule = 2)$y, n = pkk$n_dcv)
    # scale bar: 20 um on every thumbnail (aesthetic pass 2026-11-11: one bar length; was 10 or 20), under its left end
    sb <- 20
    x0 <- tx(min(ext[, 1])); y0 <- min(ty(ext[, 2])) - 0.1
    sbar[[k]] <- data.table(x = x0, xend = x0 + sb * s, y = y0, lab = sprintf("%d \u00b5m", sb))
  }
  TR <- rbindlist(tri); PNL <- rbindlist(pnl); PTS <- rbindlist(pts); BAR <- rbindlist(bars); SB <- rbindlist(sbar)
  p <- ggplot() + theme_house(legend = "none")
  if (nrow(TR)) {
    TR[, g := factor(g, unique(g[order(ord)]))]
    p <- p + geom_polygon(data = TR, aes(x, y, group = g, fill = shade, colour = shade), linewidth = 0.05) +
      scale_fill_gradient(low = house_col("mark"), high = house_col("mark_dark"), guide = "none") +
      scale_colour_gradient(low = house_col("mark"), high = house_col("mark_dark"), guide = "none")
  }
  p <- p + geom_path(data = PNL, aes(x, y, group = id), colour = house_col("mark"), linewidth = 0.3, lineend = "round") +
    geom_point(data = PTS, aes(x, y), colour = paper_col("primary_neurite"), size = 0.35, stroke = 0, shape = 16, alpha = 0.5) +
    # key beside the last (shortest-reaching) strip
    annotate("point", x = 71, y = 1, colour = paper_col("primary_neurite"), size = 0.7, shape = 16) +
    annotate("text", x = 73, y = 1, label = "DCV", hjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    geom_segment(data = SB, aes(x = x, xend = xend, y = y, yend = y), colour = house_col("ink"), linewidth = 0.35) +
    geom_text(data = SB, aes(x = xend, y = y, label = lab), hjust = -0.15, vjust = 0.5, size = pt_size(HOUSE_PT$text),
              family = "Helvetica")
  cut <- key[L > XCUT]
  p <- p +
    geom_segment(data = key, aes(x = 0, xend = pmin(L, XCUT), y = row, yend = row), colour = house_col("context"), linewidth = 0.25) +
    geom_line(data = cb[s_um <= XCUT], aes(s_um, row + 0.12 + 0.28 * rz, group = id), colour = house_col("mark"), linewidth = 0.25) +
    # break mark and the full length where a strip is cut
    geom_segment(data = cut, aes(x = XCUT + 0.6, xend = XCUT + 2.2, y = row - 0.22, yend = row + 0.22), colour = house_col("ink"), linewidth = 0.3) +
    geom_segment(data = cut, aes(x = XCUT + 2.0, xend = XCUT + 3.6, y = row - 0.22, yend = row + 0.22), colour = house_col("ink"), linewidth = 0.3) +
    # the full length on the name line, right-aligned to the break mark (at 9/28 it no longer fits right of the mark; 2026-11-29)
    geom_text(data = cut, aes(x = XCUT + 3.6, y = row + 0.5, label = sprintf("%.0f \u00b5m", L)), hjust = 1, vjust = 0.5,
              size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    # packet marks withdrawn (ASB 2026-11-10: the packet caller is being replaced); NP-DCVs only
    geom_segment(data = d[s_um <= XCUT], aes(x = s_um, xend = s_um, y = row - 0.17, yend = row + 0.08), colour = paper_col("primary_neurite"),
                 linewidth = 0.12, alpha = 0.7) +
    geom_text(data = key, aes(x = 0, y = row + 0.5, label = lab), hjust = 0, vjust = 0.5, size = pt_size(HOUSE_PT$text),
              family = "Helvetica") +
    scale_y_continuous(NULL, breaks = NULL, expand = expansion(add = c(0.45, 0.25))) +
    scale_x_continuous("distance from soma edge (\u00b5m)", breaks = seq(0, 75, 25), limits = XL, expand = expansion(0),
                       guide = guide_axis(cap = "both")) +
    labs(title = "DCVs along the primary neurite at four points of the continuum (FAFB)",
         subtitle = "Left: soma and primary neurite (own scale bar), DCVs magenta; right: ticks DCVs, grey SWC radius") +
    theme(axis.line.y = element_blank())
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = FIG, h_main = ROW_H / 0.625)
  write_stat_sidecar(stub(stem), "Primary-neurite exemplar strips (FAFB)",
    US(c("Rows are labelled by cell type only. The four original exemplars were picked at the ends and the middle of the old continuum",
      "(built partly on the withdrawn packet caller); their role words are no longer used. Coverage: of 6,953 FAFB DCV-rich neurons with a measured",
      "primary neurite >= 30 um and a soma root, 99.8% carry >= 1 NP-DCV on it, 87.3% >= 10 and 50.4% >= 30 (trunk_neurons_all_pn_fafb, pn5 positions).",
      "Producer: R/figures/panels_primary_neurite.R; neurons R/analysis/primary_neurite_continuum_exemplars.R (each type's exemplar_id).",
      sprintf("%s %s (%d neurons in the type): primary neurite %.1f um, %d NP-DCVs, %.2f /um", E$cell_type, E$id, E$n_type, E$L, E$n, E$density),
      "No packet marks (old caller withdrawn 2026-11-10).",
      sprintf("Thumbnails: soma and primary neurite only. Soma = FlyWire v783 mesh (gs://flywire_v141_m783; O2 script f3r_pn_exemplar_meshes.py) cropped to the sphere around the soma centre reaching the primary neurite start; drawn for %d of 4.", length(have)),
      "Primary neurite = the neurite_trunk cable centreline (X_pn 0.03, not SWC label 7), grey, fixed drawn width; every NP-DCV as a magenta point (0.35 pt, alpha 0.5) at its s on the thin grey cable; no packet marks.",
      "Each thumbnail is rotated to the first two principal axes of its primary neurite (soma left) and scaled independently; each has its own 20 um scale bar.",
      sprintf("Strips drawn to %d um from the soma edge (aesthetic pass 2026-11-11); longer primary neurites are cut there with a break mark and their length printed: %s.", XCUT,
              if (any(E$L > XCUT)) paste(sprintf("%s %.0f um", E$cell_type[E$L > XCUT], E$L[E$L > XCUT]), collapse = "; ") else "none"),
      if (length(skel)) sprintf("Soma drawn from the SKELETON (SWC nodes as discs of their radius; v783 mesh not yet fetched) for: %s.", paste(E$cell_type[E$id %in% skel], E$id[E$id %in% skel], collapse = "; ")) else "All somata from the v783 mesh.",
      "DNg26 (5th row, ASB 2026-11-10): its type exemplar neuron. Caveat (pile inside a large soma?), skeleton:",
      "the soma-proximal pile (NP-DCVs at s < 10 um) lies 9.8-11.9 um from the soma centre (10th percentile to median, the 3 neurons with a",
      "soma record), outside the SWC soma radius (2.2-5.6 um; 0% of pile NP-DCVs within it): the pile is on the primary neurite, not inside the soma.",
      "Mesh check (v783 mesh, O2 job 938d28da): mesh vertices of the soma body lie 2-8 um from the soma centre (vertex count per 1-um shell",
      "drops from ~830 at 6-7 um to ~120 at 9-10 um, neurite level); the pile's NP-DCVs lie >= 10.2 um (1st percentile; median 11.5 um) from",
      "the centre, i.e. on the proximal primary neurite 2-4 um beyond the soma surface. Caveat cleared.")))
  invisible(p)
}

# ------------------------------------------------------------------------------------------------ f transit load
panel_pn_transit <- function(stem = "cell_dcv_v4_pn_transit_combined", w = house_w(SLOT(7)), h = ROW_H) {
  # 2026-11-11 (ASB): moved to S11 -> stem cell_dcv_s11_pn_transit_combined, 12/24 x 2.0 in
  # S12 aesthetic review (ASB 2026-11-11: "d's labels overlap"): 7/28 (was 6/28); each named type labelled on one line, clear of the
  # others, with a grey leader where the label stands off its point ("SLP114, SLP115" spaced; "m_NSC_DILP (BANC)" one line); the
  # dataset key a one-line bottom key like the page's other dataset keys (was two coloured words on the y axis).
  T <- rd("pn_transit_by_type.csv")
  T[, ds := factor(toupper(dataset), c("FAFB", "BANC"))]
  set.seed(1); T <- T[sample(.N)][order(n)]       # every type (no floor, ASB 2026-11-11); small types drawn first
  source("R/figures/helpers_n_key.R", local = TRUE)
  # axes tight to the data on each side (ASB 2026-11-10: fill the slot; no empty decade), not a forced square
  xl <- range(T$arbor_density) * c(0.9, 1.1); yl <- range(T$pn_density) * c(0.9, 1.1)
  # the four FAFB types drawn in e and marked in g (R/analysis/primary_neurite_continuum_exemplars.R), same magenta
  E <- rd("pn_exemplars_fafb.csv", colClasses = c(id = "character"))
  # neurosecretory exemplar from BANC (review 2026-11-11: FAFB neurosecretory outputs lie outside the volume)
  nm <- T[type %in% E$cell_type & ((dataset == "fafb" & !grepl("_NSC_", type)) | (dataset == "banc" & grepl("_NSC_", type)))]
  stopifnot(nrow(nm) == nrow(E))
  nm[, lab := fifelse(dataset == "banc", paste(type, "(BANC)"), gsub(",", ", ", type, fixed = TRUE))]
  # label anchor as a multiple of the point's own x and y (log axes), and the text justification
  lab_pos <- list(m_NSC_DILP = c(0.28, 9.0, 0, 0.5), lLN2X12 = c(0.62, 1.0, 1, 0.5), SMP592 = c(1.45, 1.0, 0, 0.5),
                  "SLP114,SLP115" = c(0.9, 0.24, 1, 0.5))
  stopifnot(all(nm$type %in% names(lab_pos)))
  nm[, `:=`(lx = arbor_density * vapply(type, function(t) lab_pos[[t]][1], 0), ly = pn_density * vapply(type, function(t) lab_pos[[t]][2], 0),
            hj = vapply(type, function(t) lab_pos[[t]][3], 0), vj = vapply(type, function(t) lab_pos[[t]][4], 0))]
  ld <- nm[type %in% c("m_NSC_DILP", "SLP114,SLP115")]   # the two labels that stand off their points get a leader
  p <- ggplot(T, aes(arbor_density, pn_density, colour = ds)) + theme_house(legend = "bottom") +
    geom_abline(slope = 1, intercept = 0, colour = house_col("ref"), linewidth = 0.3, linetype = "dashed") +
    geom_point(aes(size = n, alpha = n), stroke = 0, shape = 16) +
    # S12 fix (coordinator 2026-11-12): the neurons key was faint (1-neuron key mark at 0.3 mm, alpha 0.2) and its title sat
    # against the y axis's "100". Key now under the plot, on its own line after the dataset key; the smallest size and
    # opacity raised a step (0.3 -> 0.4 mm, 0.2 -> 0.3) so the 1- and 3-neuron marks print; the largest unchanged.
    scale_size_n(range = c(0.4, 1.2)) + scale_alpha_n(range = c(0.3, 0.7)) +
    geom_segment(data = ld, aes(x = lx * fifelse(hj == 0, 1.08, 0.92), y = ly * fifelse(ly > pn_density, 0.85, 1.18), xend = arbor_density, yend = pn_density),
                 inherit.aes = FALSE, colour = house_col("ref"), linewidth = 0.25) +
    geom_point(data = nm, colour = paper_col("primary_neurite"), size = 0.9, shape = 16) +
    geom_text(data = nm, aes(x = lx, y = ly, label = lab, hjust = hj, vjust = vj), inherit.aes = FALSE, colour = house_col("ink"),
              size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    guides(colour = guide_house_keys(override.aes = list(size = 1.2, alpha = 1), order = 1)) + n_key(where = "bottom") +
    # key spacing between n_key()'s tight (marks crowd their numbers) and default (the "30" clipped at 7/28)
    guides(size = (KG <- ggplot2::guide_legend(position = "bottom", order = 2, override.aes = list(colour = house_col("mark_dark"), shape = 16),
             theme = theme(legend.key.spacing.x = unit(1.5, "pt"), legend.key.width = unit(4, "pt"),
                           legend.text = element_text(size = pt_theme(HOUSE_PT$text), margin = margin(0, 2.5, 0, 0.5))))), alpha = KG) +
    theme(legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(0, "pt")) +
scale_colour_manual(values = DSC, name = NULL) +
    scale_x_log10("arbor DCVs/\u00b5m", breaks = log_breaks(xl), labels = function(b) format(b, drop0trailing = TRUE)) +
    scale_y_log10("neurite DCVs/\u00b5m", breaks = log_breaks(yl), labels = function(b) format(b, drop0trailing = TRUE)) +
    annotation_logticks(sides = "bl", short = unit(0.03, "cm"), mid = unit(0.05, "cm"), long = unit(0.08, "cm"), linewidth = 0.2) +
    coord_cartesian(xlim = xl, ylim = yl, expand = FALSE, clip = "off") +
labs(title = "Primary-neurite load is a reproducible property of a cell type",
         subtitle = "Every cell type; geometric means; dashed: equal density; magenta: types of e (neurosecretory from BANC)")
  save_panel(p, stem, w, h / 0.625 + 0.9, fig = FIG, h_main = h / 0.625)
  S <- rd("pn_packet_stats.csv")[section == "transit"]
  write_stat_sidecar(stub(stem), "Primary-neurite transit load (FAFB and BANC)",
    US(c("Producer: R/figures/panels_primary_neurite.R; numbers R/analysis/primary_neurite_stats.R (data/derived/neurite_trunk/pn_packet_stats.csv).",
      "turnover = primary-neurite NP-DCV density / arbour NP-DCV density (cable outside the primary neurite); a static count is",
      "flux x residence time, so turnover is a RELATIVE transit load across types, not a rate.",
      N_KEY_TXT,
      sprintf("Reproducibility first (every type, >= 1 neuron a side / present in both; weighted by min n in brackets; the old n >= 2 a side / >= 3 in both floor as sensitivity): turnover L-R %s [%s] (FAFB, %s) / %s [%s] (BANC, %s); FAFB-BANC %s [%s] over %s types (old floor %s, %s).",
              S[item == "fafb_rho_lr_turnover", value], S[item == "fafb_rho_lr_turnover_weighted", value], S[item == "fafb_rho_lr_turnover_ge2", note],
              S[item == "banc_rho_lr_turnover", value], S[item == "banc_rho_lr_turnover_weighted", value], S[item == "banc_rho_lr_turnover_ge2", note],
              S[item == "fafb_banc_rho_turnover", value], S[item == "fafb_banc_rho_turnover_weighted", value], S[item == "fafb_banc_n_types", value],
              S[item == "fafb_banc_rho_turnover_ge3", value], S[item == "fafb_banc_rho_turnover_ge3", note]),
      "Coupling of the two densities is weak and shares a neuron-level detection factor.",
      "Neurosecretory types (outputs largely outside FAFB): the magenta m_NSC_DILP point is its BANC value. Matched types present in both",
      "datasets with no type floor (9: SEZ_NSC_CAPA, SEZ_NSC_Hugin, l_NSC_CRZ, l_NSC_ITP, l_NSC_unknown, m_NSC_DH44, m_NSC_DILP, m_NSC_DMS,",
      "m_NSC_unknown; SEZ_NSC_CAPA and l_NSC_ITP were below the old n >= 3 floor): FAFB higher in 9 of 9 (m_NSC_DILP 21.2 vs 4.6; l_NSC_ITP 55.6 vs",
      "20.2, the highest type in both). The 7 previously matched types: median turnover 9.8 (FAFB) vs 3.2 (BANC), at the 98.1st (FAFB) / 95.1st",
      "(BANC) percentile of all type turnovers. State the rank (among the highest in both), not the two magnitudes.",
      sprintf("%s = %s (%s)", S$item, S$value, S$note))))
  invisible(p)
}

# ------------------------------------------------------------------------------------------------ g continuum
panel_pn_continuum <- function(stem = "cell_dcv_v4_pn_continuum_fafb", w = house_w(SLOT(6))) {
  # Axes named by their loadings (pn_groups_stability_fafb.csv pc1/pc2_loadings): PC1 loads -0.54 / -0.50 / -0.52 on
  # clumping (uniform and calibre nulls) and packet excess, so it is drawn NEGATED (right = more clumped into packets);
  # PC2 loads +0.61 on NP-DCV density and +0.52 on density-calibre coupling. Types beyond the window are drawn on its
  # edge as triangles (DNg26, n = 4, sits at -PC1 9.8, PC2 10.8).
  G <- rd("pn_groups_fafb.csv"); St <- rd("pn_groups_stability_fafb.csv")
  E <- rd("pn_exemplars_fafb.csv", colClasses = c(id = "character"))
  XLIM <- c(-4.4, 6.4); YLIM <- c(-3.8, 6.0)
  G[, `:=`(x = -pc1, y = pc2)]
  G[, off := x < XLIM[1] | x > XLIM[2] | y < YLIM[1] | y > YLIM[2]]
  G[, `:=`(xd = pmin(pmax(x, XLIM[1]), XLIM[2]), yd = pmin(pmax(y, YLIM[1]), YLIM[2]))]
  ex <- G[cell_type %in% E$cell_type]
  ex[, role := E$role[match(cell_type, E$cell_type)]]
  ex[, `:=`(hj = c("packet end" = 0.9, "stream end" = 0.2, "dense end" = 0.5, centre = 0.5)[role],
            vj = c("packet end" = -0.9, "stream end" = 1.9, "dense end" = -0.9, centre = 1.9)[role])]
  off <- G[off == TRUE]
  p <- ggplot(G[off == FALSE], aes(xd, yd)) + theme_house(legend = "none") +
    geom_point(colour = house_col("mark"), size = 0.4, alpha = 0.45, stroke = 0, shape = 16) +
    geom_point(data = off, colour = house_col("mark_dark"), size = 0.9, shape = 17) +
    geom_text(data = off[which.max(abs(x) + abs(y))], aes(label = paste0(cell_type, " (off scale)")), hjust = 1.1, vjust = 0.5,
              size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("mark_dark")) +
    geom_point(data = ex, colour = paper_col("primary_neurite"), size = 0.9, shape = 16) +
    geom_text(data = ex, aes(label = cell_type, hjust = hj, vjust = vj), size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    scale_x_continuous("clumping into packets", labels = pl) +
    scale_y_continuous("density and caliber coupling", labels = pl) +
    coord_cartesian(xlim = XLIM, ylim = YLIM, expand = FALSE, clip = "off") +
    labs(title = "Primary-neurite placement is a continuum across cell types",
         subtitle = "FAFB cell types (>= 3 neurons); magenta: the four types drawn in e")
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = FIG, h_main = ROW_H / 0.625)
  S <- rd("pn_packet_stats.csv")[section %in% c("continuum", "continuum_named")]
  write_stat_sidecar(stub(stem), "Primary-neurite placement continuum (FAFB; BANC projected)",
    US(c("Producer: R/figures/panels_primary_neurite.R; profiles and stability R/analysis/primary_neurite_groups.R; reproducibility R/analysis/primary_neurite_stats.R.",
      "x = clumping into packets = -PC1 (drawn negated so that right = more clumped / more packet excess); y = density and calibre coupling = PC2. Off-window types on the edge (triangles):",
      sprintf("  %s (%d neurons): -PC1 %.2f, PC2 %.2f", off$cell_type, off$n, off$x, off$y),
      sprintf("FAFB stability: %s = %s %s", St$metric, signif(St$value, 3), St$note),
      sprintf("%s = %s (%s)", S$item, S$value, S$note))))
  invisible(p)
}

# ------------------------------------------------------------------------------------------------ f candidate: survey raster
survey_raster <- function(ds = "fafb", what = c("rel", "abs"), cohort = "rich", margin = TRUE, base = 6) {
  # One row per cell type (R/analysis/primary_neurite_survey.R); rows ordered by profile PC1 (soma pile at the top ->
  # even spread at the bottom); colour = absolute NP-DCVs per um (type mean), log scale, house sequential white -> ink.
  what <- match.arg(what)
  TY <- rd(sprintf("pn_survey_%s_types_%s.csv", cohort, ds))[is.finite(soma_pile)]
  M <- rd(sprintf("pn_survey_%s_%s_%s.csv", cohort, what, ds))
  if (what == "abs") setnames(M, "a", "b")
  TY <- TY[order(soma_pile)][, row := rev(seq_len(.N))]
  M <- merge(M, TY[, .(type, row)], by = "type")
  NB <- max(M$b); nr <- nrow(TY)
  E <- rd("pn_exemplars_e_fafb.csv", colClasses = c(id = "character"))
  ex <- TY[type %in% E$cell_type]
  lims <- c(0.1, 30)
  p <- ggplot(M, aes(b, row, fill = pmin(pmax(dens, lims[1]), lims[2]))) + theme_house(legend = "bottom") +
    geom_raster() +
    scale_fill_gradient("NP-DCVs/\u00b5m", low = "white", high = house_col("ink"), trans = "log10", limits = lims,
                        breaks = c(0.1, 1, 10), labels = c("0.1", "1", "10"),
                        guide = guide_colourbar(barheight = unit(0.05, "in"), barwidth = unit(0.6, "in"), title.vjust = 1))
  xr <- c(0.5, NB + 0.5)
  if (margin) {
    X0 <- NB + 1; BW <- NB * 0.2
    xe <- X0 + BW + NB * 0.08; xg <- xe + NB * 0.1
    GC <- c(neurosecretory = paper_col("neurosecretory"), `AL local neuron` = paper_col("antennal_lobe_local_neuron"),
            `clock neuron` = paper_col("clock"))
    G <- TY[!is.na(group) & group != ""]
    p <- p +
      geom_rect(data = TY, aes(xmin = X0, xmax = X0 + BW * pmin(pmax(clump, 0), 2) / 2, ymin = row - 0.5, ymax = row + 0.5),
                inherit.aes = FALSE, fill = house_col("mark")) +
      geom_segment(data = ex, aes(x = xe - NB * 0.035, xend = xe + NB * 0.035, y = row, yend = row), inherit.aes = FALSE,
                   colour = paper_col("primary_neurite"), linewidth = 0.6) +
      geom_segment(data = G, aes(x = xg - NB * 0.035, xend = xg + NB * 0.035, y = row, yend = row, colour = group), inherit.aes = FALSE,
                   linewidth = 0.6) +
      scale_colour_manual(NULL, values = GC, guide = "none") +
      annotate("text", x = c(X0 + BW / 2, xe, xg), y = nr + nr * 0.015, label = c("clumping", "in e", "named"),
               angle = 90, hjust = 0, vjust = 0.5, size = pt_size(HOUSE_PT$text) * 0.8, family = "Helvetica") +
      annotate("text", x = 0.5, y = nr * c(1.15, 1.085, 1.02), label = names(GC), colour = GC, hjust = 0,
               vjust = 0, size = pt_size(HOUSE_PT$text) * 0.8, family = "Helvetica")
    xr <- c(0.5, xg + NB * 0.06)
  }
  xl <- if (what == "rel") "primary neurite" else "from soma edge (\u00b5m)"
  br <- if (what == "rel") c(0.5, NB + 0.5) else c(0.5, 10.5, 20.5, 30.5)
  bl <- if (what == "rel") c("soma edge", "arbour") else c("0", "20", "40", "60")
  p + scale_x_continuous(xl, breaks = br, labels = bl, expand = expansion(0)) +
    scale_y_continuous(sprintf("%d cell types", nr), breaks = c(nr, 1), labels = c("soma pile", "even"),
                       expand = expansion(add = c(0.5, 0.5))) +
    coord_cartesian(xlim = xr, ylim = c(0.5, nr + 0.5), expand = FALSE, clip = "off") +
    theme(axis.ticks.y = element_blank(), axis.line = element_blank(), axis.text.y = element_text(angle = 90, hjust = c(1, 0)),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.02, "in"), legend.justification = "left",
          axis.title.x = element_text(hjust = 0.3), plot.margin = margin(if (margin) 34 else 4, 2, 2, 2))
}

panel_pn_survey <- function(stem = "cell_dcv_v4_pn_survey_fafb", w = house_w(SLOT(6)), cohort = "rich") {
  p <- survey_raster("fafb", "rel", cohort = cohort) +
    labs(title = sprintf("NP-DCVs along the primary neurite, every %scell type (FAFB)", if (cohort == "rich") "DCV-rich " else ""),
         subtitle = "Rows: cell types ordered soma pile -> even; colour: NP-DCVs per um; bar: clumping beyond caliber-weighted chance; ticks: e, groups")
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = FIG, h_main = ROW_H / 0.625)
  S <- readLines(file.path(DER, sprintf("pn_survey_%s_stats.txt", cohort)))
  write_stat_sidecar(stub(stem), sprintf("Survey raster: NP-DCVs along the primary neurite per cell type (FAFB; %s)", if (cohort == "rich") "DCV-rich types" else "all neurons"),
    US(c("Producer: R/figures/panels_primary_neurite.R; matrices R/analysis/primary_neurite_survey.R. CANDIDATE replacement for the continuum panel.",
      "FAFB positions: every measured neuron with >= 5 NP-DCVs on the primary neurite (O2 job 938d28da, pn5_dcv_fafb.parquet); BANC (supplement):",
      "PREVIEW >= 30 cohort positions (its all-neuron run failed on a missing input). Included: neurons with >= 10 NP-DCVs on the primary neurite,",
      sprintf("%s, types >= 2 neurons. Clumping margin: neurons of the >= 30 cohort only (cable table), type mean over those.", if (cohort == "rich") "DCV-rich types (presyn_pools_cohort.csv)" else "every type (dark/light not drawn; DCV-rich share in the stats)"),
      "Columns: 20 bins of relative position s / L (soma edge 0 -> primary-neurite end 1, the arbour entry); each neuron's length L",
      "normalises position only. Colour: ABSOLUTE NP-DCVs per um in the bin (count / (L / 20)), mean over the type's neurons; log scale,",
      "clipped to 0.1-30 /um (white -> ink).",
      "Row order: profile PC1 of R/analysis/primary_neurite_profiles.R (soma pile at the top -> even spread at the bottom); chosen over the",
      "continuum x (clumping into packets) because it exists for every survey type (the continuum covers types >= 3 in the >= 30 cohort)",
      "and is computed from the same positions the raster shows; the two orders agree (Spearman in the stats).",
      "Margin: bar = caller-free clumping, type mean of log2(VMR of NP-DCV counts in 1-um bins / mean VMR of 100 shuffles that keep each",
      "10-um block's count and place NP-DCVs by caliber (pi r^2 x length)); bar from 0 to 2 (4x), negative drawn as 0 (python/presynapse/primary_neurite_clumpfree.py).",
      "No packet caller is used in this panel. Magenta ticks = the types drawn in e;",
      "ink ticks = neurosecretory (*_NSC_*, DNc01/02, ...), AL local neurons (lLN*, il3LN*, v*LN*), clock neurons (s-LNv, l-LNv, LNd, DN1-3, LPN).",
      S)))
  invisible(p)
}

# ------------------------------------------------------------------------------------------------ f: trace embedding
trace_map <- function(thumb_r = 1.42, tw = 0.30, th = 0.17, null = TRUE, banc = FALSE, lab_size = 0.85, reg = NULL, null_pts = FALSE) {
  # UMAP of normalised primary-neurite NP-DCV traces (python/presynapse/primary_neurite_trace_embedding.py); one point per neuron,
  # coloured by the soma-pile score; k-means region mean traces as thumbnails on a ring, linked to their centres.
  M <- rd("pn_trace_embedding_neurons.csv", colClasses = c(id = "character"))
  R <- if (is.null(reg)) rd("pn_trace_embedding_regions.csv") else reg
  NL <- rd("pn_trace_embedding_null.csv", colClasses = c(id = "character"))
  E <- rd("pn_exemplars_e_fafb.csv", colClasses = c(id = "character"))
  P <- if (banc) rd("pn_trace_embedding_banc.csv", colClasses = c(id = "character")) else if (null_pts) NL else M
  cx <- mean(range(M$u1)); cy <- mean(range(M$u2)); rx <- diff(range(M$u1)) / 2; ry <- diff(range(M$u2)) / 2
  R[, ang := atan2((u2 - cy) / ry, (u1 - cx) / rx)]
  R <- R[order(ang)]
  R[, ang2 := seq(-pi, pi, length.out = .N + 1)[-1] - pi / .N + (mean(ang) - mean(seq(-pi, pi, length.out = .N + 1)[-1] - pi / .N))]
  R[, `:=`(tx = cx + thumb_r * rx * cos(ang2), ty = cy + thumb_r * ry * sin(ang2))]
  W <- tw * 2 * rx; H <- th * 2 * ry
  bins <- paste0("b", 1:20); ymax <- max(as.matrix(R[, ..bins]))
  TR <- rbindlist(lapply(seq_len(nrow(R)), function(i) data.table(region = R$region[i],
    x = R$tx[i] - W / 2 + (seq_len(20) - 0.5) / 20 * W, y = R$ty[i] - H / 2 + unlist(R[i, ..bins]) / ymax * H)))
  BX <- R[, .(region, xmin = tx - W / 2, xmax = tx + W / 2, ymin = ty - H / 2, ymax = ty + H / 2, base = ty - H / 2 + H / ymax)]
  ex <- M[id %in% E$id][, type := gsub(",", ", ", type, fixed = TRUE)]
  p <- ggplot() + theme_house(legend = "bottom")
  p <- p +
    geom_point(data = P[order(abs(pile))], aes(u1, u2, colour = pile), size = 0.4, stroke = 0, shape = 16, alpha = 0.9) +
    # title shortened and to the LEFT of the bar (house colourbar; aesthetic pass 2026-11-11); first / last fifth is in the legend
    scale_colour_paper_div("soma pile (log2)", midpoint = 0, limits = c(-5, 5), breaks = c(-4, 0, 4), labels = pl,
                           guide = guide_colourbar(barheight = unit(0.05, "in"), barwidth = unit(0.6, "in"),
                                                   title.position = "left", title.vjust = 1)) +
    (if (null) list(stat_density_2d(data = NL, aes(u1, u2), colour = house_col("mark_dark"), linewidth = 0.2, bins = 6),
      annotate("text", x = median(NL$u1), y = quantile(NL$u2, 0.015), label = "shuffle", vjust = 1,
               size = pt_size(HOUSE_PT$text) * lab_size, family = "Helvetica", colour = house_col("mark_dark")))) +
    geom_segment(data = R, aes(x = u1, y = u2, xend = tx, yend = ty), colour = house_col("mark"), linewidth = 0.2) +
    geom_rect(data = BX, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = "white", colour = house_col("context"), linewidth = 0.2) +
    geom_segment(data = BX, aes(x = xmin, xend = xmax, y = base, yend = base), colour = house_col("context"), linewidth = 0.2, linetype = "dashed") +
    geom_line(data = TR, aes(x, y, group = region), colour = house_col("mark_dark"), linewidth = 0.4)
  if (!banc && !null_pts) p <- p +
    geom_point(data = ex, aes(u1, u2), shape = 21, size = 1.3, stroke = 0.5, colour = paper_col("primary_neurite"), fill = NA) +
    # names kept inside the point cloud (xlim / ylim), off the thumbnail ring, on a white halo (aesthetic pass 2026-11-11: they ran
    # into the thumbnails and were hard to read over the points)
    ggrepel::geom_text_repel(data = ex, aes(u1, u2, label = type), size = pt_size(HOUSE_PT$text) * lab_size, family = "Helvetica",
                             colour = paper_col("primary_neurite"), segment.size = 0.15, min.segment.length = 0, box.padding = 0.45,
                             bg.colour = "white", bg.r = 0.12, xlim = cx + c(-1, 1) * rx * 1.02, ylim = cy + c(-1, 1) * ry * 1.02, seed = 1)
  p + scale_x_continuous("UMAP 1", breaks = NULL) + scale_y_continuous("UMAP 2", breaks = NULL) +
    coord_cartesian(xlim = cx + c(-1, 1) * (thumb_r * rx + W / 2), ylim = cy + c(-1, 1) * (thumb_r * ry + H / 2), expand = FALSE, clip = "off") +
    theme(axis.line = element_blank(), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.02, "in"))
}

panel_pn_trace_embedding <- function(stem = "cell_dcv_v4_pn_trace_embedding_fafb", w = house_w(SLOT(13))) {   # 13/28 (2026-11-11 layout)
  p <- trace_map(tw = 0.16, th = 0.20, thumb_r = 1.36, lab_size = 1) + labs(title = "NP-DCV trace shapes along the primary neurite (FAFB)",
                          subtitle = "point = neuron; thumbnails = region mean trace (soma left)")
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = FIG, h_main = ROW_H / 0.625)
  write_stat_sidecar(stub(stem), "Embedding of normalised primary-neurite NP-DCV traces (FAFB; BANC projected)",
    US(c("Producer: R/figures/panels_primary_neurite.R; embedding python/presynapse/primary_neurite_trace_embedding.py (umap-learn; ASB 2026-11-11).",
      "Trace per neuron: NP-DCV counts in 20 bins of relative position along the primary neurite (soma edge 0 -> arbor 1), Gaussian-smoothed",
      "(SD 0.75 bin), divided by the neuron's mean (shape only: no count, no length). UMAP: Hellinger on the shape (renormalised to sum 1),",
      "n_neighbors 30, min_dist 0.3, random_state 20261111; axes carry no units. Colour: soma-pile score log2((first fifth + 0.05) /",
      "(last fifth + 0.05)), diverging, clipped to +-5. Thumbnails: mean shape of the 8 k-means regions of the map (seed 20261111), soma",
      "left, dashed line = even spread (1), common height scale; each linked to its region centre.",
      "Grey contours: the same neurons' NP-DCVs shuffled within the neurite by caliber (pi r^2 x length; neurons with a cable table, the",
      ">= 30 cohort), one draw each, projected with umap.transform. Magenta rings: the e exemplars present (lLN2X12 is not a DCV-rich type).",
      "Cohort: FAFB DCV-rich types (presyn_pools_cohort.csv), primary neurite >= 30 um, soma root, >= 10 NP-DCVs on it (O2 job 938d28da positions).",
      readLines(file.path(DER, "pn_trace_embedding_stats.txt")))))
  invisible(p)
}

panel_pn_trace_embedding_supp <- function(stem = "cell_dcv_v4_pn_trace_embedding_supp_combined", w = house_w(SLOT(16))) {
  R12 <- rd("pn_trace_embedding_regions12.csv")
  a <- trace_map(thumb_r = 1.40, tw = 0.22, th = 0.12, null = FALSE, reg = R12[dataset == "fafb"]) + labs(title = "FAFB (fitted)")
  b <- trace_map(thumb_r = 1.40, tw = 0.22, th = 0.12, null = FALSE, banc = TRUE, reg = R12[dataset == "banc"]) +
    labs(title = "BANC (projected)")
  cc <- trace_map(thumb_r = 1.40, tw = 0.22, th = 0.12, null = FALSE, null_pts = TRUE, reg = R12[dataset == "fafb"]) +
    labs(title = "caliber shuffle (projected)")
  p <- patchwork::wrap_plots(a, b, cc, nrow = 1, guides = "collect") & theme(legend.position = "bottom")
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = FIG, h_main = ROW_H / 0.625)
  write_stat_sidecar(stub(stem), "Trace embedding, FAFB | BANC projected | caliber shuffle projected",
    US(c("Producer: R/figures/panels_primary_neurite.R; python/presynapse/primary_neurite_trace_embedding.py. BANC: DCV-rich neurons of the >= 30",
      "primary-neurite cohort run (preview positions), types on fafb_cell_type, projected into the FAFB map with umap.transform.",
      readLines(file.path(DER, "pn_trace_embedding_stats.txt")))))
  invisible(p)
}

survey2_raster <- function(ds = "fafb", ticks = TRUE, groups = FALSE) {
  # Repaired 3f (review 2026-11-11; python/presynapse/primary_neurite_survey2.py): rows ordered by the LEFT neurons' soma-pile score,
  # raster of the RIGHT neurons; left facet the data, right facet the same neurons with NP-DCVs shuffled by caliber.
  TY <- rd(sprintf("pn_survey2_types_%s.csv", ds))[order(order_left)][, row := rev(seq_len(.N))]
  M <- rbind(rd(sprintf("pn_survey2_rel_%s.csv", ds))[, panel := "DCVs"],
             rd(sprintf("pn_survey2_null_%s.csv", ds))[, panel := "caliber shuffle"])
  M[, panel := factor(panel, c("DCVs", "caliber shuffle"))]
  M <- merge(M, TY[, .(type, row)], by = "type")
  nr <- nrow(TY); lims <- c(0.1, 30)
  p <- ggplot(M, aes(b, row, fill = pmin(pmax(dens, lims[1]), lims[2]))) + theme_house(legend = "bottom") +
    geom_raster() + facet_wrap(~panel, nrow = 1) +
    scale_fill_gradient("NP-DCVs/\u00b5m", low = "white", high = house_col("ink"), trans = "log10", limits = lims,
                        breaks = c(0.1, 1, 10), labels = c("0.1", "1", "10"),
                        guide = guide_colourbar(barheight = unit(0.05, "in"), barwidth = unit(0.6, "in"), title.vjust = 1))
  xr <- c(0.5, 20.5)
  if (ticks) {
    E <- rd("pn_exemplars_e_fafb.csv", colClasses = c(id = "character"))
    GC <- c(neurosecretory = paper_col("neurosecretory"), `AL local` = paper_col("antennal_lobe_local_neuron"),
            clock = paper_col("clock"))
    grp <- function(t) { g <- rep(NA_character_, length(t))
      pats <- c(neurosecretory = "_NSC_|^DNc0[12]$", `AL local` = "^l?LN|^lLN|^il3LN|^v\\d?LN|^l2LN|^LN\\d",
                clock = "^s-LNv|^l-LNv|^LNd|^DN1a|^DN1p|^DN2|^DN3|^LPN|^5th")
      for (k in names(pats)) g[is.na(g) & grepl(pats[[k]], t, perl = TRUE)] <- k; g }
    TY[, group := grp(type)]
    pn <- factor("caliber shuffle", levels(M$panel))
    ex <- TY[type %in% E$cell_type][, panel := pn]; G <- TY[!is.na(group)][, panel := pn]
    if (!groups) G <- G[0]
    xe <- 22.5; xg <- 25
    p <- p +
      geom_segment(data = ex, aes(x = xe - 0.9, xend = xe + 0.9, y = row, yend = row), inherit.aes = FALSE,
                   colour = paper_col("primary_neurite"), linewidth = 0.6) +
      geom_segment(data = G, aes(x = xg - 0.9, xend = xg + 0.9, y = row, yend = row, colour = group), inherit.aes = FALSE, linewidth = 0.6) +
      scale_colour_manual(NULL, values = GC, guide = guide_legend(nrow = 1, override.aes = list(linewidth = 1.2))) +
      geom_text(data = data.table(panel = pn, x = if (groups) c(xe, xg) else numeric(0), lab = if (groups) c("in e", "named") else character(0)), aes(x = x, y = nr * 1.01, label = lab),
                inherit.aes = FALSE, angle = 90, hjust = 0, vjust = 0.5, size = pt_size(HOUSE_PT$text), family = "Helvetica")
    xr <- c(0.5, if (groups) xg + 1.2 else xe + 1.2)
  }
  p + scale_x_continuous("soma \u2192 arbor", breaks = NULL, expand = expansion(0)) +
    scale_y_continuous(sprintf("%d cell types", nr), breaks = c(nr, 1), labels = c("soma pile", "even"), expand = expansion(0)) +
    coord_cartesian(xlim = xr, ylim = c(0.5, nr + 0.5), expand = FALSE, clip = "off") +
    theme(axis.ticks.y = element_blank(), axis.line = element_blank(), axis.text.y = element_text(angle = 90, hjust = c(1, 0)),
          legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(0.02, "in"), legend.justification = "left",
          strip.text = element_text(face = "plain", size = pt_theme(HOUSE_PT$text), hjust = 0, margin = margin(0, 0, 2, 0)), panel.spacing.x = unit(0.08, "in"),
          legend.box = "vertical", legend.spacing.y = unit(0.01, "in"), legend.key.width = unit(0.12, "in"),
          legend.text = element_text(size = pt_theme(HOUSE_PT$dense)), legend.title = element_text(size = pt_theme(HOUSE_PT$dense)),
          plot.margin = margin(if (ticks) 16 else 4, 2, 2, 2))
}

panel_pn_survey2 <- function(stem = "cell_dcv_v4_pn_survey_fafb", w = house_w(SLOT(6))) {
  p <- survey2_raster("fafb") +
    labs(title = "NP-DCVs pile up at the soma edge of the primary neurite across DCV-rich cell types (FAFB)",
         subtitle = "Rows ordered by left neurons, right neurons drawn; right: the same NP-DCVs shuffled by caliber; magenta ticks: types of e")
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = FIG, h_main = ROW_H / 0.625)
  write_stat_sidecar(stub(stem), "Survey raster, repaired: held-out order, caliber-weighted chance, soma-edge check (FAFB; DCV-rich)",
    US(c("Producer: R/figures/panels_primary_neurite.R; matrices python/presynapse/primary_neurite_survey2.py (Figure 3 scientific review 2026-11-11).",
      "Rows: DCV-rich FAFB cell types with >= 1 included neuron on each side. Order = mean soma-pile score (profile PC1,",
      "R/analysis/primary_neurite_profiles.R) of the type's LEFT neurons; the raster shows its RIGHT neurons only, so the order is not",
      "the displayed statistic. Columns: 20 bins of s / L (soma edge 0 -> primary-neurite end 1); colour: NP-DCVs per um (type mean of",
      "right neurons), log scale clipped to 0.1-30. Right facet: the same right neurons, NP-DCVs shuffled within the neurite with",
      "probability pi r^2 x length (SWC radius), B = 20, mean. Included: primary neurite >= 30 um, soma root, >= 10 NP-DCVs on it and a",
      "cable table (the >= 30 cohort run; needed for the caliber null). No packet caller and no clumping bar (dropped).",
      "Ticks: magenta = the types drawn in e present here (named groups -- neurosecretory, AL local, clock -- in the supplementary version).",
      "Soma-edge check: see the contrast lines below (first 2 um of the neurite dropped).",
      readLines(file.path(DER, "pn_survey2_stats.txt")))))
  invisible(p)
}

panel_pn_survey2_supp <- function(stem = "cell_dcv_v4_pn_survey_supp_combined", w = house_w(SLOT(14))) {
  a <- survey2_raster("fafb", ticks = TRUE, groups = TRUE) + labs(title = "FAFB")
  b <- survey2_raster("banc", ticks = TRUE, groups = TRUE) + labs(title = "BANC")
  p <- patchwork::wrap_plots(a, b, nrow = 1, guides = "collect") & theme(legend.position = "bottom")
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = FIG, h_main = ROW_H / 0.625)
  write_stat_sidecar(stub(stem), "Survey raster, repaired, FAFB and BANC (held-out order, caliber-weighted chance)",
    US(c("Producer: R/figures/panels_primary_neurite.R; python/presynapse/primary_neurite_survey2.py. BANC types on fafb_cell_type; each dataset ordered",
      "by its own left neurons.", readLines(file.path(DER, "pn_survey2_stats.txt")))))
  invisible(p)
}

panel_pn_survey_supp <- function(stem = "cell_dcv_v4_pn_survey_supp_combined", w = house_w(SLOT(18))) {
  a <- survey_raster("fafb", "rel", margin = TRUE) + labs(title = "FAFB, relative position")
  b <- survey_raster("fafb", "abs", margin = FALSE) + labs(title = "FAFB, first 60 \u00b5m")
  cc <- survey_raster("banc", "rel", margin = TRUE) + labs(title = "BANC, relative position")
  p <- patchwork::wrap_plots(a, b, cc, nrow = 1, guides = "collect") & theme(legend.position = "bottom")
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = FIG, h_main = ROW_H / 0.625)
  write_stat_sidecar(stub(stem), "Survey raster companion: FAFB relative, FAFB absolute (first 60 um), BANC relative (DCV-rich PREVIEW)",
    US(c("Producer: R/figures/panels_primary_neurite.R; matrices R/analysis/primary_neurite_survey.R.",
      "Absolute: 2-um bins over the first 60 um from the soma edge; a bin is averaged over the type's neurons whose primary neurite covers it.",
      "BANC: types on fafb_cell_type, rows ordered by BANC's own soma-pile score.", readLines(file.path(DER, "pn_survey_rich_stats.txt")))))
  invisible(p)
}

# ------------------------------------------------------------------------------------------------ g candidate: profiles
panel_pn_profiles <- function(cohort = "rich", stem = sprintf("cell_dcv_v4_pn_profile_embedding_%s_fafb", cohort),
                              w = house_w(SLOT(6))) {
  # CANDIDATE for g (ASB 2026-11-10), not a replacement: FAFB cell types on the first two principal components of their
  # primary-neurite NP-DCV density profile (R/analysis/primary_neurite_profiles.R: 20 relative-position bins, normalised
  # per neuron, Hellinger, PCA on type means). Glyphs at the axis ends: mean profile of the types in the outer 10% of
  # that axis (density relative to uniform; dashed = even spread), on one common scale.
  T <- rd(sprintf("pn_profiles_%s_types.csv", cohort))[dataset == "fafb" & n >= 2]
  X <- rd(sprintf("pn_profiles_%s_extremes.csv", cohort))
  E <- rd("pn_exemplars_fafb.csv", colClasses = c(id = "character"))
  XLIM <- c(-0.82, 0.82); YLIM <- c(-0.64, 0.62)
  T[, `:=`(xd = pmin(pmax(pc1, XLIM[1]), XLIM[2]), yd = pmin(pmax(pc2, YLIM[1]), YLIM[2]))]
  ex <- T[type %in% E$cell_type]
  gl <- data.table(pc = c("pc1", "pc1", "pc2", "pc2"), end = c("low", "high", "high", "low"),
                   x0 = c(-0.81, 0.51, -0.15, -0.15), y0 = c(-0.06, -0.06, 0.44, -0.63),
                   lab = c("soma pile", "even", "proximal", "both ends"))
  GW <- 0.30; GH <- 0.13; dmax <- sqrt(max(X[pc != "all"]$density))       # square-root height scale, common to the four glyphs
  G <- merge(X[pc != "all"], gl, by = c("pc", "end"))
  G[, `:=`(gx = x0 + pos * GW, gy = y0 + GH * sqrt(density) / dmax)]
  U <- gl[, .(x = x0, xend = x0 + GW, y = y0 + GH / dmax, lab, x0, y0)]
  pt_col <- if (cohort == "all") ifelse(T$rich, house_col("mark_dark"), house_col("context")) else house_col("mark")
  p <- ggplot(T, aes(xd, yd)) + theme_house(legend = "none") +
    geom_point(colour = pt_col, size = 0.4, alpha = 0.5, stroke = 0, shape = 16) +
    geom_rect(data = gl, aes(xmin = x0 - 0.01, xmax = x0 + GW + 0.01, ymin = y0 - 0.01, ymax = y0 + GH + 0.045),
              inherit.aes = FALSE, fill = "white", alpha = 0.85, colour = NA) +
    geom_segment(data = U, aes(x = x, xend = xend, y = y, yend = y), inherit.aes = FALSE, colour = house_col("ref"),
                 linewidth = 0.2, linetype = "dashed") +
    geom_segment(data = U, aes(x = x, xend = xend, y = y0, yend = y0), inherit.aes = FALSE, colour = house_col("context"), linewidth = 0.2) +
    geom_line(data = G, aes(gx, gy, group = paste(pc, end)), inherit.aes = FALSE, colour = house_col("ink"), linewidth = 0.4) +
    geom_text(data = U, aes(x = x0 + GW / 2, y = y0 + GH + 0.005, label = lab), inherit.aes = FALSE, vjust = 0, hjust = 0.5,
              size = pt_size(HOUSE_PT$text) * 0.85, family = "Helvetica") +
    geom_point(data = ex, colour = paper_col("primary_neurite"), size = 0.9, shape = 16) +
    ggrepel::geom_text_repel(data = ex, aes(label = type), size = pt_size(HOUSE_PT$text) * 0.85, family = "Helvetica",
              colour = paper_col("primary_neurite"), segment.size = 0.15, box.padding = 0.25, min.segment.length = 0,
              seed = 1, xlim = c(-0.45, 0.45), ylim = c(-0.4, 0.4)) +
    scale_x_continuous("spread along neurite", breaks = NULL) +
    scale_y_continuous("proximal bias", breaks = NULL) +
    coord_cartesian(xlim = XLIM, ylim = YLIM, expand = FALSE, clip = "off") +
    labs(title = "Where along the primary neurite NP-DCVs sit, by cell type",
         subtitle = if (cohort == "all") "FAFB cell types (>= 2 neurons, >= 10 NP-DCVs on the neurite); dark: DCV-rich types" else
           "FAFB DCV-rich cell types (>= 2 neurons, >= 10 NP-DCVs on the neurite); glyphs: mean profile, soma left; magenta: types of e")
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = FIG, h_main = ROW_H / 0.625)
  S <- readLines(file.path(DER, sprintf("pn_profiles_%s_stats.txt", cohort)))
  write_stat_sidecar(stub(stem), sprintf("Primary-neurite NP-DCV density profiles, %s cohort (FAFB; BANC projected)", cohort),
    c("Producer: R/figures/panels_primary_neurite.R; numbers R/analysis/primary_neurite_profiles.R. CANDIDATE for g, not the g asset.",
      "Profile per neuron: share of its primary-neurite NP-DCVs in 20 equal bins from the soma edge (0) to the neurite end (1),",
      "normalised per neuron; Hellinger; PCA on FAFB type means (types >= 2 neurons). x = spread along neurite = PC1 (+ = later mean position); y = proximal bias = PC2 (+ = more in bins 6-15).",
      "Glyphs: mean relative density (1 = even spread, dashed) of the types in the outer 10% of each axis, soma edge on the left; height ~ sqrt(density), one scale for the four.",
      S))
  invisible(p)
}

# ------------------------------------------------------------------------------------------------ h features
panel_wc_features <- function(stem = "cell_dcv_v4_pn_packet_features_combined", w = house_w(SLOT(6))) {   # 6/28 (2026-11-29 re-letter: Figure 3f)
  # CALIBRATED RATIOS. The caller (python/presynapse/neurite_trunk_wholecell.py) drops soma-zone NP-DCVs before the scan (snapped onto the
  # first kept pieces they would make artificial packets next to the nucleus) and splits every significant stretch into packets of
  # <= 1 um of cable. Each row: packets at the feature relative to the local cable (O/E, chance = 20 pieces within 10 um of the
  # packet peak), observed NP-DCVs over NP-DCVs shuffled along the neuron's own cable (python/presynapse/packet_calibration.py; summary
  # python/presynapse/packet_calibration_summary.py -> data/derived/packet_calibration/). A ratio of 1 = the feature attracts packets no
  # more than packets made by chance clustering of shuffled NP-DCVs. Filled = uniform shuffle (by cable length); open =
  # caliber-preserving shuffle (by cable volume). Gray = not significant (95% CI spans 1 or permutation P >= 0.05). BANC drawn
  # (h is BANC only); FAFB in the sidecar.
  CD <- "data/derived/packet_calibration"
  Fe <- fread(file.path(CD, "packet_calibration_features.csv"))
  Sh <- fread(file.path(CD, "packet_calibration_share.csv"))
  meta <- jsonlite::fromJSON(file.path(CD, "packet_calibration.json"))
  feats <- c("own presynapse", "mitochondrion", "branch point", "bouton", "near nucleus")
  Fe <- Fe[chance == "cable" & feature %in% feats]
  if (uniqueN(Fe$variant) != 1) stop("panel_wc_features: expected one caller variant in packet_calibration_features.csv, got ",
                                     paste(unique(Fe$variant), collapse = ", "))
  Fe[, sig := is.finite(calibrated_ratio) & (calibrated_lo > 1 | calibrated_hi < 1) & p_perm < 0.05]
  Fe[, feat := factor(feature, rev(feats))]
  Fe[, nl := factor(null, c("uni", "vol"))]
  F <- Fe[dataset == "banc"]; FF <- Fe[dataset == "fafb"]
  pd <- position_dodge(width = 0.5)
  xr <- range(c(F$calibrated_lo, F$calibrated_hi, 0.9, 1.1), na.rm = TRUE) * c(1 / 1.08, 1.08)
  br <- c(0.25, 0.5, 1, 2, 4); br <- br[br >= xr[1] & br <= xr[2]]
  F[, col := ifelse(sig, "sig", "ns")]
  lab_nl <- c(uni = "uniform shuffle", vol = "caliber-preserving shuffle")
  p <- ggplot(F, aes(calibrated_ratio, feat, shape = nl, group = nl, colour = col)) + theme_house(legend = "bottom") +
    geom_vline(xintercept = 1, colour = house_col("ref"), linewidth = 0.3, linetype = "dashed") +
    geom_errorbar(aes(xmin = calibrated_lo, xmax = calibrated_hi), width = 0, linewidth = 0.35, position = pd,
                  orientation = "y", na.rm = TRUE) +
    # co-author review 2026-11-25 (Theresa McKim: "points are too small to see"): 0.9 -> 1.4, stroke 0.35 -> 0.45
    geom_point(size = 1.4, position = pd, fill = "white", stroke = 0.45, na.rm = TRUE) +
    geom_text(data = F[sig == FALSE], aes(x = pmin(calibrated_hi, xr[2]) * 1.03, label = "n.s."), position = pd, hjust = 0,
              size = pt_size(HOUSE_PT$dense), family = "Helvetica", show.legend = FALSE) +
    annotate("text", x = 1, y = Inf, label = "shuffled", vjust = -0.4, size = pt_size(HOUSE_PT$text), family = "Helvetica",
             colour = house_col("ref")) +
    scale_colour_manual(NULL, values = c(sig = unname(DSC["BANC"]), ns = house_col("ref")), guide = "none") +
    scale_shape_manual(NULL, values = c(uni = 16, vol = 21), labels = lab_nl,
                       guide = guide_legend(override.aes = list(colour = house_col("ink")))) +
    scale_x_log10("packets at feature\n(× shuffled)", breaks = br, labels = function(b) format(b, drop0trailing = TRUE)) +
    scale_y_discrete(NULL) + logticks_paper(sides = "b") +
    coord_cartesian(xlim = xr, ylim = c(0.35, length(feats) + 0.6), expand = FALSE, clip = "off") +
    theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(),
          axis.text.y = element_text(hjust = 0, size = pt_theme(HOUSE_PT$text)), plot.margin = margin(16, 12, 2, 2),   # 9 pt clipped the ascenders of "shuffled" (co-author review 2026-11-25)
          axis.title.x = element_text(hjust = 1),
          legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(0, "pt"), legend.margin = margin(0, 0, 0, 0),
          legend.box.spacing = unit(2, "pt"), legend.key.width = unit(8, "pt"), legend.key.spacing.y = unit(0, "pt"),
          legend.direction = "vertical", legend.justification = "left", legend.location = "plot") +
    labs(title = "DCV packets at cable features, against shuffled DCVs",
         subtitle = paste("BANC. Packets at each feature relative to nearby cable, observed over shuffled NP-DCVs (dashed line,",
                          "chance clustering). Gray, not significant. FAFB in source data.",
                          "Efferent neurons (motor, neurosecretory, other efferent) are excluded: their axons leave the dataset,",
                          "so their own presynapses are incomplete."))
  save_panel(p, stem, w, 2.05 / 0.625 + 0.9, fig = FIG, h_main = 2.05 / 0.625)
  fmt <- function(d) paste(d[order(feat, nl), sprintf("%s, %s %.2f [%.2f, %.2f] P %.3g%s", as.character(feat), lab_nl[as.character(nl)],
                                                      calibrated_ratio, calibrated_lo, calibrated_hi, p_perm, ifelse(sig, "", " (n.s.)"))],
                           collapse = "; ")
  shl <- Sh[, sprintf("%s %s: observed %.3f of NP-DCVs outside the soma zone in packets (pooled; median per neuron %.3f) vs %.3f [%.3f, %.3f] under the %s (P %.3g; %d neurons, %d shuffles)",
                      toupper(dataset), variant, obs_pooled_share, obs_median_share, null_pooled_share_mean, null_pooled_share_lo,
                      null_pooled_share_hi, lab_nl[null], p_pooled, n_neurons, n_perm)]
  write_stat_sidecar(stub(stem), "Whole-cell NP-DCV packets at cable features, calibrated against shuffled NP-DCVs (BANC drawn; FAFB in this sidecar)",
    US(c(paste("Drawn (BANC):", fmt(F)), paste("FAFB (not drawn):", fmt(FF)), shl,
      "Producer: R/figures/panels_primary_neurite.R panel_wc_features; caller python/presynapse/neurite_trunk_wholecell.py (defaults SOMA_EXCLUDE = True,",
      "CAP_UM = 1); calibration python/presynapse/packet_calibration.py (O2, packet_calibration_20261124/run.sh) and python/presynapse/packet_calibration_summary.py",
      "(data/derived/packet_calibration/packet_calibration_features.csv, packet_calibration_share.csv, packet_calibration.json).",
      "PACKETS: soma-zone NP-DCVs (nearest skeleton node <= 5 um geodesic or <= 10 um Euclidean from the root) are dropped; the rest go to",
      "the nearest skeleton piece outside the soma zone. Poisson scan on the piece tree (window +-0.5 um geodesic; baseline = median window",
      "density within 10 um, floored at 0.5x the neuron mean; P < 1e-4); each significant stretch is split into packets of <= 1 um of",
      "cable, grown greedily from its highest-count piece; packets with >= 5 NP-DCVs are kept.",
      "RATIO: per feature, O/E = summed packets at the feature / summed local chance (20 pieces within 10 um geodesic of the packet peak,",
      "same window radius); calibrated ratio = observed O/E / O/E of the packets called on shuffled NP-DCVs (same caller, same local chance).",
      "Shuffles: NP-DCVs redistributed within each SWC compartment label, in proportion to piece length (uniform) or length x radius^2",
      "(caliber-preserving). 95% CI from 200 resamples of cell types (BANC fafb_cell_type, then cell_type); P = one-sided permutation P",
      "of the observed O/E against the shuffle O/Es. Not significant = CI spans 1 or P >= 0.05 (drawn gray).",
      "Features: own presynapse within 1 um of a window piece; mitochondrion within 0.5 um; branch point after nat::prune_twigs(5 um);",
      "bouton = axonal swelling (radius > 1.5x the median within 5 um, 0.5-3 um long) with >= 1 own presynapse; near nucleus = within",
      "10 um of the nucleus surface.",
      sprintf("Sample: BANC %s, FAFB %s neurons after the efferent rule, drawn at random with a fixed seed from the cohort; %s shuffles per model.",
              meta$banc$neurons_after_efferent_rule, meta$fafb$neurons_after_efferent_rule, meta$banc$permutations_per_model),
      meta$efferent_rule,
      "Full cohort, observed packets against local chance only (python/presynapse/neurite_trunk_wholecell_stats.py):",
      readLines(file.path(DER, "wc_stats.txt")))))
  invisible(p)
}

panel_pn_pile_clump <- function(stem = "cell_dcv_v4_pn_pile_clump_fafb", w = house_w(SLOT(8)), y = c("clump", "density"), fig = FIG) {
  # Figure 3g (ASB 2026-11-11): per CELL TYPE, two caller-free, interpretable primary-neurite trace metrics
  # (python/presynapse/primary_neurite_pile_clump.py): x soma pile, y clumping (default) or NP-DCVs per um (the alternative). FAFB
  # DCV-rich types, every type (no size floor, ASB 2026-11-11; size/alpha = neurons, helpers_n_key.R); dashed = the
  # shuffle nulls (0); the f exemplars ringed magenta and named;
  # neurosecretory types open diamonds (as in i). No statistics on the panel (sidecar).
  y <- match.arg(y)
  T <- rd("pn_pile_clump_types_fafb.csv"); X <- rd("pn_pile_clump_exemplar_extra_fafb.csv")
  E <- rd("pn_exemplars_e_fafb.csv", colClasses = c(id = "character"))
  nsc <- unique(rd("../presyn_pools_by_type.csv")[dataset == "fafb" & group == "neurosecretory", cell_type])
  T[, yv := get(y)]; X[, yv := get(y)]
  ex <- rbind(T[type %in% E$cell_type, .(type, pile, yv)], X[type %in% E$cell_type & !type %in% T$type, .(type, pile, yv)])
  ex[, lab := gsub(",", "/", type)]
  NS <- T[type %in% nsc]
  ylab <- if (y == "clump") "clumping (log2 VMR vs shuffle)" else "DCVs per \u00b5m"
  source("R/figures/helpers_n_key.R", local = TRUE)
  p <- ggplot(T, aes(pile, yv)) + theme_house() +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.3, colour = house_col("ref")) +
    (if (y == "clump") geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, colour = house_col("ref"))) +
    geom_point(data = T[!type %in% nsc][order(n)], aes(size = n, alpha = n), colour = house_col("mark"), stroke = 0, shape = 16) +
    geom_point(data = NS, shape = 23, size = 1.3, colour = house_col("ink"), fill = "white", stroke = 0.35) +
    geom_point(data = ex, shape = 21, size = 2.0, stroke = 0.6, colour = paper_col("primary_neurite"), fill = NA) +
    ggrepel::geom_text_repel(data = ex, aes(label = lab), size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = paper_col("primary_neurite"),
                             segment.size = 0.2, segment.colour = paper_col("primary_neurite"), min.segment.length = 0, box.padding = 0.35,
                             point.padding = 0.15, max.overlaps = Inf, seed = 7) +
    annotate("text", x = I(0.99), y = I(0.02), label = "\u25c7 neurosecretory", hjust = 1, vjust = 0, size = pt_size(HOUSE_PT$text) * 0.9,
             family = "Helvetica", colour = house_col("ink")) +
    scale_size_n() + scale_alpha_n() +
    scale_x_continuous("soma pile (log2 first / last fifth)", labels = function(b) gsub("-", "\u2212", format(b, trim = TRUE))) +   # true minus (2026-11-12)
    (if (y == "density") scale_y_log10(ylab, labels = function(b) format(b, drop0trailing = TRUE, trim = TRUE)) else scale_y_continuous(ylab, labels = function(b) gsub("-", "\u2212", format(b, trim = TRUE)))) +
    (if (y == "density") annotation_logticks(sides = "l", linewidth = 0.2, short = unit(0.03, "in"), mid = unit(0.05, "in"), long = unit(0.07, "in"))) +
    n_key(pos = c(0.02, 0.98))
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = fig, h_main = ROW_H / 0.625)
  write_stat_sidecar(file.path("figures", fig, "links", stem),
    sprintf("Primary-neurite trace metrics per cell type: soma pile x %s (FAFB DCV-rich types)", if (y == "clump") "clumping" else "NP-DCV density"),
    US(c("Producer: R/figures/panels_primary_neurite.R panel_pn_pile_clump; metrics python/presynapse/primary_neurite_pile_clump.py (caller-free, positions only).",
      "Point = a FAFB DCV-rich cell type, every type with >= 1 neuron having both metrics (median over its neurons); neurons: primary neurite >= 30 um,",
      N_KEY_TXT,
      "soma root, >= 10 NP-DCVs on it (O2 job 938d28da positions); clumping needs the >= 30 NP-DCV cable-table cohort.",
      "x soma pile = log2((NP-DCVs in the first fifth + 0.5) / (in the last fifth + 0.5)) of the primary neurite (equal-length fifths, so the density",
      "ratio; 0 = even, > 0 = piled at the soma). y clumping = log2(variance-to-mean ratio of 1-um-bin counts / its mean over 100 caliber-weighted",
      "shuffles within 10-um blocks), python/presynapse/primary_neurite_clumpfree.py; 0 = as clumped as caliber chance. Dashed lines = the shuffle nulls (0).",
      "Magenta rings: the f exemplars' types (lLN2X12 is not a DCV-rich type: its point is its own 13 measured neurons, not among the grey types).",
      "Open diamonds: neurosecretory types (presyn_pools_by_type.csv group neurosecretory, as in i). Alternative y (NP-DCVs per um): figures/exploratory/",
      "links/cell_dcv_v4_pn_pile_density_fafb (more reproducible, but it measures load, not how the trace is shaped).",
      readLines(file.path(DER, "pn_pile_clump_stats.txt")))))
  invisible(p)
}

# ------------------------------------------------------------------------------------------------ supplement geometry
panel_pn_geometry <- function(stem = "cell_dcv_v4_pn_packet_geometry_combined", w = house_w(SLOT(9))) {
  # Within-neuron statistics only: pooled distance bins mix neurons of different primary-neurite length (long neurites
  # alone reach the far bins), which is why the pooled spacing curve rises and falls.
  G <- rd("pn_packet_geometry_per_neuron.csv", colClasses = c(id = "character"))
  lab <- c(rho_extent = "extent", rho_ndcv = "size", rho_spacing = "spacing")
  L <- melt(G, id.vars = c("id", "dataset"), measure.vars = names(lab), variable.name = "what", value.name = "rho")[is.finite(rho)]
  L[, what := factor(lab[as.character(what)], lab)]
  L[, ds := factor(toupper(dataset), c("FAFB", "BANC"))]
  p <- ggplot(L, aes(rho, colour = ds)) + theme_house(legend = "none") +
    geom_vline(xintercept = 0, colour = house_col("ref"), linewidth = 0.3, linetype = "dashed") +
    stat_ecdf(linewidth = 0.4, pad = FALSE) +
    facet_wrap(~what, ncol = 3) +
    scale_colour_manual(values = DSC) +
    scale_x_continuous("within-neuron Spearman with distance", breaks = c(-1, 0, 1), labels = pl) +
    scale_y_continuous("share of neurons", breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(title = "Distal packets are smaller, not wider, and further apart",
         subtitle = "Neurons with >= 4 packets on the primary neurite; FAFB vermillion, BANC slate")
  save_panel(p, stem, w, ROW_H / 0.625 + 0.9, fig = FIG, h_main = ROW_H / 0.625)
  S <- rd("pn_packet_stats.csv")[section == "geometry"]
  write_stat_sidecar(stub(stem), "Packet geometry along the primary neurite (FAFB and BANC)",
    c("Producer: R/figures/panels_primary_neurite.R; numbers R/analysis/primary_neurite_stats.R (pn_packet_geometry_per_neuron.csv).",
      sprintf("%s = %s (%s)", S$item, S$value, S$note)))
  invisible(p)
}

if (sys.nframe() == 0) {
  panel_pn_strips(); panel_pn_transit(); panel_pn_continuum(); panel_wc_features(); panel_pn_geometry()
}
