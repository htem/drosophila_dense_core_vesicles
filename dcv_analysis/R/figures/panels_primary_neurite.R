########################################################################
# #### Figure 3 row 2: NP-DCVs on the primary neurite                    ####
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

US <- function(x) {                                      # the manuscript is US English; identifiers (x_calibre_y) untouched
  for (p in list(c("calibre", "caliber"), c("Calibre", "Caliber"), c("centre", "center"), c("Centre", "Center"),
                 c("arbour", "arbor"), c("Arbour", "Arbor"), c("ARBOUR", "ARBOR"), c("colour", "color")))
    x <- gsub(sprintf("(?<![_A-Za-z])%s", p[1]), p[2], x, perl = TRUE)
  x
}

# ------------------------------------------------------------------------------------------------ e strips
panel_pn_strips <- function(stem = "cell_dcv_v4_pn_strips_fafb", w = house_w(SLOT(9))) {   # 9/28 (row 2 = e strips 9 | f packets 6 | g volume 5 | h decay 8)
  # Exemplars by their place on the continuum of g (R/analysis/primary_neurite_continuum_exemplars.R): packet end (lowest
  # PC1), centre, dense end (highest PC2), stream end (highest PC1); each the type's exemplar neuron. Left: v783 mesh,
  # frontal view (FlyWire x right, y down), primary neurite in its compartment colour; right: the NP-DCV strip.
  E <- rd("pn_exemplars_e_fafb.csv", colClasses = c(id = "character"))       # four continuum exemplars + DNg26
  d <- as.data.table(arrow::read_parquet(file.path(DER, "trunk_dcv_pn_fafb_continuum_exemplars.parquet"))); d[, id := as.character(id)]
  cb <- as.data.table(arrow::read_parquet(file.path(DER, "trunk_cable_pn_fafb_continuum_exemplars.parquet"))); cb[, id := as.character(id)]
  pk <- rd("trunk_waves_packets_pn_fafb.csv.gz", colClasses = c(id = "character"))[id %in% E$id]
  E[, row := rev(seq_len(.N))]
  # rows labelled by cell type only
  E[, lab := gsub(",", ", ", cell_type, fixed = TRUE)]
  key <- E[, .(id, row, lab, L)]
  d <- merge(d[in_cohort == TRUE], key, by = "id"); pk <- merge(pk, key, by = "id"); cb <- merge(cb, key, by = "id")
  cb[, rz := (radius_swc - min(radius_swc)) / max(diff(range(radius_swc)), 1), by = id]
  # Thumbnails: soma + primary neurite only, each neuron scaled independently with its own scale bar.
  # Frame: 3-D PCA of the primary-neurite cable points -> x = first axis (soma on the left), y = second, depth = third.
  # Soma: v783 mesh (250-nm vertex clustering) cropped to the sphere around the soma centre that reaches the primary
  # neurite's start (s = 0, soma-zone edge), grey, depth-shaded. Primary neurite: the neurite_trunk cable centreline, grey, at
  # a fixed drawn width (true calibre 0.2-0.6 um is below a line width at this scale). NP-DCVs: magenta points on the
  # centreline at their s; packets: black bars beside the cable (offset along the local normal), as in the strip.
  # Strips cut at XCUT um: four of the five primary neurites end at 61-80 um, so an axis to
  # SMP592's 190 um would leave two thirds of every other row empty; SMP592 is cut at XCUT with a break mark and
  # its length printed. The thumbnails take the room.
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
      # no mesh for this neuron (DNg26): soma from the skeleton -- SWC nodes within the same sphere, each drawn as a disc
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
    # every NP-DCV on the cable (as the strip ticks); no packet marks
    pkk <- pk[id == E$id[k]]
    if (nrow(pkk)) bars[[length(bars) + 1]] <- data.table(x = approx(c1$s_um, X2, pkk$centre_um, rule = 2)$y,
                                                         y = approx(c1$s_um, Y2, pkk$centre_um, rule = 2)$y, n = pkk$n_dcv)
    # scale bar: 20 um on every thumbnail (one bar length), under its left end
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
    # the full length on the name line, right-aligned to the break mark (at 9/28 it does not fit right of the mark)
    geom_text(data = cut, aes(x = XCUT + 3.6, y = row + 0.5, label = sprintf("%.0f \u00b5m", L)), hjust = 1, vjust = 0.5,
              size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    # no packet marks; NP-DCVs only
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
  # S11 stem cell_dcv_s11_pn_transit_combined, 12/24 x 2.0 in.
  # 7/28; each named type labelled on one line, clear of the
  # others, with a grey leader where the label stands off its point ("SLP114, SLP115" spaced; "m_NSC_DILP (BANC)" one line); the
  # dataset key a one-line bottom key like the page's other dataset keys.
  T <- rd("pn_transit_by_type.csv")
  T[, ds := factor(toupper(dataset), c("FAFB", "BANC"))]
  set.seed(1); T <- T[sample(.N)][order(n)]       # every type (no floor); small types drawn first
  source("R/figures/helpers_n_key.R", local = TRUE)
  # axes tight to the data on each side (fill the slot; no empty decade), not a forced square
  xl <- range(T$arbor_density) * c(0.9, 1.1); yl <- range(T$pn_density) * c(0.9, 1.1)
  # the four FAFB types drawn in e and marked in g (R/analysis/primary_neurite_continuum_exemplars.R), same magenta
  E <- rd("pn_exemplars_fafb.csv", colClasses = c(id = "character"))
  # neurosecretory exemplar from BANC (FAFB neurosecretory outputs lie outside the volume)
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
    # The neurons key sits under the plot, on its own line after the dataset key; the smallest size and opacity
    # (0.4 mm, alpha 0.3) are large enough for the 1- and 3-neuron marks to print.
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
  # clumping (uniform and calibre nulls) and packet excess, so it is drawn negated (right = more clumped into packets);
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

# ------------------------------------------------------------------------------------------------ h features
panel_wc_features <- function(stem = "cell_dcv_v4_pn_packet_features_combined", w = house_w(SLOT(6))) {   # 6/28 (Figure 3f)
  # Calibrated ratios. The caller (python/presynapse/neurite_trunk_wholecell.py) drops soma-zone NP-DCVs before the scan (snapped onto the
  # first kept pieces they would make artificial packets next to the nucleus) and splits every significant stretch into packets of
  # <= 1 um of cable. Each row: packets at the feature relative to the local cable (O/E, chance = 20 pieces within 10 um of the
  # packet peak), observed NP-DCVs over NP-DCVs shuffled along the neuron's own cable (python/presynapse/packet_calibration.py; summary
  # python/presynapse/packet_calibration_summary.py -> data/derived/packet_calibration/). A ratio of 1 = the feature attracts packets no
  # more than packets made by chance clustering of shuffled NP-DCVs. Filled = uniform shuffle (by cable length); open =
  # calibre-preserving shuffle (by cable volume). Grey = not significant (95% CI spans 1 or permutation P >= 0.05). BANC drawn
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
    # point size 1.4, stroke 0.45, large enough to see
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
          axis.text.y = element_text(hjust = 0, size = pt_theme(HOUSE_PT$text)), plot.margin = margin(16, 12, 2, 2),   # a smaller margin clips the ascenders of "shuffled"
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
