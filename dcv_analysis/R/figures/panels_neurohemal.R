# =============================================================================
# panels_neurohemal.R -- neurohemal release sites on the dorsal nerve cord (BANC): DNg28, CAPA (ENXXX012) and FMRFa (EN27X010) neurons.
#
#   cell_dcv_neurohemal_meshes_banc    the neurons' meshes over the cord, dorsal and side view per type, NP-DCVs amber, DCVs called 5-HT in blue
#   cell_dcv_neurohemal_density_banc   NP-DCVs per um of cable in the neuropil, cell body rind and at the tissue surface, per neuron
#   cell_dcv_neurohemal_em_banc        EM fields: boutons at the surface, NP-DCVs and DCVs called 5-HT
# Inputs: data/derived/neurohemal/* (R/analysis/neurohemal_cable.R, python/presynapse/neurohemal_sites.py, O2 script neurohemal_em_fields.py)
# and BANC v888 meshes (bancr, cached under data/cache/neurohemal_mesh).
# Run: source("R/startup/load_light.R"); source("R/figures/panels_neurohemal.R"); build_neurohemal_panels()
# =============================================================================
suppressMessages({ library(dplyr); library(readr); library(ggplot2); library(patchwork); library(nat); library(bancr) })
if (!exists("dcv_decimate_any")) source("R/process/mesh_decimate.R")
NH_DIR  <- "data/derived/neurohemal"
NH_MESH <- "data/cache/neurohemal_mesh"
NH_TYPES <- c(DNg28 = "DNg28 (serotonin)", ENXXX012 = "CAPA (ENXXX012)", EN27X010 = "FMRFa (EN27X010)")
NH_FACES <- 40000L
NH_LETTER_PT <- 8
.nh_w <- function(cols) (cols / 24 * PAGE_W - NH_LETTER_PT / 72) / 0.625     # saved width of a panel holding `cols` of 24
.nh_read <- function(f, ...) read_csv(file.path(NH_DIR, f), col_types = cols(root_id = "c", .default = col_guess()), ...)

# ---- meshes --------------------------------------------------------------------------------------------------------
NH_DORSAL <- rbind(c(-1, 0, 0), c(0, -1, 0), c(0, 0, 1))   # x reversed (fly's left on the left), anterior up
NH_SIDE   <- rbind(c(0, 0, 1), c(0, -1, 0), c(1, 0, 0))    # dorsal to the right, anterior up
NH_CORD_Y <- c(290000, 1045000)                            # nm, neck connective and cord
.nh_meshes <- function(ids) {
  dir.create(NH_MESH, showWarnings = FALSE, recursive = TRUE)
  out <- lapply(ids, function(id) {
    f <- file.path(NH_MESH, sprintf("%s_f%d.rds", id, NH_FACES))
    if (!file.exists(f)) saveRDS(dcv_decimate_any(bancr::banc_read_neuron_meshes(id)[[1]], NH_FACES, what = id), f)
    readRDS(f)
  })
  stats::setNames(out, ids)
}
.nh_crop <- function(m, yr = NH_CORD_Y) {                  # faces with every vertex in the window
  v <- m$vb[2, ]; m$it <- m$it[, apply(m$it, 2, function(i) all(v[i] >= yr[1] & v[i] <= yr[2])), drop = FALSE]
  m
}
.nh_poly <- function(m, rot) {                             # one mesh as projected triangles
  p <- t(rot %*% m$vb[1:3, ]); i <- as.vector(m$it)
  data.frame(x = p[i, 1] / 1000, y = p[i, 2] / 1000, g = rep(seq_len(ncol(m$it)), each = 3))
}
.nh_layer <- function(d, fill, alpha = 1, lw = 0)
  ggrastr::rasterise(geom_polygon(data = d, aes(x, y, group = g), fill = fill, colour = if (lw > 0) fill else NA, linewidth = lw, alpha = alpha), dpi = 600)

panel_neurohemal_meshes <- function() {
  co <- .nh_read("neurohemal_cohort_banc.csv") %>% filter(cohort == "primary")
  dcv <- arrow::read_parquet(Sys.getenv("DCV_NEUROHEMAL_DET", file.path("data/cache/neurohemal", "dcv_rep_slim.parquet"))) %>%
    mutate(root_id = as.character(root_id)) %>%
    filter(root_id %in% co$root_id, call %in% c("np", "ser"), global_y_nm > NH_CORD_Y[1], global_y_nm < NH_CORD_Y[2]) %>%
    left_join(co %>% select(root_id, cell_type), by = "root_id")
  ms <- lapply(.nh_meshes(co$root_id), .nh_crop)
  tis <- .nh_crop(Rvcg::vcgQEdecim(rgl::as.mesh3d(bancr::banc.surf), tarface = 40000, silent = TRUE)); npl <- .nh_crop(rgl::as.mesh3d(bancr::banc_vnc_neuropil.surf))
  tile <- function(types, rot, lab, bar) {
    ctx <- function(m) .nh_poly(m, rot)
    ids <- co$root_id[co$cell_type %in% types]
    q <- t(rot %*% t(as.matrix(dcv[dcv$cell_type %in% types, c("global_x_nm", "global_y_nm", "global_z_nm")]))) / 1000
    q <- data.frame(x = q[, 1], y = q[, 2], call = dcv$call[dcv$cell_type %in% types])
    set.seed(1); q <- q[sample(nrow(q)), ]
    win <- range(ctx(npl)$x) + c(-15, 15)
    p <- ggplot() + .nh_layer(ctx(tis), house_col("context"), 0.35) + .nh_layer(ctx(npl), house_col("mark"), 0.25)
    for (id in ids) p <- p + .nh_layer(.nh_poly(ms[[id]], rot), house_col("ink"), 1, 0.12)
    p <- p + ggrastr::rasterise(geom_point(data = q, aes(x, y, colour = call), show.legend = FALSE, size = 0.05, stroke = 0, shape = 16, alpha = 0.6), dpi = 600) + scale_colour_manual(values = c(np = paper_col("dcv_em"), ser = paper_col("dcv_em_second"))) +
      annotate("text", x = mean(win), y = -NH_CORD_Y[1] / 1000 + 8, label = lab, size = pt_size(HOUSE_PT$text), family = "Helvetica", vjust = 0) +
      coord_equal(xlim = win, ylim = c(-NH_CORD_Y[2] / 1000, -NH_CORD_Y[1] / 1000 + 150), expand = FALSE, clip = "on") +
      theme_void() + theme(plot.margin = margin(1, 2, 1, 2))
    if (bar) p <- p + annotate("segment", x = win[2] - 100, xend = win[2], y = -NH_CORD_Y[2] / 1000 + 6, yend = -NH_CORD_Y[2] / 1000 + 6, linewidth = 0.6) +
      annotate("text", x = win[2], y = -NH_CORD_Y[2] / 1000 + 24, label = "100 μm", hjust = 1, vjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica")
    list(p = p, w = diff(win))
  }
  ts <- unlist(lapply(names(NH_TYPES), function(k) list(
    tile(k, NH_DORSAL, sub(" ", "\n", NH_TYPES[[k]]), FALSE),
    tile(k, NH_SIDE, if (k == names(NH_TYPES)[1]) "side view" else "", k == "EN27X010"))), recursive = FALSE)
  list(plot = wrap_plots(lapply(ts, `[[`, "p"), nrow = 1, widths = vapply(ts, `[[`, 0, "w")), n = table(distinct(co, cell_type, neuron)$cell_type), n_seg = table(co$cell_type), n_dcv = table(dcv$cell_type))
}

# ---- density ---------------------------------------------------------------------------------------------------------
panel_neurohemal_density <- function() {
  d <- .nh_read("neurohemal_compartments_banc.csv") %>% filter(cohort == "primary", compartment %in% c("neuropil", "rind", "neck", "surface")) %>%
    mutate(type = factor(NH_TYPES[cell_type], NH_TYPES), compartment = factor(compartment, c("neuropil", "rind", "neck", "surface")))
  m <- .nh_read("neurohemal_calibre_matched_banc.csv") %>%
    filter(cohort == "primary", radius == "r90", surface_cut == "3um", target == "surface", region == "all", ref == "neuropil") %>%
    mutate(type = factor(NH_TYPES[cell_type], NH_TYPES))
  lab <- m %>% group_by(type) %>% summarise(lab = sprintf("NP matched\n%.2f\u2013%.2f", min(oe), max(oe)), .groups = "drop")
  ser <- .nh_read("neurohemal_calls_banc.csv") %>% filter(cell_type == "DNg28", compartment %in% levels(d$compartment)) %>%
    group_by(root_id, cell_type, compartment) %>% summarise(ser_per_um = sum(call_ser) / sum(cable_um), .groups = "drop") %>%
    mutate(type = factor(NH_TYPES[cell_type], NH_TYPES), compartment = factor(compartment, levels(d$compartment)))
  p <- ggplot(d, aes(compartment, np_per_um, group = root_id)) +
    geom_line(colour = house_col("ref"), linewidth = 0.3) +
    geom_point(aes(size = share_cable, fill = compartment), shape = 21, colour = house_col("ink"), stroke = 0.3) +
    geom_line(data = ser, aes(y = ser_per_um), colour = paper_col("dcv_em_second"), linewidth = 0.3, linetype = 2) +
    geom_point(data = ser, aes(y = ser_per_um), colour = paper_col("dcv_em_second"), size = 1.1, shape = 17) +
    geom_text(data = lab, aes(x = ifelse(as.integer(type) == 1, 2.5, 2), y = 95, label = lab), inherit.aes = FALSE, size = pt_size(HOUSE_PT$text), family = "Helvetica", lineheight = 0.9, vjust = 1) +
    facet_grid(. ~ type, scales = "free_x", space = "free_x", labeller = labeller(type = function(x) sub(" .*", "", x))) +
    scale_y_log10(limits = c(0.03, 100), breaks = c(0.1, 1, 10), labels = c("0.1", "1", "10")) +
    annotation_logticks(sides = "l", linewidth = 0.25, short = unit(1.5, "pt"), mid = unit(2.2, "pt"), long = unit(3, "pt")) +
    scale_fill_manual(values = c(neuropil = house_col("mark"), rind = house_col("context"), neck = "white", surface = paper_col("dcv_em")), guide = "none") +
    scale_size_area(max_size = 4.2, breaks = c(0.1, 0.4, 0.8), labels = c("10%", "40%", "80%"), name = "share of cable") +
    labs(x = NULL, y = "DCVs per μm of cable", title = "NP-DCVs per μm of cable by where the cable runs") +
    theme_paper() + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), strip.text = element_text(face = "plain", size = HOUSE_PT$text / 0.625), panel.spacing.x = unit(6, "pt"),
                          plot.title = element_text(face = "plain"), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
  attr(p, "tab") <- d; attr(p, "matched") <- m
  p
}

# ---- EM fields -------------------------------------------------------------------------------------------------------
NH_FIELD_UM <- 5
panel_neurohemal_em <- function() {
  f <- .nh_read("em_fields_shown.csv"); NH_CALL <- c(np = paper_col("dcv_em"), ser = paper_col("dcv_em_second"))
  mk <- read_csv(file.path(NH_DIR, "em_fields_marks.csv.gz"), col_types = cols(group_id = "c"))
  gap <- 0.03; n <- nrow(f)
  p <- ggplot() + theme_void(base_family = "Helvetica")
  for (i in seq_len(n)) {
    x0 <- (i - 1) * (1 + gap)
    em <- png::readPNG(file.path(NH_DIR, "em_fields", paste0(f$site[i], "_em.png"))); if (length(dim(em)) == 3) em <- em[, , 1]
    hs <- png::readPNG(file.path(NH_DIR, "em_fields", paste0(f$site[i], "_host.png"))); if (length(dim(hs)) == 3) hs <- hs[, , 1]
    ov <- matrix("#00000000", nrow(hs), ncol(hs)); ov[hs > 0.5] <- grDevices::adjustcolor(grDevices::colorRampPalette(c(paper_col("banc"), "white"))(100)[46], 0.95)
    p <- p + annotation_raster(grDevices::as.raster(em), x0, x0 + 1, 0, 1, interpolate = TRUE) +
      annotation_raster(ov, x0, x0 + 1, 0, 1, interpolate = FALSE)
    q <- mk %>% filter(site == f$site[i], call %in% c("np", "ser")) %>% mutate(x = (x_um - f$crop_x0_um[i]) / NH_FIELD_UM, y = 1 - (y_um - f$crop_y0_um[i]) / NH_FIELD_UM) %>%
      group_by(group_id, call) %>% filter(all(x > 0 & x < 1 & y > 0 & y < 1)) %>% arrange(k, .by_group = TRUE) %>% ungroup() %>% mutate(x = x + x0)
    p <- p + geom_polygon(data = q, aes(x, y, group = group_id, colour = call, fill = call), linewidth = 0.3, show.legend = FALSE)
  }
  ext <- f %>% mutate(i = row_number(), x = (i - 1) * (1 + gap) + lab_x, y = lab_y) %>% filter(!is.na(lab_x))
  ss <- pt_size(HOUSE_PT$text)
  p <- p + scale_colour_manual(values = NH_CALL) + scale_fill_manual(values = c(np = grDevices::adjustcolor(NH_CALL[["np"]], 0.25), ser = grDevices::adjustcolor(NH_CALL[["ser"]], 0.5)))
  p + theme(plot.margin = margin(0, 0, 0, 0)) + geom_text(data = f %>% mutate(x = (row_number() - 1) * (1 + gap) + 0.5), aes(x, 1.02, label = title), size = ss, family = "Helvetica", vjust = 0, lineheight = 0.9) +
    geom_text(data = ext, aes(x, y, label = "outside"), size = ss, family = "Helvetica", colour = house_col("ink")) +
    annotate("rect", xmin = n + (n - 1) * gap - 0.04 - 1 / NH_FIELD_UM, xmax = n + (n - 1) * gap - 0.04, ymin = 0.035, ymax = 0.065, fill = "white", colour = "black", linewidth = 0.15) +
    coord_equal(xlim = c(0, n + (n - 1) * gap), ylim = c(0, 1.12), expand = FALSE) + labs(title = "EM at boutons of the three cell types")
}

build_neurohemal_panels <- function() {
  a <- panel_neurohemal_meshes()
  save_panel(a$plot, "cell_dcv_neurohemal_meshes_banc", w = .nh_w(14), h = 3.3, fig = "figure_3")
  write_stat_sidecar("figures/figure_3/links/cell_dcv_neurohemal_meshes_banc", "BANC v888 meshes of the neurohemal cohort over the cord", c(
    "Two tiles per type. Grey, the cord's tissue outline (bancr::banc.surf) and neuropil (banc_vnc_neuropil.surf); black, neuron meshes; amber, NP-DCVs; blue, DCVs called 5-HT (triage calls).",
    paste0("Neurons (segments): ", paste(sprintf("%s %d (%d)", names(a$n), as.integer(a$n), as.integer(a$n_seg[names(a$n)])), collapse = ", "),
           "; the right DNg28 neuron is two segments, pooled. DCVs drawn: ", paste(names(a$n_dcv), a$n_dcv, collapse = ", "), "."),
    "Views: dorsal (fly's left on the left, anterior up) and side (dorsal right, anterior up)."))
  p <- panel_neurohemal_density()
  save_panel(p, "cell_dcv_neurohemal_density_banc", w = .nh_w(9), h = 3.3, fig = "figure_3")
  neurohemal_stats()
  save_panel(panel_neurohemal_em(), "cell_dcv_neurohemal_em_banc", w = .nh_w(24), h = .nh_w(24) * 1.12 / (6 + 5 * 0.03) + 0.28, h_main = .nh_w(24) * 1.12 / (6 + 5 * 0.03), fig = "figure_3")
  e <- .nh_read("em_fields_sites.csv") %>% filter(site %in% .nh_read("em_fields_shown.csv")$site)
  write_stat_sidecar("figures/figure_3/links/cell_dcv_neurohemal_em_banc", "EM fields at boutons of DNg28, CAPA and FMRFa neurons (BANC)", c(
    sprintf("5 um fields, 4 nm EM; outline, the neuron's v888 segment with vesicle holes closed; amber, NP-DCVs; blue, DCVs called 5-HT (triage calls); white bar, 1 um. No fusion profile is marked."),
    sprintf("%s: root %s, section %d, bouton at x %d y %d z %d nm; detector instances in the host profile %d, assigned to the neuron %d, called NP %d, called 5-HT %d",
            e$site, e$root_id, e$section, e$x_nm, e$y_nm, e$z_nm, e$n_instances_in_host, e$n_dcv_in_host, e$n_np_in_host, e$n_ser_in_host)))
}

# ---- numbers -----------------------------------------------------------------------------------------------------------
#' Every number quoted about the neurohemal cohort, per neuron and per cell type (median, range over neurons, n, sides).
neurohemal_stats <- function() {
  sp <- .nh_read("neurohemal_cable_split_banc.csv"); cm <- .nh_read("neurohemal_compartments_banc.csv"); cal <- .nh_read("neurohemal_calibre_matched_banc.csv")
  pc <- .nh_read("neurohemal_pieces_banc.csv.gz")
  rg <- function(x, k = 2) { x <- x[is.finite(x)]; if (!length(x)) return("NA"); sprintf("%s (%s to %s)", signif(median(x), k), signif(min(x), k), signif(max(x), k)) }
  main <- cal %>% filter(radius == "r90", surface_cut == "3um", target == "surface", region == "all", ref == "neuropil")
  sens <- cal %>% filter(target == "surface", region == "all", ref == "neuropil")
  wide <- cm %>% filter(compartment %in% c("neuropil", "rind", "surface"))
  lines <- c("Cable split: skeleton cable outside the cell body (12 um); surface = outside the neuropil and within 3 um of the tissue surface; rind = outside",
             "the neuropil and deeper. NP-DCV = triage call. Values: median over neurons (range). Calibre-matched = observed / expected NP-DCVs on surface",
             "cable against the same neuron's neuropil cable of the same radius decile.", "")
  pc <- pc %>% left_join(.nh_read("neurohemal_cohort_banc.csv") %>% select(root_id, neuron), by = "root_id")
  dep <- pc %>% mutate(root_id = neuron) %>% filter(region == "cord", compartment %in% c("rind", "surface")) %>% group_by(root_id) %>%
    summarise(median_depth_um = matrixStats::weightedMedian(depth_um, len_um), within3 = sum(len_um[depth_um <= 3]) / sum(len_um), .groups = "drop")
  for (coh in c("primary", "secondary")) for (ct in unique(sp$cell_type[sp$cohort == coh])) {
    s <- sp %>% filter(cell_type == ct, cohort == coh); w <- wide %>% filter(root_id %in% s$root_id); g <- function(k, v) w[[v]][w$compartment == k]
    m <- main %>% filter(root_id %in% s$root_id); dd <- dep %>% filter(root_id %in% s$root_id)
    side <- table(ifelse(is.na(s$side), "unassigned", s$side))
    lines <- c(lines, sprintf("%s: n = %d neurons (%s)", ct, nrow(s), paste(names(side), side, collapse = ", ")),
      sprintf("  cable um: arbor %s, neuropil %s, rind %s, surface %s; surface share of arbor %s", rg(s$arbor_um, 3), rg(s$neuropil_um, 3), rg(s$rind_um, 3), rg(s$surface_um, 3), rg(s$surface_share)),
      sprintf("  surface cable in the cord um %s, of it on the dorsal side %s; in the brain %s", rg(s$surface_cord_um, 3), rg(s$surface_cord_dorsal_um, 3), rg(s$surface_brain_um, 3)),
      sprintf("  surface cable with no cell body between it and the exterior (5 um): share %s; with cell bodies beneath (10 um): share %s", rg(s$surface_no_soma_above_share), rg(s$surface_soma_below_share)),
      sprintf("  cord cable outside the neuropil: median depth under the tissue surface um %s; share within 3 um %s", rg(dd$median_depth_um), rg(dd$within3)),
      sprintf("  NP-DCVs: neuropil %s, rind %s, surface %s; share of arbor NP-DCVs on surface %s", rg(g("neuropil", "n_np"), 3), rg(g("rind", "n_np"), 3), rg(g("surface", "n_np"), 3), rg(g("surface", "share_np"))),
      sprintf("  NP-DCVs per um: neuropil %s, rind %s, surface %s; per um3 neuropil %s, surface %s", rg(g("neuropil", "np_per_um")), rg(g("rind", "np_per_um")), rg(g("surface", "np_per_um")), rg(g("neuropil", "np_per_um3")), rg(g("surface", "np_per_um3"))),
      sprintf("  calibre-matched surface / neuropil %s; above 1 in %d of %d neurons (surface cable used %s)", rg(m$oe), sum(m$oe > 1, na.rm = TRUE), sum(is.finite(m$oe)), rg(m$covered)),
      sprintf("    sensitivity, surface cut 2 um %s, 5 um %s; median-radius calibre %s", rg(sens$oe[sens$root_id %in% s$root_id & sens$surface_cut == "2um" & sens$radius == "r90"]),
              rg(sens$oe[sens$root_id %in% s$root_id & sens$surface_cut == "5um" & sens$radius == "r90"]), rg(sens$oe[sens$root_id %in% s$root_id & sens$surface_cut == "3um" & sens$radius == "r50"])),
      sprintf("  boutons per 100 um: neuropil %s, surface %s; NP-DCVs per bouton (neuron medians): neuropil %s, surface %s", rg(g("neuropil", "boutons_per_100um")), rg(g("surface", "boutons_per_100um")), rg(g("neuropil", "np_per_bouton")), rg(g("surface", "np_per_bouton"))),
      sprintf("  packets (calibre null): share of NP-DCVs in packets neuropil %s, surface %s; packets per 100 um neuropil %s, surface %s", rg(g("neuropil", "packet_share_cal")), rg(g("surface", "packet_share_cal")), rg(g("neuropil", "packets_per_100um_cal")), rg(g("surface", "packets_per_100um_cal"))),
      sprintf("  detected presynaptic sites: neuropil %s, surface %s; per um neuropil %s, surface %s", rg(g("neuropil", "n_presyn"), 3), rg(g("surface", "n_presyn"), 3), rg(g("neuropil", "presyn_per_um")), rg(g("surface", "presyn_per_um"))), "")
  }
  ca <- .nh_read("neurohemal_calls_banc.csv") %>% filter(cohort == "primary", compartment != "soma")
  ca <- ca %>% mutate(zone = ifelse(compartment %in% c("surface", "neck"), paste(compartment, region), compartment)) %>%
    group_by(cell_type, root_id, side, zone) %>%
    summarise(cable = sum(cable_um), dm = weighted.mean(dcv_to_presyn_um_median, n_dcv), dw = weighted.mean(dcv_within_1um_presyn, n_dcv),
              nm = weighted.mean(np_to_presyn_um_median, n_np, na.rm = TRUE), nw = weighted.mean(np_within_1um_presyn, n_np, na.rm = TRUE),
              across(c(n_presyn, n_dcv, n_np, call_nonnp, call_ser, call_oa), sum), .groups = "drop") %>% arrange(cell_type, root_id, zone)
  lines <- c(lines, "Triage calls per neuron and zone (neck = neck connective, cord and brain = region); distance to the neuron's nearest detected presynaptic site:",
    sprintf("  %s %s %s %s: cable %.0f um; DCVs %d (NP %d, non-NP %d, 5-HT %d, OA %d; 5-HT share %.2g); NP per um %.2g, 5-HT per um %.2g; presynaptic sites %d; DCV to presynapse um %.2g, within 1 um %.2g; NP-DCV %.2g, within 1 um %.2g",
      ca$cell_type, ca$root_id, ca$side, ca$zone, ca$cable, ca$n_dcv, ca$n_np, ca$call_nonnp, ca$call_ser, ca$call_oa, ca$call_ser / ca$n_dcv, ca$n_np / ca$cable, ca$call_ser / ca$cable, ca$n_presyn, ca$dm, ca$dw, ca$nm, ca$nw), "")
  nk <- pc %>% filter(region == "neck", root_id %in% c("720575941535103978", "720575941482057414")) %>% group_by(root_id) %>%
    summarise(md = matrixStats::weightedMedian(depth_um, len_um), w = sum(len_um[depth_um <= 3]) / sum(len_um), .groups = "drop")
  lines <- c(lines, sprintf("DNg28 neck cable %s: median depth under the tissue surface %.2g um, share within 3 um %.2g", nk$root_id, nk$md, nk$w),
             "DNg28 right is two segments (720575941482057414 sheath axon, 720575941442683050 cell body and brain arbor), closest mesh points 7.3 um apart; pooled as one neuron. n = 2 neurons, no test.", "")
  ex <- file.path(NH_DIR, "em_fields_sites.csv")
  if (file.exists(ex)) {
    e <- .nh_read("em_fields_sites.csv")
    lines <- c(lines, "EM fields: detector instances inside the host profile (holes closed), how many are assigned to the neuron, and the NP and 5-HT calls among those:",
               sprintf("  %s (%s, section %d): %d instances, %d assigned, %d NP, %d 5-HT", e$site, e$root_id, e$section, e$n_instances_in_host, e$n_dcv_in_host, e$n_np_in_host, e$n_ser_in_host))
  }
  write_stat_sidecar("figures/figure_3/links/cell_dcv_neurohemal_density_banc", "Neurohemal cohort (BANC v888): NP-DCVs in the neuropil, cell body rind and at the tissue surface",
    lines, table = wide %>% filter(cohort == "primary") %>% left_join(main %>% select(root_id, matched = oe), by = "root_id") %>%
      mutate(matched = ifelse(compartment == "surface", matched, NA)) %>%
      select(cell_type, root_id, side, compartment, cable_um, n_np, np_per_um, matched, n_boutons, np_per_bouton, packet_share_cal, n_presyn))
}
