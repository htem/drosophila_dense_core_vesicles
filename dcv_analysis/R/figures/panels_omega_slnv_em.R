########################################################################
# #### S11, s-LNv fusion EM (cell_dcv_s12v3_omega_em_fafb):            ####
# #### candidate contact sheet and site table; the panel is not built   ####
########################################################################
# Aim: show an omega site (a vesicle fusing with the s-LNv membrane) as the EM cutout of Figure S12e.
#
# What this writes (exploratory; on no page)
#   figures/exploratory/presyn_exemplars/links/cell_dcv_s12v3_omega_em_contact_fafb    every annotated omega site, FAFB v14 4 nm EM
#       at the annotation's own CATMAID coordinates (annotated section), 1.5 um field; orange = the matched s-LNv_b's own
#       membrane in that section (FlyWire v783 mesh sliced at the section and moved into v14); cyan cross = the
#       annotation point exactly (sheet x, y in 4 nm px). Ordered by distance from the annotation to that membrane.
#   data/derived/presyn_exemplars/omega_em/omega_em_centre_test.csv   per point: is it at the centre of the s-LNv profile? (below)
#   data/derived/presyn_exemplars/omega_em/omega_em_sites.csv   per omega / docked point: distance to the s-LNv membrane in the
#       annotated section (nm), inside the s-LNv profile (ray cast), and the same for sections -1 / +1.
# Why the panel (cell_dcv_s12v3_omega_em_fafb) is not built: an omega profile is a vesicle open to the plasma
#   membrane, so a pixel-accurate omega annotation must lie on the membrane. Here the median annotation sits 326 nm
#   from the s-LNv's own membrane (in-section), only 8 of 59 within 100 nm, and none of the 59 fields shows an omega
#   at the point (judged by eye on this sheet and on 3 um, +-1 section views). The coordinates are in the right space
#   (46 of 59 fall inside the s-LNv's own profile) but mark a place on the neuron, not the profile. Picking an omega
#   by eye elsewhere in the field would be a new annotation, not the annotators', so the panel is not built.
#
# Inputs
#   EM      data/cache/presyn_exemplars/omega_em3/<neuron>_<pic>_<kind>_dz<k>.png (gitignored): 3 um, 750 x 750 px at 4 nm, sections
#           -1..+1, precomputed://gs://neuroglancer-fafb-data/fafb_v14/fafb_v14_orig mip 0, read at (x*4, y*4, z*40) nm,
#           no transform (O2 script f3r_main_omega_em_outline.py, O2 job 6f0fd8e4); the 2 um, +-2 section set of
#           O2 script f3r_main_fetch_omega_em.py (job fe2b3a7c) is in data/cache/presyn_exemplars/omega_em/.
#   outline data/derived/presyn_exemplars/omega_em/outlines/<tag>_outline_flywire_v1.csv (field px; mesh slice moved FlyWire ->
#           v14 with the services.itanna.io flywire_v1 field)
#   index   data/derived/presyn_exemplars/omega_em/omega_em3_index.csv
#
#   Rscript R/figures/panels_omega_slnv_em.R          (from the repo root)
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")

OE_EM  <- "data/cache/presyn_exemplars/omega_em3"
OE_DIR <- "data/derived/presyn_exemplars/omega_em"
OE_PX_NM <- 4
OE_TILE_UM <- 1.5
OE_FIG <- "exploratory/presyn_exemplars"

.oe_outline <- function(tag) {
  f <- file.path(OE_DIR, "outlines", paste0(tag, "_outline_flywire_v1.csv"))
  if (!file.exists(f)) return(NULL)
  utils::read.csv(f)
}
# exact distance from point p to a set of segments, and point-in-polygon by ray casting (the outline is a closed slice)
.oe_dist <- function(s, p) {
  ax <- s$x0; ay <- s$y0; bx <- s$x1; by <- s$y1
  vx <- bx - ax; vy <- by - ay; L2 <- pmax(vx^2 + vy^2, 1e-12)
  t <- pmin(1, pmax(0, ((p[1] - ax) * vx + (p[2] - ay) * vy) / L2))
  min(sqrt((ax + t * vx - p[1])^2 + (ay + t * vy - p[2])^2))
}
.oe_inside <- function(s, p) {
  cr <- (s$y0 > p[2]) != (s$y1 > p[2])
  xi <- s$x0[cr] + (p[2] - s$y0[cr]) * (s$x1[cr] - s$x0[cr]) / (s$y1[cr] - s$y0[cr])
  sum(xi > p[1]) %% 2 == 1
}

site_table <- function() {
  ix <- utils::read.csv(file.path(OE_DIR, "omega_em3_index.csv"), colClasses = c(root_783 = "character", neuron = "character"))
  n_px <- round(ix$field_um[1] * 1000 / OE_PX_NM)
  ctr <- c(n_px / 2, n_px / 2)
  ix$d_mem_nm <- NA_real_; ix$inside <- NA
  for (i in seq_len(nrow(ix))) {
    s <- .oe_outline(ix$tag[i]); if (is.null(s) || !nrow(s)) next
    ix$d_mem_nm[i] <- .oe_dist(s, ctr) * OE_PX_NM; ix$inside[i] <- .oe_inside(s, ctr)
  }
  w <- ix |> mutate(section = section - dz) |>        # the annotated section, so the three dz rows share one key
    select(neuron, root_783, pic_no, kind, quality, section, dz, d_mem_nm, inside) |>
    tidyr::pivot_wider(names_from = dz, values_from = c(d_mem_nm, inside), names_glue = "{.value}_dz{dz}")
  names(w) <- sub("dz-1$", "dzm1", sub("dz1$", "dzp1", names(w)))
  w <- w |> mutate(d_mem_min_nm = pmin(`d_mem_nm_dzm1`, `d_mem_nm_dz0`, `d_mem_nm_dzp1`, na.rm = TRUE)) |> arrange(kind, d_mem_nm_dz0)
  utils::write.csv(w, file.path(OE_DIR, "omega_em_sites.csv"), row.names = FALSE)
  w
}

contact_sheet <- function(w) {
  om <- w |> filter(kind == "omega") |> arrange(d_mem_nm_dz0)
  n_px <- 750; half <- round(OE_TILE_UM * 1000 / OE_PX_NM / 2); c0 <- n_px / 2
  tiles <- lapply(seq_len(nrow(om)), function(i) {
    r <- om[i, ]; tag <- sprintf("%s_%d_omega_dz+0", r$neuron, r$pic_no)
    img <- png::readPNG(file.path(OE_EM, paste0(tag, ".png")))
    if (length(dim(img)) == 3) img <- img[, , 1]
    sub <- img[(c0 - half + 1):(c0 + half), (c0 - half + 1):(c0 + half)]
    q <- stats::quantile(sub, c(0.01, 0.995)); sub[] <- pmin(1, pmax(0, (sub - q[1]) / (q[2] - q[1])))   # sub[] keeps the matrix dims
    ras <- grDevices::as.raster(sub)
    s <- .oe_outline(tag)
    g <- ggplot() + annotation_raster(ras, xmin = c0 - half, xmax = c0 + half, ymin = -(c0 + half), ymax = -(c0 - half))
    if (!is.null(s)) g <- g + geom_segment(data = s, aes(x = x0, y = -y0, xend = x1, yend = -y1), colour = paper_col("dcv_em"),
                                           linewidth = 0.25, alpha = 0.9)
    g + annotate("point", x = c0, y = -c0, shape = 3, size = 1.6, stroke = 0.5, colour = "#00B4FF") +
      annotate("label", x = c0 - half, y = -(c0 - half), hjust = 0, vjust = 1, label.size = 0, label.r = unit(0, "pt"),
               label.padding = unit(1, "pt"), fill = "black", colour = "white", size = pt_size(HOUSE_PT$dense), family = "Helvetica",
               label = sprintf("%s p%d %s  %d nm%s", r$neuron, r$pic_no, r$quality, round(r$d_mem_nm_dz0),
                               ifelse(isTRUE(r$inside_dz0), "", " out"))) +
      coord_equal(xlim = c(c0 - half, c0 + half), ylim = c(-(c0 + half), -(c0 - half)), expand = FALSE) + theme_void()
  })
  p <- wrap_plots(tiles, ncol = 8) + plot_annotation(
    title = "s-LNv fusion (omega) annotations in the FAFB v14 EM: the points do not land on fusion profiles",
    subtitle = paste("All 59 omega points of the 7 annotated s-LNv (McKim / Zandawala, Hofbauer et al. 2024), FAFB v14",
      "(fafb_v14_orig, 4 nm) at the sheet's own CATMAID coordinates, annotated section, 1.5 um field, no transform. Cyan cross:",
      "the annotation point. Orange: the matched neuron's own membrane in that section (FlyWire v783 mesh slice moved into v14).",
      "Label: neuron, picture number, quality, distance from the point to that membrane ('out' = point outside the profile).",
      "Ordered by that distance."),
    theme = theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold", family = "Helvetica"),
                  plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text), family = "Helvetica")))
  stem <- "cell_dcv_s12v3_omega_em_contact_fafb"
  save_panel(p, stem, 8 * 1.05 / 0.625, 8 * 1.05 / 0.625 + 0.9, fig = OE_FIG, h_main = 8 * 1.05 / 0.625)
  o <- w |> filter(kind == "omega"); d <- w |> filter(kind == "docked")
  writeLines(c(paste("Date:", Sys.Date()), "Producer: R/figures/panels_omega_slnv_em.R",
    "Source: data/derived/presyn_exemplars/omega_em/omega_em_sites.csv (from the O2 fields of O2 script f3r_main_omega_em_outline.py, job 6f0fd8e4).",
    sprintf("omega points: %d; distance to the s-LNv membrane in the annotated section, median %.0f nm [IQR %.0f-%.0f]; within 50 nm %d, within 100 nm %d; inside the s-LNv profile %d",
            nrow(o), median(o$d_mem_nm_dz0, na.rm = TRUE), quantile(o$d_mem_nm_dz0, .25, na.rm = TRUE), quantile(o$d_mem_nm_dz0, .75, na.rm = TRUE),
            sum(o$d_mem_nm_dz0 <= 50, na.rm = TRUE), sum(o$d_mem_nm_dz0 <= 100, na.rm = TRUE), sum(o$inside_dz0, na.rm = TRUE)),
    sprintf("omega, nearest of sections -1/0/+1: median %.0f nm; within 100 nm %d", median(o$d_mem_min_nm, na.rm = TRUE), sum(o$d_mem_min_nm <= 100, na.rm = TRUE)),
    sprintf("docked points (neuron 2006): %d; median %.0f nm; inside %d", nrow(d), median(d$d_mem_nm_dz0, na.rm = TRUE), sum(d$inside_dz0, na.rm = TRUE)),
    "By eye (this sheet; 3 um and +-1 section views in the report): no field shows a vesicle open to the plasma membrane at the annotation point."),
    file.path("figures", OE_FIG, "links", paste0(stem, "_stats.txt")))
  invisible(p)
}

# The centre test: is the annotation where the vesicle is, or at the centre of the neurite profile (where a CATMAID
# treenode, and so a tag on it, sits)? Per point, annotated section: the s-LNv region holding the point (grid at 4 px
# inside the mesh slice by ray-cast parity, then the 4-connected component holding the field centre); profiles touching
# the field edge are not closed and are skipped. q = share of the region's grid cells nearer its centroid than the point
# (uniform placement: q ~ U(0, 1), so P(q < 0.25) = 0.25).
centre_test <- function() {
  ix <- utils::read.csv(file.path(OE_DIR, "omega_em3_index.csv"), colClasses = c(root_783 = "character", neuron = "character"))
  ix <- ix[ix$dz == 0, ]
  n_px <- round(ix$field_um[1] * 1000 / OE_PX_NM); st <- 4; g <- seq(st / 2, n_px, by = st); ng <- length(g)
  out <- lapply(seq_len(nrow(ix)), function(i) {
    s <- .oe_outline(ix$tag[i]); if (is.null(s) || !nrow(s)) return(NULL)
    ins <- matrix(FALSE, ng, ng)
    for (yy in seq_len(ng)) {                         # one ray-cast per grid row: crossings of the row's y
      y <- g[yy]; cr <- (s$y0 > y) != (s$y1 > y); if (!any(cr)) next
      xi <- sort(s$x0[cr] + (y - s$y0[cr]) * (s$x1[cr] - s$x0[cr]) / (s$y1[cr] - s$y0[cr]))
      ins[yy, ] <- findInterval(g, xi) %% 2 == 1
    }
    c0 <- c(which.min(abs(g - n_px / 2)), which.min(abs(g - n_px / 2)))
    if (!ins[c0[1], c0[2]]) return(data.frame(tag = ix$tag[i], kind = ix$kind[i], closed = NA, r_eq_nm = NA_real_, d_centroid_nm = NA_real_, q = NA_real_))
    lab <- matrix(FALSE, ng, ng); lab[c0[1], c0[2]] <- TRUE; front <- list(c0)
    while (length(front)) {                            # flood fill, 4-connected
      nxt <- list()
      for (q in front) for (d in list(c(1, 0), c(-1, 0), c(0, 1), c(0, -1))) {
        v <- q + d; if (any(v < 1) || any(v > ng)) next
        if (ins[v[1], v[2]] && !lab[v[1], v[2]]) { lab[v[1], v[2]] <- TRUE; nxt[[length(nxt) + 1]] <- v }
      }
      front <- nxt
    }
    closed <- !(any(lab[1, ]) || any(lab[ng, ]) || any(lab[, 1]) || any(lab[, ng]))
    w <- which(lab, arr.ind = TRUE); cy <- mean(g[w[, 1]]); cx <- mean(g[w[, 2]])
    dpt <- sqrt((n_px / 2 - cx)^2 + (n_px / 2 - cy)^2); dall <- sqrt((g[w[, 2]] - cx)^2 + (g[w[, 1]] - cy)^2)
    data.frame(tag = ix$tag[i], kind = ix$kind[i], closed = closed, r_eq_nm = sqrt(nrow(w) * st^2 / pi) * OE_PX_NM,
               d_centroid_nm = dpt * OE_PX_NM, q = mean(dall < dpt))
  })
  ct <- do.call(rbind, out); utils::write.csv(ct, file.path(OE_DIR, "omega_em_centre_test.csv"), row.names = FALSE)
  cc <- ct[!is.na(ct$closed) & ct$closed, ]
  lines <- vapply(split(cc, cc$kind), function(z) {
    k <- sum(z$q < 0.25); b <- stats::binom.test(k, nrow(z), 0.25)
    sprintf("%s: %d closed profiles; point in the central 25%% of the profile area %d (%.0f%%; uniform 25%%), binomial P = %.1g; median distance to centroid %.0f nm = %.2f profile radii (r_eq median %.0f nm)",
            z$kind[1], nrow(z), k, 100 * k / nrow(z), b$p.value, median(z$d_centroid_nm), median(z$d_centroid_nm / z$r_eq_nm), median(z$r_eq_nm))
  }, "")
  attr(ct, "lines") <- c(sprintf("Centre test (annotated section): %d omega and %d docked points; profile not closed in the field or point outside: %d",
                                 sum(ct$kind == "omega"), sum(ct$kind == "docked"), sum(is.na(ct$closed) | !ct$closed)), unname(lines))
  ct
}

if (sys.nframe() == 0) {
  w <- site_table()
  ct <- centre_test()
  contact_sheet(w)
  cat(attr(ct, "lines"), sep = "\n", file = file.path("figures", OE_FIG, "links", "cell_dcv_s12v3_omega_em_contact_fafb_stats.txt"), append = TRUE)
  cat(attr(ct, "lines"), sep = "\n")
  message("panels_omega_slnv_em: cell_dcv_s12v3_omega_em_fafb NOT built -- the annotations are not pixel-accurate")
}
