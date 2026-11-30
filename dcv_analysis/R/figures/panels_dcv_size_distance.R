# Figure S11 (c): DCV size against geodesic distance from the soma, per NP-DCV kind -- FAFB whole-cell cohort.
#
# ASB 2026-10-18: "in the methods, we can have a plot that shows DCV size against geodesic distance from soma,
# perhaps by NP DCV-kind?" -- the distance-resolved support for Figure 3(f) (DCV diameter by compartment).
# Data: data/derived/presynapse/size_by_soma_distance.csv.gz (O2 script o16_size_by_soma_distance.py; O2 request O16): one row per
# neuron x compartment x geodesic-distance bin x production A class (plus pooled "NP", "non_NP", "all" rows), with the
# median equiv_diam in 8 nm px. Same compartment and soma-distance definitions as O14 / O15 (soma = within 5 um of the
# SWC root, so it is bin 0-5 only).
# The per-row medians are QUANTISED (pixel areas), so each point is the MEAN over neurons of their per-row medians
# (O2's advice), over neurons with >= 3 detections in that compartment x bin x class; a point needs >= 20 neurons.
# Root ids are read AS TEXT.

SD_FILE <- "data/derived/presynapse/size_by_soma_distance.csv.gz"
SD_BINS <- c("0-5", "5-10", "10-25", "25-50", "50-100", "100-200", "200-400", ">400")
SD_MIN_DET <- 3
SD_MIN_NEURONS <- 20

dcv_size_distance <- function() {
  d <- readr::read_csv(SD_FILE, show_col_types = FALSE,
                       col_types = readr::cols(root_783 = "c", class_display_id = "c", .default = readr::col_guess()))
  stopifnot(all(c("compartment", "dist_bin", "class_display_id", "np_status", "n_det", "equiv_diam_px8_median") %in% names(d)))
  d <- d[d$n_det >= SD_MIN_DET & d$dist_bin %in% SD_BINS, ]
  # trunk = primary neurite + linker, as Figure 3(f); the soma bin is the shared starting point of every facet
  d$part <- ifelse(d$compartment %in% c("primary_neurite", "linker"), "trunk", d$compartment)
  d <- d[d$part %in% c("soma", "trunk", "dendrite", "axon"), ]
  d$nm <- 8 * d$equiv_diam_px8_median
  d$group <- ifelse(d$class_display_id == "NP", "all NP kinds",
             ifelse(d$class_display_id == "non_NP", "non-NP",
             ifelse(d$np_status == "NP" & !d$class_display_id %in% c("all", "NP", "non_NP"), paste0("kind ", d$class_display_id), NA)))
  d <- d[!is.na(d$group), ]
  a <- stats::aggregate(nm ~ part + dist_bin + group, d, function(v) c(mean = mean(v), n = length(v)))
  a <- data.frame(a[, c("part", "dist_bin", "group")], mean_nm = a$nm[, "mean"], n_neurons = a$nm[, "n"])
  a <- a[a$n_neurons >= SD_MIN_NEURONS, ]
  # the soma point opens each compartment's facet
  soma <- a[a$part == "soma", ]
  a <- rbind(a[a$part != "soma", ], do.call(rbind, lapply(c("trunk", "dendrite", "axon"), function(p) transform(soma, part = p))))
  a$part <- factor(a$part, levels = c("trunk", "dendrite", "axon"))
  a$x <- match(a$dist_bin, SD_BINS)
  a$kind <- grepl("^kind ", a$group)
  a
}

panel_dcv_size_distance <- function(a) {
  # Facets side by side so the decline reads across, and NP-DCVs only.
  # DENSITY is NOT drawn: the O16 table has no cable length per compartment x distance bin, so a per-um density
  # cannot be formed from it; it needs O2 script o16_size_by_soma_distance.py to write cable length per bin.
  cols <- c(trunk = unname(paper_col("linker")), dendrite = unname(paper_col("dendrite")), axon = unname(paper_col("axon")))
  pooled <- a[!a$kind & a$group == "all NP kinds", ]
  # TICKS AT THE BIN EDGES, horizontal (S12 aesthetic review 2026-11-04): the old rotated bin names labelled only three of
  # eight bins ("soma", "25-50", ">400"). Each point sits at its bin's centre (x = 1..8); the edges 0, 5, 10, 25, 50, 100,
  # 200, 400 um sit between them (x = 0.5..7.5), every edge ticked, every second labelled -- true distances, no ranges.
  edge_x <- seq(0.5, 7.5, 1)
  edge_lab <- c("0", "", "10", "", "50", "", "200", "")
  ggplot2::ggplot() +
    # each kind in its compartment's colour, faint: flat gray lines read as gridlines (review S12c, 2026-11-04)
    ggplot2::geom_line(data = a[a$kind, ], ggplot2::aes(x, mean_nm, group = group, colour = part, linetype = "each NP kind"),
                       linewidth = 0.25, alpha = 0.35) +
    ggplot2::geom_line(data = pooled, ggplot2::aes(x, mean_nm, colour = part, linetype = "all NP kinds"), linewidth = 0.8) +
    ggplot2::geom_point(data = pooled, ggplot2::aes(x, mean_nm, colour = part), size = 0.9) +
    ggplot2::facet_wrap(~ part, nrow = 1) +
    ggplot2::scale_colour_manual(values = cols, guide = "none") +
    ggplot2::scale_linetype_manual(values = c(`all NP kinds` = "solid", `each NP kind` = "solid"),
                                   breaks = c("all NP kinds", "each NP kind"), name = NULL,
                                   # S12 aesthetic review (ASB 2026-11-11): the key says "placement class" (ASB 2026-11-30), the words (c) uses for the same
                                   # display ids. The thin lines are not named one by one. O16 was re-run on the 2026-11-09 calls
                                   # (O2 job ba2af6fd, 2026-11-13: non-NP display ids 10, 11, 12, as in c), so the classes here
                                   # are c's.
                                   labels = c("all placement classes", "each placement class"),
                                   guide = guide_house_keys(nrow = 1, override.aes = list(
                                     colour = c(house_col("ink"), house_col("ink")),
                                     linewidth = c(0.8, 0.3), alpha = c(1, 0.35)))) +
    ggplot2::scale_y_continuous(breaks = c(50, 75, 100)) +
    ggplot2::scale_x_continuous(breaks = edge_x, labels = edge_lab, limits = c(0.5, 8.5), expand = ggplot2::expansion(0)) +
    ggplot2::labs(x = "distance from soma (µm)", y = "DCV diameter (nm)") +   # NP-DCV in titles (ASB 2026-11-09)
    theme_house() + ggplot2::theme(legend.location = "plot") +   # key from the panel's left edge: one line at 8.75/28
    # facet titles plain, not bold (S12 review 2026-11-04; bold is for panel letters and DCV-rich names)
    ggplot2::theme(strip.text = ggplot2::element_text(face = "plain"),
                   panel.spacing.x = grid::unit(0.12, "in"), plot.margin = ggplot2::margin(8, 6, 4, 4))
}

build_fig3_dcv_size_distance <- function(w = (PAGE_W / 3 - 8 / 72) / 0.625, h = 2.24 / 0.625) {   # S11(c), row 1 in thirds (ASB); 2.24 drawn puts its x axis level with (a)/(b)'s
  a <- dcv_size_distance()
  save_panel(panel_dcv_size_distance(a), "cell_dcv_size_distance_fafb", w, h, fig = "figure_3", h_main = h, axis_one_line = TRUE)
  pooled <- a[!a$kind, ]
  pooled <- pooled[order(pooled$group, pooled$part, pooled$x), ]
  utils::write.csv(a[order(a$group, a$part, a$x), c("part", "dist_bin", "group", "mean_nm", "n_neurons")],
                   "data/derived/fig3_dcv_size_distance_summary.csv", row.names = FALSE)
  first_last <- do.call(rbind, lapply(split(pooled, list(pooled$group, pooled$part), drop = TRUE), function(g)
    data.frame(group = g$group[1], part = g$part[1], soma = g$mean_nm[g$x == 1], far = g$mean_nm[which.max(g$x)],
               far_bin = g$dist_bin[which.max(g$x)], n_far = g$n_neurons[which.max(g$x)])))
  write_stat_sidecar(file.path("figures", "figure_3", "links", "cell_dcv_size_distance_fafb"),
    "NP-DCVs only (is_np, cut033) -- NP-DCV diameter against geodesic distance from the soma, per NP-DCV kind (FAFB whole-cell cohort)",
    c(sprintf("%-13s %-8s soma %.1f nm -> %.1f nm at %s um (%d neurons)", first_last$group, first_last$part,
              first_last$soma, first_last$far, first_last$far_bin, first_last$n_far),
      sprintf("Points: mean over neurons of each neuron's median diameter in that compartment x bin x class (>= %d detections); drawn where >= %d neurons.",
              SD_MIN_DET, SD_MIN_NEURONS),
      "Medians are quantised (pixel areas), hence means of medians. Diameter = 8 x equiv_diam (8 nm px). Trunk = primary neurite + linker.",
      sprintf("Thin, faint, each NP kind in its compartment colour (%d drawn); bold, all NP kinds pooled. Non-NP is not drawn (NP-DCVs only, ASB 2026-11-03).", length(unique(a$group[a$kind]))),
      "producer: R/figures/panels_dcv_size_distance.R; data: data/derived/presynapse/size_by_soma_distance.csv.gz (O2 script o16_size_by_soma_distance.py)"))
  invisible(a)
}
