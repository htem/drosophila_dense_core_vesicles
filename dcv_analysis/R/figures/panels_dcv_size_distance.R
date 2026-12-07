# NP-DCV size against geodesic distance from the soma, by compartment -- FAFB whole-cell cohort.
#
# Data: data/derived/presynapse/size_by_soma_distance.csv.gz (O2 script o16_size_by_soma_distance.py): one row per
# neuron x compartment x geodesic-distance bin x appearance class x np_status (plus pooled "NP", "non_NP", "all" rows),
# with the median equiv_diam in 8 nm px. np_status is per DCV, the NP-DCV call of settings/np_dcv_source.csv; the class is
# an appearance grouping and holds NP-DCVs and other DCVs. Soma = within 5 um of the SWC root, so it is bin 0-5 only.
# The per-row medians are quantised (pixel areas), so each point is the mean over neurons of their per-row medians,
# over neurons with >= 3 detections in that compartment x bin x class; a point needs >= 20 neurons.
# Root ids are read as text.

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
  # pooled: every NP-DCV; "class <id>": the NP-DCVs of one appearance class
  d$group <- ifelse(d$class_display_id == "NP", "all NP-DCVs",
             ifelse(d$class_display_id == "non_NP", "non-NP",
             ifelse(d$np_status == "NP" & !d$class_display_id %in% c("all", "NP", "non_NP"), paste0("class ", d$class_display_id), NA)))
  d <- d[!is.na(d$group), ]
  a <- stats::aggregate(nm ~ part + dist_bin + group, d, function(v) c(mean = mean(v), n = length(v)))
  a <- data.frame(a[, c("part", "dist_bin", "group")], mean_nm = a$nm[, "mean"], n_neurons = a$nm[, "n"])
  a <- a[a$n_neurons >= SD_MIN_NEURONS, ]
  # the soma point opens each compartment's facet
  soma <- a[a$part == "soma", ]
  a <- rbind(a[a$part != "soma", ], do.call(rbind, lapply(c("trunk", "dendrite", "axon"), function(p) transform(soma, part = p))))
  a$part <- factor(a$part, levels = c("trunk", "dendrite", "axon"))
  a$x <- match(a$dist_bin, SD_BINS)
  a$kind <- grepl("^class ", a$group)
  a
}

panel_dcv_size_distance <- function(a) {
  # Facets side by side so the decline reads across, and NP-DCVs only.
  # Density is not drawn: the O16 table has no cable length per compartment x distance bin, so a per-um density
  # cannot be formed from it; it needs O2 script o16_size_by_soma_distance.py to write cable length per bin.
  cols <- c(trunk = unname(paper_col("linker")), dendrite = unname(paper_col("dendrite")), axon = unname(paper_col("axon")))
  pooled <- a[!a$kind & a$group == "all NP-DCVs", ]
  # Ticks at the bin edges, horizontal. Each point sits at its bin's centre (x = 1..8); the edges 0, 5, 10, 25, 50, 100,
  # 200, 400 um sit between them (x = 0.5..7.5), every edge ticked, every second labelled: true distances, no ranges.
  edge_x <- seq(0.5, 7.5, 1)
  edge_lab <- c("0", "", "10", "", "50", "", "200", "")
  ggplot2::ggplot() +
    # the NP-DCVs of each appearance class in the compartment's colour, faint: flat grey lines read as gridlines
    ggplot2::geom_line(data = a[a$kind, ], ggplot2::aes(x, mean_nm, group = group, colour = part, linetype = "by class"),
                       linewidth = 0.25, alpha = 0.35) +
    ggplot2::geom_line(data = pooled, ggplot2::aes(x, mean_nm, colour = part, linetype = "all NP-DCVs"), linewidth = 0.8) +
    ggplot2::geom_point(data = pooled, ggplot2::aes(x, mean_nm, colour = part), size = 0.9) +
    ggplot2::facet_wrap(~ part, nrow = 1) +
    ggplot2::scale_colour_manual(values = cols, guide = "none") +
    ggplot2::scale_linetype_manual(values = c(`all NP-DCVs` = "solid", `by class` = "solid"),
                                   breaks = c("all NP-DCVs", "by class"), name = NULL,
                                   # "placement class" is the page's word for these display ids. A class is an appearance
                                   # grouping; each thin line is the NP-DCVs of one class, not named one by one.
                                   labels = c("all NP-DCVs", "by placement class"),
                                   guide = guide_house_keys(nrow = 1, override.aes = list(
                                     colour = c(house_col("ink"), house_col("ink")),
                                     linewidth = c(0.8, 0.3), alpha = c(1, 0.35)))) +
    ggplot2::scale_y_continuous(breaks = c(50, 75, 100)) +
    ggplot2::scale_x_continuous(breaks = edge_x, labels = edge_lab, limits = c(0.5, 8.5), expand = ggplot2::expansion(0)) +
    ggplot2::labs(x = "distance from cell body (µm)", y = "NP-DCV diameter (nm)") +   ## NP-DCV in titles
    theme_house() + ggplot2::theme(legend.location = "plot") +   # key from the panel's left edge: one line at 8.75/28
    # facet titles plain, not bold (bold is for panel letters and DCV-rich names)
    ggplot2::theme(strip.text = ggplot2::element_text(face = "plain"),
                   panel.spacing.x = grid::unit(0.12, "in"), plot.margin = ggplot2::margin(8, 6, 4, 4))
}

build_fig3_dcv_size_distance <- function(w = (PAGE_W / 3 - 8 / 72) / 0.625, h = 2.24 / 0.625) {   # S11(c), row 1 in thirds; 2.24 drawn puts its x axis level with (a)/(b)'s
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
    "NP-DCV diameter against geodesic distance from the cell body, by compartment (FAFB whole-cell cohort)",
    c(sprintf("%-13s %-8s cell body %.1f nm -> %.1f nm at %s um (%d neurons)", first_last$group, first_last$part,
              first_last$soma, first_last$far, first_last$far_bin, first_last$n_far),
      sprintf("Points: mean over neurons of each neuron's median diameter in that compartment x bin x class (>= %d detections); drawn where >= %d neurons.",
              SD_MIN_DET, SD_MIN_NEURONS),
      "Medians are quantised (pixel areas), hence means of medians. Diameter = 8 x equiv_diam (8 nm px). Trunk = primary neurite + linker.",
      "NP-DCV = a DCV the triage network calls NP (per-DCV call, settings/np_dcv_source.csv). A placement class is an appearance grouping and holds NP-DCVs and other DCVs.",
      sprintf("Bold, all NP-DCVs pooled; thin, faint, the NP-DCVs of each placement class in its compartment color (%d drawn). Other DCVs (non-NP rows above) are not drawn.", length(unique(a$group[a$kind]))),
      "producer: R/figures/panels_dcv_size_distance.R; data: data/derived/presynapse/size_by_soma_distance.csv.gz (O2 script o16_size_by_soma_distance.py)"))
  invisible(a)
}
