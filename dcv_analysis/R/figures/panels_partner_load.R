########################################################################
#### Figure 3(i) -- do a neuron's partners differ in DCV load?       ####
########################################################################
#
# Position is not an independent variable to be controlled for: position and cell-type
# connectivity are intimately linked. So no spatial null is used. Instead, within compartment
# (dendrite, axon) and between compartments, the question is whether there are cell-type
# partners connected to with high-load DCV synapses, or low-load ones, i.e. total load per
# connection normalised by synaptic count, only considering connections with >= 10 synapses to
# the cell type, and what that distribution looks like.
#
# WHAT IS DRAWN. Two rows, because the question has two halves:
#   (top)    the distribution he asked for -- one point per CONNECTION (a presynaptic
#            neuron, a partner cell type, one compartment, >= 10 synapses), scored as the
#            MEAN DCV load over that connection's synapses.
#   (bottom) which partner types sit high or low, as each connection's log2 against its
#            OWN presynaptic neuron's median partner. That within-neuron referencing is
#            what makes the two rows different questions: the top row is absolute load,
#            which a big DCV-rich neuron raises for all its partners at once; the bottom
#            row asks whether a partner is loaded more than its neuron's other partners.
#
# NO NULL IS DRAWN and none is needed: nothing here is permuted and no position enters the
# statistic. The one comparison the producer makes -- between-partner variance against the
# variance the connection's own synapse count would produce -- is a measurement-error
# check, not a spatial control, and it belongs in the sidecar rather than on the page.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_partner_load.R")
#   build_partner_load_panel()
suppressMessages({ library(dplyr); library(ggplot2); library(patchwork) })

# House colours and the no-gridlines theme (criterion 7). Defined here rather than
# borrowed from panels_within_neuron_placement.R so this file can be sourced alone.
CA <- paper_col("axon"); CD <- paper_col("dendrite")
CV <- paper_col("dcv");  CM <- paper_col("mid_grey")
CL <- paper_col("line_grey"); CK <- paper_col("dark_grey")
NOGRID <- theme(panel.grid = element_blank())

PL_CONN <- "data/fafb/fafb_783_partner_load_connections.csv"
PL_TYPE <- "data/fafb/fafb_783_partner_load_bytype.csv"
PL_JSON <- "data/fafb/fafb_783_partner_load_summary.json"
PL_LABEL_N <- 5   # how many types to name at each end of the bottom row

build_partner_load_panel <- function() {
  for (f in c(PL_CONN, PL_TYPE, PL_JSON))
    if (!file.exists(f))
      stop("partner-load panel: ", f, " is missing -- run\n",
           "  /opt/miniconda3/bin/python3 python/presynapse/partner_load_contrast.py")

  conn <- readr::read_csv(PL_CONN, show_col_types = FALSE, progress = FALSE,
                          col_types = readr::cols(pre = readr::col_character(),
                                                  .default = readr::col_guess()))
  byty <- readr::read_csv(PL_TYPE, show_col_types = FALSE, progress = FALSE)
  s    <- jsonlite::fromJSON(PL_JSON)
  # rule 17b: the producer drops efferent presynaptic neurons (their own presynapses are incomplete) and records the count
  if (is.null(s$efferent_excluded))
    stop("partner-load panel: ", PL_JSON, " has no `efferent_excluded` -- it predates the efferent rule; rerun ",
         "python/presynapse/partner_load_contrast.py")

  conn <- conn %>% mutate(compartment = factor(.data$compartment,
                                               levels = c("axon", "dendrite")))
  med <- conn %>% group_by(compartment) %>%
    summarise(m = median(.data$mean_load, na.rm = TRUE), .groups = "drop")

  sub <- sprintf(paste(
    "One CONNECTION is one presynaptic neuron, one partner cell type and one compartment, with at least %d synapses:",
    "%s connections over %s neurons and %s partner types. Its statistic is the MEAN DCV load (exp(-d/250 nm) summed",
    "over the neuron's own vesicles) across those synapses, i.e. total load normalized by synapse count. NOTHING IS",
    "PERMUTED AND NO POSITION ENTERS THE STATISTIC -- this replaces a spatial-null panel that answered a network",
    "question with a positional control. The effect is modest but exceeds its own measurement error: a neuron's",
    "partners span a median %.2f-fold (p90/p10) in the axon and %.2f-fold in the dendrite, and the between-partner",
    "variance beats what the connection's own synapse count would produce in %.0f%% of axons and %.0f%% of dendrites.",
    "Referenced to each presynaptic neuron's OWN median partner, %s partner types with >= 20 connections span",
    "%+.2f to %+.2f log2; the low end is a coherent group (%s: ellipsoid-body ring and compass neurons) and the high",
    "end is led by %s. Between compartments the contrast is nearly absent: over %s (neuron, partner type) pairs",
    "contacted in BOTH, the axon is only %.2f-fold heavier."),
    s$min_synapses_per_connection,
    format(s$n_connections, big.mark = ","), format(s$n_neurons, big.mark = ","),
    format(s$n_partner_types, big.mark = ","),
    s$fold_p90_p10_median$axon, s$fold_p90_p10_median$dendrite,
    100 * s$frac_var_ratio_above_1$axon, 100 * s$frac_var_ratio_above_1$dendrite,
    format(nrow(byty), big.mark = ","),
    s$bytype_log2_range[1], s$bytype_log2_range[2],
    paste(utils::head(s$bytype_lowest, 4), collapse = ", "),
    utils::tail(s$bytype_highest, 1), format(s$both_compartments_n_pairs, big.mark = ","),
    s$axon_over_dendrite_fold_median)

  # ONE PLOT, NOT TWO. The first version stacked this distribution over a per-type
  # ranking. It read acceptably as the draft asset and was UNREADABLE as `_main`:
  # this slot gives h_main = 2.6 in, drawn at 1.625 in, and two rows of axes in that
  # height overprinted every tick label and every type name. Opening the `_main` png
  # is what caught it -- the draft looked fine. The per-type ranking is a supplement
  # panel's worth of material, not half of this one; its numbers are in the sidecar
  # and in fafb_783_partner_load_bytype.csv, and the extremes are named above.
  lab <- sprintf("%s (median %.1f)", levels(conn$compartment), med$m)
  # HOUSE STYLE: each curve is named beside its own peak instead of in
  # a key under the panel -- axon just right of its median line, dendrite just left of its own, on
  # two lines so neither crosses a dashed median. The peak height is found on log10(load), the
  # scale the curve is drawn on, with the same `adjust`.
  .peak_y <- function(v) max(stats::density(log10(v[v > 0 & is.finite(v)]), adjust = 1.1)$y)
  pk <- data.frame(compartment = factor(levels(conn$compartment), levels = levels(conn$compartment)),
                   y = vapply(levels(conn$compartment), function(k)
                              .peak_y(conn$mean_load[conn$compartment == k]), 0))
  pk$x   <- med$m[match(pk$compartment, med$compartment)] *
            ifelse(pk$compartment == "axon", 1.45, 0.75)
  pk$hj  <- ifelse(pk$compartment == "axon", 0, 1)
  pk$vj  <- ifelse(pk$compartment == "axon", -0.1, 0.5)   # axon sits ABOVE its peak, clear of the curve
  pk$lab <- sprintf("%s\nmedian %.1f", pk$compartment, med$m[match(pk$compartment, med$compartment)])
  # HOUSE STYLE (2026-10-21): theme_house() and house_text(); the x axis starts where the densities do
  # (aesthetic review S12b: ~40% of the width was empty below 0.3)
  x_lo <- stats::quantile(conn$mean_load[conn$mean_load > 0 & is.finite(conn$mean_load)], 0.002, names = FALSE)
  p <- ggplot(conn, aes(.data$mean_load, colour = .data$compartment,
                        fill = .data$compartment)) + theme_house(legend = "none") +
    geom_density(alpha = 0.18, linewidth = 0.6, adjust = 1.1) +
    geom_vline(data = med, aes(xintercept = .data$m, colour = .data$compartment),
               linetype = "dashed", linewidth = 0.4, show.legend = FALSE) +
    house_text(data = pk, aes(.data$x, .data$y, label = .data$lab, colour = .data$compartment,
                              hjust = .data$hj, vjust = .data$vj), pt = HOUSE_PT$title, lineheight = 0.9,
               inherit.aes = FALSE, show.legend = FALSE) +
    scale_colour_manual(values = c(axon = CA, dendrite = CD), guide = "none") +
    scale_fill_manual(values = c(axon = CA, dendrite = CD), guide = "none") +
    scale_x_log10(labels = log_labels_house, expand = expansion(mult = c(0.02, 0.02))) +
    coord_cartesian(xlim = c(x_lo, max(conn$mean_load, na.rm = TRUE))) +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.26))) +   # head-room for the axon label
    # black, 0.3 (design review 2026-10-07): in CM at 0.25 the ticks vanished at print size.
    annotation_logticks(sides = "b", colour = "black", short = unit(1, "pt"),
                        mid = unit(1.8, "pt"), long = unit(2.6, "pt"),
                        linewidth = 0.3) +
    labs(title = "A neuron loads some partner cell types more than others",
         subtitle = sub,
         # S12 review 2026-11-04: "load" named with its unit -- exp(-d/250 nm)-weighted own DCVs, truncated at 3 um
         # (python/presynapse/compute_presynapse_dcv_load.py); "one point per connection" is legend material (criterion 1)
         x = "weighted DCVs per synapse",   # 26 characters fit one line here; the 3 um / 250 nm weighting is in the legend
         y = "density (KDE)") +   # a kernel density over log10 load, not a quantity (S12 review 2026-11-04)
    NOGRID

  save_panel(p, "cell_dcv_partner_load_fafb", w = (PAGE_W / 3 - 8 / 72) / 0.625, h = 8.4,   # S12 row 1 in thirds, 2026-10-18 (ASB)
            
             fig = "figure_3", h_main = 3.30, axis_one_line = TRUE)   # 3.30: x axis level with (a) and (c) without growing S11 row 1

  # THE SIDECAR. Two things live here rather than on the page: the measurement-error
  # check (between-partner variance against what the connection's own synapse count
  # would produce), which is a diagnostic and not a result, and the full per-type
  # ranking, which the subtitle names only the ends of. The house rule is that the
  # assembler and numbers.R PARSE these lines rather than carrying literals.
  writeLines(c(
    "Does a neuron load some partner cell types more than others? (FAFB cell-DCV)",
    strrep("-", 74), "",
    paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "Producer: R/figures/panels_partner_load.R",
    "Source: data/fafb/fafb_783_partner_load_connections.csv, _bytype.csv, _summary.json",
    "  (python/presynapse/partner_load_contrast.py)", "",
    sprintf("Connections (>= %d synapses to the partner cell type): %s over %s neurons and %s partner types",
            s$min_synapses_per_connection, format(s$n_connections, big.mark = ","),
            format(s$n_neurons, big.mark = ","), format(s$n_partner_types, big.mark = ",")),
    sprintf("Median mean-load per synapse: axon %.3f, dendrite %.3f",
            s$mean_load_250_by_compartment$axon, s$mean_load_250_by_compartment$dendrite),
    sprintf("Efferent rule (ASB 2026-11-19; python/common/presyn_flow_rule.py): excluded FAFB %d neurons, %d types (%s). %s",
            s$efferent_excluded$n_neurons, s$efferent_excluded$n_types,
            paste(s$efferent_excluded$types, collapse = ", "),
            "Efferent neurons (motor, neurosecretory, other efferent) are excluded: their axons leave the dataset, so their own presynapses are incomplete."),
    "",
    "NO SPATIAL NULL. Nothing is permuted and no position enters the statistic. This panel",
    "replaces cell_dcv_load_structure_fafb, which scored each grouping against a null that",
    "permuted the partner label within spatial blocks of presynapses -- a positional control",
    "on a network question, which ASB rejected on 2026-09-21.",
    "",
    sprintf("Within-neuron spread across partner types (p90/p10): axon median %.3f-fold (n = %d), dendrite %.3f-fold (n = %d)",
            s$fold_p90_p10_median$axon, s$n_neurons_scored_for_spread$axon,
            s$fold_p90_p10_median$dendrite, s$n_neurons_scored_for_spread$dendrite),
    "",
    "MEASUREMENT-ERROR CHECK (not a spatial control): each neuron's observed between-partner",
    "variance against the variance its own synapse counts would produce, mean of var_i/n_i.",
    sprintf("  variance ratio, median: axon %.3f, dendrite %.3f",
            s$var_ratio_median$axon, s$var_ratio_median$dendrite),
    sprintf("  share of neurons with ratio > 1: axon %.1f%%, dendrite %.1f%%",
            100 * s$frac_var_ratio_above_1$axon, 100 * s$frac_var_ratio_above_1$dendrite),
    "",
    sprintf("Between compartments: over %s (neuron, partner type) pairs contacted in BOTH at n >= %d,",
            format(s$both_compartments_n_pairs, big.mark = ","), s$min_synapses_per_connection),
    sprintf("  median log2 axon/dendrite %+.4f (%.3f-fold), axon heavier in %.1f%% of pairs",
            s$axon_over_dendrite_log2_median, s$axon_over_dendrite_fold_median,
            100 * s$frac_axon_heavier),
    "",
    sprintf("Partner types with >= 20 connections: %s, spanning %+.3f to %+.3f log2 against the",
            format(nrow(byty), big.mark = ","), s$bytype_log2_range[1], s$bytype_log2_range[2]),
    "  presynaptic neuron's own median partner.",
    paste("  lowest:", paste(s$bytype_lowest, collapse = ", ")),
    paste("  highest:", paste(s$bytype_highest, collapse = ", ")),
    "", strrep("-", 60),
    sprintf("FULL PER-TYPE RANKING (%d rows)", nrow(byty)), "",
    utils::capture.output(print(as.data.frame(byty), row.names = FALSE, digits = 4))),
    file.path("figures", "figure_3", "links", "cell_dcv_partner_load_fafb_stats.txt"))
  invisible(p)
}
