# ==== Figure S22 (h): are the large neuromodulation effects on the shortest sensory -> readout path? ====
# Tests whether modulation can redirect sensory-to-readout flow even when neither the DCV-rich modulator
# nor its direct targets lie on the shortest path.
# Input: data/derived/influence/neuromod_offpath_{summary,examples}.csv from python/influence/neuromod_offpath.py.
# Each effect (modulator m; partners P whose inputs are gained x1.34; channel k -> readout r) is
# classed on the model's silenced, thresholded graph as:
#   on-path modulator  a neuron of m is on the path;
#   on-path partner    m is not, a partner is (an edge into a partner is on the path: the gain rule);
#   off-path           neither.
# Facets: path = all fewest-hop paths, or the single strongest path (sum of -log W). Bars compare the
# top 10% of |effect| per experiment with the rest. Effect sizes: AL = |rank change| of k among 61
# channels; FAFB screen and BANC clusters = |change in k's share of the readout's drive|, pp.
# Called from R/figures/build_neuromodulation_panels.R, which saves figures/figure_7/links/f7op_offpath.* .

F6OP_SUMMARY <- "data/derived/influence/neuromod_offpath_summary.csv"
F6OP_EXAMPLES <- "data/derived/influence/neuromod_offpath_examples.csv"
F6OP_CLASSES <- c("ON-PATH-MODULATOR", "ON-PATH-PARTNER", "OFF-PATH")
F6OP_LABELS <- c("modulator on path", "partner on path", "off path")
F6OP_ARMS <- c(AL = "AL modulators\n(FAFB)", `FAFB screen` = "DCV-rich types\n(FAFB)",
               `BANC clusters` = "connectivity\ngroups (BANC)")   # strips: what was modulated, and in which dataset

# Read the summary table, gain knob only, top-10% vs rest rows; warns if an experiment is missing.
f7op_read <- function() {
  s <- read.csv(F6OP_SUMMARY, stringsAsFactors = FALSE, check.names = FALSE)
  s <- s[s$knob == "gain" & s$group %in% c("large (top 10%)", "other (below top 10%)"), ]
  miss <- setdiff(names(F6OP_ARMS), unique(s$arm))
  if (length(miss)) warning("f7op_read: summary lacks arm(s) ", paste(miss, collapse = ", "),
                            " -- the panel draws only the arms present")
  stopifnot(nrow(s) > 0)
  s
}

# Stacked bars of path class fractions (T = top 10%, R = rest), faceted path definition x experiment.
# Returns the ggplot; saving is left to the caller.
build_f7op_offpath <- function() {
  s <- f7op_read()
  rows <- list()
  for (pdef in c("hop", "strong")) for (cl in F6OP_CLASSES) {
    rows[[length(rows) + 1]] <- data.frame(arm = s$arm, group = s$group, n = s$n,
                                           def = c(hop = "fewest hops", strong = "strongest")[[pdef]],
                                           class = cl, frac = s[[paste0(pdef, "_", cl)]])
  }
  d <- do.call(rbind, rows)
  d$arm <- factor(F6OP_ARMS[d$arm], levels = unname(F6OP_ARMS))
  d$group <- factor(ifelse(grepl("^large", d$group), "T", "R"), levels = c("T", "R"))   # T = top 10% of |effect|, R = the rest
  d$class <- factor(d$class, levels = F6OP_CLASSES)
  d$def <- factor(d$def, levels = c("fewest hops", "strongest"))
  cols <- c(`ON-PATH-MODULATOR` = paper_col("path_on_modulator"),
            `ON-PATH-PARTNER` = paper_col("path_on_partner"),
            `OFF-PATH` = paper_col("path_off"))
  # house_bar() owns sizes, widths and legend layout; this sets data, facets, colours and labels.
  house_bar(d, group, frac, fill = class, horizontal = FALSE, width = 0.8) +
    ggplot2::facet_grid(def ~ arm) +
    # three keys do not fit one line of a 4/12 slot at 6 pt: two lines, the house maximum
    ggplot2::scale_fill_manual(values = cols, labels = F6OP_LABELS, name = NULL, guide = guide_house_keys(nrow = 2)) +
    ggplot2::scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1"), expand = c(0, 0)) +
    ggplot2::labs(x = "top 10% (T) vs rest (R)", y = "fraction of effects") +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "plain"),   # plain: no bold titles on plots
                   strip.text.y = ggplot2::element_text(angle = -90, hjust = 0.5, face = "plain"),
                   panel.spacing.x = grid::unit(.pu(4), "pt"), panel.spacing.y = grid::unit(.pu(7), "pt"))
}

# Write the stats sidecar: off-path fractions per experiment and the worked AL examples.
f7op_sidecar <- function() {
  s <- read.csv(F6OP_SUMMARY, stringsAsFactors = FALSE, check.names = FALSE)
  e <- if (file.exists(F6OP_EXAMPLES)) read.csv(F6OP_EXAMPLES, stringsAsFactors = FALSE) else NULL
  g <- s[s$group %in% c("large (top 10%)", "other (below top 10%)", "large (paper: >= 3 ranks)", "all"), ]
  pc <- function(x) sprintf("%.0f%%", 100 * x)
  lines <- c(
    "Producer python/influence/neuromod_offpath.py; tables data/derived/neuromod_offpath_{al,screen,banc,summary,examples}.csv.",
    "Graph = the model's operator (unsigned, >= 3 synapses, rho 0.852), other sensory channels deleted per channel.",
    "A partner is on a path when an edge INTO it is a path edge (the gain scales its inputs): a partner that is a readout neuron counts, a channel neuron in P does not.",
    "Top 10% = |effect| >= the experiment's 90th percentile (ties included). Gain x1.3416 throughout.",
    "Efferent rule: efferent neurons are never modulators; wholly efferent FAFB screen types are dropped and BANC clusters keep only non-efferent members (counts in the f7sd and f7ce sidecars). The AL arm has no efferent modulator.",
    "", "OFF-PATH fraction, fewest-hop set / strongest single path / strongest within 1%:",
    sprintf("  %-14s %-6s %-26s n=%5d  %s / %s / %s   (median off-path share of the CHANGE, per-neuron: hop %s, strong %s)",
            g$arm, g$knob, g$group, g$n, pc(g[["hop_OFF-PATH"]]), pc(g[["strong_OFF-PATH"]]), pc(g[["strong_tie_OFF-PATH"]]),
            ifelse(is.na(g$median_off_change_hop), "-", pc(g$median_off_change_hop)),
            ifelse(is.na(g$median_off_change_strong), "-", pc(g$median_off_change_strong))))
  if (!is.null(e)) lines <- c(lines, "", "Worked examples (AL, gain x1.34, OFF-PATH under both definitions):",
    sprintf("  %s on %s -> %s: rank %d -> %d (%+d). Strongest path %s (weight %.3g); %d hop(s) on the shortest path set of %d neurons; shortest route through a partner %g hops; strongest route through a partner %s, %.0fx weaker.",
            e$manipulation, e$channel, e$readout, e$rank_base, e$rank_mod, e$delta_rank, e$best_path, e$best_path_weight,
            as.integer(e$d_hop), e$n_hop_nodes, e$shortest_hops_via_partner, e$strongest_route_via_partner, e$weight_ratio_best_over_via))
  write_stat_sidecar(file.path("figures", "figure_7", "links", "f7op_offpath"),
                     "Where the large neuromodulation effects sit relative to the shortest sensory -> readout path", lines)
}
