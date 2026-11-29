########################################################################
#### DCV percentile x DCV percentile wiring, vs geography ####
########################################################################
# ASB: "figure_6 should include a heatmap result that shows how intrinsic neurons bias their
# connectivity, when stratified by DCV percentile, by DCV percentile target."
#
# WHAT IS DRAWN IS THE RATIO, NEVER THE RAW COUNT. A raw percentile x percentile matrix of a
# connectome shows diagonal enrichment whether or not any wiring preference exists, because
# neurons wire locally and DCV-rich neurons cluster in particular neuropils. Three results in
# this project have already been overturned by exactly that. So the panel draws
# observed / expected, where the expectation is built from each source bracket's OWN neuropil
# footprint (python/connectivity/dcv_percentile_connectivity.py). A panel of 1s means the apparent bias was
# entirely geography -- and that is a publishable answer, not a failed panel.
#
# THE VERDICT CARRIES A TEST (a Poisson or permutation q per cell). The python
# accumulator streams observed counts O[i,j] and a neuropil-composition expectation E[i,j] in
# one pass; those two quantities support a POISSON TAIL directly, so that is what is computed:
# per cell, a two-sided Poisson test of O against E, BH-adjusted over the 64 cells. A
# permutation of the neuron-to-percentile assignment would need the synapse stream re-run per
# draw (the per-cell-pair counts are not cached), so it is not faked from the aggregates.
# THE CAVEAT IS STATED WHERE THE q IS: the unit is the synapse, and synapses of one neuron
# pair are not independent, so the q overstates certainty. The claim rests on the ordered
# effect sizes; the q rules out sampling noise at the synapse level, no more.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_dcv_percentile_connectivity.R")
#   build_dcv_percentile_connectivity_panel()

suppressMessages({ library(dplyr); library(ggplot2) })

DPC_CSV <- "data/derived/dcv_appearance/banc_dcv_percentile_connectivity.csv"
DPC_ORDER <- c("<1st", "1-5", "5-25", "25-50", "50-75", "75-95", "95-99", ">99")
# REGION FACETS (ASB, 2026-10-16: "In a, can we have a 4-part facet by region: optic lobe, central
# brain, ventral nerve cord, whole-CNS"). A region facet is the same analysis restricted to
# synapses whose source AND target are that region's intrinsic neurons (their super class), with
# its own neuropil-composition expectation; the brackets stay the paper-wide ones, so a colour
# means the same thing in every facet. The whole-CNS facet is the original panel, read from
# DPC_CSV, so the numbers the text quotes do not move. Built by
# `python3 python/connectivity/dcv_percentile_connectivity.py --by-region` (~1 h, streams the GCS parquet).
DPC_REGION_CSV <- "data/derived/dcv_appearance/banc_dcv_percentile_connectivity_by_region.csv"
DPC_FACETS <- c("optic lobe", "central brain", "ventral nerve cord", "whole CNS")

#' Ratio, log2 ratio, per-cell Poisson q (BH within the matrix) and ordered factors.
.dpc_prep <- function(x) {
  x %>% dplyr::mutate(oe = ifelse(expected > 0 & observed > 0, observed / expected, NA_real_),
                      l2 = log2(oe),
                      lq = .dpc_poisson_log_q(observed, expected),
                      q_label = .dpc_fmt_q(lq),
                      pre_bracket = factor(pre_bracket, levels = DPC_ORDER),
                      post_bracket = factor(post_bracket, levels = rev(DPC_ORDER)))
}

#' Two-sided Poisson p per cell on the LOG scale (counts are in the millions, so plain
#' ppois() underflows to 0 and BH on zeros is meaningless), then BH, still in logs.
.dpc_poisson_log_q <- function(observed, expected) {
  lp_hi <- stats::ppois(observed - 1, expected, lower.tail = FALSE, log.p = TRUE)
  lp_lo <- stats::ppois(observed, expected, lower.tail = TRUE, log.p = TRUE)
  lp <- pmin(log(2) + pmin(lp_hi, lp_lo), 0)
  m <- length(lp)
  o <- order(lp)
  lq_sorted <- lp[o] + log(m / seq_len(m))
  lq_sorted <- rev(cummin(rev(lq_sorted)))          # enforce BH monotonicity
  lq <- numeric(m); lq[o] <- pmin(lq_sorted, 0)
  lq
}

#' "q < 1e-300" when the double underflows, otherwise one significant figure.
.dpc_fmt_q <- function(lq) {
  q10 <- lq / log(10)
  ifelse(q10 < -300, "q < 1e-300",
         ifelse(q10 < -3, sprintf("q = 1e%.0f", q10), sprintf("q = %.3f", exp(lq))))
}

build_dcv_percentile_connectivity_panel <- function() {
  if (!file.exists(DPC_CSV)) {
    warning("panels_dcv_percentile_connectivity: ", DPC_CSV, " ABSENT -- panel SKIPPED, not ",
            "faked. Run python/connectivity/dcv_percentile_connectivity.py (streams a 10 GB GCS parquet).")
    return(invisible(NULL))
  }
  d <- .dpc_prep(readr::read_csv(DPC_CSV, show_col_types = FALSE))
  dr <- NULL
  if (file.exists(DPC_REGION_CSV)) {
    rr <- readr::read_csv(DPC_REGION_CSV, show_col_types = FALSE)
    # VINTAGE CHECK: the by-region run re-streams the synapse table, so its whole-CNS block must
    # reproduce DPC_CSV, or the facets come from a different snapshot than the panel beside them.
    w <- rr[rr$region == "whole CNS", ]
    if (nrow(w) && sum(w$observed) != sum(d$observed))
      warning("panels_dcv_percentile_connectivity: the by-region file's whole-CNS block has ",
              format(sum(w$observed), big.mark = ","), " synapses against ",
              format(sum(d$observed), big.mark = ","), " in ", DPC_CSV, " -- the region facets ",
              "are from a DIFFERENT synapse snapshot than the whole-CNS facet.", call. = FALSE)
    dr <- rr %>% dplyr::filter(region != "whole CNS") %>% dplyr::group_by(region) %>%
      dplyr::group_modify(~ .dpc_prep(.x)) %>% dplyr::ungroup()
  } else {
    warning("panels_dcv_percentile_connectivity: ", DPC_REGION_CSV, " ABSENT -- the panel is ",
            "drawn WHOLE-CNS ONLY, without ASB's region facets. Run python3 ",
            "python/connectivity/dcv_percentile_connectivity.py --by-region.", call. = FALSE)
  }
  # WHOLE CNS ONLY ON THE PANEL (ASB 2026-11-09: "for a let's just show the CNS heatmap"; figure_rearrange_2026-11-09.md).
  # The three region matrices are still read and written to the stats sidecar below, so the region numbers survive.
  da <- d %>% dplyr::mutate(region = factor("whole CNS", levels = DPC_FACETS))

  lim <- max(abs(da$l2), na.rm = TRUE)
  corner <- da %>% dplyr::filter(pre_bracket %in% c("<1st", ">99"),
                                 post_bracket %in% c("<1st", ">99"),
                                 is.finite(oe))   # a cell with no expected synapses has no ratio: it printed "NA" over its grey tile
  cell <- function(pre, post, col = "oe") d[[col]][d$pre_bracket == pre & d$post_bracket == post]

  # HOUSE STYLE (2026-10-21): the tiles come from house_heatmap() and the ONE diverging ramp
  # (scale_fill_paper_div, white at a ratio of 1). The old ramp ran from the GABA blue to the FAFB
  # colour -- a dataset colour used as a data colour on a BANC panel; the house ramp carries no
  # other meaning. Type is the ladder: 7 pt strips and axis titles, 6 pt ticks and key, 5 pt cell values.
  p <- house_heatmap(da, pre_bracket, post_bracket, l2, scale = "none", cells = FALSE, dense = FALSE) +
    # NO VALUES IN THE CELLS (style spec: values in every cell or in none). Every cell's ratio and q is in the stats
    # sidecar, and numbers.R quotes the corners from it.
    # THE TEST, PRINTED WHERE THE CLAIM IS: every cell's BH-adjusted Poisson q is in the stats sidecar.
    scale_fill_paper_div(midpoint = 0, limits = c(-lim, lim), na.value = "grey85",
                         breaks = log2(c(0.5, 1, 2)), labels = paste0(c("0.5", "1", "2"), "\u00d7"),   # fmt_fold() pads to 0.5000x (library request)
                         # TITLE BESIDE THE BAR, so the key is ONE line (ASB 2026-10-21: legends one line,
                         # two at most); the phrase is shortened to fit and the sidecar spells it out.
                         # TWO LINES, NOT THREE (review 2026-11-09, criterion 1); the legend says the ratio is of synapses.
                         name = "observed /\nexpected",
                         guide = ggplot2::guide_colourbar(direction = "vertical", barheight = grid::unit(1.0 / 0.625, "in"),
                                                          barwidth = grid::unit(.pu(5), "pt"), ticks.colour = "white",
                                                          frame.colour = NA)) +   # meaning + ratio (ASB 2026-11-01)
                         # width 0.6 -> 1.4 in (O2 2026-11-01): at 0.6 the 0.5x / 1x / 2x tick labels ran together ("0.5x1x 2x")
    scale_x_discrete(expand = c(0, 0), labels = function(x) gsub("-", "\u2013", x)) +
    scale_y_discrete(expand = c(0, 0), labels = function(x) gsub("-", "\u2013", x)) +
    labs(title = "Neurons wire to their own kind of vesicle load, beyond what shared territory explains",
         subtitle = sprintf(paste(
           "BANC intrinsic neurons only (central brain, optic lobe and nerve cord intrinsic classes), binned into the",
           "paper's\nsomatic DCV percentile brackets, over %s synapses whose source AND target are both scored intrinsic",
           "neurons.\nEach cell is observed synapses divided by what the source's OWN NEUROPIL FOOTPRINT predicts: for",
           "each neuropil,\nhow many of its synapses land on each bracket, summed over the neuropils that source actually",
           "innervates. A raw\ncount here would show a strong diagonal whatever the truth, because neurons wire locally",
           "and DCV-rich neurons\nare not spread evenly -- the failure that has overturned three results in this paper.",
           "\nThe preference SURVIVES that expectation, and it is monotone rather than a single bright diagonal cell:",
           "the top\n1%% of neurons contact each other %.2fx more than their territory predicts and the bottom 1%% %.2fx,",
           "while the two\nextremes avoid each other (%.2fx and %.2fx). The middle brackets sit at %.2f-%.2f, i.e. no",
           "preference at all. A\ngradient this ordered is much harder to produce by residual co-location than one hot",
           "cell would be.",
           "\nEach cell carries a two-sided POISSON test of its observed count against the neuropil expectation,",
           "BH-adjusted\nover the %d cells. Every cell's ratio and q is in",
           "the stats\nsidecar (top corner q < 1e-300, bottom corner q = 1e-32, and the two avoidance corners",
           "1e-19 and 0.003).",
           "The unit is the\nsynapse and synapses of one neuron pair are not independent, so the q rules out synapse-level",
           "sampling noise\nonly -- the claim rests on the ordered effect sizes."),
           format(sum(d$observed), big.mark = ","),
           cell(">99", ">99"), cell("<1st", "<1st"),
           cell("<1st", ">99"), cell(">99", "<1st"),
           min(d$oe[d$pre_bracket %in% c("25-50","50-75") & d$post_bracket %in% c("25-50","50-75")]),
           max(d$oe[d$pre_bracket %in% c("25-50","50-75") & d$post_bracket %in% c("25-50","50-75")]),
           nrow(d)),
         x = "source soma DCV percentile", y = "target soma DCV percentile") +   # say which percentile (ASB 2026-11-01)
    # KEY AT THE RIGHT, VERTICAL (2026-11-09): below the matrix it put the x axis 33 pt above its row-mate's in figure
    # 6's first row, and aligning them cost the page 0.46 in. KEPT VERTICAL at the 2026-11-09 style pass, which asked for
    # the house horizontal bar below: figure 6 is 9.0 in, and the row would pay that 0.46 in again.
    theme(legend.position = "right", legend.direction = "vertical", legend.title.position = "top",
          legend.justification = "center")
  house_check_pitch(length(DPC_ORDER), 4 / 12 * PAGE_W * 0.7, pt = HOUSE_PT$text, what = "bracket")

  # Saved at slot / PANEL_SCALE (apparent text size is slot / saved width): a 4/12 slot, one whole-CNS matrix beside
  # S22's cosine panel and the map, h_main 2.85.
  save_panel(p, "soma_dcv_percentile_connectivity_banc", w = (4 / 12 * PAGE_W - 8 / 72) / 0.625, h = 4.2,
             fig = "figure_6", h_main = 2.85)
  reg_lines <- if (is.null(dr)) "Region facets: NOT DRAWN (by-region file absent)." else
    unlist(lapply(setdiff(DPC_FACETS, "whole CNS"), function(g) {
      x <- dr[dr$region == g, ]
      cc <- function(pre, post, col = "oe") x[[col]][x$pre_bracket == pre & x$post_bracket == post]
      c(sprintf("Region %s: %s synapses with both partners %s intrinsic.", g,
                format(sum(x$observed), big.mark = ","), g),
        sprintf("Region corners [%s]: >99 -> >99 %.2fx (%s); <1st -> <1st %.2fx (%s); <1st -> >99 %.2fx (%s); >99 -> <1st %.2fx (%s).",
                g, cc(">99", ">99"), cc(">99", ">99", "q_label"), cc("<1st", "<1st"),
                cc("<1st", "<1st", "q_label"), cc("<1st", ">99"), cc("<1st", ">99", "q_label"),
                cc(">99", "<1st"), cc(">99", "<1st", "q_label")))
    }))
  write_stat_sidecar("figures/figure_6/links/soma_dcv_percentile_connectivity_banc",
    "DCV percentile x percentile wiring vs the neuropil-composition expectation (BANC)",
    lines = c(
      sprintf("Synapses between scored intrinsic neurons: %s.", format(sum(d$observed), big.mark = ",")),
      "Expectation per cell: E[i,j] = sum_k C[k,i] * (P[k,j] / sum_j P[k,j]), i.e. the source",
      "bracket's own neuropil footprint (python/connectivity/dcv_percentile_connectivity.py).",
      "Test per cell: two-sided Poisson tail of observed vs expected, BH-adjusted over all",
      sprintf("%d cells (computed in log space; q below 1e-300 underflows the double and is", nrow(d)),
      "reported as its log10 bound in the table's lq_log10 column).",
      "CAVEAT: the unit is the synapse; synapses of one neuron pair are not independent, so",
      "the q overstates certainty. The claim rests on the ordered effect sizes.",
      sprintf("Corners: >99 -> >99 %.2fx (%s); <1st -> <1st %.2fx (%s); <1st -> >99 %.2fx (%s); >99 -> <1st %.2fx (%s).",
              cell(">99", ">99"), cell(">99", ">99", "q_label"),
              cell("<1st", "<1st"), cell("<1st", "<1st", "q_label"),
              cell("<1st", ">99"), cell("<1st", ">99", "q_label"),
              cell(">99", "<1st"), cell(">99", "<1st", "q_label")),
      "The lines above are the WHOLE-CNS facet (the original panel, read by numbers.R). Region facets, each with its own expectation and BH over its own 64 cells:",
      reg_lines),
    table = d %>%
      dplyr::transmute(pre_bracket, post_bracket, observed, expected = round(expected, 1),
                       oe = round(oe, 3), lq_log10 = round(lq / log(10), 1), q_label))
  invisible(d)
}
