########################################################################
#### Antennal lobe classes: where their somata and whole cells sit    ####
#### in the DCV distribution                                        ####
########################################################################
# Optional S12 panel (on no page). One row per antennal lobe class, one strip per
# measure, FAFB and BANC side by side: the median percentile of the class's neurons (bar = IQR) among every neuron of the
# dataset with that measure. Data: data/derived/al/al_pn_np_class_percentiles.csv (R/analysis/al_pn_np_percentile.R).
# Uniglomerular PN somata sit near the middle of the soma distribution, while their whole cells sit high.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_al_pn_np.R"); build_al_class_percentile_panel()
suppressMessages({ library(dplyr); library(ggplot2) })

build_al_class_percentile_panel <- function(stem = "soma_dcv_al_class_percentile_combined", slot_in = PAGE_W / 2,
                                            fig = "figure_3") {
  f <- "data/derived/al/al_pn_np_class_percentiles.csv"
  if (!file.exists(f)) stop("build_al_class_percentile_panel: ", f, " absent -- run R/analysis/al_pn_np_percentile.R")
  ML <- c(soma = "cell body NP-DCV density (rule)", cell = "whole-cell NP-DCVs")
  CLS <- c("uPN", "mPN", "LN", "CN")
  d <- readr::read_csv(f, show_col_types = FALSE) %>%
    dplyr::filter(measure %in% names(ML), class %in% CLS) %>%
    dplyr::mutate(measure = factor(ML[measure], levels = ML), class = factor(class, levels = rev(CLS)),
                  dataset = factor(dataset, levels = c("FAFB", "BANC")))
  stopifnot(nrow(d) == length(ML) * length(CLS) * 2, all(d$n_neurons >= 10))
  cols <- c(FAFB = paper_col("fafb"), BANC = paper_col("banc"))
  dg <- ggplot2::position_dodge(width = 0.55)
  p <- ggplot(d, aes(y = class, x = median_pct, colour = dataset)) +
    geom_vline(xintercept = 50, linetype = "22", colour = house_col("ref"), linewidth = .pu(0.3) / ggplot2::.pt) +
    geom_errorbar(aes(xmin = q25_pct, xmax = q75_pct), width = 0, orientation = "y", position = dg, linewidth = 0.5) +
    geom_point(position = dg, size = 1.6) +
    facet_wrap(~measure, nrow = 1) +
    scale_colour_manual(values = cols, name = "dataset") +
    scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = ggplot2::expansion(add = 3)) +
    labs(x = "percentile among all neurons", y = NULL,
         title = "Uniglomerular PN cell bodies sit mid-distribution; their whole cells sit high",
         subtitle = paste("Median percentile of each antennal lobe class's neurons (bar, IQR) among every neuron of the",
                          "dataset with that measure. uPN/mPN, uni-/multiglomerular projection neurons; LN, local;",
                          "CN, centrifugal. Cell body: NP-DCV density, the measure the DCV-rich rule cuts; whole cell: NP-DCVs per \u00b5m of cable.",
                          "Dashed line, 50th percentile.")) +
    theme_house(legend = "bottom") +
    theme(panel.spacing.x = grid::unit(.pu(14), "pt"), plot.margin = ggplot2::margin(4, 18, 4, 4))
  w <- house_w(slot_in); h <- 2.3 / 0.625
  save_panel(p, stem, w = w, h = h, fig = fig)
  invisible(p)
}
