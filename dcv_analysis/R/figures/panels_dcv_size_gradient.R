# Figure 3 (f): DCVs get smaller, and their core a smaller share, from soma to arbour -- within neuron, FAFB-CELL.
#
# Prior work (data/derived/LITERATURE_NOTES_DCV_2026-10-16.md):
#   Geffen & Ostberg 1969 J Physiol 204:583, cat splenic sympathetic neurones, Table 1: large granular vesicles
#     787 A in the soma (n 21) and 688 A in constricted axons (n 661), 87% of soma. (Their 443 A terminal vesicles
#     are small dense-core vesicles, a different organelle, so they are NOT drawn.)
#   Merighi 2018 Front Cell Neurosci 12:272, rat DRG, immunogold: terminal/soma LDCV diameter 68.9/105.8 nm
#     (unlabelled), 75.1/100.3 (single-labelled), 78.3/164.5 (double-labelled), 878 LDCVs.
# Ours: per neuron, the median of each compartment's whole-cell DCVs divided by the median of its perisomatic DCVs
# (data/derived/presynapse/fafb_783_appearance_by_compartment_nponly_per_neuron.csv; trunk = primary neurite + linker). Root ids are
# read AS TEXT: read as double, distinct 64-bit ids collide.
# NP KINDS ONLY: the table is python/presynapse/appearance_by_compartment.py DCV_NP_ONLY=1, which drops detections of the
# _fafbcell kinds the bottom-decile test calls non-NP. Against an every-kind table the gradient halves (dendrite
# 95.1% vs 90.6%, axon 92.2% vs 85.8%, trunk 97.5% vs 95.1% of perisomatic diameter) and keeps its direction -- so part
# of the every-kind gradient is error kinds that sit in the arbour, not NP vesicles shrinking.

GRAD_FILE <- "data/derived/presynapse/fafb_783_appearance_by_compartment_nponly_per_neuron.csv"
GRAD_LIT <- data.frame(
  metric = "DCV diameter",
  source = c("cat sympathetic axon (Geffen & Ostberg 1969)", rep("rat DRG terminal (Merighi 2018)", 3)),
  label = c("cat axon", "rat terminal", "rat terminal", "rat terminal"),
  pct = c(100 * 688 / 787, 100 * 68.91 / 105.8, 100 * 75.13 / 100.3, 100 * 78.26 / 164.5),
  stringsAsFactors = FALSE)

dcv_size_gradient <- function() {
  pn <- utils::read.csv(GRAD_FILE, stringsAsFactors = FALSE, colClasses = c(root_783 = "character"))
  stopifnot(!anyDuplicated(pn[, c("root_783", "cls")]))
  ps <- pn[pn$cls == "perisomatic", c("root_783", "equiv_diam", "core_frac")]
  names(ps)[2:3] <- c("d0", "c0")
  x <- merge(pn[pn$cls %in% c("trunk", "dendrite", "axon"), c("root_783", "cls", "equiv_diam", "core_frac")], ps, by = "root_783")
  long <- rbind(data.frame(root_783 = x$root_783, cls = x$cls, metric = "DCV diameter", pct = 100 * x$equiv_diam / x$d0,
                           diff = x$equiv_diam - x$d0),
                data.frame(root_783 = x$root_783, cls = x$cls, metric = "core fraction", pct = 100 * x$core_frac / x$c0,
                           diff = x$core_frac - x$c0))
  long$cls <- factor(long$cls, levels = c("trunk", "dendrite", "axon"))
  long$metric <- factor(long$metric, levels = c("DCV diameter", "core fraction"))
  long
}

# `metrics`: Figure 3(f) draws DCV diameter alone (ASB 2026-10-18: "Figure 3e has a lot of space ... squeeze in
# another panel ... report the DCV size result, promoting that up"); both metrics remain available for a supplement.
panel_dcv_size_gradient <- function(d, metrics = c("DCV diameter", "core fraction")) {
  one <- length(metrics) == 1L
  d <- d[d$metric %in% metrics, ]; d$metric <- droplevels(d$metric)
  cols <- c(trunk = unname(paper_col("linker")), dendrite = unname(paper_col("dendrite")), axon = unname(paper_col("axon")))
  med <- stats::aggregate(pct ~ cls + metric, d, stats::median)
  lit <- GRAD_LIT; lit$metric <- factor(lit$metric, levels = levels(d$metric)); lit$x <- 3.42
  # HOUSE STYLE: house_box() owns the box geometry and the theme; the builder adds the literature
  # points, the 100% reference and the colour roles.
  p <- house_box(d, cls, pct, fill = cls, legend = "inside") +
    ref_hline(100, "threshold") +
    ggplot2::geom_point(data = lit, ggplot2::aes(x = x, y = pct, shape = label), size = 1.5, stroke = 0.5, colour = house_col("ink"), inherit.aes = FALSE) +
    (if (!one) ggplot2::facet_wrap(~ metric, ncol = 1, scales = "free_y")) +
    ggplot2::scale_fill_manual(values = cols, guide = "none") +
    ggplot2::scale_shape_manual(values = c("cat axon" = 5, "rat terminal" = 2), name = NULL, guide = guide_house_keys(nrow = 2)) +
    # medians in the x labels (diameter / core fraction): in-box labels overprinted the boxes at a third-page width
    # ONE METRIC (Figure 3f): names only -- the box draws the median and the legend gives it; two-line labels
    # could not fit three compartments into the 6/28 slot, flat or angled (2026-10-18)
    ggplot2::scale_x_discrete(labels = function(k) vapply(k, function(z) if (one) z else sprintf("%s\n%.0f / %.0f%%", z,
      med$pct[med$cls == z & med$metric == "DCV diameter"], med$pct[med$cls == z & med$metric == "core fraction"]), ""),
      expand = ggplot2::expansion(add = c(0.6, 0.9))) +
    # the literature points sit outside the boxes' whisker range, so the whiskers show the full range, not the house crop
    ggplot2::coord_cartesian(ylim = NULL) +
    ggplot2::scale_y_continuous(labels = function(v) paste0(v, "%")) +
    # ONE METRIC: the metric is named in the y title, not in a facet title (aesthetic review 2026-10-21, 3f);
    # "DCV diameter, % of perisomatic" does not fit one line of the 2.05 in plot height
    ggplot2::labs(x = if (one) NULL else "median, diameter / core",
                  y = if (one) "DCV diameter (% of perisomatic)" else "% of the neuron's perisomatic DCVs") +
    ggplot2::theme(legend.position.inside = if (one) c(0.02, 0.02) else c(0.02, 0.53), legend.justification = c(0, 0),
                   legend.key = ggplot2::element_blank(),
                   # at Figure 3(f)'s 6/28 slot the three compartment names run together flat; angled 30 degrees
                   axis.text.x = if (one) ggplot2::element_text(angle = 30, hjust = 1, vjust = 1) else ggplot2::element_text())
  suppressMessages(p)
}

# Figure 3(f): beside (e) in its half-width slot, 6 of the left column's 14 columns, (e)'s height.
build_dcv_size_gradient <- function(w = (6 / 28 * PAGE_W - 8 / 72) / 0.625, h = 2.05 / 0.625,
                                         metrics = "DCV diameter") {   # slot minus the 8 pt letter gutter
  d <- dcv_size_gradient()
  # whiskers only: clip each facet to the 2-98% range so the boxes are readable; the stats use every neuron
  lim <- stats::aggregate(pct ~ metric, d, function(v) stats::quantile(v, c(0.02, 0.98)))
  keep <- unlist(lapply(levels(d$metric), function(m) { q <- lim$pct[lim$metric == m, ]; which(d$metric == m & d$pct >= q[1] & d$pct <= q[2]) }))
  save_panel(panel_dcv_size_gradient(d[keep, ], metrics), "cell_dcv_size_gradient_fafb", w, h, fig = "figure_3", h_main = h,
             axis_one_line = TRUE)
  s <- do.call(rbind, lapply(split(d, list(d$cls, d$metric), drop = TRUE), function(g) data.frame(
    cls = g$cls[1], metric = g$metric[1], n = nrow(g), median_pct = stats::median(g$pct),
    q25 = stats::quantile(g$pct, 0.25), q75 = stats::quantile(g$pct, 0.75),
    frac_lower = mean(g$diff < 0), frac_tie = mean(g$diff == 0), frac_higher = mean(g$diff > 0),
    p_wilcox = stats::wilcox.test(g$diff)$p.value)))
  rownames(s) <- NULL
  utils::write.csv(s, "data/derived/presynapse/dcv_size_gradient_summary.csv", row.names = FALSE)
  write_stat_sidecar(file.path("figures", "figure_3", "links", "cell_dcv_size_gradient_fafb"),
    "DCV diameter and core fraction by compartment, relative to the same neuron's perisomatic DCVs (FAFB-CELL)",
    c(apply(s, 1, function(r) sprintf("%-14s %-8s n %s: median %.1f%% (IQR %.1f-%.1f); lower in %.1f%%, tie %.1f%%, higher %.1f%% of neurons; Wilcoxon p %.1e",
                                      r[["metric"]], r[["cls"]], r[["n"]], as.numeric(r[["median_pct"]]), as.numeric(r[["q25"]]), as.numeric(r[["q75"]]),
                                      100 * as.numeric(r[["frac_lower"]]), 100 * as.numeric(r[["frac_tie"]]), 100 * as.numeric(r[["frac_higher"]]), as.numeric(r[["p_wilcox"]]))),
      "Per neuron: median over the compartment's whole-cell DCVs / median over its perisomatic DCVs. Trunk = primary neurite + linker.",
      "Boxes drawn on the 2-98% range of neurons per facet; statistics on all neurons. Ties: diameters are whole 8 nm pixels.",
      sprintf("Reference points (diameter only): %s", paste(sprintf("%s %.0f%%", GRAD_LIT$source, GRAD_LIT$pct), collapse = "; ")),
      "Geffen & Ostberg's 443 A terminal vesicles are small dense-core vesicles and are not drawn.",
      "NP kinds only: detections of _fafbcell kinds called non-NP by the bottom-decile test are dropped.",
      sprintf("producer: R/figures/panels_dcv_size_gradient.R; data: %s", GRAD_FILE)))
  invisible(s)
}
