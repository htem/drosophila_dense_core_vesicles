###########################################################################
####  Do DCV-rich afferents wire differently?                          ####
###########################################################################
# Third-width panels, one per question:
#   afferent_wiring_targets_{banc,fafb}  afferent-type DCV vs the synapse-weighted soma DCV density of its
#                                        intrinsic postsynaptic partners (type medians)
#   afferent_wiring_inputs_{banc,fafb}   the same for its intrinsic presynaptic partners (axo-axonic input)
#   (The share of output onto ascending neurons is not drawn: it held only within function x body region, not
#    within function. Its test rows stay in data/derived/connectivity/afferent_connectivity_wiring_tests.csv.)
# Unit = afferent cell type. Afferent DCV = type-median axonal DCV per um^3 of axon (the threshold RDS's
# sensory_types; cut = that dataset's afferent threshold). Edges count >= 3. Statistics (Spearman, label
# permutations pooled and within cell_function / body region) are computed in python/connectivity/afferent_connectivity.py
# and only read here, so the panel and the sidecar quote one source.
#
#   Rscript R/process/afferent_wiring_export.R && python3 python/connectivity/afferent_connectivity.py
#   source("R/startup/load_light.R"); source("R/figures/panels_afferent_wiring.R"); build_afferent_wiring_panels()
# cell_dcv_afferent_partner_scatter_* asks the same per neuron, over all partners (other afferents included), with no null.
suppressMessages({ library(dplyr); library(ggplot2) })

AW_FIG <- "figure_5"   # storage folder of the afferent wiring assets
# 4/12 slot: BANC targets sits beside the afferent type distribution in the main figure, and the inputs / FAFB
# scatters three to a row in the supplement
AW_W   <- house_w(6.85 * 4 / 12)
# h_main (saved inches): 2.70 fits the three-line y title (quantity, then the unit "(NP-DCV / cell body volume)" over two
# lines) and draws at ~1.7 in. The afferent type distribution beside BANC targets takes this height too
# (SENSORY_TYPES_BANC_H <- AW_H, R/figures/panels_peptidergic_classes.R): change the row's height here only.
AW_H   <- 2.70
AW_SRC <- c(targets = "data/derived/connectivity/afferent_connectivity_targets.csv",
            inputs  = "data/derived/connectivity/afferent_connectivity_inputs.csv",
            wiring  = "data/derived/connectivity/afferent_connectivity_wiring.csv",
            stats   = "data/derived/connectivity/afferent_connectivity_stats.csv",
            tests   = "data/derived/connectivity/afferent_connectivity_wiring_tests.csv")

# cell_function -> display group; palette keys from settings/paper_colours.csv (no hex here)
# proprioception takes the palette's "proprioception" key (black), not "proprioceptive" (brown), which sat too
# close to tactile's dark red to tell apart at 1 pt.
AW_GROUPS <- c(olfactory = "olfactory", gustatory = "gustatory", tactile = "tactile",
               proprioception = "proprioception", auditory = "auditory", nociception = "nociception",
               visceral = "visceral_circulatory", other = "unknown")
.aw_group <- function(cf) {
  cf <- sub("^fafb:", "", as.character(cf))
  dplyr::case_when(
    cf %in% c("olfactory") ~ "olfactory",
    cf %in% c("gustatory", "gustatory_tactile") ~ "gustatory",
    cf %in% c("tactile", "mechanosensory") ~ "tactile",
    cf %in% c("proprioception") ~ "proprioception",
    cf %in% c("auditory") ~ "auditory",
    cf %in% c("nociception") ~ "nociception",
    cf %in% c("aorta", "interoceptive", "oxygenation", "visceral_chemosensation", "visceral_mechanosensation",
              "unknown_mechanosensory", "enteric / nutrient") ~ "visceral",
    TRUE ~ "other")
}
.aw_cols <- function() stats::setNames(vapply(AW_GROUPS, paper_col, character(1)), names(AW_GROUPS))

.aw_read <- function(k) {
  if (!file.exists(AW_SRC[[k]])) stop(AW_SRC[[k]], " absent -- run python3 python/connectivity/afferent_connectivity.py")
  readr::read_csv(AW_SRC[[k]], show_col_types = FALSE, progress = FALSE,
                  col_types = readr::cols(.default = readr::col_guess()))
}

.aw_stat <- function(S, ds, side, control, measure = "partner_dcv_wmean")
  S %>% dplyr::filter(.data$dataset == .env$ds, .data$side == .env$side, .data$measure == .env$measure,
                      .data$control == .env$control)

.aw_fmt_rho <- function(r) house_minus(sprintf("%+.2f", r))
.aw_fmt_p <- function(p, nperm = 10000) if (p <= 1 / (nperm + 1) + 1e-12) sprintf("P \u2264 %s", format(1 / nperm, scientific = FALSE)) else
  sprintf("P = %s", format(signif(p, 2), scientific = FALSE))

#' Afferent DCV against partner DCV, one point per afferent cell type.
.aw_scatter <- function(ds, side) {
  d <- .aw_read(side) %>% dplyr::filter(.data$dataset == ds, .data$used, is.finite(.data$partner_dcv_wmean),
                                        .data$afferent_dcv > 0)
  S <- .aw_read("stats")
  thr <- readRDS(if (ds == "banc") "data/thresholds/cell_dcv_threshold_banc.rds" else "data/thresholds/cell_dcv_threshold.rds")$threshold
  d$group <- factor(.aw_group(d$cell_function), levels = names(AW_GROUPS))
  sp <- .aw_stat(S, ds, side, "pooled"); sf <- .aw_stat(S, ds, side, "cell_function")
  # No statistics on the panel: the pooled rho and its P go to the
  # stats sidecar's first line, with the within-function rho, n and the stratification. Applies to every call, so the
  # Figure S24 twins carry no note either.
  lab <- sprintf("Pooled Spearman rho = %s, permutation %s", .aw_fmt_rho(sp$rho), .aw_fmt_p(sp$p_perm))
  who <- if (side == "targets") "postsynaptic targets" else "presynaptic inputs"
  # The partner axis is soma NP-DCV density (R/process/afferent_wiring_export.R), so it carries the soma DCV-rich
  # cut and the within-dataset percentile guides of the per-neuron soma distribution, read from the column the cut
  # was fitted on; only guides inside the plotted range are drawn (a guide outside it would stretch the axis).
  .rc <- dcv_rich_cut(ds)
  soma <- (if (ds == "banc") banc.dcv else fafb.meta)[[.rc$col]]
  soma <- soma[is.finite(soma) & soma > 0]
  soma_thr <- .rc$cut
  yr <- range(d$partner_dcv_wmean)
  pq <- stats::quantile(soma, PCTS / 100, names = FALSE); keep <- pq > yr[1] & pq < yr[2]
  p <- house_scatter(d, afferent_dcv, partner_dcv_wmean, colour = group, log_x = TRUE, log_y = TRUE,
                     point_size = 0.9, alpha = 0.8)
  p$layers <- c(list(
    geom_hline(yintercept = pq[keep], linetype = "dotted", colour = paper_col("mid_grey"), linewidth = 0.3),
    threshold_hline(soma_thr),
    # the afferent (axonal) cut: the same dashed gold-brown as (a) and (b), the full height (no stats band above the data)
    annotate("segment", x = thr, xend = thr, y = I(0), yend = I(1), linetype = "dashed",
             colour = house_col("accent"), linewidth = 0.5)), p$layers)
  # percentile names at the right end of their guides, above the line (house standard, so they sit in the same
  # place on every guide and panel). x = +Inf survives the log transform; hjust 1 keeps the name inside the panel.
  pl <- data.frame(y = pq[keep], lab = .ord_suffix(PCTS[keep]))
  p <- p +
    annotate("text", x = Inf, y = pl$y, label = pl$lab, hjust = 1.05, vjust = -0.3,
             size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "grey35") +
    # dataset name inside the panel, top-left, in the dataset colour with the word (as soma_dcv_vs_soma_volume_combined):
    # npc coordinates, so it moves no scale and no data mark
    annotate("text", x = I(0.03), y = I(0.975), label = toupper(ds), hjust = 0, vjust = 1, size = pt_size(HOUSE_PT$title),
             family = "Helvetica", fontface = "plain", colour = paper_col(ds)) +
    scale_colour_manual(values = .aw_cols(), drop = TRUE, name = NULL, labels = function(b) sub("^proprioception$", "proprio.", b)) +
    guides(colour = guide_house_keys(nrow = 2, override.aes = list(size = 1.4, alpha = 1))) +
    # key aligned to the whole plot, not the panel, so its two rows of four fit the 4/12 slot
    theme(legend.location = "plot", legend.justification = "left") +
    logticks_paper() +
    labs(title = sprintf("Afferent DCV vs %s' DCV (%s)", if (side == "targets") "targets" else "inputs", toupper(ds)),
         subtitle = paste0("One point per afferent cell type. y: synapse-weighted mean cell body NP-DCV density of its intrinsic ",
                           who, " (type medians; edges \u2265 3 synapses). Dashed: afferent DCV-rich cut (vertical) and cell body NP-DCV threshold (horizontal)."),
         # x: the axonal measure in the one form (a) and (b) use; Greek mu (U+03BC), upright in
         # Helvetica, not the micro sign (U+00B5), which Helvetica draws slanted
         # y: cell body NP-DCV density is a ratio, so the axis gives the quantity and the house unit (UNIT_SOMA_NP_DCV),
         # one wording per quantity across the paper. x names the quantity before the unit, in the same words as the
         # afferent type distribution with "afferent" in front.
         x = "afferent axonal DCV density (DCVs per \u03bcm\u00b3)",
         # "cell body" is left to the unit: with it the first line overran the 1.7 in row's plot height
         y = axis_soma_np_dcv(if (side == "targets") "target" else "input", soma = FALSE, unit_stack = TRUE))   # THREE lines, against the two-line rule, on purpose: "(NP-DCV / cell body volume)" on one line is cut at the canvas top, and the row cannot grow (Figure 4 is 0.11 in under the page budget)
  # no headroom band (no stats note on the panel)
  ysc <- p$scales$get_scales("y"); ysc$expand <- ggplot2::expansion(mult = c(0.04, 0.04))   # ggproto: set in place
  nm <- sprintf("afferent_wiring_%s_%s", side, ds)
  h <- AW_H
  save_panel(p, nm, AW_W, h + label_block_height(plot_label_text(p), AW_W), fig = AW_FIG, h_main = h)
  rows <- S %>% dplyr::filter(.data$dataset == .env$ds, .data$side == .env$side, !grepl("^within", .data$control))
  within <- S %>% dplyr::filter(.data$dataset == .env$ds, .data$side == .env$side, grepl("^within", .data$control))
  write_stat_sidecar(file.path("figures", AW_FIG, "links", nm),
    sprintf("Afferent DCV vs %s' DCV (%s)", side, toupper(ds)), c(
      lab,
      sprintf("Afferent cell types plotted: %d (>= 30 synapses with measured intrinsic partners); DCV-rich: %d (cut %.2f DCV per um^3 of axon)",
              nrow(d), sum(d$dcv_rich), thr),
      sprintf("Intrinsic synapses with a partner cell body DCV value: median coverage %.3f", stats::median(d$coverage)),
      "Statistic: Spearman rho at type level; null = afferent DCV permuted across types (10,000). Stratified: within-stratum",
      "percentile ranks, centerd, permuted within stratum (strata with < 4 types dropped).",
      "measure: partner_dcv_wmean = synapse-weighted mean partner cell body density; _pct_ = partner percentile;",
      "partner_rich_share = share of synapses onto DCV-rich partner types; _localonly = ascending/descending partners removed.",
      "Source: data/derived/connectivity/afferent_connectivity_stats.csv"),
    table = as.data.frame(rbind(rows, within) %>% dplyr::mutate(dplyr::across(c(rho, p_perm), ~ signif(.x, 3)))))
  invisible(p)
}

build_afferent_wiring_panels <- function(datasets = c("banc", "fafb")) {
  for (ds in datasets) for (side in c("targets", "inputs")) .aw_scatter(ds, side)
  cat("wrote afferent_wiring_* -- OPEN THE PNGs\n")
}

if (!interactive() && sys.nframe() == 0L) {
  suppressMessages(source("R/startup/load_light.R"))
  build_afferent_wiring_panels()
}
