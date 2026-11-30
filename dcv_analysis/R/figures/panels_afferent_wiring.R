###########################################################################
####  Do DCV-rich afferents wire differently? (Figure 6, afferents)    ####
###########################################################################
# Three half-width panels, one per question ASB asked (2026-10-24):
#   afferent_wiring_targets_{banc,fafb}  afferent-type DCV vs the synapse-weighted soma DCV density of its
#                                        INTRINSIC postsynaptic partners (type medians)
#   afferent_wiring_inputs_{banc,fafb}   the same for its intrinsic PRESYNAPTIC partners (axo-axonic input)
#   (afferent_wiring_ascending_banc, the share of output onto ascending neurons, was CUT 2026-11-02 (ASB): on the
#    10-27 pin it held only within function x body region (P = 0.0043), not within function (P = 0.18). Its test
#    rows stay in data/derived/connectivity/afferent_connectivity_wiring_tests.csv; recover the panel code from git if needed.)
# Unit = afferent cell type. Afferent DCV = type-median axonal DCV per um^3 of axon (the threshold RDS's
# sensory_types; cut = that dataset's afferent threshold). Edges count >= 3. Statistics (Spearman, label
# permutations pooled and within cell_function / body region) are computed in python/connectivity/afferent_connectivity.py
# and only read here, so the panel and the sidecar quote one source.
#
#   Rscript R/process/afferent_wiring_export.R && python3 python/connectivity/afferent_connectivity.py
#   source("R/startup/load_light.R"); source("R/figures/panels_afferent_wiring.R"); build_afferent_wiring_panels()
# Supersedes, as the Figure 6 version of the question, cell_dcv_afferent_partner_scatter_* (S13a), which is
# left in place: that panel is per NEURON, over all partners (other afferents included), with no null.
suppressMessages({ library(dplyr); library(ggplot2) })

AW_FIG <- "figure_5"   # the afferent figure (2026-10-24)
# 4/12 slot: the afferent page is three columns below (a|b) -- (c) over (e) | (d) | (f) -- and the
# FAFB / inputs scatters sit three to a row in the supplement
AW_W   <- house_w(6.85 * 4 / 12)
AW_H   <- 2.60                  # h_main (saved inches); 3.30 -> 2.60 so (c) and (e) stack beside (d)
# Figure 5(d) only (aesthetic review 2026-11-04): (e) and (f) beside it were re-saved taller, so the page grows rows 2-3
# anyway, and at 2.60 the two-line y title was clipped at the top. The S19 scatters clipped the same way
# ("... per soma voxe", rebuild 2026-11-07), so they take 3.30 too; S19 had 0.83 in to spare.
# targets_banc 3.30 -> 4.60 (style review 2026-11-09): figure 5 row 1 takes ~0.8 in of the page's spare height, so the
# house two-line y title "(DCV volume / soma volume)" fits; (a) beside it grows by the same (SENSORY_TYPES_BANC_H).
# 4.60 -> 4.87 so its plot top meets (a)'s (first rebuild left a 0.17 in band above (c)).
AW_H_MAIN <- c(afferent_wiring_targets_banc = 4.87, afferent_wiring_inputs_banc = 3.30,
               afferent_wiring_targets_fafb = 3.30, afferent_wiring_inputs_fafb = 3.30)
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
  # NO STATISTICS ON THE PANEL (ASB's panel rule; review 2026-11-09 on figure 5c): the pooled rho and its P go to the
  # stats sidecar's first line, with the within-function rho, n and the stratification. Applies to every call, so the
  # Figure S24 twins lose the note too.
  lab <- sprintf("Pooled Spearman rho = %s, permutation %s", .aw_fmt_rho(sp$rho), .aw_fmt_p(sp$p_perm))
  who <- if (side == "targets") "postsynaptic targets" else "presynaptic inputs"
  # The partner axis is SOMA DCV density, so it carries the soma DCV-rich cut and the within-dataset percentile guides
  # of the per-neuron soma distribution (aesthetic review 2026-11-04), only those inside the plotted range (a guide
  # outside it would stretch the axis).
  # ON SOMA NP-DCV DENSITY since 2026-11-28: the partner values are NP-DCV (R/process/afferent_wiring_export.R),
  # and so are the cut and the percentile guides, read from the column the cut was fitted on.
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
  # percentile names at the RIGHT END of their guides, above the line (house standard; style review 2026-11-09: placed
  # where the fewest points lay, they sat in a different spot on every guide and every panel). x = +Inf survives the
  # log transform (figure-aesthetic-review lesson 19); hjust 1 keeps the name inside the panel.
  pl <- data.frame(y = pq[keep], lab = .ord_suffix(PCTS[keep]))
  p <- p +
    annotate("text", x = Inf, y = pl$y, label = pl$lab, hjust = 1.05, vjust = -0.3,
             size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "grey35") +
    scale_colour_manual(values = .aw_cols(), drop = TRUE, name = NULL, labels = function(b) sub("^proprioception$", "proprio.", b)) +
    guides(colour = guide_house_keys(nrow = 2, override.aes = list(size = 1.4, alpha = 1))) +
    # key aligned to the whole plot, not the panel, so its two rows of four fit the 4/12 slot
    theme(legend.location = "plot", legend.justification = "left") +
    logticks_paper() +
    labs(title = sprintf("Afferent DCV vs %s' DCV (%s)", if (side == "targets") "targets" else "inputs", toupper(ds)),
         subtitle = paste0("One point per afferent cell type. y: synapse-weighted mean soma NP-DCV density of its intrinsic ",
                           who, " (type medians; edges \u2265 3 synapses). Dashed: afferent DCV-rich cut (vertical) and soma NP-DCV threshold (horizontal)."),
         # x: the axonal measure in the one form (a) and (b) use (aesthetic review 2026-11-04); Greek mu (U+03BC), upright in
         # Helvetica, not the micro sign (U+00B5), which Helvetica draws slanted
         # y: NOT "(DCVs per um^3)" as the 2026-11-04 review proposed -- soma DCV density is a VOLUME RATIO (DCV voxels /
         # soma voxels, dimensionless), and ASB asked for quantity + ratio on this axis (2026-11-01). Second pass the same
         # day: the ratio in words, "DCV voxels per soma voxel", the house "X per Y" form of the x axis, not "DCV / soma
         # volume". Two lines (wrap_axis_titles breaks at the bracket); one line does not fit the 4/12 panel's height.
         # 2026-11-09 (style review): ONE wording per quantity across the paper, so y is the house soma unit
         # "(DCV volume / soma volume)" (UNIT_SOMA_DCV, as figure 1, S4, S13, S15), and x names the quantity before the unit,
         # in the same words as (a) with "afferent" in front.
         x = "afferent axonal DCV density (DCVs per \u03bcm\u00b3)",
         y = axis_soma_np_dcv(if (side == "targets") "target" else "input"))
  # no headroom band: the stats note left the panel (2026-11-09)
  ysc <- p$scales$get_scales("y"); ysc$expand <- ggplot2::expansion(mult = c(0.04, 0.04))   # ggproto: set in place
  nm <- sprintf("afferent_wiring_%s_%s", side, ds)
  h <- if (nm %in% names(AW_H_MAIN)) AW_H_MAIN[[nm]] else AW_H
  save_panel(p, nm, AW_W, h + label_block_height(plot_label_text(p), AW_W), fig = AW_FIG, h_main = h)
  rows <- S %>% dplyr::filter(.data$dataset == .env$ds, .data$side == .env$side, !grepl("^within", .data$control))
  within <- S %>% dplyr::filter(.data$dataset == .env$ds, .data$side == .env$side, grepl("^within", .data$control))
  write_stat_sidecar(file.path("figures", AW_FIG, "links", nm),
    sprintf("Afferent DCV vs %s' DCV (%s)", side, toupper(ds)), c(
      lab,
      sprintf("Afferent cell types plotted: %d (>= 30 synapses with measured intrinsic partners); DCV-rich: %d (cut %.2f DCV per um^3 of axon)",
              nrow(d), sum(d$dcv_rich), thr),
      sprintf("Intrinsic synapses with a partner soma DCV value: median coverage %.3f", stats::median(d$coverage)),
      "Statistic: Spearman rho at type level; null = afferent DCV permuted across types (10,000). Stratified: within-stratum",
      "percentile ranks, centerd, permuted within stratum (strata with < 4 types dropped).",
      "measure: partner_dcv_wmean = synapse-weighted mean partner soma density; _pct_ = partner percentile;",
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
