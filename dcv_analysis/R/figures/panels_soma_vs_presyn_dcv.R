#' Somatic DCV density against DCV load at the presynapse -- figure 1 (j)
#'
#' ASB, 2026-09-21: *"Change j to a correlation between soma DCVs and DCVs at presynapse"*, then
#' *"it is not meant to use the SAME neurons as figure 3, it is using the same idea on
#' calculating DCV density relative to presynapses"*, and *"whatever recipe produces the highest
#' correlation"*.
#'
#' THE RECIPE WAS CHOSEN BY MEASUREMENT, AND THE DISTANCE-BASED ONES LOST. A pilot over 1,682
#' neurons in 399 cell types, reading the full per-vesicle detection table
#' (`data/fafb/fafb_783_cell_dcv_detection.feather`, 142.5M rows) against every neuron's own
#' presynapses (`data/fafb/fafb_783_synapses.parquet`, 55.6M rows) with a per-neuron KD-tree:
#'
#'     mean DCV -> nearest own presynapse distance      rho +0.067
#'     median distance                                  rho -0.062
#'     fraction of DCVs within 1 um of a presynapse     rho +0.113
#'     DCVs within 500 nm, per presynapse               rho +0.652
#'     DCVs within 1 um, per presynapse                 rho +0.675
#'     DCVs per presynapse, no distance term            rho +0.716   <- drawn
#'
#' The radius series is MONOTONE -- 500 nm 0.652, 1 um 0.675, no cut-off 0.716 -- so every
#' distance restriction costs correlation and no radius can beat the unrestricted count. Pure
#' distance is uncorrelated. The reason is that somatic DCV density tracks ABUNDANCE, and
#' dividing by a distance throws that away: two neurons with very different vesicle loads can
#' share a mean DCV-to-presynapse distance. The pilot script is kept at
#' an O2 pilot script (pilot_presyn.py, in the session record); re-run it before trusting these.
#'
#' SO THE SCORE IS DCV COUNT PER PRESYNAPSE, which needs only per-neuron aggregates and is
#' therefore available for EVERY FAFB neuron -- 7,980 cell types, against 495 for figure 3's
#' placement set. That matters for two reasons ASB raised: the panel no longer looks sparse
#' beside its row-mates (which carry 7,381 and 8,590 types), and KENYON CELLS ARE PRESENT.
#' They are absent from figure 3's set entirely (0 of 4,111 neurons), because that set is
#' DCV-rich by construction and Kenyon cells are DCV-POOR at the soma -- which is precisely the
#' claim the KC highlight exists to make.
#'
#' Inputs:  fafb.meta -- soma_dcv_density, dcv_count (cell model), total_outputs, cell_type
#' Outputs: figures/figure_1/links/soma_dcv_vs_presyn_dcv_fafb.{png,pdf} + _main + sidecars

FIG_SPD   <- "figure_1"
if (!exists(".hx_scatter_box")) source("R/figures/house_track_fig1_helpers.R")   # house helpers
SPD_MIN_PRE <- 20    # a load per release site is meaningless on a handful of them
SPD_MIN_N   <- 3     # a per-cell-type call needs members to reproduce across

# Saved at the slot x 1.6 (build contract). (j) is one of figure 1's four row-4 scatters, and
# all four are drawn to ONE fixed data box (FIG1_SCATTER_PANEL_IN), so this must match the
# geometry of the panel it replaces or the row stops being uniform.
SPD_W  <- (17 / 72 * PAGE_W - 8 / 72) / 0.625  # 2.410 in: the assembler's f1_row4 slot, 17/72 since ASB 2026-11-09 widened (h) (6/24 = 2.562 before)
SPD_H  <- 9.5                     # draft asset: the title block wraps at this width
SPD_HM <- 2.45                    # `_main`; matches SVC_HM / ROW4_HM

soma_vs_presyn_stats <- function() {
  meta <- get0("fafb.meta", ifnotfound = NULL)
  if (is.null(meta)) stop("soma_vs_presyn_stats(): fafb.meta not loaded -- source load_meta.R.")
  # x is SOMA NP-DCV DENSITY, the DCV-rich threshold's metric (thr$density_col_fafb, ROADMAP §790), so the cut drawn on
  # the axis is on the axis's own metric
  scol <- dcv_rich_density_col("fafb")
  need <- c("root_783", scol, "dcv_count", "total_outputs", "cell_type", "flow")
  miss <- setdiff(need, colnames(meta))
  if (length(miss)) stop("soma_vs_presyn_stats(): fafb.meta lacks ", paste(miss, collapse = ", "))

  # EFFERENT NEURONS OUT: their axons leave the dataset, so
  # total_outputs and the whole-cell dcv_count miss what lies outside it; the denominator is
  # their own presynapses, so the ratio is not comparable. Every affected type is wholly efferent.
  n_eff <- sum(meta$flow %in% "efferent")
  if (n_eff == 0)
    warning("soma_vs_presyn_stats(): fafb.meta has NO flow == 'efferent' neurons -- the efferent ",
            "exclusion removes nothing; check the flow column.", call. = FALSE, immediate. = TRUE)
  d <- meta |>
    dplyr::mutate(soma_dcv_density = .data[[scol]]) |>   # the NP-DCV column under the local name
    dplyr::filter(!flow %in% "efferent",
                  !is.na(soma_dcv_density), soma_dcv_density > 0,
                  !is.na(dcv_count), !is.na(total_outputs), total_outputs >= SPD_MIN_PRE) |>
    dplyr::mutate(presyn_load = dcv_count / total_outputs) |>
    dplyr::filter(presyn_load > 0)
  if (nrow(d) == 0) stop("soma_vs_presyn_stats(): 0 neurons after filtering.")

  ct <- d |>
    dplyr::filter(!is.na(cell_type), cell_type != "") |>
    dplyr::group_by(cell_type) |>
    dplyr::summarise(n = dplyr::n(),
                     soma = median(soma_dcv_density), presyn = median(presyn_load),
                     .groups = "drop") |>
    dplyr::filter(n >= SPD_MIN_N) |>
    # The paper's filter for known-peptidergic work is `!grepl("^KC", cell_type)`; here the
    # Kenyon cells are the POINT, so they are kept and flagged instead.
    dplyr::mutate(kc = grepl("^KC", cell_type))

  rt <- suppressWarnings(cor.test(log10(ct$soma), log10(ct$presyn), method = "spearman"))
  rn <- suppressWarnings(cor.test(log10(d$soma_dcv_density), log10(d$presyn_load),
                                  method = "spearman"))
  fit <- lm(log10(presyn) ~ log10(soma), data = ct)
  ct$resid <- resid(fit)

  thr <- tryCatch(readRDS("data/peptidergic_threshold.rds")$threshold, error = function(e) { warning("panels_soma_vs_presyn_dcv.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(thr))
    warning("soma_vs_presyn_stats(): peptidergic_threshold.rds absent -- the DCV-rich line is ",
            "NOT drawn.", call. = FALSE, immediate. = TRUE)

  list(neurons = d, types = ct, rho_type = unname(rt$estimate), p_type = rt$p.value,
       rho_neuron = unname(rn$estimate), r2 = summary(fit)$r.squared, n_efferent_meta = n_eff,
       slope = unname(coef(fit)[2]), threshold = thr,
       n_kc_types = sum(ct$kc), n_kc_neurons = sum(grepl("^KC", d$cell_type)),
       kc_resid = median(ct$resid[ct$kc]), other_resid = median(ct$resid[!ct$kc]))
}

panel_soma_vs_presyn_dcv <- function(st) {
  ct <- st$types
  # GREY FOR THE POPULATION, HIGHLIGHT FOR THE KENYON CELLS (ASB, 2026-09-21: "we still want j
  # to highlight KCs, other points in grey, as before"). This is the convention the retired
  # soma-vs-cell panel used and the row's other scatters follow. `highlight` is #EE4244 and the
  # threshold line below is BLACK, so the two never compete -- drawing both red is what made the
  # first version of this panel unreadable.
  p <- ggplot2::ggplot(ct, ggplot2::aes(x = soma, y = presyn))
  # the DCV-rich threshold (gold-brown dashed) and the 50th and 99th percentiles of FAFB soma DCV density (dotted;
  # review 2026-11-04: j had the threshold but no percentile guide)
  if (!is.null(st$threshold)) p <- p + .hx_soma_refs(x = "fafb")
  p <- p +
    ggplot2::geom_point(data = dplyr::filter(ct, !kc),
                        colour = house_col("mark"), alpha = 0.35, size = 0.7, stroke = 0) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                         colour = house_col("ink"), linewidth = 0.6) +
    # KCs in DARK GREY, not red (house style 2026-10-16): they are a named exception, not a
    # dataset and not DCV identity, so they take the non-accent highlight.
    ggplot2::geom_point(data = dplyr::filter(ct, kc),
                        colour = house_col("mark_dark"), alpha = 0.95, size = 1.3, stroke = 0) +
    # TOP-LEFT on two lines, as its row-mates h and i (review 2026-11-04: it was bottom-right on three); on a white
    # ground, so the threshold line that once ran through "R² = 0.45" here passes under it.
    # NO STATISTICS ON THE PANEL (ASB 2026-11-09 panel rules): rho, R-squared and n are in the stats sidecar.
    # The label sits ON the Kenyon-cell cluster, not in a free corner. A corner label forces the
    # reader to match a colour across the panel; at this point size the KC cloud is small and
    # the label reads as its caption. Placed at the cluster's own median, lifted clear of it.
    # On a WHITE GROUND (style review 2026-11-09: the dotted 50th-percentile line ran through "Kenyon"; moving the label
    # left of the line clipped the K at the y axis, and right of it the label meets the threshold), so the line breaks
    # behind the text. Two lines from the cluster's left edge, lifted clear of it.
    ggplot2::annotate("label",
                      x = min(ct$soma[ct$kc]),
                      y = stats::median(ct$presyn[ct$kc]) * 6,   # x6 (O2, 2026-10-24): lower, the v2 fit ran through the label
                      # hjust 0 NOT 0.5: a centred label put the K outside the panel.
                      hjust = 0, vjust = 0, fill = "white", border.colour = NA, label.padding = grid::unit(0.6, "pt"),
                      label.r = grid::unit(0, "pt"),
                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("mark_dark"),
                      lineheight = 0.9, label = "Kenyon\ncells") +
    # three decades labelled, horizontal (review finding f-i); every decade keeps its log tick
    ggplot2::scale_x_log10(breaks = c(0.001, 0.01, 0.1), labels = .hx_log_labels) +
    ggplot2::scale_y_log10(labels = .hx_log_labels) +
    .hx_logticks() +
    ggplot2::labs(
      title = "Somatic vesicle load predicts how much cargo reaches the release sites",
      subtitle = sprintf(paste(
        "One point per FAFB cell type with %d or more scored neurons (%s types). x, the type's",
        "median soma NP-DCV density; y, its median number of whole-cell DCV detections per",
        "presynapse. Black, the log-log fit (slope %.2f); gold-brown dashed, the NP-DCV threshold.",
        "Spearman %.2f across types and %.2f per neuron. Kenyon cells (%s types, %s neurons) are",
        "dark gray: they sit %s the fit (median residual %+.2f against %+.2f for every other",
        "type), i.e. they carry more cargo at their presynapses than their somatic load predicts,",
        "which is the axonal-loading exception the somatic model cannot see. A distance-weighted",
        "score was tested against this one and correlates less well; see the builder's header.",
        "Efferent neurons are excluded: their axons leave the dataset, so their own presynapses are incomplete."),
        SPD_MIN_N, format(nrow(ct), big.mark = ","), st$slope, st$rho_type, st$rho_neuron,
        format(st$n_kc_types, big.mark = ","), format(st$n_kc_neurons, big.mark = ","),
        if (st$kc_resid > st$other_resid) "ABOVE" else "BELOW", st$kc_resid, st$other_resid),
      # the paper-wide unit on a second line, the far-end alignment that keeps it inside the canvas (.hx_unit_titles);
      # y "DCVs per presynapse", worded as k (review 2026-11-04)
      # NO-BREAK SPACES: wrap_axis_titles() estimates ~18 characters fit this run and split the 19-character title in
      # two; it is ~1.3 in against the 1.65 in box (read off the render).
      x = AXIS_SOMA_NP_DCV, y = "DCVs\u00a0per\u00a0presynapse") +   # "vol." both sides (review 2026-11-04: "(DCV / soma volume)" read as a count per volume); the unabbreviated 26-character bracket clipped at this 2.38 in slot (re-measured locally 2026-11-04)
        # x is a density (ASB, 2026-10-15)
    # HOUSE THEME + the shared panel box, as its row-mates (h), (i) use (2026-10-24): under
    # theme_fig1_scatter() the x labels drew rotated 90 degrees beside three horizontal rows.
    theme_house(legend = "none") + .hx_scatter_box() + .hx_unit_titles() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 2), hjust = 1),
                   # y title lowered along the axis, as in (g): drawn at full size its top end
                   # ran under the panel tag on the assembled page (2026-10-15).
                   axis.title.y = ggplot2::element_text(hjust = 0.3))
  p
}

build_soma_vs_presyn_dcv_panel <- function(w = SPD_W, h = SPD_H, h_main = SPD_HM) {
  st <- soma_vs_presyn_stats()
  save_panel(panel_soma_vs_presyn_dcv(st), "soma_dcv_vs_presyn_dcv_fafb",
             w = w, h = h, fig = FIG_SPD, h_main = h_main)
  write_stat_sidecar(
    file.path("figures", FIG_SPD, "links", "soma_dcv_vs_presyn_dcv_fafb"),
    "FAFB soma NP-DCV density against whole-cell DCV detections per presynapse",
    c(sprintf("Neurons: %s with a soma DCV score and >= %d presynapses",
              format(nrow(st$neurons), big.mark = ","), SPD_MIN_PRE),
      sprintf("Cell types: %s with >= %d such neurons",
              format(nrow(st$types), big.mark = ","), SPD_MIN_N),
      sprintf("Spearman per cell type: %+.3f (P = %.3g)", st$rho_type, st$p_type),
      sprintf("Spearman per neuron:    %+.3f", st$rho_neuron),
      sprintf("log-log R2 %.3f, slope %.3f", st$r2, st$slope),
      sprintf("Efferent neurons (flow == 'efferent', %s in fafb.meta) excluded before every filter (their axons leave the volume)",
              format(st$n_efferent_meta, big.mark = ",")),
      sprintf("Kenyon cells: %s types, %s neurons; median residual %+.3f against %+.3f for all",
              format(st$n_kc_types, big.mark = ","), format(st$n_kc_neurons, big.mark = ","),
              st$kc_resid, st$other_resid),
      "",
      "WHY THIS SCORE AND NOT A DISTANCE-WEIGHTED ONE. Measured on 1,682 neurons in 399 types,",
      "per-neuron KD-tree from the 142.5M-row detection table against each neuron's own",
      "presynapses: mean distance rho +0.067, median distance -0.062, fraction within 1 um",
      "+0.113, within-500 nm per presynapse +0.652, within-1 um per presynapse +0.675, and this",
      "score (no distance term) +0.716. The radius series is monotone, so no cut-off can beat",
      "the unrestricted count. Somatic DCV density tracks ABUNDANCE and a distance discards it."))

  invisible(st)
}
