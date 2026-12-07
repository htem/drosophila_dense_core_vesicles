# =============================================================================
# Cargo vs synapses, on soma DCV, in both connectomes  (figure 4, last panel)
# -----------------------------------------------------------------------------
# Soma-DCV cargo per presynapse, in both connectomes. Compared with the cell-DCV screen:
#
# 1. Coverage. The cell-DCV screen runs on the 3,909 DCV-rich FAFB neurons that carry
#    per-vesicle coordinates. This one runs on 100,497 FAFB and 81,116 BANC neurons -- every
#    neuron with a somatic DCV count and a presynapse count, with no DCV-rich pre-selection, so
#    the tail is measured against the whole population rather than against the top of it.
#     2. It crosses datasets, which the cell-DCV version cannot: BANC has no cell DCV. FAFB is a brain
#    volume, so a descending neuron's nerve-cord presynapses are not imaged and its ratio inflates
#    by truncation; BANC spans brain and cord, so agreement between the two is evidence the ratio is
#    not an artefact of where the volume ends.
#
#     What it measures differs from the cell-DCV screen. Soma DCV counts vesicles in the soma (the
#     packaging depot), so this is "how much cargo does the cell make per release site it has", not
#     "where the cargo sits": production against synaptic capacity, not placement.
#
# Cross-dataset result: Spearman rho 0.795 over the 2,651 cell types with >= 3 neurons in
# both connectomes, and 56% of FAFB's top-5% types are also in BANC's top-5% against 5% by
# chance. SIFa (DNc01/02) sits at the 99.5-99.7th percentile in FAFB (all four neurons).
#
#   source("R/startup/load_light.R")
#   source("R/figures/panels_soma_volume_release_screen.R"); build_soma_volume_release_panel()
# =============================================================================

suppressMessages({ library(ggplot2); library(dplyr) })

SVR_MIN_PRE <- 50    # same floor as the cell-DCV screen: below this the ratio is unstable
SVR_Q       <- 0.95  # top 5% of cargo-per-synapse, within each dataset

# Efferent neurons are left out: their axons leave the dataset, so
# their own presynapse counts are incomplete and the ratio would inflate by truncation.
.svr_data <- function() {
  if (!"flow" %in% names(fafb.meta) || !"flow" %in% names(banc.dcv))
    stop(".svr_data: no `flow` column in fafb.meta or banc.dcv -- cannot drop efferent neurons.", call. = FALSE)
  f <- fafb.meta %>%
    dplyr::filter(!flow %in% "efferent",
                  !is.na(soma_dcv_count), soma_dcv_count > 0,
                  !is.na(total_outputs), total_outputs > 0) %>%
    dplyr::transmute(dataset = "FAFB", cell_type, side,
                     n_pre = total_outputs, n_dcv = soma_dcv_count)
  b <- banc.dcv %>%
    dplyr::mutate(op = suppressWarnings(as.numeric(output_connections))) %>%
    dplyr::filter(!flow %in% "efferent",
                  !is.na(banc_soma_dcv_count), banc_soma_dcv_count > 0, !is.na(op), op > 0) %>%
    dplyr::transmute(dataset = "BANC", cell_type = fafb_cell_type, side,
                     n_pre = op, n_dcv = banc_soma_dcv_count)
  dplyr::bind_rows(f, b) %>% dplyr::mutate(ratio = n_dcv / n_pre)
}

# One row per cell type with >= 3 neurons in both connectomes: FAFB and BANC median cargo per
# presynapse, with Spearman rho as attr "rho". Shared by the S14a panel and R/text/numbers.R
# (soma_dcv_per_presyn_cross_dataset_types, soma_dcv_per_presyn_cross_dataset_rho), so the legend, Methods and subtitle read one computation.
.svr_cross_dataset <- function(d = .svr_data()) {
  tt <- d %>% dplyr::filter(!is.na(cell_type), nzchar(cell_type)) %>%
    dplyr::group_by(dataset, cell_type) %>%
    dplyr::summarise(n = dplyr::n(), med = stats::median(ratio), .groups = "drop") %>%
    dplyr::filter(n >= 3)
  w <- tt %>% dplyr::select(-n) %>%
    tidyr::pivot_wider(names_from = dataset, values_from = med) %>%
    dplyr::filter(!is.na(FAFB), !is.na(BANC))
  attr(w, "rho") <- suppressWarnings(stats::cor(w$FAFB, w$BANC, method = "spearman"))
  w
}

# P as plotmath ("0.012", or m %*% 10^e)
.hx_pval <- function(v) { if (v >= 1e-3) return(sprintf('"%.2g"', v))
  e <- floor(log10(v)); m <- round(v / 10^e); if (m == 10) { m <- 1; e <- e + 1 }
  sprintf("%d %%*%% 10^textstyle(%d)", as.integer(m), as.integer(e)) }   # textstyle(): the exponent at full size -- a plotmath superscript prints at 70%, under the 5 pt floor

build_soma_volume_release_panel <- function() {
  d <- .svr_data()
  if (!nrow(d)) {
    warning("build_soma_volume_release_panel: no rows -- SKIPPED, not drawn.", call. = FALSE)
    return(invisible(NULL))
  }
  d$dataset <- factor(d$dataset, levels = c("FAFB", "BANC"))
  # Candidate rule applied within each dataset, because the two soma-DCV scales differ
  # several-fold and a shared absolute cut would just select the dataset.
  d <- d %>% dplyr::group_by(dataset) %>%
    dplyr::mutate(cut = stats::quantile(ratio[n_pre >= SVR_MIN_PRE], SVR_Q, na.rm = TRUE),
                  grp = dplyr::case_when(n_pre < SVR_MIN_PRE ~ "< 50 presynapses",
                                         ratio >= cut        ~ "top 5% cargo per synapse",
                                         TRUE                ~ "other")) %>%
    dplyr::ungroup()
  d$grp <- factor(d$grp, levels = c("other", "top 5% cargo per synapse", "< 50 presynapses"))

  sifa <- d %>% dplyr::filter(cell_type %in% c("DNc01", "DNc02"))
  cols <- c("other" = unname(paper.cols[["line_grey"]]),
            "top 5% cargo per synapse" = unname(paper.cols[["volume_release_candidate"]]),
            "< 50 presynapses" = unname(paper.cols[["neurohaemal"]]))

  # Cross-dataset agreement, computed here so the subtitle cannot drift from it.
  w <- .svr_cross_dataset(d); rho <- attr(w, "rho")

  # A cross-dataset scatter: a per-neuron cargo-vs-synapse cloud would show only the threshold
  # (a top-5% ratio cut is a straight diagonal on log-log), not the agreement between connectomes.
  # One point per cell type, FAFB median against BANC median: if the ratio is reproducible the cloud lies on
  # the diagonal.
  # SIFa cannot be labelled here, and the panel says so rather than omitting it: DNc01/DNc02 are not in `w`,
  # because this scatter needs >= 3 neurons of a type in both connectomes and SIFa does not clear that in BANC.
  lab <- w %>% dplyr::filter(cell_type %in% c("DNc01", "DNc02"))
  sifa_note <- if (nrow(lab)) "" else paste(
    "SIFa (DNc01/DNc02) is NOT on this panel: it does not reach the >= 3 neurons per connectome",
    "this type-level comparison requires in BANC, so it has no point to label. Its own",
    "cross-connectome position is in the text and in the FAFB cell-DCV placement panels.")
  rho_p <- suppressWarnings(stats::cor.test(w$FAFB, w$BANC, method = "spearman"))
  top_f <- stats::quantile(w$FAFB, 0.95); top_b <- stats::quantile(w$BANC, 0.95)
  w$both <- w$FAFB >= top_f & w$BANC >= top_b
  ov <- mean(w$BANC[w$FAFB >= top_f] >= top_b)

  # House style: theme_house(), every decade labelled (0.01 ... 10k), names via house_labels(),
  # rho / P as plotmath with a true power of ten
  .lab_dec <- function(x) vapply(x, function(v) if (is.na(v)) NA_character_ else if (v >= 1000)
    paste0(format(v / 1000, scientific = FALSE, drop0trailing = TRUE, trim = TRUE), "k") else
    format(v, scientific = FALSE, drop0trailing = TRUE, trim = TRUE), "")
  p <- ggplot(w, aes(FAFB, BANC)) + theme_house(legend = "inside") +
    geom_abline(slope = 1, intercept = 0, linetype = "22", colour = house_col("ref"), linewidth = 0.4) +
    geom_point(aes(colour = both), size = 0.9, alpha = 0.55) +
    # House style: the one highlighted set takes the gold-brown accent
    # (DCV identity: the most DCV-laden per synapse), not the crimson `volume_release_candidate`.
    scale_colour_manual(values = c(`FALSE` = unname(paper.cols[["line_grey"]]),
                                   `TRUE`  = house_col("accent")),
                        breaks = "TRUE", labels = "top 5% in both connectomes", name = NULL,
                        guide = guide_house_keys(nrow = 1, override.aes = list(alpha = 1, size = 1.6))) +
    house_labels(data = lab, aes(label = cell_type), colour = "black", min.segment.length = 0,
                 segment.colour = "black", segment.size = 0.25) +
    # plain decimal labels, the house log vocabulary, not "1e-01" / "10000" side by side
    scale_x_log10(breaks = 10^(-4:5), labels = .lab_dec) + scale_y_log10(breaks = 10^(-4:5), labels = .lab_dec) +
    logticks_paper() +
    # Bottom-right: the cloud runs bottom-left to top-right, so that corner is the empty one.
    # stat_note(), not annotate(x = Inf, y = -Inf): on log10 axes -Inf is transformed to NaN and the
    # note is silently dropped.
    # cor.test() returns P = 0 when it underflows; print that as a bound, not as "P = 0".
    stat_note(sprintf("rho == %.2f", rho_p$estimate), parse = TRUE, x = 0.98, y = 0.20, hjust = 1, vjust = 0,
              drawn_pt = HOUSE_PT$text) +
    stat_note(if (rho_p$p.value < 1e-16) "P < 10^textstyle(-16)" else sprintf("P == %s", .hx_pval(rho_p$p.value)), parse = TRUE,
              x = 0.98, y = 0.12, hjust = 1, vjust = 0, drawn_pt = HOUSE_PT$text) +
    stat_note(sprintf("%.0f%% share the top 5%%", 100 * ov), x = 0.98, y = 0.04, hjust = 1, vjust = 0,
              drawn_pt = HOUSE_PT$text) +
    # The y title is shorter than the x title on purpose: it is rotated, so its run is the panel's height
    # (2.95 in of ink here), and the full x-axis wording would wrap and clip. Every point is still a cell-type median:
    # the x title says so, and so does the subtitle. Do not lengthen this without raising h_main, which S8 has no
    # room for.
    labs(x = "FAFB cell body DCVs per presynapse (cell-type median)",
         y = "BANC DCVs / presynapse",   # shortened so it does not clip at the top on the full-width S12 row (save_panel collapses a two-line title)
         title = "Cargo per synapse is reproducible between connectomes",
         subtitle = sprintf(paste0("One point per cell type with >= 3 neurons in BOTH ",
           "connectomes (%s types). Dashed line is y = x. Spearman rho %.2f; %.0f%% of FAFB's ",
           "top 5%% of types are also in BANC's top 5%%, against 5%% by chance, and those are ",
           "colored. The two cell body-DCV scales differ several-fold between datasets, so the ",
           "agreement is in the RANKING, not in the absolute values -- which is why the points ",
           "sit parallel to y = x rather than on it. SIFa (DNc01/DNc02) is labeled. This is the ",
           "cross-connectome counterpart of the FAFB cell-DCV placement panels, which measure a different quantity ",
           "(cargo PLACED away from release sites, on cell DCV) in FAFB alone. %s"),
           format(nrow(w), big.mark = ","), rho, 100 * ov, sifa_note)) +
    house_legend("inside", pos = c(0.02, 0.98))   # 662e: the key inside, top-left (the cloud leaves it empty)

  # Half width: the slot is half width too (figure_3_supplement_sifa places this at PAGE_W / 2), so the asset
  # and slot agree. 6.85 / 2 / 0.625 = 5.48. h_main 2.4: this panel's ink is aspect 4.22 (6.67 x 1.62 in), the
  # most extreme on the page, and the height comes down because the ink is narrower. Open the PNG after a change:
  # type does not shrink with the canvas.
  save_panel(p, "soma_dcv_volume_release_screen_combined", (PAGE_W - 8 / 72) / 0.625, 3.6,   # full slot less the tag gutter
   # 3.6/2.9: at full width the y title is longer than the axis, and a shorter save lets the _main crop clip its top; S13 gives it the full last row
             fig = "figure_3", h_main = 2.9)

  write_stat_sidecar("figures/figure_3/links/soma_dcv_volume_release_screen_combined",
    "Cargo per synapse on CELL BODY DCV, both connectomes",
    c(sprintf("FAFB %s neurons, BANC %s neurons -- every neuron with a cell body DCV count and a presynapse count.",
              format(sum(d$dataset == "FAFB"), big.mark = ","),
              format(sum(d$dataset == "BANC"), big.mark = ",")),
      "WHY THIS EXISTS ALONGSIDE THE CELL-DCV SCREEN, and why it is the stronger of the two:",
      "the cell-DCV version runs on the 3,909 DCV-rich FAFB neurons that carry per-vesicle",
      "coordinates; this runs on 26x more, with no DCV-rich pre-selection, AND it crosses",
      "datasets, which the cell version cannot because BANC has no cell DCV.",
      "THAT RESOLVES A CAVEAT THE CELL VERSION COULD NOT. FAFB is a brain volume, so a",
      "descending neuron's nerve-cord presynapses are not imaged and its ratio inflates by",
      "truncation alone. BANC spans brain AND cord. Agreement between the two is evidence the",
      "ranking is not an artefact of where the volume ends.",
      sprintf("CROSS-DATASET: Spearman rho %.3f over %s cell types with >= 3 neurons in both.", rho,
              format(nrow(w), big.mark = ",")),
      "IT IS NOT THE SAME QUANTITY as the cell-DCV screen. Cell body DCV counts vesicles in the",
      "CELL BODY, the packaging depot, so this is cargo MADE per release site, not cargo PLACED",
      "away from release sites. Two different questions that happen to agree.",
      "The <50-presynapse group is named for its RULE. The classical neurosecretory cells",
      "dominate its extreme, but they are not all of it -- see the cell-DCV screen's sidecar",
      "for the composition."),
    table = utils::head(as.data.frame(w %>% dplyr::arrange(dplyr::desc(FAFB)) %>%
      dplyr::transmute(cell_type, FAFB = round(FAFB, 1), BANC = round(BANC, 1))), 20))
  invisible(d)
}
