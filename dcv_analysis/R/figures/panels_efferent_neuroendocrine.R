########################################################################
#### figure 5: efferents, neuroendocrine versus motor                ####
########################################################################
# This page is Figure 5. If we look at influence from sensory cell classes onto efferent neurons, influence
# onto visceral endocrine neurons is more similar between brain and VNC than influence onto motor neurons,
# drawing out a "neuroendocrine axis" that links brain and body via the AN/DN group.
#
# The claim is tested. It holds:
#   endocrine brain-vs-cord Spearman +0.600, motor +0.500, difference +0.100,
#   region-shuffle P = 0.0005 (2000 shuffles), and with motor subsampled to endocrine's n the
#   motor value is +0.446 [+0.318, +0.544]; endocrine sits at the 100th percentile of it.
# The n-matched result is the load-bearing one: endocrine is the smaller class (202 vs 783), and
# a correlation of means is more stable with more neurons, so the raw contrast alone would be
# confounded by n in the direction that flatters the claim.
#
# BANC's `visceral control` super-cluster roster is `data/banc/banc_visceral_control_andn.csv`:
# 91 neurons / 30 cell types / 67 ascending + 24 descending, matching an independent count from
# BANC-project. `panel_en_nsc_andn_share()` reads the AN/DN conduit as a share of each endocrine
# cell's input.
#
# numbers.R computes its efferent rows from `.en_efferent_rich_data()` and `EN_SUM` below, so
#
#   source("R/startup/load_light.R"); source("R/figures/panels_efferent_neuroendocrine.R")
#   build_efferent_neuroendocrine_panels()
suppressMessages({ library(dplyr); library(ggplot2); library(tidyr) })

# The sub-class influence table (calculator, full graph) and the summary
# json of its n-matched null. One choice: EN_SUM is computed from EN_SRC, so repoint them together.
# numbers.R reads EN_SUM for efferent_nmatched_null_banc.
EN_SRC  <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator.csv"
EN_SUM  <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_summary.json"
EN_FIG  <- "figure_4"

#' The share of each efferent group's cell types that is DCV-rich, computed once. numbers.R calls this
#' for the dcv_rich_share_* / dcv_rich_n_types_* rows, so it is pure (no I/O beyond the threshold).
.en_efferent_rich_data <- function() {
  rc <- dcv_rich_cut("banc"); th <- rc$cut   # soma NP-DCV density
  dc <- rc$col
  if (!dc %in% names(banc.dcv)) stop(".en_efferent_rich_data: banc.dcv has no `", dc, "`.", call. = FALSE)
  b <- banc.dcv %>%
    dplyr::filter(!is.na(.data[[dc]]), .data[[dc]] > 0,
                  !is.na(cell_type), cell_type != "", !grepl("^KC", cell_type)) %>%
    dplyr::mutate(grp = dplyr::case_when(
      super_class %in% c("visceral_circulatory", "ascending_visceral_circulatory") ~ "endocrine efferent",
      super_class %in% "motor" ~ "motor efferent",
      super_class %in% c("ascending", "descending") ~ "ascending / descending",
      TRUE ~ "other intrinsic")) %>%
    dplyr::filter(!is.na(grp))
  # DCV-rich is a cell-type call, never per neuron. Median density per type against
  # the threshold, then the share of each group's types that clear it.
  ct <- b %>% dplyr::group_by(grp, cell_type) %>%
    dplyr::summarise(med = median(.data[[dc]]), n = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(rich = med > th)
  ct %>% dplyr::group_by(grp) %>%
    dplyr::summarise(pct = 100 * mean(rich), n_types = dplyr::n(),
                     n_rich = sum(rich), .groups = "drop") %>%
    dplyr::mutate(grp = factor(grp, levels = grp[order(pct)]))
}


# --------------------------------------------------------------------------------------------
# Ascending/descending input as a share of each neuroendocrine type's total input
#
# The concrete form of the "shared axis of neuroendocrine control" claim: a handful of ANs and DNs supply a
# real fraction of the input to neurosecretory cells in both ganglia.
#
# Reads a committed table, computes nothing here. `data/derived/connectivity/nsc_andn_connectivity.csv` carries
# the raw synapse count and both denominators, so this panel and its transpose (3.5) are one
# `fill =` apart.
NSC_ANDN_SRC <- "data/derived/connectivity/nsc_andn_connectivity.csv"

# `top_n` is per ganglion and exists because the cord has far more neuroendocrine types than
# the brain: drawn unfiltered it is 28 bars against 12, and the cord's y labels collide into
# an unreadable stack. Capping by AN/DN share keeps the types the panel is about and drops the tail;
# the number dropped is printed in the subtitle, so the cap is never silent.
panel_en_nsc_andn_share <- function(min_share = 0.02, label_above = 0.10, top_n = 12) {
  if (!file.exists(NSC_ANDN_SRC))
    stop("panel_en_nsc_andn_share(): ", NSC_ANDN_SRC, " ABSENT. Build it with\n",
         "  python3 python/connectivity/nsc_andn_connectivity.py\n",
         "It is not derivable from the loaders: banc.dcv drops the unannotated, and the shares ",
         "need every input the target has, not only its annotated input.", call. = FALSE)
  d <- readr::read_csv(NSC_ANDN_SRC, show_col_types = FALSE, progress = FALSE)

  # Keep only targets an AN/DN actually supplies. A type whose whole AN/DN input is a rounding
  # error is a bar of white space.
  keep <- d |>
    dplyr::group_by(post_cell_type) |>
    dplyr::summarise(tot = sum(share_of_target_input), .groups = "drop") |>
    dplyr::filter(tot >= min_share) |>
    dplyr::pull(post_cell_type)
  d <- d |> dplyr::filter(post_cell_type %in% keep)
  if (nrow(d) == 0) stop("panel_en_nsc_andn_share(): no target clears min_share = ", min_share)

  rank <- d |> dplyr::group_by(target_ganglion, post_cell_type) |>
    dplyr::summarise(tot = sum(share_of_target_input), .groups = "drop") |>
    dplyr::arrange(target_ganglion, dplyr::desc(tot))
  n_before <- dplyr::n_distinct(rank$post_cell_type)
  rank <- rank |> dplyr::group_by(target_ganglion) |> dplyr::slice_head(n = top_n) |>
    dplyr::ungroup()
  d <- d |> dplyr::filter(post_cell_type %in% rank$post_cell_type)
  n_dropped <- n_before - dplyr::n_distinct(d$post_cell_type)

  # order targets by how much AN/DN input they take, within ganglion
  ord <- d |> dplyr::group_by(post_cell_type, target_ganglion) |>
    dplyr::summarise(tot = sum(share_of_target_input), .groups = "drop") |>
    dplyr::arrange(target_ganglion, tot)
  d$post_cell_type <- factor(d$post_cell_type, levels = unique(ord$post_cell_type))
  d$src <- factor(d$pre_super_class, levels = c("ascending", "descending"))

  lab <- dplyr::filter(d, share_of_target_input >= label_above)
  tot <- dplyr::group_by(d, post_cell_type, target_ganglion) |>
    dplyr::summarise(tot = sum(share_of_target_input),
                     n = dplyr::first(target_total_input_syn), .groups = "drop")

  # One row per type and source class. d holds one row per presynaptic type, so geom_col would stack several
  # rectangles of one colour whose antialiased edges read as unexplained sub-segments. Totals do not change; `tot` is computed above.
  d <- d |> dplyr::group_by(post_cell_type, target_ganglion, src) |>
    dplyr::summarise(share_of_target_input = sum(share_of_target_input), .groups = "drop")

  # House style: stacked horizontal bars from house_bar().
  # "central brain", not "brain": no optic-lobe type is drawn
  gl <- c(brain = "central brain", cord = "nerve cord")      # the page's region pair
  d$target_ganglion <- factor(gl[as.character(d$target_ganglion)], levels = unname(gl))
  tot$target_ganglion <- factor(gl[as.character(tot$target_ganglion)], levels = unname(gl))
  rows <- dplyr::distinct(d, post_cell_type, target_ganglion)
  rows$face <- dcv_rich_label_style(as.character(rows$post_cell_type), "banc")$face
  message("  nsc share: DCV-rich (bold) ", sum(rows$face == "bold"), " of ", nrow(rows), " drawn types")
  # printed width of the longest name at the 6 pt text step (Helvetica ~0.6 em a glyph), plus a 3 pt gap
  lab_w <- max(nchar(as.character(rows$post_cell_type))) * 0.6 * HOUSE_PT$text + 3
  # No input-synapse column (no n on panels): each type's total input
  # synapses is in the stats sidecar (build_efferent_neuroendocrine_panels), with the column's header.
  p <- house_bar(d, post_cell_type, share_of_target_input, fill = src, width = 0.78) +
    # AN/DN hues from the palette, as figure 5(j) draws the same split.
    ggplot2::scale_fill_manual(values = c(ascending  = paper.cols[["ascending"]],
                                          descending = paper.cols[["descending"]]),
                               name = NULL, drop = FALSE, guide = guide_house_keys()) +
    # 0 / 50 / 100: at the 7/12 slot five ticks run into each other; bare ticks, "(%)" in the title
    ggplot2::scale_y_continuous(labels = function(b) 100 * b, breaks = c(0, 0.5, 1),
                                limits = c(0, 1), oob = scales::oob_keep, expand = ggplot2::expansion(mult = c(0, 0))) +
    ggplot2::facet_wrap(~ target_ganglion, scales = "free_y", nrow = 1) +
    # The type names are drawn as text, not as axis labels, so a DCV-rich type can be bold (the paper-wide convention,
    # face only, names stay black). A vectorised element_text face is applied from index 1
    # in each free-scale facet, so it would bold the cord rows by the brain's pattern, and ggtext cannot render in this
    # R (xfun mismatch). The axis labels are blanked and their room is given back as margin and facet spacing.
    house_text(data = rows, ggplot2::aes(x = post_cell_type, y = -0.015, label = post_cell_type, fontface = face),
               inherit.aes = FALSE, hjust = 1, colour = house_col("ink")) +
    # facet gap holds the second facet's type names; the right margin is the house 4 pt
    # and the strips are the house ones (7 pt bold, left), unclipped so "central brain" may run past its bars
    ggplot2::theme(plot.margin = ggplot2::margin(4, 8, 4, 4 + .pu(lab_w)),
                   panel.spacing.x = grid::unit(.pu(8 + lab_w), "pt"),
                   axis.text.y = ggplot2::element_blank(),
                   strip.clip = "off") +
    ggplot2::labs(
      title = "A few ascending and descending neurons supply neuroendocrine cells in both ganglia",
      subtitle = paste(
        "Per neuroendocrine (visceral/circulatory) cell type, the fraction of its TOTAL input synapses",
        "coming from ascending and descending neurons, on connections of five synapses or more.",
        "Types taking under",
        sprintf("%.0f%%", 100 * min_share), "of their input from AN/DN are not drawn, and each",
        sprintf("ganglion is capped at its top %d (%d further type%s dropped).",
                top_n, n_dropped, if (n_dropped == 1) "" else "s"),
        "The denominator is every input the type has, not only its AN/DN input."),
      x = NULL, y = "ascending + descending fraction of input synapses (%)")   # no AN/DN jargon
  attr(p, "tot") <- tot
  p
}

# The sensory-to-efferent influence matrix is drawn per target type by
# `panels_sensory_endocrine_influence.R`. `panel_en_nsc_andn_share()` below measures the AN/DN
# conduit as a share of each endocrine cell's input, not as a DCV comparison against the AN/DN
# population, because the AN/DN population as a whole is the least DCV-rich group on the page.
build_efferent_neuroendocrine_panels <- function() {
  # One panel (header). This call is the panel's only build entry point: without it nothing errors,
  # the page simply keeps the existing asset.
  #
  # The asset name `..._nsc_ascending_input_share_banc` understates its content: the panel draws ascending and
  # descending, split by target ganglion.
  # S19 d at the full-width slot less the 8 pt tag gutter
  p <- panel_en_nsc_andn_share()
  tot <- attr(p, "tot")
  write_stat_sidecar(file.path("figures", EN_FIG, "links", "soma_dcv_nsc_ascending_input_share_banc"),
    "Ascending + descending share of neuroendocrine input (BANC)", c(
    "Producer: R/figures/panels_efferent_neuroendocrine.R (panel_en_nsc_andn_share).",
    "Total input synapses per drawn cell type (the denominator; not printed on the panel):",
    sprintf("  %s (%s): %s input synapses, ascending + descending share %.0f%%", tot$post_cell_type, tot$target_ganglion,
            format(tot$n, big.mark = ","), 100 * tot$tot)))
  save_panel(p,     "soma_dcv_nsc_ascending_input_share_banc", (7 / 12 * PAGE_W - 8 / 72) / 0.625, 4.6, fig = EN_FIG, h_main = 2.8)   # 7/12 (S13 row shared with the efferent CNS-output scatter); 12 rows keep a 7 pt printed pitch
  invisible(TRUE)
}
