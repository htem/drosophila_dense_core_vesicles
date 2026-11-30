########################################################################
#### FIGURE 5: efferents, neuroendocrine versus motor                ####
########################################################################
# THIS PAGE IS FIGURE 5 (the quote below calls it "figure 6").
# ASB: *"The theme of figure 6 will be efferent neurons, neuroendocrine versus motor.
# The idea is that if we look at influence from sensory cell classes onto efferent neurons, we see
# that influence onto visceral endocrine neurons is more similar, between brain and VNC, than
# motor neurons ... draw out this clear 'neuroendocrine axis' that links brain and body via this
# AN/DN group."*
#
# THE CLAIM IS TESTED (a real number is not automatically a finding). It holds:
#   endocrine brain-vs-cord Spearman +0.600, motor +0.500, difference +0.100,
#   region-shuffle P = 0.0005 (2000 shuffles), and with motor SUBSAMPLED to endocrine's n the
#   motor value is +0.446 [+0.318, +0.544] -- endocrine sits at the 100th percentile of it.
# The n-matched result is the load-bearing one: endocrine is the smaller class (202 vs 783), and
# a correlation of means is more stable with more neurons, so the raw contrast alone would be
# confounded by n in the direction that flatters the claim.
#
# BANC's `visceral control` super-cluster roster is `data/banc/banc_visceral_control_andn.csv`:
# 91 neurons / 30 cell types / 67 ascending + 24 descending, matching an independent count from
# BANC-project. `panel_en_nsc_andn_share()` reads the AN/DN conduit as a share of each endocrine
# cell's input.
#
# numbers.R COMPUTES its efferent rows from `.en_efferent_rich_data()` and `EN_SUM` below, so
# both must stay here.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_efferent_neuroendocrine.R")
#   build_efferent_neuroendocrine_panels()
suppressMessages({ library(dplyr); library(ggplot2); library(tidyr) })

# The sub-class influence table (calculator, full graph) and the summary
# json of its n-matched null. ONE choice: EN_SUM is computed from EN_SRC, so repoint them together.
# numbers.R reads EN_SUM for efferent_nmatched_null_banc.
EN_SRC  <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator.csv"
EN_SUM  <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_summary.json"
EN_FIG  <- "figure_4"

#' The share of each efferent group's cell types that is DCV-rich, computed ONCE. Its panel
#' (`soma_dcv_efferent_rich_banc`) retired 2026-10-25; numbers.R calls this for the
#' dcv_rich_share_* / dcv_rich_n_types_* rows, so it is pure (no I/O beyond the threshold).
#'
#' SPLIT OUT 2026-09-22 BECAUSE THE PANEL WAS THE ONLY RECORD OF ITS OWN NUMBERS. The body
#' quotes all four ("86% of the 58 endocrine efferent types ... 15% of 993 ascending and
#' descending ones"), and they existed nowhere but the rendered image: no sidecar, so
#' `numbers.R` could not read them and no grep of the repo could find them. A session checking
#' that sentence searched every `_stats.txt` and concluded the numbers were unsourced -- the
#' absence was the SIDECAR, not the number.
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
  # DCV-RICH IS A CELL-TYPE CALL, NEVER PER NEURON. Median density per type against
  # the threshold, then the share of each group's TYPES that clear it.
  ct <- b %>% dplyr::group_by(grp, cell_type) %>%
    dplyr::summarise(med = median(.data[[dc]]), n = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(rich = med > th)
  ct %>% dplyr::group_by(grp) %>%
    dplyr::summarise(pct = 100 * mean(rich), n_types = dplyr::n(),
                     n_rich = sum(rich), .groups = "drop") %>%
    dplyr::mutate(grp = factor(grp, levels = grp[order(pct)]))
}


# --------------------------------------------------------------------------------------------
# ASCENDING/DESCENDING INPUT AS A SHARE OF EACH NEUROENDOCRINE TYPE'S TOTAL INPUT
#
# The collaborator's page-1 and page-2 bar charts, which are the concrete form of the "shared
# axis of neuroendocrine control" claim: a handful of ANs and DNs supply a real fraction of the
# input to neurosecretory cells in BOTH ganglia.
#
# READS A COMMITTED TABLE, computes nothing here. `data/derived/connectivity/nsc_andn_connectivity.csv` carries
# the raw synapse count and BOTH denominators, so this panel and its transpose (3.5) are one
# `fill =` apart. Six of eight of the collaborator's own printed bar totals reproduce from it to
# the synapse.
NSC_ANDN_SRC <- "data/derived/connectivity/nsc_andn_connectivity.csv"

# `top_n` is per GANGLION and exists because the cord has far more neuroendocrine types than
# the brain: drawn unfiltered it is 28 bars against 12, and the cord's y labels collide into
# an unreadable stack. The mock draws about a dozen a side. Capping by AN/DN share keeps the
# types the panel is ABOUT and drops the tail; the number dropped is printed in the subtitle,
# so the cap is never silent.
panel_en_nsc_andn_share <- function(min_share = 0.02, label_above = 0.10, top_n = 12) {
  if (!file.exists(NSC_ANDN_SRC))
    stop("panel_en_nsc_andn_share(): ", NSC_ANDN_SRC, " ABSENT. Build it with\n",
         "  python3 python/connectivity/nsc_andn_connectivity.py\n",
         "It is not derivable from the loaders: banc.dcv drops the unannotated, and the shares ",
         "need every input the target has, not only its annotated input.", call. = FALSE)
  d <- readr::read_csv(NSC_ANDN_SRC, show_col_types = FALSE, progress = FALSE)

  # KEEP ONLY TARGETS AN AN/DN ACTUALLY SUPPLIES. A type whose whole AN/DN input is a rounding
  # error is a bar of white space, and the mock draws none of them.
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

  # ONE ROW PER TYPE AND SOURCE CLASS (aesthetic review 2026-11-04). d holds one row per PRESYNAPTIC TYPE, so geom_col stacked several
  # rectangles of one color and their antialiased edges read as unexplained sub-segments. Totals do not change; `tot` is computed above.
  d <- d |> dplyr::group_by(post_cell_type, target_ganglion, src) |>
    dplyr::summarise(share_of_target_input = sum(share_of_target_input), .groups = "drop")

  # HOUSE STYLE (2026-10-21): stacked horizontal bars from house_bar(); the total-input count is a right-hand
  # COLUMN outside the 0-100% axis (clip off) at the 6 pt annotation size in dark grey -- it printed at ~3 pt
  # in light grey before, and the axis ran to 120% to make room for it.
  # "central brain", not "brain": no optic-lobe type is drawn (aesthetic review 2026-11-04)
  gl <- c(brain = "central brain", cord = "nerve cord")      # the page's region pair (aesthetic review)
  d$target_ganglion <- factor(gl[as.character(d$target_ganglion)], levels = unname(gl))
  tot$target_ganglion <- factor(gl[as.character(tot$target_ganglion)], levels = unname(gl))
  rows <- dplyr::distinct(d, post_cell_type, target_ganglion)
  rows$face <- dcv_rich_label_style(as.character(rows$post_cell_type), "banc")$face
  message("  nsc share: DCV-rich (bold) ", sum(rows$face == "bold"), " of ", nrow(rows), " drawn types")
  # printed width of the longest name at the 6 pt text step (Helvetica ~0.6 em a glyph), plus a 3 pt gap
  lab_w <- max(nchar(as.character(rows$post_cell_type))) * 0.6 * HOUSE_PT$text + 3
  # THE INPUT-SYNAPSE COLUMN IS GONE (2026-11-09 style pass, ASB panel rule: no n on panels): each type's total input
  # synapses is in the stats sidecar (build_efferent_neuroendocrine_panels), with the column's header.
  p <- house_bar(d, post_cell_type, share_of_target_input, fill = src, width = 0.78) +
    # AN/DN HUES FROM THE PALETTE, as figure 5(j) draws the same split (ASB, 2026-10-16: restore
    # category colours; the morning's two greys were reverted the same day).
    ggplot2::scale_fill_manual(values = c(ascending  = paper.cols[["ascending"]],
                                          descending = paper.cols[["descending"]]),
                               name = NULL, drop = FALSE, guide = guide_house_keys()) +
    # 0 / 50 / 100: at the 7/12 slot five ticks run into each other; bare ticks, "(%)" in the title
    ggplot2::scale_y_continuous(labels = function(b) 100 * b, breaks = c(0, 0.5, 1),
                                limits = c(0, 1), oob = scales::oob_keep, expand = ggplot2::expansion(mult = c(0, 0))) +
    ggplot2::facet_wrap(~ target_ganglion, scales = "free_y", nrow = 1) +
    # THE TYPE NAMES ARE DRAWN AS TEXT, NOT AS AXIS LABELS, so a DCV-rich type can be BOLD (the paper-wide convention,
    # face only, names stay black; aesthetic review 2026-11-04). A vectorised element_text face is applied from index 1
    # in EACH free-scale facet, so it would bold the cord rows by the brain's pattern, and ggtext cannot render in this
    # R (xfun mismatch). The axis labels are blanked and their room is given back as margin and facet spacing.
    house_text(data = rows, ggplot2::aes(x = post_cell_type, y = -0.015, label = post_cell_type, fontface = face),
               inherit.aes = FALSE, hjust = 1, colour = house_col("ink")) +
    # facet gap holds the second facet's type names; with the count column gone the right margin is the house 4 pt
    # and the strips are the house ones (7 pt bold, left), unclipped so "central brain" may run past its bars
    ggplot2::theme(plot.margin = ggplot2::margin(4, 8, 4, 4 + .pu(lab_w)),
                   panel.spacing.x = grid::unit(.pu(8 + lab_w), "pt"),
                   axis.text.y = ggplot2::element_blank(),
                   strip.clip = "off") +
    ggplot2::labs(
      title = "A few ascending and descending neurons supply neuroendocrine cells in both ganglia",
      subtitle = paste(
        "Per neuroendocrine (visceral/circulatory) cell type, the share of its TOTAL input synapses",
        "coming from ascending and descending neurons, on connections of five synapses or more.",
        "Types taking under",
        sprintf("%.0f%%", 100 * min_share), "of their input from AN/DN are not drawn, and each",
        sprintf("ganglion is capped at its top %d (%d further type%s dropped).",
                top_n, n_dropped, if (n_dropped == 1) "" else "s"),
        "The denominator is every input the type has, not only its AN/DN input."),
      x = NULL, y = "ascending + descending share of input synapses (%)")   # no AN/DN jargon (review 2026-11-04)
  attr(p, "tot") <- tot
  p
}

# The sensory-to-efferent influence matrix is drawn per TARGET TYPE by
# `panels_sensory_endocrine_influence.R`. `panel_en_nsc_andn_share()` below measures the AN/DN
# conduit as a SHARE of each endocrine cell's input, not as a DCV comparison against the AN/DN
# population, because the AN/DN population as a whole is the least DCV-rich group on the page.
build_efferent_neuroendocrine_panels <- function() {
  # One panel (header). This call is the panel's only build entry point: without it nothing errors,
  # the page simply keeps the old asset.
  #
  # ITS NAME IS WRONG. The asset is `..._nsc_ascending_input_share_banc`
  # but the panel draws ASCENDING AND DESCENDING, split by target ganglion -- which is how its
  # subject came to be mistaken for an ascending-only roster. Renaming it moves a placed asset and
  # its legend, so it is a separate change.
  # S19 d at the full-width slot LESS the 8 pt tag gutter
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
