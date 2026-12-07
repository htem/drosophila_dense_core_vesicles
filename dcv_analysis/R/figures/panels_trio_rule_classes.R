########################################################################
#### Figure 2: the processing rule against DCV load, class by class   ####
########################################################################
#
# What the panel is for. Panel (a) asks whether the rule reproduces a region's DCV-rich rate.
# This asks the sharper question: does it reproduce the rate in the two classes the paper makes
# claims about? The answer is not the same for both, and the disagreement is the content:
#
#   Neuroendocrine: both modalities put it far right. BANC's neurosecretory cells are the
#   most DCV-rich population in the paper (97% of 70 in the brain, 81% of 117 in the cord),
#   and the fate-marked cells the rule scores are ~1.7x the population rate.
#   Motor: the EM puts motor neurons 2.6-2.9x above their region's rate; the rule puts them
#   1.0-1.2x above. So the transcriptome rule does not see the motor DCV load the EM sees,
#   a real limit of a cargo-processing rule, and it is drawn.
#
#
# The two arms are not the same kind of measurement, and the panel must not imply they are.
#   * the EM arm is a per-neuron rate on BANC's own threshold: a census.
#   * the RNA arm is a per-cell detection rate after thinning, which is depth-dependent. Each
#   atlas is thinned to its own target by its own producer (1,071 UMI for the Allen brain,
#   the 10th percentile of its non-zero nUMI, and 6,546 UMI for the Cachero cord, read off
#   the `depth_ok` boundary, not that table's 10th percentile of 10,598), so
#   motor-vs-other within an atlas is valid while the absolute level is not comparable
#   between atlases or to panel (a)'s common-depth bars.
#   Stated in the legend and quantified in the sidecar; the ratio is the number to quote.
#   * Neuroendocrine cells cannot be named in either transcriptome. The cord's neurosecretory
#   hemilineage 00B is absent from the Cachero atlas and the Allen per-cell table carries
#   cluster ids rather than cell types, so the RNA neuroendocrine row is dimm+ cells, the
#   classic peptidergic-fate marker, a proxy. It is marked as one on the panel's y label and
#   the anatomically-matched cord check (hemilineage 27X, 18% neurosecretory and 67% DCV-rich
#   in BANC) is in the sidecar, where it comes out higher, not lower.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_trio_rule_classes.R")
#   build_trio_rule_class_panels()
suppressMessages({ library(dplyr); library(ggplot2) })

TRIO_CLASS_SRC <- "data/derived/single_cell/trio_rule_motor_neuroendocrine.csv"

#' Long-form panel input: one row per (region, class, modality).
.trio_class_data <- function() {
  if (!file.exists(TRIO_CLASS_SRC))
    stop("panels_trio_rule_classes: ", TRIO_CLASS_SRC, " is absent. Run\n",
         "  Rscript R/analysis/trio_rule_motor_neuroendocrine.R")
  d <- readr::read_csv(TRIO_CLASS_SRC, show_col_types = FALSE, progress = FALSE)
  # the RNA arm at each atlas's own depth: the rows whose region has no "@ ... UMI" suffix
  rna <- d %>%
    dplyr::filter(atlas %in% c("Allen et al. 2026", "Cachero et al. 2026"),
                  region %in% c("central brain", "nerve cord"),
                  group %in% c("all neurons", "motor neurons", "dimm+ cells")) %>%
    dplyr::transmute(region, modality = "machinery+ (RNA)",
                     class = dplyr::recode(group, "all neurons" = "all neurons",
                                           "motor neurons" = "motor",
                                           "dimm+ cells" = "VC*"),
                     pct = 100 * frac_trio_ds, n = n_cells_depth_matched)
  em <- d %>%
    dplyr::filter(atlas == "BANC (EM)") %>%
    dplyr::transmute(region, modality = "DCV-rich (EM)",
                     class = dplyr::recode(group, "all neurons" = "all neurons",
                                           "motor neurons" = "motor",
                                           "neurosecretory cells" = "VC*"),
                     pct = 100 * frac_dcv_rich, n = n_cells)
  out <- dplyr::bind_rows(em, rna)
  # One row per cell of the panel, checked. A duplicated group label would silently overplot.
  stopifnot(!any(duplicated(out[, c("region", "modality", "class")])))
  out$class <- factor(out$class, levels = c("all neurons", "motor", "VC*"))
  out$region <- factor(out$region, levels = c("central brain", "nerve cord"))
  out$modality <- factor(out$modality, levels = c("DCV-rich (EM)", "machinery+ (RNA)"))
  out
}

panel_trio_rule_by_class <- function() {
  d <- .trio_class_data()
  # the baseline each class is read against, drawn as a light rule so the eye does not have to
  # travel to the "all neurons" row. It is the same number as that row, not a second estimate.
  base <- d[d$class == "all neurons", c("region", "modality", "pct")]
  names(base)[3] <- "base_pct"

  # Vertical bars: dodged vertical bars put six marks in each facet, side by side across the full slot width.
  # Class names are wrapped rather than angled: angled ticks at this width push the axis title
  # off the bottom of the saved panel. Every label is wrapped; "neuroendocrine*" has no space, so it is given an
  # explicit soft hyphen, or it would print straight through "motor" at this width.
  .CLASS_LAB <- c(`all neurons` = "all\nneurons", motor = "motor",
                  # "VC*": the legend names this class VC throughout.
                  `VC*` = "VC*")
  stopifnot(all(levels(d$class) %in% names(.CLASS_LAB)))
  d$class_lab <- factor(.CLASS_LAB[as.character(d$class)],
                        levels = unname(.CLASS_LAB[levels(d$class)]))
  # House style: the bars come from house_bar() (dodged, vertical); the builder sets data, facets,
  # colour roles and labels. Region names are the precise ones, "central brain" / "nerve cord":
  # the RNA arm is the Allen central-brain atlas and the EM arm is BANC
  # banc_region == "central_brain" (R/analysis/trio_rule_motor_neuroendocrine.R), so neither includes the optic lobe.
  # The all-neuron rules are neutral ink, told apart by dash (a gold-brown dashed line would read as the
  # DCV-rich threshold). Keyed on the legend's second line.
  base$ref <- c(`DCV-rich (EM)` = "all neurons, EM", `machinery+ (RNA)` = "all neurons, RNA")[as.character(base$modality)]
  p <- house_bar(d, class_lab, pct, fill = modality, position = "dodge", horizontal = FALSE, width = 0.62)
  # the baseline each class is read against, as a horizontal rule per modality. It is the same
  # number as the "all neurons" bar, not a second estimate. Drawn under the bars, and keyed by
  # linetype on the legend's second line ("all-neuron rate"), so the dashed lines are named.
  p$layers <- c(geom_hline(data = base, aes(yintercept = base_pct, linetype = ref),
                           colour = house_col("mark_dark"), linewidth = 0.3), p$layers)
  p <- p +
    # facet_wrap(ncol = 1), not facet_grid(region ~ .) with switch = "y": a switched strip puts
    # the region name rotated down the left edge, where at this slot width it is cut by the panel border.
    # A top strip is horizontal and cannot clip.
    facet_wrap(~ region, ncol = 1, strip.position = "top") +
    # Gold-brown for the DCV call, grey for the RNA one (house style):
    # BANC blue and glutamate teal read as a dataset and a transmitter, neither of which this is.
    scale_fill_manual(values = c(`DCV-rich (EM)` = house_col("accent"),
                                 `machinery+ (RNA)` = house_col("mark")),
                      name = NULL, guide = guide_house_keys(order = 1)) +
    scale_colour_manual(values = c(`DCV-rich (EM)` = house_col("accent"),
                                   `machinery+ (RNA)` = house_col("mark")),
                        guide = "none") +
    scale_linetype_manual(values = c(`all neurons, EM` = "dashed", `all neurons, RNA` = "dotted"), name = NULL,
                          guide = guide_house_keys(order = 2, override.aes = list(colour = house_col("mark_dark"), linewidth = 0.35))) +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100),
                       expand = expansion(mult = c(0, 0.04))) +
    labs(y = "neurons in class (%)", x = NULL,   # says what is counted
         # The RNA bars are machinery detection, not the Nplp1 rule of panel (a): the cord input
         # (cachero_percell_scores.csv.gz) carries the trio and dimm but no Nplp1, and cord_percell_scored_genes.csv.gz
         # has no row correspondence with it (292,916 vs 218,664 rows). Adding Nplp1 to cachero_percell_scores.py would
         # allow the panel (a) rule. Machinery detection is the right term for a class comparison: the switch says
         # whether a neuron runs the programme, the machinery how much cargo it makes, and this panel asks whether the
         # classes that make the most vesicles also carry the most machinery.
    title = "Motor and neuroendocrine neurons by processing capacity",
         subtitle = paste("Per class, the share of neurons the connectome calls DCV-rich and",
                          "the share of cells the trio rule calls positive. Gray lines mark each",
                          "modality's all-neuron rate in that region, dashed EM and dotted RNA. *Neuroendocrine is",
                          "BANC's neurosecretory cells on the EM side and dimm+ cells on the",
                          "RNA side -- neither transcriptome names neuroendocrine cells, so",
                          "the RNA row is a fate-marker proxy. RNA rates are detection after",
                          "thinning each atlas to its own target depth, which differs between",
                          "them, so they are comparable within an atlas and not between.")) +
    # Two legend lines, the house maximum: the two modality keys on the first, the dashed
    # all-neuron rule on the second. Anchored at the plot's left edge, which has the y-axis
    # title's width to spare; house_bar() supplies theme_house() and the one-line key geometry.
    # house strips (7 pt bold, left); no plain override
    theme(legend.location = "plot", legend.box = "vertical", legend.box.just = "left",
          legend.spacing.y = grid::unit(.pu(1), "pt"))
  attr(p, "stats") <- list(d = d, src = readr::read_csv(TRIO_CLASS_SRC, show_col_types = FALSE,
                                                        progress = FALSE))
  p
}

build_trio_rule_class_panels <- function() {
  p <- panel_trio_rule_by_class()
  # 4 of 12 columns on figure 4's row, saved at slot / PANEL_SCALE. The width is fixed by that contract;
  # height is the free dimension, matched to its row neighbour np_proc_motor_enrichment_combined, so the two
  # stacked facets do not compress their three class labels. The saved total keeps its 1.7 in title and label
  # block above h_main.
  save_panel(p, "cell_dcv_trio_rule_by_class_banc_rna", (4 / 12 * PAGE_W - 8 / 72) / 0.625, 5.3,   # less the 8 pt tag gutter
             fig = "figure_2", h_main = 3.15, axis_one_line = TRUE)   # h_main 3.15 matches its row neighbour
  s <- attr(p, "stats")
  .v <- function(reg, cls, mod) {
    x <- s$d$pct[s$d$region == reg & s$d$class == cls & s$d$modality == mod]
    if (!length(x)) NA_real_ else x[1]
  }
  .n <- function(reg, cls, mod) {
    x <- s$d$n[s$d$region == reg & s$d$class == cls & s$d$modality == mod]
    if (!length(x)) NA_integer_ else x[1]
  }
  .row <- function(reg, cls) sprintf(
    "  %-14s %-15s EM %5.1f%% (n = %6s, %.1fx base)   RNA %5.1f%% (n = %7s, %.2fx base)",
    reg, cls, .v(reg, cls, "DCV-rich (EM)"),
    format(.n(reg, cls, "DCV-rich (EM)"), big.mark = ","),
    .v(reg, cls, "DCV-rich (EM)") / .v(reg, "all neurons", "DCV-rich (EM)"),
    .v(reg, cls, "rule-positive (RNA)"),
    format(.n(reg, cls, "rule-positive (RNA)"), big.mark = ","),
    .v(reg, cls, "rule-positive (RNA)") / .v(reg, "all neurons", "rule-positive (RNA)"))
  .g <- function(reg, grp, col) {
    x <- s$src[[col]][s$src$region == reg & s$src$group == grp]
    if (!length(x) || is.na(x[1])) NA_real_ else 100 * x[1]
  }
  write_stat_sidecar(
    file.path("figures", "figure_2", "links", "cell_dcv_trio_rule_by_class_banc_rna"),
    "Motor and neuroendocrine neurons: what the EM measures and what processing CAPACITY predicts",
    c("THE RULE: amon + Pal2 + 7B2, a cell positive when at least two of the three are detected",
      "after thinning. Adopted 2026-09-21 in place of amon alone.",
      "",
      .row("central brain", "motor"),
      .row("central brain", "VC*"),
      .row("nerve cord", "motor"),
      .row("nerve cord", "VC*"),
      "",
      "READ THE RATIOS, NOT THE LEVELS, ACROSS ARMS. The EM rate is a census; the RNA rate is a",
      "detection rate and moves with sequencing depth. Neuroendocrine cells come out high in",
      "both arms. MOTOR NEURONS DO NOT: the EM puts them 2.6x (brain) and 2.9x (cord) above",
      "their region's rate, the rule 1.0x and 1.1x. A cargo-processing rule does not reproduce",
      "the motor DCV load, and that is a limit of the rule rather than a doubt about the EM.",
      "",
      "DENOMINATORS AND ANNOTATIONS.",
      "  EM motor: BANC `super_class == motor` -- 104 brain, 695 cord neurons with a scored cell body.",
      "  EM neuroendocrine: BANC `cell_sub_class` carrying neurosecretory_cell -- 70 and 117.",
      "  RNA motor: rhea & futsch & twit all detected (Nguyen et al. 2024 markers) -- a MARKER",
      "    call, not an annotation. 2,279 of 288,018 Allen brain cells (0.8%) and 17,529 of",
      "    218,664 Cachero cord cells (8.0%).",
      "  RNA neuroendocrine: dimm+ cells -- a PROXY. 343 Allen brain cells, 968 Cachero cord",
      "    cells. Neither atlas can name neuroendocrine cells: the cord's neurosecretory",
      "    hemilineage 00B (39 of its 55 BANC neurons are annotated neurosecretory) is ABSENT",
      "    from the Cachero atlas -- 00A, which is present, holds zero neurosecretory cells in",
      "    BANC and is 16% DCV-rich, so it is not a substitute.",
      "",
      "THE ANATOMICALLY-MATCHED CORD CHECK, which the dashed proxy does not understate:",
      sprintf("  hemilineage 27X (18%% neurosecretory and 67%% DCV-rich in BANC): %.1f%% trio-positive",
              .g("nerve cord", "hemilineage 27X", "frac_trio_ds")),
      sprintf("  against %.1f%% for all cord cells at the same depth.",
              .g("nerve cord", "all neurons", "frac_trio_ds")),
      "",
      "DEPTH. Each atlas is thinned to ITS OWN target and the two differ: the Allen brain",
      "target is 1,071 UMI, which IS the 10th percentile of its non-zero nUMI; the Cachero cord",
      "target is 6,546 UMI, read off the depth_ok boundary rather than asserted -- it is NOT",
      "that table's 10th percentile, which is 10,598. Figure 2(a) instead uses a",
      "CROSS-ATLAS common depth of 2,817 UMI, so its bars and these dots are not on one scale.",
      "At 2,817 UMI the cord numbers are",
      sprintf("  all cells %.1f%%, motor %.1f%%, hemilineage 27X %.1f%%",
              .g("nerve cord @ 2817 UMI", "all neurons", "frac_trio_ds"),
              .g("nerve cord @ 2817 UMI", "motor neurons", "frac_trio_ds"),
              .g("nerve cord @ 2817 UMI", "hemilineage 27X", "frac_trio_ds")),
      "-- the cord all-cell figure agrees with panel (a)'s 12.2% bar, which is the check that",
      "the two depths differ only as intended. The motor ratio RISES at the lower depth (1.2x",
      "against 1.1x) and the 27X ratio rises to 4.9x, so the panel's own depth is the",
      "CONSERVATIVE choice for both claims.",
      "",
      "dimm AGAINST THE RULE, at cell level and depth-matched. dimm+ cells are 1.7x (brain) and",
      "1.65x (cord) likelier to be rule-positive than dimm- cells -- so dimm does mark",
      "peptidergic cells. But dimm is detected in only 0.13% of brain and 0.47% of cord cells,",
      "and just 0.8% of rule-positive cord cells are dimm+. Across the 32 paired cord",
      "hemilineages dimm's correlation with BANC cell body DCV density is +0.025 -- nothing. (The",
      "hemilineage-level CrebA figure is NOT quoted: the gene screen was recomputed on the",
      "correct density metric and CrebA was not among the genes recomputed. The cell-level CrebA",
      "numbers in the table below are measured here and stand.) Both facts hold at once: dimm",
      "marks a small, genuinely peptidergic set -- the",
      "neuroendocrine cells -- and does not track vesicle load across the cell-type pool,",
      "because most DCV-rich neurons are not dimm+. The fate marker and the cargo-processing",
      "machinery are not the same axis.",
      "",
      "Source: data/derived/single_cell/trio_rule_motor_neuroendocrine.csv",
      "        (R/analysis/trio_rule_motor_neuroendocrine.R)"),
    table = as.data.frame(s$src[, c("atlas", "region", "group", "n_cells",
                                    "n_cells_depth_matched", "frac_dcv_rich", "frac_trio_ds",
                                    "frac_amon_ds", "frac_dimm_ds", "frac_CrebA_ds")]))
  invisible(p)
}
