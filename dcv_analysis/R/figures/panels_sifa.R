# =============================================================================
# SIFa volume-transmission panels (supplement-11, beside figure 5)
# -----------------------------------------------------------------------------
# The SIFa case study is the paper's "action" vignette: one peptidergic type (DNc01/02),
# followed from release to reach to receptor. The analysis, its data tables and the working README are in
# figures/figure_sifa/; this script is the panel source of truth.
#
# Four panels, in story order:
#   (a) release is diffuse -- DCVs sit along the arbour, not at synapses
#   (b) near != targeted -- enrichment vs a per-neuropil co-location null, plus the
#       within-type / both-hemisphere reproducibility axis (the co-location tenet)
#   (c) the in-reach core set -- and its top two are SIFa's own synaptic partners
#   (d) the receptor layer -- SIFaR across VNC hemilineages (panels_sifar_vnc.R, run
#       separately; its asset lands beside these under figure_3/links/)
#
# All three panels here are FAFB cell-DCV (per-vesicle coordinates are FAFB-only).
#
#   Rscript R/figures/panels_sifa.R
# =============================================================================
source("R/startup/load_light.R")
suppressMessages({ library(ggplot2); library(dplyr); library(readr); library(ggrepel) })

FIG <- "figure_3"   # Figure S11 is related to figure 4

panel_sifa_release_ecdf <- function() {
  rel <- read_csv_robust("data/derived/sifa/sifa_dcv_release_sites.csv.gz")   # readr dies on .csv.gz on O2
  frac_near <- mean(rel$near_presyn, na.rm = TRUE)
  p <- ggplot(rel, aes(dist_to_presyn_nm / 1000)) +
    # ink, not the olive accent: olive is "top 5% in both connectomes" in (a) on the same page
    stat_ecdf(geom = "step", colour = house_col("ink"), linewidth = 0.9) +
    ref_vline(0.2, "guide") +
    house_text(data = data.frame(x = 0.2, y = 0.98), aes(x, y), label = "200 nm", hjust = -0.1, vjust = 1,
               colour = "grey40", inherit.aes = FALSE) +
    # decimal labels, not 1e-02: the house log-label format across supplement-11/-5
    scale_x_log10(labels = scales::label_number(drop0trailing = TRUE)) +
    coord_cartesian(xlim = c(0.05, NA)) +   # the first 35% of the range (0.02-0.05 um) was flat at zero
    logticks_paper("b") +
    # No conclusion text on the panel. The
    # "only 0.4% of DCVs within 200 nm" line is the panel's reading, and a reading belongs in
    # the legend. It is in the subtitle below, which is what assemble_manuscript.R collects, and
    # in the stats sidecar, so the number has one home instead of three that can disagree.

    # The count is computed, not typed, so the subtitle's count and the percentage beside it share one
    # denominator.
    labs(title = "SIFa releases diffusely, not at synapses",
         subtitle = paste(sprintf("each of %s SIFa cell-DCVs: distance to the nearest SIFa presynapse (ECDF). Only %.2f%% lie within 200 nm of one (dotted line), so the peptide is not released at its own synapses.",
                                  format(nrow(rel), big.mark = ","), 100 * frac_near)),
         x = "distance to nearest presynapse (µm, log)",
         y = "cumulative fraction") +
    theme_house()
  # axis_one_line, with a short x title: a long title either wraps to two lines or, with the flag
  # on, is clipped silently in the asset. The panel, its subtitle and every axis on it are
  # SIFa's, so a second "SIFa" in the title carries nothing.
  # h_main 3.3: one ECDF curve does not need more height at the fixed scale, and the row matches
  # its partner (b).
  save_panel(p, "cell_dcv_sifa_release_ecdf_fafb", w = (PAGE_W / 2 - 8 / 72) / 0.625, h = 4.2, fig = FIG, h_main = 3.3,
             axis_one_line = TRUE)
}


# q (or P) as plotmath: "0.012" when >= 0.001, else m %*% 10^e. A candidate for house_plots.R (library request).
.hx_q <- function(q) vapply(q, function(v) {
  if (is.na(v)) return('"NA"'); if (v >= 1e-3) return(sprintf('"%.3f"', v))
  e <- floor(log10(v)); m <- round(v / 10^e); if (m == 10) { m <- 1; e <- e + 1 }
  sprintf("%d %%*%% 10^textstyle(%d)", as.integer(m), as.integer(e)) }, "")   # textstyle(): the exponent at full size -- a plotmath superscript prints at 70%, under the 5 pt floor

panel_sifa_core_targets <- function() {
  core <- readr::read_csv("data/derived/sifa/sifa_core_targets.csv", show_col_types = FALSE) %>%
    dplyr::arrange(med_enrich_app) %>%
    dplyr::mutate(cell_type = factor(cell_type, levels = cell_type),
                  kind = factor(kind, levels = c("wired synaptic partner",
                                                 "non-wired volume candidate")))
  # Purpose-named palette keys (not `gaba` or `highlight`, which mean other things in the paper): wired vs
  # non-wired keep their purpose palette keys. Row labels carry an "(asc.)" suffix (below) instead of super-class
  # hues, so labels are black.
  kcol <- c(`wired synaptic partner`     = unname(paper.cols[["sifa_wired_partner"]]),
            `non-wired volume candidate` = unname(paper.cols[["sifa_volume_candidate"]]))
  remnant <- core %>% dplyr::filter(kind == "non-wired volume candidate")
  wired   <- core %>% dplyr::filter(kind == "wired synaptic partner")
  # One of the nine clears the bilateral criterion vacuously. `hemi_ok` is TRUE for every row,
  # but `both_hemis` is FALSE for lLN2F_b: that type has a single member, present on one side, so
  # `frac_apposed` is 1.0 by construction and "apposed on both hemispheres" has nothing to be true
  # of. Named rather than dropped: excluding it would move a count the manuscript quotes.
  one_sided <- core %>% dplyr::filter(!as.logical(both_hemis))
  # Counts are computed, not typed: the panel plots every row of the CSV (two wired partners and seven
  # non-wired candidates), and `sifa_core_target_types` is nrow of the same file, so subtitle, panel and number
  # agree. "The top two" is likewise derived rather than asserted.
  asc <- core$cell_type[core$super_class == "ascending"]

  # ascending types carry an "(asc.)" suffix instead of a red/green label colour (unkeyed, CVD-unsafe)
  core$cell_type <- factor(as.character(core$cell_type), levels = levels(core$cell_type),
                           labels = ifelse(levels(core$cell_type) %in% as.character(asc), paste(levels(core$cell_type), "(asc.)"),
                                           levels(core$cell_type)))
  p <- ggplot(core, aes(med_enrich_app, cell_type, colour = kind)) + theme_house(legend = "inside") +
    geom_segment(aes(x = 1, xend = med_enrich_app, yend = cell_type),
                 colour = "black", linewidth = 0.4) +
    geom_point(aes(fill = kind), shape = 21, colour = house_col("ink"), stroke = 0.5, size = 3.2) +
    # One decimal below 10x. At "%.0f" the five non-wired candidates would all print "3x", five
    # identical numbers on rows sorted by an ordering the reader could not see. The two wired types
    # are ~100x and ~54x, where a decimal is noise, so the precision follows the magnitude. Each row
    # carries its own Poisson q (the per-type median of the per-neuron q vs the neuropil null, from
    # sifa_core_set.py).
    # value on mark at 6 pt; q as a true power of ten (plotmath), never 7e-49
    house_text(aes(label = sprintf('"%s, " * q == %s',
                                   ifelse(med_enrich_app < 10, sprintf("%.1f\u00d7", med_enrich_app), sprintf("%.0f\u00d7", med_enrich_app)),
                                   .hx_q(med_q_app))),
               parse = TRUE, hjust = -0.12, colour = "black", show.legend = FALSE) +
    scale_x_log10(expand = expansion(mult = c(0.02, 0.60)),   # 0.30 -> 0.60: room for the plotmath q label
                  labels = scales::label_number(drop0trailing = TRUE)) +
    annotation_logticks(sides = "b", colour = "black", linewidth = 0.3,
                        short = unit(1, "pt"), mid = unit(1.8, "pt"), long = unit(2.6, "pt")) +
    scale_fill_manual(values = kcol, name = NULL, guide = guide_house_keys(nrow = 2)) +
    guides(colour = "none") +
    # Labels are ordered by the factor levels, which is the order ggplot draws the discrete breaks in (here the
    # same as the row order of `core`, because the factor was built from the arranged frame).
    # The subtitle names the ascending type (8 central-brain-intrinsic to 1 ascending), so colour is never the
    # sole encoding.
    labs(title = "The in-reach candidate set",
         subtitle = sprintf(paste("%d cell types passing the three-axis filter (>= 50%% of members",
                          "apposed on both hemispheres; median\nenrichment >= 2 with median Poisson",
                          "q < 0.05 vs the co-location null; dosage floors). %d of them are",
                          "SIFa's\nown synaptic partners (co-fasciculation); the other %d are a weak",
                          "non-wired antennal-lobe remnant at %.1f-%.1fx\n(Poisson q %.0e to %.3f,",
                          "printed per row).%s%s Who responds needs receptor data."),
                          nrow(core), nrow(wired), nrow(remnant),
                          min(remnant$med_enrich_app), max(remnant$med_enrich_app),
                          min(remnant$med_q_app), max(remnant$med_q_app),
                          if (length(asc))
                            sprintf(" %s %s ascending (marked asc.), the rest central-brain intrinsic.",
                                    paste(asc, collapse = ", "),
                                    if (length(asc) == 1) "is" else "are") else "",
                          if (nrow(one_sided))
                            sprintf(" %s is present on ONE side only, so its bilateral criterion is vacuous.",
                                    paste(one_sided$cell_type, collapse = ", ")) else ""),
         x = "enrichment vs co-location null (log)", y = NULL) +
    # (ascending types are suffixed "(asc.)"; labels are not coloured by super class)
    house_legend("inside", pos = c(0.98, 0.04)) +
    theme(axis.title.y = element_blank())
  # Half width: 6.85 / 2 / 0.625 = 5.48, matching slot_in = PAGE_W / 2
  # in figure_3_supplement_sifa; the contract binds at both ends, and a slot change that is
  # not matched here silently rescales the type to (slot / saved).
  # h_main 3.0: the canvas is half width, so the same point sizes take a larger share of it and need less
  # height. Open the PNG at drawn size after a change.
  save_panel(p, "cell_dcv_sifa_core_targets_fafb", w = (PAGE_W / 2 - 8 / 72) / 0.625, h = 3.7, fig = FIG, h_main = 3.0,
             axis_one_line = TRUE)
}


# ---------------------------------------------------------------------------------------------
# (c) Distance from SIFa's DCVs to the arbours of cell types whose SIFaR expression is known (cell types
# with RNA-seq data). Producer: R/analysis/sifa_dcv_distance_to_types.R. One point
# per neuron: the fraction of its arbour points (synapse positions) within 2 um of the nearest
# DNc01/02 DCV, by cell type, ordered by the type's SIFaR level; grey band = the brain-wide
# background (every other central-brain / visual-projection neuron, subsampled). Two arms, two
# atlases: central-brain split-GAL4 RNA-seq (log1p SIFaR) and the optic lobe (Kurmangaliyev 2020
# pseudobulk at 96 h APF). The x is rank within arm so the two scales share one axis.
panel_sifa_distance_types <- function() {
  d <- readr::read_csv("data/derived/sifa/sifa_dcv_distance_to_types_fafb.csv", show_col_types = FALSE)
  bg <- d %>% dplyr::filter(arm == "background")
  tg <- d %>% dplyr::filter(arm != "background", !is.na(sifar_level), !is.na(sifar_type))
  # types with >= 3 scored neurons; keep the 14 central-brain types and the 16 optic types with
  # the widest SIFaR spread (the atlas has 55 named types; a 70-type strip is unreadable)
  ty_all <- tg %>% dplyr::group_by(arm, sifar_type) %>%
    dplyr::summarise(n = dplyr::n(), sifar_level = sifar_level[1],
                     med = median(frac_within_2um), .groups = "drop") %>%
    dplyr::filter(n >= 3)
  ty <- ty_all %>% dplyr::group_by(arm) %>%
    dplyr::arrange(dplyr::desc(sifar_level), .by_group = TRUE) %>%
    dplyr::mutate(rank = dplyr::row_number()) %>%
    dplyr::filter(!grepl("optic", arm) | rank <= 8 | rank > dplyr::n() - 8) %>%
    dplyr::mutate(rank = dplyr::row_number()) %>% dplyr::ungroup() %>%
    dplyr::mutate(arm = factor(arm, levels = c("central brain (split-GAL4 RNA-seq)", "optic lobe (Kurmangaliyev 2020)"),
                               labels = c("central brain, split-GAL4 RNA-seq", "optic lobe, Kurmangaliyev 2020")))
  # join on type and arm: joining on type alone would give the optic facet an "NA"
  # column of neurons whose type name also occurs in the other arm's table.
  tg <- tg %>% dplyr::mutate(arm = factor(arm, levels = c("central brain (split-GAL4 RNA-seq)", "optic lobe (Kurmangaliyev 2020)"),
                                          labels = levels(ty$arm))) %>%
    dplyr::inner_join(ty %>% dplyr::select(sifar_type, arm, rank, med), by = c("sifar_type", "arm"))
  # A discrete x per facet, not a numeric rank with per-arm labels: a numeric scale is shared by
  # both facets, which would print both arms' type names on top of each other at every
  # rank. Levels are ordered arm-by-arm by rank, and free_x drops the other arm's levels.
  lv <- ty %>% dplyr::arrange(arm, rank) %>% dplyr::pull(sifar_type)
  lv <- make.unique(lv)   # a type present in both arms (none today) would otherwise collapse
  ty$xlab <- factor(lv, levels = lv)
  tg <- tg %>% dplyr::left_join(ty %>% dplyr::select(sifar_type, arm, xlab), by = c("sifar_type", "arm"))
  # the statistic is over every type with >= 3 neurons (52 optic), not the 16 drawn: the drawn set
  # is the two tails of the SIFaR ranking, and a correlation on the tails alone overstates it
  rho <- ty_all %>%
    dplyr::mutate(arm = factor(arm, levels = c("central brain (split-GAL4 RNA-seq)", "optic lobe (Kurmangaliyev 2020)"),
                               labels = levels(ty$arm))) %>% dplyr::group_by(arm) %>%
    dplyr::summarise(rho = suppressWarnings(stats::cor(sifar_level, med, method = "spearman")), n = dplyr::n(),
                     p = suppressWarnings(stats::cor.test(sifar_level, med, method = "spearman")$p.value), .groups = "drop") %>%
    dplyr::mutate(lab = sprintf("\u03c1 = %s, P = %.2g, %d types%s", house_minus(sprintf("%+.2f", rho)), p, n,
                                ifelse(grepl("optic", arm), " (16 drawn)", "")))
  bgq <- stats::quantile(bg$frac_within_2um, c(0.25, 0.5, 0.75))
  # the background band and the open type-median circles are keyed in one line under the panel
  p <- ggplot(tg, aes(xlab, frac_within_2um)) + theme_house() +
    geom_rect(data = data.frame(k = "background neurons, IQR and median"),
              aes(xmin = -Inf, xmax = Inf, ymin = bgq[[1]], ymax = bgq[[3]], fill = k), alpha = 0.8, inherit.aes = FALSE) +
    annotate("segment", x = -Inf, xend = Inf, y = bgq[[2]], yend = bgq[[2]], colour = "grey60", linewidth = 0.3) +
    geom_jitter(width = 0.18, height = 0, size = 0.6, alpha = 0.45, colour = unname(paper.cols[["fafb"]])) +   # FAFB neurons in FAFB red
    geom_point(data = ty, aes(xlab, med, shape = "type median"), size = 1.9, stroke = 0.4, fill = "white",
               colour = unname(paper.cols[["ink"]])) +
    house_text(data = rho, aes(x = -Inf, y = Inf, label = lab), hjust = -0.05, vjust = 1.4,
               colour = unname(paper.cols[["dark_grey"]]), inherit.aes = FALSE) +
    scale_fill_manual(values = c(`background neurons, IQR and median` = "grey88"), name = NULL, guide = guide_house_keys(nrow = 1)) +
    scale_shape_manual(values = c(`type median` = 21), name = NULL, guide = guide_house_keys(nrow = 1)) +
    facet_wrap(~ arm, scales = "free_x", ncol = 2) +
    scale_x_discrete(expand = expansion(add = 0.6)) +
    # top head-room so the stats line clears the data
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = expansion(mult = c(0.02, 0.18))) +
    labs(title = "SIFa receptor expression does not place a cell type nearer SIFa's vesicles",
         subtitle = paste("One point per FAFB neuron: the share of its arbor (synapse positions) lying within 2 um of",
                          "the nearest DNc01/02 DCV. Cell types ordered left to right from highest to lowest SIFaR",
                          "expression in RNA-seq; open circles, the type median; gray, the median and interquartile",
                          "range of 1,500 other central-brain and visual-projection neurons."),
         x = "cell type, ranked by SIFaR expression (high to low)", y = "arbor <2 µm from SIFa DCV") +   # 26 chars, one line
    theme_paper() +
    # 45 degrees at the 6 pt tick size: 12-16 types per facet leave the pitch (at 90 degrees it is 4.4 pt)
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          panel.grid.major.x = element_blank())
  save_panel(p, "cell_dcv_sifa_distance_sifar_types_fafb", w = (PAGE_W - 8 / 72) / 0.625, h = 3.9, fig = FIG, h_main = 3.45,
             axis_one_line = TRUE)   # keeps the y title on one line
  write_stat_sidecar(file.path("figures", FIG, "links", "cell_dcv_sifa_distance_sifar_types_fafb"),
    "Arbour proximity to DNc01/02 DCVs, by SIFaR-known cell type", c(
    sprintf("Date: %s", Sys.Date()),
    "Source: data/derived/sifa/sifa_dcv_distance_to_types_fafb.csv (R/analysis/sifa_dcv_distance_to_types.R)",
    sprintf("Background: %d neurons, within-2um share median %.3f, IQR %.3f-%.3f", nrow(bg), bgq[[2]], bgq[[1]], bgq[[3]]),
    paste0("  ", rho$arm, ": ", rho$lab),
    "Types drawn (rank, type, SIFaR level, n neurons, median share):",
    sprintf("  %s | %d %s | %.2f | n=%d | %.3f", ty$arm, ty$rank, ty$sifar_type, ty$sifar_level, ty$n, ty$med)))
  invisible(p)
}

# (d) The nerve cord: how close every hemilineage's neurons come to the DNc01/02 axon, with 15B
# named. BANC has no cell-DCV coordinates, so the cord arm uses the DNc01/02 axon skeleton as the proxy
# for its DCV positions: the FAFB arm shows SIFa's DCVs travel along the axon, 94.9% more than a
# micron from any presynapse (a). Producer: R/analysis/sifa_axon_proximity_vnc.R.
panel_sifa_axon_proximity_vnc <- function() {
  d <- readr::read_csv("data/derived/sifa/sifa_axon_proximity_vnc_banc.csv", show_col_types = FALSE)
  h <- d %>% dplyr::group_by(hemilineage) %>%
    dplyr::summarise(n = dplyr::n(), med = median(frac_within_2um), q1 = quantile(frac_within_2um, 0.25),
                     q3 = quantile(frac_within_2um, 0.75), sifar_pct = sifar_pct[1], .groups = "drop") %>%
    dplyr::filter(n >= 5, !is.na(sifar_pct))
  is15 <- h$hemilineage == "15B"
  ct <- suppressWarnings(stats::cor.test(h$sifar_pct, h$med, method = "spearman"))
  is27 <- h$hemilineage == "27X"
  p <- ggplot(h, aes(sifar_pct, med)) + theme_house(legend = "inside") +
    geom_linerange(aes(ymin = q1, ymax = q3), colour = "grey75", linewidth = 0.3) +
    geom_point(aes(size = n), shape = 21, fill = "grey80", colour = "grey30", stroke = 0.3) +
    geom_point(data = h[is15, ], aes(size = n), shape = 21, fill = unname(paper.cols[["sifar_aminergic"]]),   # 15B in its (f) palette hue, so one hemilineage is one colour on the page
               colour = "grey20", stroke = 0.4) +
    # 27X in its (f) neurosecretory hue as well, so the two highlighted hemilineages read the same on both panels
    geom_point(data = h[is27, ], aes(size = n), shape = 21, fill = unname(paper.cols[["neurosecretory"]]),
               colour = "grey20", stroke = 0.4) +
    house_labels(data = h[is15 | is27 | h$med >= sort(h$med, decreasing = TRUE)[4], ],
                 aes(label = hemilineage), min.segment.length = 0, box.padding = 0.4) +
    # stat_note(), not annotate(x = -Inf): on this log10 x axis -Inf is log-transformed to NaN and
    # the note is silently dropped.
    stat_note(sprintf("\u03c1 = %s, P = %.2g, %d hemilineages", house_minus(sprintf("%+.2f", ct$estimate)), ct$p.value, nrow(h)),
              colour = house_col("mark_dark"), drawn_pt = HOUSE_PT$text) +
    scale_x_log10() + logticks_paper("b") +
    # labels to 0.1%: at accuracy 1 the 2.5% / 7.5% breaks print as "2%" / "8%", which read as a sqrt axis
    scale_y_continuous(labels = function(v) paste0(format(100 * v, trim = TRUE, drop0trailing = TRUE), "%"),
                       expand = expansion(mult = c(0.02, 0.12))) +
    scale_size_area(max_size = 4, name = "neurons", breaks = c(12, 50, 150)) +
    guides(size = guide_house_keys(nrow = 1, override.aes = list(fill = "grey80", colour = "grey30"))) +   # key glyphs match the drawn points   # key glyphs match the drawn points
    labs(title = "Nerve-cord hemilineages against the SIFa axon: 15B is not nearer",
         subtitle = paste("Per BANC nerve-cord hemilineage (all 15B neurons; up to 12 sampled from each other), the",
                          "median share of a neuron's skeleton within 2 um of the DNc01/02 axon, with interquartile",
                          "range, against the share of the hemilineage's cells expressing SIFaR (Cachero et al.). The",
                          "axon stands in for DCV positions, which BANC does not resolve."),
         x = "cells expressing SIFaR (%)", y = "within 2 \u00b5m of SIFa axon") +   # shorter: the longer title clipped at the top of the half-width panel
    house_legend("inside", pos = c(0.98, 0.98)) +   # 662e: size key inside, top-right, one line
    theme(panel.grid.major = element_blank())
  save_panel(p, "sifa_axon_proximity_vnc_hemilineage_banc", w = (PAGE_W / 2 - 8 / 72) / 0.625, h = 4.4, fig = FIG, h_main = 3.4)
  write_stat_sidecar(file.path("figures", FIG, "links", "sifa_axon_proximity_vnc_hemilineage_banc"),
    "Skeleton proximity to the DNc01/02 axon per nerve-cord hemilineage", c(
    sprintf("Date: %s", Sys.Date()),
    "Source: data/derived/sifa/sifa_axon_proximity_vnc_banc.csv (R/analysis/sifa_axon_proximity_vnc.R)",
    sprintf("Spearman rho(SIFaR %%, median within-2um share) = %+.3f, p = %.3g over %d hemilineages", ct$estimate, ct$p.value, nrow(h)),
    sprintf("15B: n = %d, median share %.3f (rank %d of %d, 1 = nearest)", h$n[is15], h$med[is15], as.integer(rank(-h$med)[is15]), nrow(h)),
    "Per hemilineage (n, median, q1, q3, SIFaR %):",
    sprintf("  %s | n=%d | %.3f | %.3f-%.3f | %.1f%%", h$hemilineage, h$n, h$med, h$q1, h$q3, h$sifar_pct)))
  invisible(p)
}

main <- function() {
  panel_sifa_release_ecdf()
  panel_sifa_core_targets()
  panel_sifa_distance_types()
  panel_sifa_axon_proximity_vnc()
}

if (sys.nframe() == 0) main()

