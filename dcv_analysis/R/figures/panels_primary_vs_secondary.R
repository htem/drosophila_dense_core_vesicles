# =============================================================================
# "are PRIMARY (embryonic-born) neurons more peptidergic?"
# -----------------------------------------------------------------------------
# The BANC connectome cannot test it: BANC's
# `putative_primary` label is applied in the BRAIN while numbered hemilineages
# (19A, 12B, ...) are the VNC nomenclature, so "primary vs secondary" there is
# 86% central-brain vs 88% VNC — a labelling convention, not a birth-order
# contrast. Any DCV difference is a region effect.
#
# The Cachero et al. 2026 atlas DOES carry a real per-cell `birthtime`
# (primary / earlysecondary / secondary) within a single region (the VNC), so the
# developmental claim is testable there — on transcript, not vesicles.
#
# Panels -- SEPARATE assets, not one composite, so each is its own lettered panel with its
# own `.labs.tsv` and the collected legend names what the reader is actually looking at:
#   birthtime_peptide_score_singlecell       per-cell peptidergic score by birth time
#                                            (Cachero), hemilineage-paired so the result is
#                                            not driven by which lineages happen to be primary
#
#   source("R/startup/load_light.R"); source("R/figures/panels_primary_vs_secondary.R")
#   build_primary_vs_secondary()
# =============================================================================
source("R/startup/load_light.R")
suppressMessages({ library(ggplot2); library(dplyr); library(tidyr); library(readr); library(patchwork) })

if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
build_primary_vs_secondary <- function() {
  outdir <- "figures/figure_1/links"  # supp-4 (scRNA support) lives beside figure 3; dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  pc_path <- dcv_ext("cachero_et_al_2026", "cachero_percell_birthtime.csv.gz")
  if (!file.exists(pc_path)) { message("run python/single_cell/cachero_birthtime_scores.py first"); return(invisible()) }
  d <- readr::read_csv(pc_path, show_col_types = FALSE) %>%
    filter(birthtime %in% c("primary", "earlysecondary", "secondary")) %>%
    mutate(birthtime = factor(birthtime, levels = c("primary", "earlysecondary", "secondary")))
  prim <- unname(paper.cols[["highlight"]]); sec <- unname(paper.cols[["gaba"]])
  mid  <- unname(paper.cols[["weak"]])   # CSV `weak` #B3B3B3, not a call-site grey
  bcol <- c(primary = prim, earlysecondary = mid, secondary = sec)
  # HOUSE STYLE (2026-10-16): ONE grey for all three bars. The class is already the x axis, so the
  # red/grey/blue fill restated it -- and red/blue read as FAFB/BANC on this paper's pages.
  bcol[] <- house_col("context")
  # "earlysecondary" is 14 characters and printed straight over its neighbours on a 4 in
  # canvas -- the three birth classes ran together as "primaryearlysecondarysecondary".
  # Break it rather than angling the axis: two short stacked words stay horizontal, which
  # is easier to read than 90-degree type in a panel this small.
  bt_lab <- c(primary = "primary", earlysecondary = "early\nsecondary", secondary = "secondary")
  # These panels each carry their variable's name in the TITLE and the axis is
  # self-describing, so the axis titles ("cls", "birthtime") are noise. `labs(x = NULL)`
  # does NOT remove an axis title -- blank the element.
  no_x <- theme(axis.title.x = element_blank())

  # --- (a) the BANC confound ---
  b <- banc.dcv %>% filter(!is.na(hemilineage), hemilineage != "", !is.na(banc_region)) %>%
    mutate(cls = ifelse(grepl("prim", hemilineage, ignore.case = TRUE), "primary",
                        ifelse(grepl("^[0-9]", hemilineage), "secondary", NA))) %>%
    filter(!is.na(cls), banc_region %in% c("central_brain", "ventral_nerve_cord", "neck_connective", "optic_lobe")) %>%
    dplyr::count(cls, banc_region) %>% group_by(cls) %>% mutate(frac = n / sum(n)) %>% ungroup()
  pA <- ggplot(b, aes(cls, frac, fill = banc_region)) +
    geom_col(width = 0.65, colour = "white", linewidth = 0.2) +
    scale_y_continuous(labels = scales::percent) +
    # Region colours come from the CSV's own `region` rows (central_brain, ventral_nerve_cord,
    # neck_connective, optic_lobe), so this panel agrees with every other region-coloured panel
    # in the paper; never a hardcoded hex.
    scale_fill_manual(values = paper.cols[c("central_brain", "ventral_nerve_cord",
                                            "neck_connective", "optic_lobe")],
                      labels = c(central_brain = "central brain",
                                 ventral_nerve_cord = "nerve cord",
                                 neck_connective = "neck connective",
                                 optic_lobe = "optic lobe"),
                      name = NULL) +
    # Legend BELOW, not beside: on a 4 in canvas a right-hand legend took 40% of the width
    # and squeezed the two bars until "primary" and "secondary" collided on the x axis.
    guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +
    # It carries its OWN subtitle now that it is a standalone panel. While it was one third
    # of a composite the explanation lived in the shared caption, and duplicating it here
    # printed the same sentence twice in the collected legend; split, there is no shared
    # caption, so without this the panel would contribute a bare title and no explanation.
    labs(title = "Why the connectome cannot answer this",
         subtitle = paste("BANC's putative_primary label is a brain convention while numbered",
                          "hemilineages are nerve-cord nomenclature, so the connectome contrast",
                          "is ~brain vs nerve cord — region, not birth order."),
         x = NULL, y = "share of neurons") +
    theme_paper() + no_x + theme(legend.position = "bottom")

  # --- (b) peptidergic score by birth time (Cachero), hemilineage-paired ---
  # Cell-level call per birth class; `pep_sum` IS KEPT in the table because numbers.R recomputes the
  # birthtime_peptide_score_* rows from it.
  # The cell-level call is Nplp1 DETECTED (>= 1 UMI), the paper's NP rule.
  # `nplp1_detected` is written by python/single_cell/cachero_birthtime_scores.py; the older multi-gene columns
  # stay in the table for provenance but nothing here reads them.
  # DRAWN AT THE COMMON DEPTH, nplp1_detected_2817 (thinned to 2,817 UMI, seed 1, cells below
  # it excluded). Primary cells are the deeper-sequenced class in 94% of paired hemilineages, median nUMI
  # 34,659 vs 19,610, so at native depth the panel would partly read depth (P 5.1e-5 native; median
  # 0.060 thinned).
  if (!"nplp1_detected_2817" %in% names(d))
    stop("panels_primary_vs_secondary: cachero_percell_birthtime.csv.gz has no `nplp1_detected_2817` ",
         "column -- rerun python/single_cell/cachero_birthtime_scores.py, which writes it.")
  dt <- d %>% filter(!is.na(nplp1_detected_2817))
  st <- d %>% group_by(birthtime) %>%
    summarise(n = dplyr::n(), med = median(pep_sum), mean = mean(pep_sum),
              n_depth = sum(!is.na(nplp1_detected_2817)),
              frac_rule = mean(nplp1_detected_2817, na.rm = TRUE), .groups = "drop")
  w <- suppressWarnings(wilcox.test(nplp1_detected_2817 ~ birthtime,
                                    data = dt %>% filter(birthtime %in% c("primary", "secondary")) %>%
                                      mutate(birthtime = droplevels(birthtime))))
  # paired within hemilineage: only lineages containing BOTH birth classes.
  # per-hemilineage mean of the 0/1 call = the hemilineage's rate.
  pr <- dt %>% filter(birthtime %in% c("primary", "secondary")) %>%
    group_by(hemilineage, birthtime) %>% summarise(m = mean(nplp1_detected_2817), n = dplyr::n(), .groups = "drop") %>%
    filter(n >= 20) %>% dplyr::select(-n) %>%
    tidyr::pivot_wider(names_from = birthtime, values_from = m) %>% filter(!is.na(primary), !is.na(secondary))
  wp <- if (nrow(pr) >= 5) suppressWarnings(wilcox.test(pr$primary, pr$secondary, paired = TRUE)) else NULL
  # The paired test carries the claim, so it is the one quoted -- BY NAME (an unnamed "p" is not
  # checkable). The unpaired rank-sum p < 2e-16 on 200k
  # cells is uninformative (any difference at this n is "significant") and is quoted only
  # when the paired test cannot be run.
  .g <- function(col, k) st[[col]][st$birthtime == k]
  # The per-stage and per-seed tests come from the producer's table. The P for the drawn seed is
  # computed again here, so a disagreement between the scipy and R tests cannot pass unseen.
  sweep_path <- "data/derived/single_cell/cachero_birthtime_nplp1_thinning.csv"
  if (!file.exists(sweep_path))
    stop("panels_primary_vs_secondary: ", sweep_path, " absent -- rerun python/single_cell/cachero_birthtime_scores.py.")
  sweep <- readr::read_csv(sweep_path, show_col_types = FALSE, col_types = readr::cols(depth = "c", scope = "c"))
  thin <- sweep %>% filter(depth == "2817")
  drawn_all <- thin %>% filter(scope == "all stages", seed == 1)
  if (!is.null(wp) && abs(log10(wp$p.value / drawn_all$p)) > 0.01)
    warning("panels_primary_vs_secondary: R paired P ", signif(wp$p.value, 4), " differs from the producer's ",
            signif(drawn_all$p, 4), " for seed 1, all stages.", call. = FALSE)
  stage_tab <- thin %>% group_by(scope) %>%
    summarise(n_hemilineages = n_hemilineages[seed == 1], primary_pct = round(100 * pooled_primary[seed == 1], 1),
              secondary_pct = round(100 * pooled_secondary[seed == 1], 1),
              p_seed1 = signif(p[seed == 1], 2), p_median = signif(median(p), 2),
              p_min = signif(min(p), 2), p_max = signif(max(p), 2),
              n_seeds_below_0.05 = sum(p < 0.05), n_seeds = dplyr::n(), .groups = "drop") %>%
    left_join(sweep %>% filter(depth == "native") %>% transmute(scope, p_native = signif(p, 2)), by = "scope") %>%
    mutate(scope = ifelse(scope == "all stages", scope, paste(scope, "h APF"))) %>%
    arrange(scope == "all stages", suppressWarnings(as.numeric(sub(" h APF", "", scope))))
  .stage_p <- function(s) stage_tab$p_median[stage_tab$scope == s]
  sub_b <- sprintf(paste("Share of mature VNC cells with Nplp1 detected after thinning to 2,817 UMI: %.0f%%, %.0f%% and %.0f%%",
                         "of primary, early-secondary and secondary cells. Points are the same rate per",
                         "hemilineage (>= 20 cells) -- the bar is over CELLS and the points over",
                         "HEMILINEAGES, so a few large lineages pull a bar away from its own cloud.%s"),
                   100 * .g("frac_rule", "primary"), 100 * .g("frac_rule", "earlysecondary"),
                   100 * .g("frac_rule", "secondary"),
                   if (!is.null(wp)) sprintf("\nWilcoxon signed-rank on per-hemilineage means, paired across the %d hemilineages containing both classes, median P over %d thinning seeds: %.2g at all stages; %.2g, %.2g, %.2g and %.2g at 6, 24, 36 and 48 h APF.",
                                             nrow(pr), sum(thin$scope == "all stages"), .stage_p("all stages"),
                                             .stage_p("6 h APF"), .stage_p("24 h APF"), .stage_p("36 h APF"), .stage_p("48 h APF"))
                   else sprintf("\nWilcoxon rank-sum, primary vs secondary cells (unpaired): P %s. Too few hemilineages contain both classes for a paired test.",
                                format.pval(w$p.value, digits = 2)))
  # BARS: the cell-level quantity is a call (detected or not), so the honest display is a rate.
  # THE PER-HEMILINEAGE POINTS are what the violin was there for: they carry the spread, and
  # they are the units the paired test in the subtitle is computed on, so the reader can see
  # the test rather than take it on trust.
  hl_rate <- dt %>% filter(!is.na(birthtime)) %>%
    group_by(hemilineage, birthtime) %>%
    summarise(rate = mean(nplp1_detected_2817), n = dplyr::n(), .groups = "drop") %>%
    filter(n >= 20)
  pB <- ggplot(st, aes(birthtime, frac_rule, fill = birthtime)) +
    geom_col(width = 0.62, alpha = 0.85) +
    geom_point(data = hl_rate, aes(birthtime, rate), inherit.aes = FALSE,
               position = position_jitter(width = 0.16, height = 0, seed = 1L),
               size = 0.5, alpha = 0.5, colour = unname(paper.cols[["dark_grey"]])) +
    # bare numbers on the ticks, "(%)" in the title (style spec 2026-11-09: not both)
    scale_y_continuous(labels = function(x) format(100 * x, trim = TRUE, drop0trailing = TRUE), limits = c(0, 1),
                       expand = expansion(mult = c(0, 0.04))) +
    scale_fill_manual(values = bcol, guide = "none") +
    # The n's live in the TICK LABELS, not floated over the violins: the full
    # comma-formatted counts overprinted each other across the three violins on this
    # 3.653 in canvas ("n= 49,844n= 9,817n=159,001"), and even shortened "n = 49.8k"
    # floats still touched. Under each class name they cannot collide.
    # CLASS NAMES ONLY (ASB 2026-11-09 panel rule: no n on panels); cells per class are in the stats sidecar
    scale_x_discrete(labels = setNames(sub("^early secondary$", "early\nsecondary", bt_lab[as.character(st$birthtime)]),
                                       as.character(st$birthtime))) +
    labs(title = "Primary neurons more often express Nplp1 early in pupal development",
         subtitle = sub_b,
         # gene italic via plotmath (aesthetic review 2026-11-04); same 16 characters as before
         x = NULL, y = expression(italic("Nplp1")^"+" ~ "cells (%)")) +   # meaning + units (ASB 2026-11-01)
    # size 8 = 5 pt drawn, the floor: with the n's stacked under the class names, three
    # two-line tick labels at theme_paper's default size ran into each other sideways
    # ("n=49.8ksecondaryn=159k") on this 3.653 in canvas.
    theme_house(legend = "none") + no_x +
    # 6 pt two-line ticks. At 90 degrees: in the 5/24 slot the three class
    # names run into each other when horizontal ("earlysecondary"), and the row-mates' category labels are at 90 too.
    theme(axis.text.x = element_text(lineheight = 0.85, angle = 90, hjust = 1, vjust = 0.5))

  # dimm by birth time: the summary is still written to cachero_birthtime_summary.csv; the
  # PANEL (birthtime_dimm_singlecell) was dropped from S4 on 2026-10-07 (ASB) and its
  # drawing code is in git before that date.
  sd_ <- d %>% group_by(birthtime) %>% summarise(mean_dimm = mean(dimm), frac = mean(dimm > 0), .groups = "drop")

  # ---- SEPARATE panels, not one composite -------------------------------------
  # save_panel, not a bare ggsave: the latter writes the draft asset only, with no
  # text-stripped `_main` and no `.labs.tsv`, so the panel cannot be assembled into a
  # figure or contribute to its legend.
  #
  # WIDTH follows the slot: 5/24 * PAGE_W (S5's bottom row is g, h, i, j at 8/6/5/5 of 24), saved
  # at slot_in / PANEL_SCALE via .hx_w(), and it must be re-derived whenever the row changes.
  # `h_main` is PINNED, so panels do not come out different shapes just because their titles
  # wrap to different numbers of lines; the draft `h` is taller only to hold that title block.
  # h_main 2.444: with the tick labels at 90 degrees the x axis sits on the row's common line at
  # this height (see panels_np_machinery_landscape.R). axis_one_line allows
  # floor(h_main * 0.98 / 0.1271) characters (18 here) and the y title is 16; a longer title
  # would be CLIPPED, not wrapped.
  sp <- function(p, nm, h) save_panel(p, nm, w = .hx_w(5 / 24 * PAGE_W), h = h, h_main = 2.444,
                                      fig = basename(dirname(outdir)), axis_one_line = TRUE)
  # pA (the BANC region confound, old S4d) is no longer saved: reorder.md v3 cut it to one
  # legend sentence on Figure S17 ("the connectome contrast reduces to region, 86% vs 88%").
  # S5 row-4 x-axis alignment with (g)/(h) REJECTED (aesthetic review 2026-11-04): the spread is set by (g)'s rotated gene names and (h)'s angled stages, not by these n= lines; aligning grows the row 0.27 in and S5 has 0.09 in.
  sp(pB, "birthtime_peptide_score_singlecell",      5.8)
  readr::write_csv(st %>% left_join(sd_, by = "birthtime"), dcv_ext("cachero_et_al_2026", "cachero_birthtime_summary.csv"))
  message("wrote birthtime_peptide_score_singlecell")
  write_stat_sidecar(file.path(outdir, "birthtime_peptide_score_singlecell"),
    "Nplp1 detection by birth order, thinned to 2,817 UMI (Cachero 2026, mature nerve-cord cells)",
    lines = c(
      "Test: Wilcoxon signed-rank, primary vs secondary, on the per-hemilineage share of cells with Nplp1 detected, hemilineages with >= 20 cells in both classes at that depth and stage.",
      "Thinning: binomial per cell to 2,817 UMI, cells below it excluded. The panel draws seed 1 because three_region_rule_calibration.py thins with it, not because of its P.",
      sprintf("Seed spread: every test repeated over seeds 1-%d; median, minimum and maximum P are below. Quote the median; a single seed is one draw.", max(thin$seed)),
      sprintf("Seed 1, all stages: R P = %.4g; producer (scipy) P = %.4g.", if (is.null(wp)) NA_real_ else wp$p.value, drawn_all$p),
      sprintf("Primary is the deeper-sequenced class: p_native is the same test without thinning. Cells at or above the depth: primary %s, early secondary %s, secondary %s.",
              format(.g("n_depth", "primary"), big.mark = ","), format(.g("n_depth", "earlysecondary"), big.mark = ","), format(.g("n_depth", "secondary"), big.mark = ",")),
      "Source: data/derived/single_cell/cachero_birthtime_nplp1_thinning.csv, written by python/single_cell/cachero_birthtime_scores.py."),
    table = as.data.frame(stage_tab))
  print(st); print(sd_); if (!is.null(wp)) print(wp)
  invisible(list(summary = st, dimm = sd_, paired = pr))
}

if (identical(environment(), globalenv()) && !interactive()) build_primary_vs_secondary()
