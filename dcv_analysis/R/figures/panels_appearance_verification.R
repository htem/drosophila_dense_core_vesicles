########################################################################
#### Figure S15: the verification behind figure 6, drawn in R        ####
########################################################################
# The drawing half of figure S10. Every panel here reads a table banked by its python producer and draws it with
# theme_paper(); nothing is computed here beyond an ECDF and a sort. The producers, one per
# panel, keep the compute:
#
#   a  metric_dual_robustness        O2 script figure5_metric_dual_robustness.py
#                                    -> data/derived/dcv_appearance/metric_dual_robustness.csv
#   b  dcv_nonnp_test (R/figures/panels_nonnp_class_test.R at slot 2.75).
#    The corpus re-identification bank (mix_space_nonnp_check_corpus.json) feeds numbers.R (nonnp_reid_auc*).
#   c  bilateral_class_validation    O2 script figure5_bilateral_validation.py
#                                    -> data/derived/dcv_appearance/bilateral_class_validation_pairs.csv
#                                       + data/derived/dcv_appearance/bilateral_class_validation.json
#   d  review_class_composition      O2 script figure5_review_class_composition.py
#                                    -> data/derived/dcv_appearance/review_class_composition.csv
#                                       + links/figure_2_review_class_composition_stats.txt
#   (an O2 pilot script, not in this repository, banked _energy.csv and links/_ranks.csv for the pilot encoder's
#   bilateral test, which is on no page; numbers.R computes s8e_* from the ranks.)
#
# Each `_main` PNG is trimmed to its ink and drawn at a fixed fraction of the 6.85 in page, so each panel is
# authored at 1.6x its drawn width (drawn at 0.625 so text lands at the house size), and the drawn widths are
# the S10_SLOT_IN constants below. Change both ends of that contract together.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_appearance_verification.R")
#   build_figure5_s10()            # a, c, d; or one of the build_figure5_s10_*() below (b is panels_nonnp_class_test.R)
#
# Class numbers: every printed class number goes through data/derived/dcv_appearance/class_display_order.csv
# (O2 script figure5_class_display_map.py; panel_utils.class_display on the python side), read
# at draw time: the banks carry internal ids, and a display column banked with a table can be
# an outdated map.

suppressMessages({ library(dplyr); library(ggplot2); library(readr); library(ggrepel) })
if (!exists("save_panel")) {
  source("R/startup/get_colours.R"); source("R/startup/theme.R"); source("R/startup/stats_sidecar.R")
}

# drawn widths on the page, in inches (= assembler W_* x 6.85). See the header.
# S10's slots (figure5_supplement_assemble.py SLOT_IN): a dual robustness | b bottom-decile test;
# c bilateral | d review composition. Three per row at 1.6-2.3 in puts the fixed-size type over plot
# areas too small for it. Four rows [a b] [c d] [e f] [g h] fit 9.0 in, every ink drawn at exactly
# 0.625 of its saved size; the room comes from the heights (S10_HFRAC, h_main / saved width) and
# from (e) at 4.15 in so (f) can sit beside it.
S10_SLOT_IN <- c(a = 3.55, b = 2.75, c = 2.55, d = 3.90)
S10_HFRAC   <- c(a = 0.80, c = 0.69, d = 0.45)
# the FAFB-cell twins of (c) and (d) are drawn on figure S8 and figure_S9_fafbcell at their own sizes,
# which this layout must not move: a builder called with a suffix takes these
S10_TWIN_SLOT_IN <- c(c = 2.85, d = 3.65)
S10_FIG     <- "figure_2"
S10_LINKS   <- file.path("figures", S10_FIG, "links")
# The FAFB cell family's twins live beside production in figures/figure_2/ (the suffix keeps them apart). The
# display maps stay in S10_FIG for every family: that is where figure5_class_display_map.py writes
# class_display_order{suffix}.csv.
.s10_fig     <- function(suffix = "") S10_FIG   # _fafbcell assets live beside production, the suffix keeps them apart
.s10_links   <- function(suffix = "") file.path("figures", .s10_fig(suffix), "links")
.s10_dataset <- function(suffix = "") if (suffix == "_fafbcell") "FAFB" else "BANC"

# The class-discovery features on (a). The classes behind figure
# 5(c)/(e) are discovered in a PCA of 14 per-vesicle features (`features` in
# data/derived/dcv_appearance/appearance_space_full.json, built by panel_utils.derive_appearance and chosen by
# the distributional side-robustness screen metric_side_robustness_bilateral300v_calsoma.csv),
# not by this panel's 47-of-65 verdict, which is over the export's per-neuron aggregates. The two
# vocabularies share no name, so (a) cannot draw "the 14"; what it can mark is the per-neuron
# aggregate of the same per-vesicle quantity, where the export carries one. This map is that
# correspondence, read from derive_appearance() by hand: names = the (a) metric, values = the
# discovery feature. The six features absent from it are ring-normalised ratios (cal_core,
# cal_spread, radial_slope, cal_p50) and two shape ratios (axis_ratio, circularity) that the
# export does not aggregate; `pop_avg_roundness` is not mapped to circularity because its
# definition is not verified in this repo (4*pi*A/P^2 is a guess, not a citation). The builder
# stops if a mapped feature is not in the json's list or a counterpart is not in the table.
S10_DISCOVERY_MAP <- c(avg_core_shell_ratio = "core_shell_ratio", equivalent_diameter_area_mean = "equiv_diam",
                       core_mean_intensity_mean = "core_mean", contrast_ratio_mean = "cal_contrast",
                       contrast_cnr_mean = "contrast_cnr", shell_mean_intensity_mean = "shell_mean",
                       eccentricity_mean = "eccentricity", core_area_fraction = "core_frac")

.s10_col <- function(key) {
  if (!key %in% names(paper.cols)) stop("palette key '", key, "' missing from settings/paper_colours.csv -- add it there, never a hex here")
  unname(paper.cols[[key]])
}
.s10_need <- function(path, producer) {
  if (!file.exists(path)) stop(path, " is ABSENT -- run ", producer, " (it banks the table; this only draws). No fallback.")
  path
}
.s10_stats <- function(name, title, lines, suffix = "") {
  write_stat_sidecar(file.path(.s10_links(suffix), name), title = title, lines = lines)
}

#' internal class id -> display number, from the current display map (never from a bank)
s10_class_display <- function(suffix = "") {
  fp <- .s10_need(file.path("data", "derived", "dcv_appearance", sprintf("class_display_order%s.csv", suffix)),
                  "O2 script figure5_class_display_map.py")
  readr::read_csv(fp, show_col_types = FALSE, col_types = readr::cols(class_id = "i", display_id = "i", non_np = "l"))
}

#' The (d)-map hue construction, replicated exactly (O2 script figure5_d_map.py): the
#' non-NP classes take neutral greys `appearance_error_<slot>` spread over the grey ramp so two of
#' them can be told apart; the NP classes take `appearance_cluster_<i>` with i enumerating the NP
#' classes in ascending internal order. Returns a named vector, names = internal ids.
s10_class_colours <- function(class_ids, non_np) {
  stopifnot(length(class_ids) == length(non_np))
  err <- sort(class_ids[non_np]); npc <- sort(class_ids[!non_np])
  out <- character(0)
  if (length(err)) {
    # spread over however many greys the palette carries (ten, evenly spaced in
    # CIE L* 32-84), never a literal: K = 25 gives 10 non-NP classes, more than a short palette holds
    n_grey <- sum(grepl("^appearance_error_[0-9]+$", names(paper.cols)))
    if (length(err) > n_grey) stop(length(err), " non-NP classes against ", n_grey, " appearance_error_ keys -- add greys to settings/paper_colours.csv")
    slot <- if (length(err) > 1) round(seq(0, n_grey - 1, length.out = length(err))) else n_grey %/% 2
    out[as.character(err)] <- vapply(slot, function(i) .s10_col(sprintf("appearance_error_%d", as.integer(i))), character(1))
  }
  # the ramp is as long as the palette says, never a literal: a hard-coded length would fall out of step as
  # keys are added to the CSV
  n_ramp <- sum(grepl("^appearance_cluster_[0-9]+$", names(paper.cols)))
  if (length(npc) > n_ramp) stop(length(npc), " NP classes against ", n_ramp, " appearance_cluster_ keys in settings/paper_colours.csv -- add keys there")
  out[as.character(npc)] <- vapply(seq_along(npc) - 1L, function(i) .s10_col(sprintf("appearance_cluster_%d", i)), character(1))
  out
}

# =====================================================================================
# (a) which measurements survive both crossings -- one point per enriched metric
# =====================================================================================
build_figure5_s10_dual_robustness <- function(slot_in = S10_SLOT_IN[["a"]], h_frac = S10_HFRAC[["a"]]) {
  d <- readr::read_csv(.s10_need("data/derived/dcv_appearance/metric_dual_robustness.csv",
                                 "O2 script figure5_metric_dual_robustness.py"), show_col_types = FALSE)
  stopifnot(all(c("label", "side_rho", "cross_rho", "verdict") %in% names(d)))
  d <- d %>% filter(is.finite(side_rho), is.finite(cross_rho))
  n_v <- table(factor(d$verdict, levels = c("both", "one", "neither")))
  lv  <- c(both = sprintf("beats both nulls (%d)", n_v[["both"]]),
           one = sprintf("beats one (%d)", n_v[["one"]]),
           neither = sprintf("beats neither (%d)", n_v[["neither"]]))
  d <- d %>% mutate(verdict_f = factor(lv[verdict], levels = unname(lv)),
                    score = side_rho + cross_rho)
  # ink, not red, for "beats both nulls": red on S9 is reserved for the error classes of (b)
  cols <- c(house_col("ink"), .s10_col("reference_grey"), .s10_col("line_grey"))
  names(cols) <- unname(lv)
  x_thr <- d$side_null_p95_median[1]; y_thr <- d$cross_null_p95_median[1]
  # the class-discovery features (header): which of the 14 this panel can show, and their verdicts
  asj <- jsonlite::fromJSON(.s10_need("data/derived/dcv_appearance/appearance_space_full.json", "O2 script dcv_appearance_space.py --all"))
  feats <- as.character(asj$features)
  if (!all(S10_DISCOVERY_MAP %in% feats))
    stop("S10_DISCOVERY_MAP names a feature not in appearance_space_full.json: ",
         paste(setdiff(S10_DISCOVERY_MAP, feats), collapse = ", "), " -- the discovery feature set has moved; re-derive the map")
  if (!all(names(S10_DISCOVERY_MAP) %in% d$metric))
    stop("S10_DISCOVERY_MAP counterpart absent from metric_dual_robustness.csv: ",
         paste(setdiff(names(S10_DISCOVERY_MAP), d$metric), collapse = ", "))
  d <- d %>% mutate(discovery = metric %in% names(S10_DISCOVERY_MAP),
                    discovery_feature = unname(S10_DISCOVERY_MAP[metric]))
  disc <- d %>% filter(discovery)
  feats_off <- setdiff(feats, S10_DISCOVERY_MAP)
  # "ringed:" short enough for the in-panel key; the legend says it is the
  # per-neuron aggregate of a per-vesicle class-discovery feature
  disc_key <- sprintf("class-discovery feature (%d of %d)", nrow(disc), length(feats))
  # Which points are labelled: the class-discovery features (bold) and the strongest and weakest survivors
  # (the frontier both ways). The unlabelled remainder is the dense top-right cloud, where a name would name
  # nothing; three survivors each way is the most the 0.55-0.75 band takes at 6 pt drawn.
  n_end <- 3L
  surv <- d %>% filter(verdict == "both") %>% arrange(desc(score))
    # label colour: survivors in their own red; everything that fails a null in reference_grey,
    # not the point's own line_grey (light grey type on white at ~6 pt drawn is unreadable)
  # Labelled: the class-discovery features and the extremes only (the failing metrics' labels
  # collide with points and the threshold lines; they are listed in the sidecar)
  lab <- bind_rows(head(surv, n_end), tail(surv, n_end), disc) %>%
    distinct(metric, .keep_all = TRUE) %>%
    mutate(lab_col = ifelse(verdict == "both", house_col("ink"), .s10_col("reference_grey")),
           lab_face = ifelse(discovery, "bold", "plain"))

  p <- ggplot(d, aes(x = side_rho, y = cross_rho)) + theme_house() +
    geom_vline(xintercept = x_thr, linetype = "dotted", colour = .s10_col("reference_grey"), linewidth = 0.35) +
    geom_hline(yintercept = y_thr, linetype = "dotted", colour = .s10_col("reference_grey"), linewidth = 0.35) +
    geom_point(aes(colour = verdict_f), size = 1.7, alpha = 0.9, shape = 16) +
    # the ring: the discovery counterparts, in their own verdict colour so the key stays one language
    geom_point(data = disc, aes(colour = verdict_f, shape = disc_key), size = 3.6, stroke = 0.5, fill = NA, alpha = 1) +
                             # point.padding small: with 65 points in the band a label that must also
                             # clear every neighbouring point has nowhere legal to go and ggrepel gives
                             # up with labels overprinting each other
    house_labels(data = lab, aes(label = label, fontface = lab_face), colour = lab$lab_col,
                 show.legend = FALSE, seed = 7, min.segment.length = 0, segment.size = 0.25,
                 segment.colour = .s10_col("line_grey"),
                 box.padding = 0.45, point.padding = 0.12, force = 25, force_pull = 0.15,
                 max.time = 30, max.iter = 300000, bg.colour = "white", bg.r = 0.1) +
    scale_colour_manual(values = cols, name = NULL, drop = FALSE) +
    scale_shape_manual(values = setNames(21, disc_key), name = NULL) +
    guides(colour = guide_house_keys(nrow = 1, order = 1, override.aes = list(shape = 16, size = 2)),
           shape = guide_house_keys(nrow = 1, order = 2, override.aes = list(size = 3, stroke = 0.5, colour = house_col("ink")))) +
    # the survivors crowd the top-right corner and the eight bold discovery names have to go
    # somewhere: the axes run past 1.0 (no breaks there) so ggrepel can put names in the blank
    # margin rather than over the points
    scale_x_continuous(breaks = seq(-1, 1, 0.2), expand = expansion(mult = c(0.06, 0.30))) +
    scale_y_continuous(breaks = seq(-1, 1, 0.2), expand = expansion(mult = c(0.05, 0.16))) +
    # The key sits inside, bottom right, where no metric falls (high left-right, negative FAFB-BANC
    # rho), saving ~0.35 in drawn of page height
    labs(x = "left-right robustness (Spearman \u03c1)",   # the type counts are in the legend (criterion 1: one line)
         y = "FAFB-BANC robustness (Spearman \u03c1)",
         title = "Which vesicle measurements survive both crossings",
         subtitle = sprintf(paste(
           "One point per enriched hand metric (%d). x: Spearman rho between LEFT and RIGHT BANC type means over",
           "%d ground-truth types with at least %d neurons per side. y: Spearman rho between BANC and FAFB type",
           "means over %d cross-matched types. Dotted lines are each axis's median pairing-shuffled null p95",
           "(%d permutations); a metric beats a null when its rho exceeds that axis's own p95. Labeled: every",
           "metric that fails a null, the %d strongest and %d weakest survivors, and (ringed, bold) the %d metrics",
           "that are the per-neuron aggregate of one of the %d per-vesicle features the vesicle classes were",
           "discovered in (%s beat both nulls%s)."),
           nrow(d), d$n_side_types[1], d$min_per_side[1], d$n_cross_types[1], d$n_perm[1], n_end, n_end,
           nrow(disc), length(feats), sum(disc$verdict == "both"),
           if (any(disc$verdict != "both")) sprintf("; %s beats only the %s null",
                                                     paste(disc$label[disc$verdict != "both"], collapse = ", "),
                                                     ifelse(disc$beats_side_null[disc$verdict != "both"][1], "left-right", "FAFB-BANC")) else "")) +
    # the two keys under the panel, one line each (they sat inside, over the cloud's lower right)
    theme(legend.box = "vertical", legend.box.just = "left", plot.margin = margin(4, 6, 2, 2))
  w <- slot_in * 1.6
  # 1.00, not 0.95: the discovery names need the height; 1.02 put the page stack at 0.986 of 0.985
  save_panel(p, "metric_dual_robustness", w = w, h = w * h_frac + label_block_height(plot_label_text(p), w),
             fig = S10_FIG, h_main = w * h_frac)
  disc_v <- disc %>% arrange(verdict, desc(score))
  .s10_stats("metric_dual_robustness", "Dual robustness of the enriched hand metrics", c(
    sprintf("metrics drawn: %d; beat both nulls: %d; one: %d; neither: %d", nrow(d), n_v[["both"]], n_v[["one"]], n_v[["neither"]]),
    sprintf("side axis: %d two-sided GT types (>= %d per side), null p95 median %.3f", d$n_side_types[1], d$min_per_side[1], x_thr),
    sprintf("cross-dataset axis: %d matched types, null p95 median %.3f", d$n_cross_types[1], y_thr),
    sprintf("labeled survivors per end: %d", n_end),
    sprintf("labeled metrics (%d): %s", nrow(lab), paste(lab$label, collapse = "; ")),
    sprintf("discovery features: %d per-vesicle features in data/derived/dcv_appearance/appearance_space_full.json (%s)", length(feats), paste(feats, collapse = ", ")),
    sprintf("discovery counterparts on panel: %d (ringed, bold label) -- %s", nrow(disc),
            paste(sprintf("%s <- %s [%s; side rho %.2f vs p95 %.2f, cross rho %.2f vs p95 %.2f]", disc_v$metric, disc_v$discovery_feature,
                          disc_v$verdict, disc_v$side_rho, disc_v$side_null_p95, disc_v$cross_rho, disc_v$cross_null_p95), collapse = "; ")),
    sprintf("discovery counterparts beating both nulls: %d; beating one: %d; neither: %d",
            sum(disc$verdict == "both"), sum(disc$verdict == "one"), sum(disc$verdict == "neither")),
    sprintf("discovery counterparts failing a null: %s",
            if (any(disc$verdict != "both")) paste(sprintf("%s (%s; fails the %s null)", disc_v$label[disc_v$verdict != "both"], disc_v$discovery_feature[disc_v$verdict != "both"],
                                                           ifelse(disc_v$beats_side_null[disc_v$verdict != "both"], "FAFB-BANC", "left-right")), collapse = "; ") else "none"),
    sprintf("discovery features NOT on this panel: %d (%s) -- ratios the export does not aggregate per neuron; their dual robustness is untested here",
            length(feats_off), paste(feats_off, collapse = ", ")),
    "colours: highlight = beats both; reference_grey = one; line_grey = neither (settings/paper_colours.csv); labels of null-failers in reference_grey",
    "source: data/derived/dcv_appearance/metric_dual_robustness.csv (O2 script figure5_metric_dual_robustness.py); discovery map S10_DISCOVERY_MAP in this file"))
  invisible(p)
}

# =====================================================================================
# (b) the corpus descriptor re-identifies the DCV-rich neurons
# =====================================================================================

# =====================================================================================
# a shared ECDF for (c) and (e): true pairs against a wrong-type null, same colours both times
# =====================================================================================
.s10_ecdf <- function(d, x_lab, clip_at = NULL, vline = NULL, vline_lab = NULL, title = NULL, subtitle = NULL, key = TRUE,
                      key_at = c(0.97, 0.12)) {
  lv <- c("wrong-type pairs (null)", "same type, L vs R")
  d <- d %>% mutate(kind = factor(kind, levels = lv))
  cols <- c(.s10_col("reference_grey"), house_col("ink")); names(cols) <- lv   # ink, not red
  p <- ggplot(d, aes(x = distance, colour = kind)) + theme_house(legend = "inside") +
    stat_ecdf(geom = "step", linewidth = 0.6, pad = FALSE) +
    scale_colour_manual(values = cols, name = NULL, guide = guide_house_keys(nrow = 2)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.02))) +
    labs(x = x_lab, y = "cumulative fraction", title = title, subtitle = subtitle) +
    # the legend sits inside, in the lower right an ECDF always leaves empty: at the bottom it
    # is wider than the panel and its second entry runs off the edge
    house_legend("inside", pos = key_at) +
    theme(legend.justification = c(1, 0), legend.key.width = grid::unit(.pu(10), "pt"), plot.margin = margin(4, 6, 2, 2))
  if (!is.null(vline)) {
    p <- p + geom_vline(xintercept = vline, linetype = "dotted", colour = .s10_col("reference_grey"), linewidth = 0.35)
    if (!is.null(vline_lab))
      p <- p + annotate("text", x = vline, y = 0.03, label = vline_lab, hjust = -0.08, vjust = 0, size = pt_size(HOUSE_PT$text),
                        family = "Helvetica", colour = .s10_col("reference_grey"))
  }
  if (!is.null(clip_at)) p <- p + coord_cartesian(xlim = c(0, clip_at), expand = TRUE)
  # the key is drawn once on the page, on (c); (e) says "colours as in (c)" in its subtitle and
  # legend
  if (!key) p <- p + theme(legend.position = "none")
  p
}

# =====================================================================================
# (c) do the two sides of a cell type take the same vesicle repertoire?
# =====================================================================================
build_figure5_s10_bilateral <- function(suffix = "", slot_in = if (nzchar(suffix)) S10_TWIN_SLOT_IN[["c"]] else S10_SLOT_IN[["c"]],
                                        h_frac = if (nzchar(suffix)) 0.82 else S10_HFRAC[["c"]]) {
  d <- readr::read_csv(.s10_need(sprintf("data/derived/dcv_appearance/bilateral_class_validation_pairs%s.csv", suffix),
                                 "O2 script figure5_bilateral_validation.py"),
                       show_col_types = FALSE, col_types = readr::cols(cell_type = "c", kind = "c", distance = "d"))
  # the _fafbcell JSON sits in links/; production's in figures/figure_2/
  .jf <- file.path("data", "derived", "dcv_appearance", sprintf("bilateral_class_validation%s.json", suffix))
  if (!file.exists(.jf) && file.exists(file.path(.s10_links(suffix), basename(.jf)))) .jf <- file.path(.s10_links(suffix), basename(.jf))
  j <- jsonlite::fromJSON(.s10_need(.jf, "O2 script figure5_bilateral_validation.py"))
  stopifnot(setequal(unique(d$kind), c("same type, L vs R", "wrong-type pairs (null)")))
  n_true <- sum(d$kind == "same type, L vs R"); n_null <- sum(d$kind != "same type, L vs R")
  if (n_true != j$n_types) stop("pairs bank has ", n_true, " true pairs but the JSON says ", j$n_types, " types -- re-run the producer")
  # axis clip at the null's 99th percentile: beyond it lie ~1% of wrong-type pairs on most of the
  # axis and no true pairs' separation information; stated in the sidecar, never silent
  clip <- unname(quantile(d$distance[d$kind != "same type, L vs R"], 0.99))
  n_beyond <- sum(d$distance > clip)
  pv <- if (j$p_value == 0) "P < 10^-300" else sprintf("P = %.2g", j$p_value)
  p <- .s10_ecdf(d, x_lab = "L-R profile distance",   # cosine, class profiles: legend; wrap_axis_titles() budgets ~22 characters at this slot   # the K and the cohort are legend material (criterion 1)
                 clip_at = clip, vline = j$null_p5, vline_lab = "null 5th pct",
                 # lower on the compact S9 panel: higher, the key crosses the null curve
                 key_at = if (nzchar(suffix)) c(0.97, 0.12) else c(0.99, 0.02),
                 title = "Do the two sides of a cell type take the same repertoire?",
                 subtitle = sprintf(paste(
                   "Per two-sided %s cell type (at least %d neurons per side; %s types, %s neurons), the cosine distance",
                   "between its left and right mean class-share profiles over the %d discovered classes, against %s wrong-type",
                   "pairings (one type's left against another's right). True pairs sit at a median distance %.2f of the",
                   "wrong-type median (%s, %s); %.0f%% of types beat the null's 5th percentile outright. The x axis is",
                   "clipped at the null's 99th percentile (%d pairs beyond it, all in the curves)."),
                   .s10_dataset(suffix), j$min_per_side, format(j$n_types, big.mark = ","), format(j$n_neurons, big.mark = ","), j$K,
                   format(n_null, big.mark = ","), j$distance_ratio, j$test, pv, 100 * j$frac_types_beating_null_p5, n_beyond))
  w <- slot_in * 1.6
  save_panel(p, paste0("bilateral_class_validation", suffix), w = w, h = w * h_frac + label_block_height(plot_label_text(p), w),
             fig = .s10_fig(suffix), h_main = w * h_frac)
  .s10_stats(paste0("bilateral_class_validation", suffix), paste0("Left-vs-right class-composition distance against a wrong-type null", if (nzchar(suffix)) paste0(" (", suffix, " family)") else ""), suffix = suffix, lines = c(
    sprintf("K: %d; types: %d; neurons: %d; wrong-type pairs: %d", j$K, j$n_types, j$n_neurons, n_null),
    sprintf("median L-R distance %.4g; median wrong-type %.4g; ratio %.3f", j$median_lr_distance, j$median_wrong_type_distance, j$distance_ratio),
    sprintf("null 5th percentile %.4g; types beating it %d/%d (%.1f%%)", j$null_p5, j$n_types_beating_null_p5, j$n_types, 100 * j$frac_types_beating_null_p5),
    sprintf("test: %s; U = %.0f, %s", j$test, j$mannwhitney_u, pv),
    sprintf("x-axis clipped at the wrong-type p99 (%.4g); %d pairs beyond it -- axis clip only", clip, n_beyond),
    "colours: highlight = same type L vs R; reference_grey = wrong-type null (the key is drawn here only; S10(e) left shares it)",
    sprintf("source: data/derived/dcv_appearance/bilateral_class_validation_pairs%s.csv + data/derived/dcv_appearance/bilateral_class_validation%s.json", suffix, suffix)))
  invisible(p)
}

# =====================================================================================
# (d) where the detector's false positives fall among the discovered classes
# =====================================================================================
build_figure5_s10_review_classes <- function(suffix = "", slot_in = if (nzchar(suffix)) S10_TWIN_SLOT_IN[["d"]] else S10_SLOT_IN[["d"]]) {
  d <- readr::read_csv(.s10_need(sprintf("data/derived/dcv_appearance/review_class_composition%s.csv", suffix),
                                 "O2 script figure5_review_class_composition.py"), show_col_types = FALSE)
  disp <- s10_class_display(suffix)
  if (nrow(d) != nrow(disp)) stop("review bank has ", nrow(d), " classes, the display map ", nrow(disp), " -- different vintages")
  d <- d %>% select(-any_of("class_display")) %>%               # the banked display column may be an outdated map (header)
    inner_join(disp, by = c("class_internal" = "class_id"), suffix = c("", ".map"))
  if (nrow(d) != nrow(disp)) stop("class ids in the review bank and the display map do not match")
  if (!all(as.logical(d$non_np) == d$non_np.map))
    stop("non-NP verdicts differ between review_class_composition.csv and class_display_order.csv -- rebuild in the REBUILD ORDER of figure5_class_metric_heatmap.py")
  d <- d %>% mutate(non_np = as.logical(non_np)) %>% arrange(ratio) %>%
    mutate(lab = ifelse(non_np, paste0(display_id, "*"), as.character(display_id)),
           lab = factor(lab, levels = lab),
           pct_rej = sprintf("%.1f%%", 100 * share_rejected))
  hue <- s10_class_colours(d$class_internal, d$non_np)
  fills <- unname(hue[as.character(d$class_internal)]); names(fills) <- levels(d$lab)
  # Bars keep the (d) map's class hue. The label is ink: a non-NP class is already starred and bold,
  # so a red label would be a second channel for the same fact.
  lab_col  <- rep(house_col("ink"), nrow(d))
  lab_face <- ifelse(d$non_np, "bold", "plain")

  # the two headline shares and the test, from the composition run's own sidecar (never typed)
  st <- .s10_need(file.path(.s10_links(suffix), sprintf("figure_2_review_class_composition%s_stats.txt", suffix)),
                  "O2 script figure5_review_class_composition.py")
  txt <- paste(readLines(st, warn = FALSE), collapse = "\n")
  g1 <- function(pat) { m <- regmatches(txt, regexec(pat, txt))[[1]]; if (length(m) < 2) NA_character_ else m[2] }
  share_rej  <- as.numeric(g1("rejected neurons\\s*:\\s*([0-9.]+)% of detections"))
  share_conf <- as.numeric(g1("confirmed neurons:\\s*([0-9.]+)% of detections"))
  pval       <- g1("p\\s*=\\s*([0-9.eE+-]+)")
  if (any(is.na(c(share_rej, share_conf))) || is.na(pval))
    stop("could not parse the headline shares / p from ", st, " -- its format has drifted")
  n_nn <- sum(d$non_np)
  top <- d[which.max(d$ratio), ]

    # white-backed labels: the parity line at 1 runs through the share labels of every bar shorter than parity
    # padding 0.02 lines: at K = 29 (the FAFB-cell family, figure S8(h)) a larger white box is taller than the
    # row pitch and blanks half of the label above it
  dense <- nrow(d) > 20
  # the grey % is named once above its column; the white label box masks the x = 1 guide under it
  p <- ggplot(d, aes(x = ratio, y = lab, fill = lab)) + theme_house(legend = "none") +
    geom_vline(xintercept = 1, linetype = "dotted", colour = .s10_col("reference_grey"), linewidth = 0.35) +
    geom_col(width = 0.75, show.legend = FALSE) +
    geom_label(aes(label = pct_rej), hjust = -0.1, size = pt_size(if (dense) HOUSE_PT$dense else HOUSE_PT$text),
               family = "Helvetica", colour = .s10_col("reference_grey"),
               fill = "white", label.size = 0, label.padding = unit(0.02, "lines")) +
    annotate("text", x = max(d$ratio), y = nrow(d) + 0.9, label = "% of rejected detections", hjust = 0.6, vjust = 0,
             size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = .s10_col("reference_grey")) +
    coord_cartesian(clip = "off") +
    # breaks stop at 2: the 16% expansion puts the limit at ~2.5, and a tick on the limit is
    # half-cut at the page edge
    scale_fill_manual(values = fills) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.16)), breaks = seq(0, 2, 0.5)) +
    scale_y_discrete(expand = expansion(add = c(0.6, 1.6))) +
    labs(x = "rejected ÷ confirmed share",   # human-rejected / confirmed somata: legend (criterion 1)
         y = "discovered class",
         title = "Where the detector's false positives fall among the discovered classes",
         subtitle = sprintf(paste(
           "A FAFB cell body the human reviewer marked as containing no dense core vesicles (Figure 1) holds only false",
           "positives, so the class composition of its detections is the composition of the detector's errors. One bar",
           "per discovered class (display numbers, as figure 6(d); * and red = the %d non-NP classes, gray bars): the",
           "class's share of detections in rejected cell bodies over its share in confirmed cell bodies, sorted; the dotted line is",
           "parity, and the small number is the class's share of all detections in rejected cell bodies. The non-NP classes",
           "hold %.1f%% of detections in rejected cell bodies against %.1f%% in confirmed (per-neuron Mann-Whitney p = %s)."),
           n_nn, share_rej, share_conf, pval)) +
    # size 8.5 (5.3 pt drawn): at K = 25 the bars are 0.08 in apart on the page and the theme's 11 pt
    # labels overprint one another
    theme(axis.text.y = suppressWarnings(element_text(colour = lab_col, face = lab_face, hjust = 1,
                                                      size = pt_theme(if (dense) HOUSE_PT$dense else HOUSE_PT$text))),
          axis.line.y = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(4, 6, 2, 2))
  w <- slot_in * 1.6
  # 0.64 w, or 0.72 w past 20 classes: 29 rows at 0.64 leave a 7 pt pitch for
  # 5.5 pt labels; on figure S8 row 5 the extra height is free, (i) beside it is taller still
  hf <- if (!nzchar(suffix)) S10_HFRAC[["d"]] else if (nrow(d) > 20) 0.72 else 0.64
  save_panel(p, paste0("review_class_composition", suffix), w = w, h = w * hf + label_block_height(plot_label_text(p), w),
             fig = .s10_fig(suffix), h_main = w * hf)
  # the reading the S10 legend composes its sentences from: display numbers, because that is
  # the vocabulary the page prints (the internal id rides beside it for anyone joining back)
  rd <- file.path(.s10_links(suffix), sprintf("figure_2_review_class_reading%s.txt", suffix))
  writeLines(c(sprintf("share_rejected\t%.1f", share_rej), sprintf("share_confirmed\t%.1f", share_conf),
               sprintf("p\t%s", pval), sprintf("n_nonnp_classes\t%d", n_nn),
               sprintf("share_of_rejected_detections_outside_nonnp_classes\t%.0f", 100 * sum(d$share_rejected[!d$non_np])),
               sprintf("highest_ratio_class\t%d", top$display_id),
               sprintf("highest_ratio_class_internal\t%d", top$class_internal),
               sprintf("highest_ratio_class_is_nonnp\t%s", if (top$non_np) "True" else "False"),
               sprintf("highest_ratio\t%.2f", top$ratio),
               "class_numbers\tdisplay (data/derived/dcv_appearance/class_display_order.csv), as figure 6(d)"), rd)
  message("  wrote ", rd)
  .s10_stats(paste0("review_class_composition", suffix), paste0("Detector false positives by discovered class", if (nzchar(suffix)) paste0(" (", suffix, " family)") else ""), suffix = suffix, lines = c(
    sprintf("classes: %d (non-NP %d: display %s / internal %s)", nrow(d), n_nn,
            paste(sort(d$display_id[d$non_np]), collapse = ","), paste(sort(d$class_internal[d$non_np]), collapse = ",")),
    sprintf("non-NP share: rejected %.1f%% vs confirmed %.1f%%, per-neuron Mann-Whitney p = %s", share_rej, share_conf, pval),
    sprintf("highest ratio %.2f at display class %d (internal %d)%s", top$ratio, top$display_id, top$class_internal, if (top$non_np) " -- a non-NP class" else ""),
    "bar colour: the (d) map's hue construction (appearance_cluster_<i> over NP classes in ascending internal order; appearance_error_<slot> greys over non-NP)",
    sprintf("source: data/derived/dcv_appearance/review_class_composition%s.csv + %s/figure_2_review_class_composition%s_stats.txt; display map data/derived/dcv_appearance/class_display_order%s.csv",
            suffix, .s10_links(suffix), suffix, suffix)))
  invisible(p)
}

build_figure5_s10 <- function() {
  build_figure5_s10_dual_robustness()
  build_figure5_s10_bilateral()
  build_figure5_s10_review_classes()
  invisible(NULL)
}
