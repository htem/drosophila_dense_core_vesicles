#!/usr/bin/env Rscript
# ---------------------------------------------------------------------------
# The sparse manual review of the somatic DCV detector (ASB, 2026-08-25).
#
# A human reviewer was shown one image per neuron for 1,000 neurons sampled across the whole
# range of the somatic DCV score, and answered one question: does this soma contain DCVs?
# The panel is that answer against the score, so a reader can see WHERE the detector's score
# starts to mean something without being handed a single summary number.
#
# This is an INDEPENDENT check in a way the ground truth is not: the ground-truth somata were
# densely annotated to TRAIN the detector, whereas these 1,000 were sampled from the detector's
# own output afterwards and judged by eye. It therefore measures the score's meaning on the
# population, not the model's fit to its labels.
#
# Inputs : data/ground_truth/dcv_detection_manual_review/1000_sample_meta_fafb.csv   (score + percentile per neuron)
#          data/ground_truth/dcv_detection_manual_review/DCV_assessment_SC_fafb.csv  (the reviewer's Yes/No)
# Outputs: figures/figure_1/links/soma_dcv_manual_review_fafb.{png,pdf} + _main + .labs.tsv
#          figures/figure_1/links/soma_dcv_manual_review_fafb_stats.txt
# Run    : Rscript R/figures/panels_manual_review.R
# ---------------------------------------------------------------------------
suppressMessages(source("R/startup/startup.R"))

# THE JOIN LIVES IN theme.R (manual_review_calls), so this panel and numbers.R cannot disagree
# about which neurons were reviewed. It matches the reviewer's id against ALL THREE ids the
# sample carries: joining on `root_783` alone dropped 64 neurons whose mean score percentile was
# 58.3 against 49.5 for the rest -- a biased loss, and a silent one.
# BOTH DATASETS, FACETED TOGETHER (ASB, 2026-09-23: "we want to facet the FAFB and BANC data
# together. X axis should be proportions adding up to 100%"). The BANC reviewer's calls arrived
# as the Sheet BANC_soma_DCV_assessment and are captured in dcv-gt by fetch_banc_assessment.R.
d_f <- manual_review_calls()
d_b <- manual_review_calls_banc()
if (is.null(d_f) || nrow(d_f) < 500)
  stop("manual review: too few scored FAFB calls (", if (is.null(d_f)) 0 else nrow(d_f),
       ") -- check the inputs")
if (is.null(d_b) || nrow(d_b) < 500)
  stop("manual review: too few scored BANC calls (", if (is.null(d_b)) 0 else nrow(d_b),
       ") -- check the inputs")
n_lost <- 1000 - nrow(d_f)

# PROPORTIONS, NOT COUNTS, AND THAT IS THE WHOLE POINT OF THE FACET. The two samples are 1,000
# and 914, so a shared COUNT axis would draw BANC's bars shorter everywhere and read as "BANC
# has fewer neurons" -- which is true of the sample and says nothing about the detector. The
# claim is about WHERE IN THE SCORE the reviewer starts saying yes, and that is a proportion
# within each bin. Each bin's bar therefore runs the full width and is split Yes/No.
d <- dplyr::bind_rows(
  d_f %>% dplyr::select(dcv_score_percentile_100, called) %>% dplyr::mutate(dataset = "FAFB"),
  d_b %>% dplyr::select(dcv_score_percentile_100, called) %>% dplyr::mutate(dataset = "BANC"))

BIN <- 5
d <- d %>% dplyr::mutate(
  grp = pmin((dcv_score_percentile_100 %/% BIN) * BIN, 100 - BIN),
  grp_lab = factor(sprintf("%d-%d", grp, grp + BIN - 1),
                   levels = sprintf("%d-%d", seq(0, 100 - BIN, BIN), seq(BIN - 1, 99, BIN))),
  called = factor(called, levels = c("Yes", "No")),   # Yes stacks on TOP
  # FAFB FIRST, left to right: it is the sample the paper introduces first and the one the
  # threshold was set on.
  dataset = factor(dataset, levels = c("FAFB", "BANC")))

tab <- d %>% dplyr::count(dataset, grp_lab, called, .drop = FALSE) %>%
  # An EMPTY bin must draw nothing, not a full bar of whichever level sorts first. `.drop =
  # FALSE` fills every (dataset, bin, call) combination, so a bin with no reviewed neurons has
  # n = 0 on both calls and `position = "fill"` would otherwise divide by zero.
  dplyr::group_by(dataset, grp_lab) %>%
  dplyr::mutate(bin_n = sum(n)) %>%
  dplyr::ungroup() %>%
  dplyr::filter(bin_n > 0)

# the crossover: the first bin where the reviewer says Yes more often than No -- PER DATASET
# now, because it is the quantity the facet exists to compare.
frac <- d %>% dplyr::group_by(dataset, grp_lab, .drop = FALSE) %>%
  dplyr::summarise(n = dplyr::n(), yes = sum(called == "Yes"), .groups = "drop") %>%
  dplyr::mutate(p = ifelse(n > 0, yes / n, NA_real_))
cross <- frac %>% dplyr::filter(!is.na(p), p > 0.5) %>%
  dplyr::group_by(dataset) %>% dplyr::slice_head(n = 1) %>% dplyr::ungroup()

# TRUE / FALSE colours from the palette, as asked -- never a hex typed here
# HOUSE STYLE (2026-10-16, figure-aesthetic-review "House style"): "saw DCVs" is DCV identity, so
# it takes the gold-brown accent; "none" is the grey context it sits on. The teal/crimson TRUE /
# FALSE pair read as a third and fourth hue on a page whose only other colours are the datasets.
fill_cols <- c(Yes = house_col("accent"), No = house_col("context"))

# HORIZONTAL bars: (l) shares row 4 with three scatters and has to be thin in x (ASB
# 2026-08-25). Twenty score bins read down the y axis, which is where the space is.
p <- ggplot(tab, aes(y = grp_lab, x = n, fill = called)) +
  geom_col(width = 0.92, orientation = "y", position = "fill") +   # NO borders (ASB)
  # n IN THE STRIP (Yervand, Doc comment C205, 2026-10-20: "needs to be more clear on the figure that
  # this is a 1000 neuron set"). The bars are proportions, so nothing else on the panel says how
  # many neurons stand behind them; counted here, never typed.
  facet_wrap(~ dataset, nrow = 1, labeller = ggplot2::as_labeller(c(
    # "(n = ...)" as (c)'s headers. ONE LINE REJECTED (review 2026-11-04): at 3/12 each facet is ~0.55 in drawn and
    # "FAFB (n = 999)" clipped to "FAFB (n =" on the render, so the count keeps its own line.
    # NO n (ASB 2026-11-09 panel rules) was the rule until co-author review 2026-11-25 (Yervand again: the panel must say it is
    # a ~1,000-neuron reviewed sample). The count is back as a SECOND strip line, counted here, never typed; the one-line
    # form clips (above). This is a deliberate exception to the no-n-on-panels rule, for ASB to confirm.
    FAFB = sprintf("FAFB\nn = %s", format(nrow(d_f), big.mark = ",")),
    BANC = sprintf("BANC\nn = %s", format(nrow(d_b), big.mark = ","))))) +
  # the facet gap lives in the final theme(), because theme_paper() overrides it if set earlier.
  # a two-swatch key on ONE line (the meaning must not rest on 5 pt words in the bars)
  scale_fill_manual(name = NULL, values = fill_cols, breaks = c("No", "Yes"),
                    labels = c(No = "no DCVs", Yes = "DCVs"), guide = guide_house_keys(nrow = 1, order = 1)) +
  # 0 / 50 / 100 with "%" in the TITLE, not on the labels: two facets share this axis, so the
  # labels are drawn twice. The panel is thin -- three labels is the most that fits without them
  # touching -- and "100" is pulled in so it never meets the next facet's "0" at the seam: the
  # 100 tick label is right-aligned to its tick by the theme below
  scale_x_continuous(expand = expansion(mult = c(0, 0.02)), breaks = c(0, 0.5, 1),
                     labels = c("0", "50", "100")) +
  # en dashes in the bin ranges (style spec 2026-11-09); the factor levels keep hyphens (the sidecar and the
  # assembler's parser read them)
  scale_y_discrete(drop = FALSE, limits = rev(levels(tab$grp_lab)),
                   breaks = rev(levels(tab$grp_lab))[c(TRUE, FALSE)],
                   labels = function(x) gsub("-", "\u2013", x)) +
  labs(title = "A human reviewer confirms the score, sparsely and independently, in both connectomes",
       subtitle = paste0(
         "One image per neuron, ", format(nrow(d_f), big.mark = ","), " FAFB and ",
         format(nrow(d_b), big.mark = ","), " BANC neurons sampled across the whole range of the ",
         "somatic DCV score and judged by eye: does this soma contain dense core vesicles? Bars ",
         "are the SHARE of calls in 5-percentile bins, so each bin runs to 100% and the two ",
         "samples compare despite their different sizes. Neither sample trained its detector."),
       # Y-AXIS TITLE RESTORED (undergrad-comprehensibility review, 2026-08-30): the tick
       # labels "5-9 ... 95-99" are unreadable as bare numbers -- a reader could not tell they
       # are percentile bins of the somatic DCV score, so the axis now says so. NB this
       # supersedes ASB 2026-08-25 ("we do not need the Y axis label 'percentile'"), which
       # removed a title that said only "percentile"; the new title names the QUANTITY, which
       # is what was missing both times.
       # The COUNT axis (x, because the bars are horizontal) is titled with what it counts,
       # not "n": at drawn size a lone "n" read as a missing label (review round, 2026-08-30).
       # ONE LINE (ASB, 2026-09-01: axis labels use at most two rows, one preferred). The
       # parenthetical made it two on a 0.9 in row; "percentile" already says it is a bin.
       # "% of neurons" (2026-10-24): "% of reviewed neurons" clipped at the house width.
       # "soma DCV percentile", worded as (j) on the same page (style review 2026-11-09)
       y = "soma DCV percentile", x = "% of neurons") +
  # TYPE AND BOX HEIGHT ARE THIS PANEL'S OWN: it sits on its own row under the EM, so the box
  # height is not pinned (a pinned scatter-box height on a twenty-bar chart makes the ink run past
  # the canvas, and save_panel then CROPS the top brackets silently).
        # NO LEGEND AT ALL. This panel's canvas is 1.37 in, drawn at 0.86 in, and a two-key
        # legend does not fit at any legible size (it clips mid-word at the top or the bottom).
        # The two colours are labelled IN PLACE instead, which is the house style anyway and
        # costs no width.
        # facet gap and strip size: the gap must be set AFTER theme_paper() or it is
        # silently reset; strips match the axis type.
  theme_house(legend = "bottom") +
  # two legend lines (the house maximum): the fills, then the dashed majority line; one line clipped at 3/12
  # strip titles plain, not bold (aesthetic review 2026-11-04)
  theme(panel.spacing.x = grid::unit(16, "pt"), plot.margin = ggplot2::margin(4, 8, 4, 4),
        legend.box = "vertical", legend.box.just = "left", legend.spacing.y = grid::unit(.pu(1), "pt"),
        panel.grid.major.y = element_blank())

# in-place labels, one per colour, placed on the bars that carry them: the "none seen" mass is
# at the low percentiles and the "DCVs seen" mass at the high ones
# INSIDE the bars, in white, and ONE WORD each: the panel is 0.86 in wide as drawn, so a label
# placed beyond a bar end is off the canvas and even "none seen" is clipped mid-word. The full
# wording ("the reviewer saw dense core vesicles" / "saw none") is in the legend.
# "DCVs" sits on the SECOND-TO-LAST band, not the last. At the old 3.4 pt it fitted on the bottom
# band; at the 5 pt floor it is taller than the space below the last row and was clipped mid-glyph
# (seen 2026-09-05). The band above is teal too -- it is below the threshold rule -- so the label
# still sits on the mass it names, which is this block's stated rule.
# ONE facet carries the key, not both. The two labels say which colour is which, and that is a
# property of the palette rather than of a dataset -- drawn in both facets they read as two
# separate findings and cost the width twice. FAFB carries them because it is the left facet.
lab_df <- data.frame(
  grp_lab = factor(c(levels(tab$grp_lab)[2], levels(tab$grp_lab)[length(levels(tab$grp_lab)) - 1L]),
                   levels = levels(tab$grp_lab)),
  n = c(0.03, 0.03), lab = c("none", "DCVs"),
  dataset = factor(c("FAFB", "FAFB"), levels = levels(tab$dataset)))
# pt_size(5), not a bare millimetre size. These two white in-bar labels are the panel's ONLY key --
# nothing else says which colour is "none" and which is "DCVs" -- so they must clear Neuron's
# 5 pt floor (check_type_size.py). The source number is the DRAWN number, since pt_size()
# applies the 0.625 and the millimetre conversion.
# label ink by the bar it sits on: white on the accent, near-black on the pale grey (house style)
lab_df$ink <- ifelse(lab_df$lab == "none", house_col("ink"), "white")
# The in-bar words are DROPPED (house migration 2026-10-21): the key below the facets now names the two fills.
# `lab_df` is kept so the provenance of the old labels stays readable.

if (nrow(cross)) {
  # geom_hline with a `dataset` column draws ONE rule per facet at that facet's own crossover,
  # which is the comparison the page is making. A bare yintercept would repeat FAFB's line in
  # the BANC facet and assert something the BANC data does not say.
  p <- p + geom_hline(data = cross %>% dplyr::mutate(
                        yy = length(levels(tab$grp_lab)) - as.numeric(grp_lab) + 1.5),
                      # the dashed line is KEYED on the legend's one line (review should-fix S1 d): it marks the first
                      # bin where 'DCVs' is the majority call. An in-panel label had no free space -- the bars fill it.
                      aes(yintercept = yy, linetype = "majority DCVs"),
                      colour = "black", linewidth = 0.35,
                      inherit.aes = FALSE) +
    scale_linetype_manual(values = c(`majority DCVs` = "dashed"), name = NULL,
                          guide = guide_house_keys(nrow = 1, order = 2))
}

# THE SIDECAR CARRIES BOTH ARMS, and it is the only machine-readable record of these numbers --
# the panel draws proportions, so the counts behind them exist nowhere else.
.arm <- function(ds) {
  fr <- frac %>% dplyr::filter(dataset == ds)
  cr <- cross %>% dplyr::filter(dataset == ds)
  n  <- sum(fr$n)
  c(sprintf("  %s: %s reviewed, DCVs present in %d (%.1f%%).",
            ds, format(n, big.mark = ","), sum(fr$yes), 100 * sum(fr$yes) / n),
    if (nrow(cr)) sprintf("    first 5-percentile bin where 'yes' exceeds 'no': %s (%.0f%% yes).",
                          as.character(cr$grp_lab[1]), 100 * cr$p[1]) else
      "    no bin reaches a majority of 'yes'.",
    sprintf("    top bin (95-99): %.0f%% yes; bottom bin (0-4): %.0f%% yes.",
            100 * fr$p[fr$grp_lab == "95-99"], 100 * fr$p[fr$grp_lab == "0-4"]))
}
writeLines(c(
  sprintf("Sparse manual review of the somatic DCV detector, FAFB and BANC. Date: %s",
          Sys.Date()),
  "",
  "One reviewer, one image per neuron, one question: does this soma contain dense core vesicles?",
  "Bars on the panel are SHARES within each 5-percentile bin (each bin runs to 100%), because the",
  "two samples differ in size and a shared count axis would read as 'BANC has fewer neurons'.",
  "",
  .arm("FAFB"),
  .arm("BANC"),
  "",
  paste("Both facets are binned on percentiles RE-DERIVED against the live soma density (all detections, 10-27 export)",
        "(FAFB: fafb.meta; BANC: banc.dcv.all, since 2026-10-23), not on the percentiles frozen into",
        "the sample CSVs when they were drawn."),
  sprintf("BANC percentile moved from as-drawn by a median of %.1f points (n = %d with a live density).",
          stats::median(abs(d_b$dcv_score_percentile_100 - d_b$dcv_score_percentile_100_sampled), na.rm = TRUE),
          sum(!is.na(d_b$banc_soma_dcv_density_now))),
  sprintf("FAFB sample: 1,000 targeted, %d carry a score and a call after matching on all three ids.",
          nrow(d_f)),
  sprintf("BANC sample: %d targeted and %d reviewed; the sample fell short of 1,000 because %s",
          nrow(d_b), nrow(d_b),
          "BANC does not name and score a counterpart for every FAFB (cell type, side) -- see 1000_sample_meta_banc_shortfall.csv.")
), "figures/figure_1/links/soma_dcv_manual_review_fafb_stats.txt")

# WIDTH: 6/24 = 3/12 of the page, sharing an S1 row 6 + 3 + 3 with the class breakdown (which
# needs 6/12 to keep its central labels off its bars). Saved at the slot width via .hx_w() so it
# draws at PANEL_SCALE; a save that does not follow the slot draws at the wrong type scale. The
# bars are horizontal (`orientation = "y"`), and the faceted panel is legible at this width --
# narrower, the y-axis labels become an unreadable smear, which only opening the panel shows.
if (!exists(".hx_w")) source("R/figures/house_track_fig1_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
FIG1_REVIEW_W <- .hx_w(6 / 24 * PAGE_W)
p <- wrap_plot_labels(p, width_in = FIG1_REVIEW_W)
# HEIGHT: this panel has TWENTY bars (5-percentile bins, labelled every other); below h_main
# 1.95 the ink runs taller than the canvas and save_panel CROPS the top brackets with no
# warning, which is only visible by opening the asset itself. h_main 2.85 is well above that
# floor and fills the row.
# axis_one_line: at FIG1_REVIEW_W the wrap budget breaks both titles ("DCV / percentile",
# "reviewed / neurons"), while the drawn panel has room for either on one line.
save_panel(p, "soma_dcv_manual_review_fafb", w = FIG1_REVIEW_W, h = 3.85, fig = "figure_1",
           h_main = 2.85, axis_one_line = TRUE)
message("wrote figures/figure_1/links/soma_dcv_manual_review_fafb.{png,pdf} + _main")

########################################################################
# CROSS-FIGURE COUPLING. This file builds panels for TWO pages: the human-review panel and the
# ROC below. Sourcing the file re-saves BOTH, so working on one silently makes the other page
# older than a panel it draws. `python3 python/checks/check_asset_staleness.py` catches it; if
# you touch one, reassemble both pages.
#### The HONEST ROC: the only place in the paper with real negatives ####
########################################################################
# An ROC that treats every UNLABELLED cell type as a negative is wrong: there are no true
# negatives by which to understand false positives. The sparse human review is the one
# exception -- a reviewer looked at 999 FAFB somata sampled across the whole score range and
# said Yes or No to each, so it carries known positives AND known negatives, and a cell-type
# version of it also translates into BANC.
#
# TWO CURVES, and the second is the one that travels. Per NEURON is the direct reading of the
# review. Per CELL TYPE aggregates the reviewed neurons of a type to a call -- positive when at
# least half are Yes, so a 1-of-2 tie counts positive (pos = yes / n >= 0.5) -- and the
# type's median density -- the unit the threshold is actually applied at (DCV-rich is a
# cell-type-level call, never per neuron), and the unit whose labels carry to BANC
# through shared type names.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_manual_review.R")
#   build_manual_review_roc()

#' Rank-based AUC (Mann-Whitney U). No package dependency, and exact for ties.
.auc_rank <- function(score, pos) {
  ok <- is.finite(score) & !is.na(pos)
  score <- score[ok]; pos <- pos[ok]
  n1 <- sum(pos); n0 <- sum(!pos)
  if (!n1 || !n0) return(NA_real_)
  (sum(rank(score)[pos]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

#' The review's two labelled sets: per neuron, and per cell type with >= `min_n` reviewed.
review_roc_data <- function(min_n = 2) {
  d <- manual_review_calls()
  d <- d[d$called %in% c("Yes", "No") &
         is.finite(d$soma_dcv_density_now) & d$soma_dcv_density_now > 0, , drop = FALSE]
  if (!nrow(d)) stop("review_roc_data: no reviewed neuron carries a usable density.", call. = FALSE)
  # JOINED ON THE RESOLVED ID (2026-10-23). This was `d$key`, the reviewer's id, which can be an
  # OLD root -- while the density above came through whichever of the sample's three ids resolves
  # in fafb.meta (.review_remap_percentile, theme.R). 63 neurons therefore had a live density and
  # "no cell_type", and the per-type curve read n = 114 types / AUC 0.931 where the review
  # supports 121 / 0.943. The cell type must come through the SAME id as the density.
  if (!".id_live" %in% names(d))
    stop("review_roc_data: manual_review_calls() returned no `.id_live` -- the resolved-id ",
         "column is missing, so cell_type cannot be joined on the id the density came through.",
         call. = FALSE)
  d$root <- as.character(d$.id_live)
  # The ROC score is SOMA NP-DCV DENSITY (thr$density_col_fafb, ROADMAP §790), the metric the DCV-rich cut is fitted on,
  # joined through the same resolved id as the cell type; the operating point is that cut.
  .npc <- dcv_rich_density_col("fafb")
  m <- fafb.meta[, c("root_783", "cell_type", .npc)]
  names(m)[3] <- "np_dens"
  m$root_783 <- as.character(m$root_783)
  m <- m[!duplicated(m$root_783), , drop = FALSE]
  j <- dplyr::left_join(d, m, by = c("root" = "root_783"))
  stopifnot(nrow(j) == nrow(d))
  n_no_np <- sum(!(is.finite(j$np_dens) & j$np_dens > 0))
  if (n_no_np)
    warning(sprintf("review_roc_data: %d of %d reviewed neurons have no soma NP-DCV density and leave both curves.",
                    n_no_np, nrow(j)), call. = FALSE)
  j <- j[is.finite(j$np_dens) & j$np_dens > 0, , drop = FALSE]
  # A neuron whose cell_type is missing cannot enter the type-level curve. WARN, naming how many
  # (a fallback must warn loudly): 0 is expected, so any miss is news.
  n_no_ct <- sum(is.na(j$cell_type) | !nzchar(j$cell_type))
  if (n_no_ct)
    warning(sprintf(paste("review_roc_data: %d of %d reviewed neurons carry no cell_type under the id",
                          "their density resolved through, and enter the per-neuron curve only."),
                    n_no_ct, nrow(j)), call. = FALSE)
  ct <- j |>
    dplyr::filter(!is.na(cell_type), nzchar(cell_type)) |>
    dplyr::group_by(cell_type) |>
    dplyr::summarise(n = dplyr::n(), yes = sum(called == "Yes"),
                     med = stats::median(np_dens), .groups = "drop") |>
    dplyr::filter(n >= min_n) |>
    dplyr::mutate(pos = yes / n >= 0.5)
  list(neuron = j, type = ct, min_n = min_n, n_no_ct = n_no_ct)
}

#' One ROC curve as a data frame, swept over the observed scores.
.roc_curve <- function(score, pos, lab) {
  ok <- is.finite(score) & !is.na(pos); score <- score[ok]; pos <- pos[ok]
  cuts <- sort(unique(score), decreasing = TRUE)
  tpr <- vapply(cuts, function(k) mean(score[pos] >= k), 0)
  fpr <- vapply(cuts, function(k) mean(score[!pos] >= k), 0)
  data.frame(fpr = c(0, fpr, 1), tpr = c(0, tpr, 1), which = lab)
}

#' The panel: both curves, with the DCV-rich cut marked as the operating point.
panel_manual_review_roc <- function(rd = review_roc_data()) {
  thr <- readRDS("data/peptidergic_threshold.rds")$threshold
  a_n <- .auc_rank(rd$neuron$np_dens, rd$neuron$called == "Yes")
  a_t <- .auc_rank(rd$type$med, rd$type$pos)
  cur <- rbind(.roc_curve(rd$neuron$np_dens, rd$neuron$called == "Yes",
                          "per neuron"),
               .roc_curve(rd$type$med, rd$type$pos,
                          "per cell type"))
  # key labels carry NO AUC (ASB 2026-11-09 panel rules: no statistics on panels); the AUCs are in the stats sidecar
  # and the legend
  # WHERE THE PAPER'S CUT SITS on each curve -- an ROC without its operating point invites the
  # reader to imagine a better one is being used.
  op <- function(score, pos, lab) data.frame(
    fpr = mean(score[!pos] >= thr), tpr = mean(score[pos] >= thr), which = lab)
  pts <- rbind(op(rd$neuron$np_dens, rd$neuron$called == "Yes",
                  "per neuron"),
               op(rd$type$med, rd$type$pos, "per cell type"))
  ggplot(cur, aes(fpr, tpr, colour = which)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = paper_col("mid_grey"),
                linewidth = 0.3) +
    geom_path(linewidth = 0.7) +
    # CONCENTRIC, NOT COINCIDENT (2026-10-23): the two operating points sit within 0.003 of each
    # other (per neuron FPR 0.0025 / TPR 0.37; per type 0 / 0.36), so at one size the black ring
    # hid the grey. The per-type ring is drawn larger, so both read.
    # Size is MAPPED (O2, 2026-10-24), not set: a set size draws both key glyphs alike, so the key
    # could not say which ring is which. Same NULL name, labels and guide as the colour scale, so
    # the two merge into one house key.
    geom_point(data = pts, aes(size = which), shape = 21, fill = NA, stroke = 0.9) +
    scale_size_manual(values = stats::setNames(
      ifelse(grepl("^per cell type", unique(cur$which)), 3.4, 1.7), unique(cur$which)),
      name = NULL, guide = guide_house_keys(nrow = 2)) +
    # NOT the dataset colours: this ROC is FAFB-only, and on S1 the teal means BANC in (b) and (c),
    # so a teal curve would read as BANC data. Black for the cell-type curve, grey for the
    # per-neuron one; the key names them.
    # palette keys, not R colour names. MAPPED BY NAME, not by unique() order, so each curve
    # keeps its colour whichever comes first in the data.
    scale_colour_manual(values = stats::setNames(
      ifelse(grepl("^per cell type", unique(cur$which)), paper_col("ink"), paper_col("reference_grey")),
      unique(cur$which)),
      name = NULL, guide = guide_house_keys(nrow = 2)) +
    # clip = "off": the per-type operating point sits at FPR 0, and clipped to the panel it drew
    # as half a ring against the y axis (review6_s1, 2026-10-24).
    coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    scale_x_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(title = "The one ROC the data supports: against a human's Yes/No",
         subtitle = paste(
           "Every other separation in this paper is measured against cell types with NO published",
           "peptide evidence, which means unlabeled, not negative. This curve is the exception:",
           sprintf("a reviewer judged %d FAFB somata sampled across the whole score range,", nrow(rd$neuron)),
           "so it has real positives AND real negatives. Open circles mark where the paper's",
           "NP-DCV threshold (the DCV-rich cut) falls on each curve; the score is soma NP-DCV density.",
           sprintf("The per-CELL-TYPE curve (%d types with >= %d reviewed neurons; positive if at least half Yes)",
                   nrow(rd$type), rd$min_n),
           "is the unit the threshold is applied at and the unit that carries to BANC through",
           "shared type names; the per-neuron curve is the direct reading of the review.",
           "Drawn on the FAFB review only; the BANC review is in the bar panel beside it."),
         x = "false positive rate", y = "true positive rate") +
    # HOUSE KEY (2026-10-16): inside, bottom-right, where the curves never go -- the key under
    # the plot cost the row its height and sat apart from the curves it names.
    theme_house(legend = "inside") + house_legend("inside", pos = c(0.98, 0.03))
}

build_manual_review_roc <- function() {
  rd <- review_roc_data()
  a_n <- .auc_rank(rd$neuron$np_dens, rd$neuron$called == "Yes")
  a_t <- .auc_rank(rd$type$med, rd$type$pos)
  # The page constants are written out rather than referenced: PAGE_W and PANEL_SCALE live in
  # assemble_manuscript.R, which the panel builders do not source, so a symbolic reference here
  # builds fine in a full run and dies with "object 'PAGE_W' not found" when the panel is built
  # alone. Same literal form as panels_dcv_spatial_density.R.
  # 6 / 12: this panel pairs with the threshold separation at half the page each, so it must be
  # SAVED at the half-page width or panel() pads it and the type scale drifts.
  save_panel(panel_manual_review_roc(rd), "soma_dcv_review_roc_fafb",
             # 5/12 -> 6/12 and fig figure_2 -> figure_1: the 2026-09-15 re-org moves this panel
             # to S1, where it closes the second EM row. ASB's test was "is this actually used
             # to calibrate our threshold? If yes, S1, if not, drop" -- it is NOT used to
             # calibrate (compute_threshold.R never reads the review), but numbers.R marks it
             # the only AUC in the paper with real negatives and review_auc_celltype "the number
             # to quote for the threshold's performance", so dropping it would orphan that.
             # HEIGHT FILLS THE SLOT (ASB: "In S1, g needs to fill the space better"). A ROC is
             # SQUARE -- the diagonal is the chance line and has to read at 45 degrees -- so the
             # lever is height: a taller canvas makes the square bigger, and since panel() trims
             # before it sizes the row, the page then draws a bigger square. Dropping coord_equal
             # would fill the canvas and is the wrong fix: it would tilt the chance diagonal and
             # the panel's whole point is distance from it. A square that fills its slot makes a
             # row as tall as the slot is wide, so the panel sits in a 3/12 slot to keep S1 inside
             # the 9.0 in budget.
             # axis_one_line (design review 2026-10-07): both 19-character titles wrapped,
             # "false / positive / rate" to THREE lines, in a 1.7 in run that holds them.
             w = .hx_w(3 / 12 * PAGE_W), h = 3.9, fig = "figure_1", h_main = 3.2,
             axis_one_line = TRUE)
  writeLines(c(
    sprintf("ROC of soma NP-DCV density against the human review. Date: %s", Sys.Date()),
    sprintf("Per NEURON: n = %d (%d yes, %d no), AUC = %.4f.",
            nrow(rd$neuron), sum(rd$neuron$called == "Yes"), sum(rd$neuron$called == "No"), a_n),
    sprintf("Per CELL TYPE (>= %d reviewed neurons; positive if at least half Yes, ties included): n = %d (%d pos, %d neg), AUC = %.4f.",
            rd$min_n, nrow(rd$type), sum(rd$type$pos), sum(!rd$type$pos), a_t),
    sprintf(paste("%d reviewed neurons carry no cell_type under the id their density resolved through",
                  "(cell_type joined on that id, not the reviewer's, since 2026-10-23) and are in the",
                  "per-neuron curve only."), rd$n_no_ct),
    "These are the ONLY labeled negatives in the project: everywhere else, a cell type with no",
    "published peptide evidence is unlabeled rather than negative."
  # This path is a LITERAL and the panel's `fig =` argument is the other end of the same
  # contract: moving the panel has to move both, or the panel and its statistics land in
  # different links/ dirs.
  ), "figures/figure_1/links/soma_dcv_review_roc_fafb_stats.txt")
  invisible(list(auc_neuron = a_n, auc_type = a_t))
}
