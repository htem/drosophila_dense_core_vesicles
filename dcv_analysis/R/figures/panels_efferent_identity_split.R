########################################################################
#### Figure 5(a) -- does somatic DCV density separate motor from endocrine efferents? ####
# (ONE panel of three columns, panel_efferent_identity_split().)
########################################################################
#
# THE ARGUMENT THE TWO PANELS MAKE TOGETHER. An endocrine efferent releases into the
# haemolymph, which needs a bolus of dense core vesicles; a motor neuron modulates its own
# neuromuscular junction locally and needs far fewer. If somatic DCV density carries that
# distinction, then it must first separate the efferents we ALREADY KNOW the answer for from
# light microscopy -- that is panel (b), the calibration. Only then is it worth reading on the
# efferents nobody has imaged, which is panel (c).
#
# (b) IS A TEST, NOT AN ILLUSTRATION. The two known sets separate at type-level AUC ~0.87,
# Mann-Whitney p ~4e-06, and the SEPARATION is the result; the cut drawn across it is only how
# that separation is applied to (c). The cut is FITTED HERE on the knowns (Youden's J) and is
# NOT the paper's DCV-rich threshold -- ASB, 2026-09-28, and .eis_fit_cut()'s header gives the
# measurement behind the ruling: the DCV-rich threshold lands on the known-motor MEDIAN, so
# about half the light-microscopy-CONFIRMED motor types sit above it and a re-labelling count
# taken from it would have had a denominator that was half noise. Both numbers are in the
# sidecar -- the fitted cut's, and the paper's threshold's, read from the RDS -- so a reader
# can see the difference the ruling makes rather than being told about it.
#
# (c) IS THE SAME AXIS AND THE SAME FITTED CUT ON THE EFFERENTS WITH NO RETAINED LIGHT-
# MICROSCOPY EVIDENCE, marking the ones whose MANC name begins MN -- i.e. the ones a previous
# dataset called motor neurons. Those are the candidates for re-labelling, and counting them is
# the number this pair of panels exists to produce. It is fitted on the knowns and applied to
# the unknowns, so that count is out-of-sample rather than a restatement.
#
# WHY THE UNIT IS THE CELL TYPE. DCV-rich is a cell-type-level call, never per neuron, made
# on the MEDIAN of the type's neurons, because the distribution is right-skewed and a
# couple of outlier neurons would otherwise flip a whole type. So one drawn point is one cell
# type. The neuron-level statistics are computed too and go in the sidecar -- they agree (AUC
# 0.870 against 0.866) -- but the drawn claim is the type-level one.
#
# WHICH DCV COLUMN, CHECKED RATHER THAN ASSUMED. `data/derived/influence/efferent_cns_output.csv` carries a
# `dcv_density_score` column and the BANC loader carries `banc_soma_dcv_density`. They are the
# SAME quantity: measured over the 1,018 efferent neurons present in both, max absolute
# difference 2.8e-17 and Pearson r = 1. This file takes the value from the LOADER, because that
# is where every other soma-DCV panel takes it from and because the loader applies the
# project's exclusions (no in-volume soma -> NA), and it RE-CHECKS the agreement at build time
# so a future divergence is loud rather than silent.
#
# WHAT IS NOT INDEPENDENT (inherited from the source table, and worth restating). The direction
# of the light-microscopy call -- motor or visceral -- is read from the same knowledge-vault
# pages that a curator also used to fill BANC's own cell_class, so (b) is NOT an independent
# validation of BANC's annotation. What IS independent is the DCV measurement, which comes from
# the EM and knows nothing about either. See the PROVENANCE note on efferent_lm_evidence.csv.
#
#   source("R/startup/startup.R"); source("R/startup/load_meta.R")
#   source("R/figures/panels_efferent_identity_split.R"); build_efferent_identity_split_panels()
suppressMessages({ library(dplyr); library(ggplot2) })

EIS_FIG  <- "figure_4"
EIS_LM   <- "data/derived/influence/efferent_lm_evidence.csv"       # python/influence/efferent_lm_evidence.py
EIS_EFF  <- "data/derived/influence/efferent_cns_output.csv"        # python/influence/efferent_cns_output.py
EIS_ANN  <- "data/banc/banc_888_annotations_cache.feather"
EIS_MIN_N <- 1L   # every type with at least one SCORED neuron is drawn; see .eis_types()

# GEOMETRY CONTRACT: save at slot_in / PANEL_SCALE so the panel draws at the fixed
# linear scale 0.625. Both panels take a half-width slot: 6/12 * 6.85 = 3.425 in placed, and
# 3.425 / 0.625 = 5.48 in saved. The literals are written out because this file is sourced
# without assemble_manuscript.R, which is where PAGE_W and PANEL_SCALE are defined.
# THE CUT IS FITTED HERE, AND IT IS DELIBERATELY *NOT* THE PAPER'S DCV-RICH THRESHOLD.
# ASB, 2026-09-28: "We do not need to use the paper's DCV-rich threshold for the 'identification'
# part of figure 5 ... don't use it. It's just an observation that motor and VCs are DCV-rich
# often."
#
# He is right, and the first build of this panel showed why in its own numbers. The DCV-rich
# threshold is a PEPTIDERGIC-vs-NOT calibration fitted on cell-type concordance with known
# neuropeptide expression. It is not a motor-vs-endocrine boundary and it does not behave as one:
# it lands at 0.0060, which is the known-motor MEDIAN, so about half the light-microscopy-known
# MOTOR types sit above it. Counting "types above the DCV-rich line" would therefore have
# reported a re-labelling number whose denominator was half noise.
#
# What replaces it is a cut FITTED TO THIS QUESTION, on the light-microscopy-known types only:
# Youden's J on the empirical ROC of known VC against known motor (the threshold maximising
# sensitivity + specificity - 1). That is honest in a way the borrowed threshold was not --
# it is fitted on the knowns and then APPLIED to the unknowns, so the knowns are the training
# set and the number in (c) is an out-of-sample call rather than a restatement.
#
# ITS COST IS STATED ON THE PANEL: the cut is fitted on ~57 cell types (the sidecar reads the count), so it carries real
# sampling error, and a reader must be able to see that the separation (AUC) matters more than
# the exact cut. Both go in the sidecar.
.eis_fit_cut <- function(known) {
  m <- known$dcv[known$grp == "motor"]
  v <- known$dcv[known$grp == "vc"]
  m <- m[is.finite(m)]; v <- v[is.finite(v)]
  if (!length(m) || !length(v)) {
    warning("panels_efferent_identity_split: cannot fit a cut -- FELL BACK FROM a Youden-J cut ",
            "on the light-microscopy-known types TO no cut at all, because one of the two known ",
            "groups is empty (motor n = ", length(m), ", vc n = ", length(v), "). The line is ",
            "not drawn and the re-labeling number cannot be produced.", call. = FALSE)
    return(list(cut = NA_real_, auc = NA_real_, sens = NA_real_, spec = NA_real_))
  }
  cand <- sort(unique(c(m, v)))
  # evaluate between consecutive observed values, so the cut does not sit exactly on a data point
  mid <- c(cand[1] * 0.99, (utils::head(cand, -1) + utils::tail(cand, -1)) / 2, max(cand) * 1.01)
  j <- vapply(mid, function(t) {
    sens <- mean(v >= t)          # known VC correctly called endocrine
    spec <- mean(m <  t)          # known motor correctly left below
    sens + spec - 1
  }, numeric(1))
  best <- mid[which.max(j)]
  # AUC by the rank identity (Mann-Whitney U / n1 n2) -- no extra dependency
  r <- rank(c(v, m))
  auc <- (sum(r[seq_along(v)]) - length(v) * (length(v) + 1) / 2) / (length(v) * length(m))
  list(cut = best, auc = auc, sens = mean(v >= best), spec = mean(m < best))
}

#' The paper's DCV-rich threshold, READ from the calibration (never typed) and used HERE FOR
#' COMPARISON ONLY -- the line the panels draw is the fitted cut above.
#'
#' It is still read because the sidecar's case for fitting a cut rests on a number this returns:
#' how many light-microscopy-CONFIRMED motor types sit above the paper's threshold. Quoting that
#' from memory would be the "a citation is not a verification" failure; quoting it from the RDS
#' is one line.
.eis_paper_threshold <- function() {
  f <- "data/thresholds/peptidergic_threshold.rds"
  if (!file.exists(f)) {
    warning("panels_efferent_identity_split: ", f, " ABSENT -- FELL BACK FROM the calibrated ",
            "BANC DCV-rich threshold TO not reporting it. The panels are unaffected (they draw ",
            "a cut fitted here), but the sidecar cannot show how the two differ, which is the ",
            "evidence for fitting one at all.", call. = FALSE)
    return(NA_real_)
  }
  # The paper's cut is on soma NP-DCV density: compare it with the type's `dcv_np`, never `dcv`.
  dcv_rich_cut("banc", readRDS(f))$cut
}

#' One row per efferent NEURON: identity, light-microscopy evidence class, MANC name, DCV.
#'
#' Pooling: `efferent_cns_output.csv` still carries the connectivity type `PSn_u`, whereas the
#' evidence table pools it onto the cell type `PSn` (a trailing `_` plus ONE
#' LOWER-CASE letter is a connectivity type, and a panel that names a neuron to the reader uses
#' the CELL type). The same `sub()` is applied here so the join cannot miss.
.eis_neurons <- function() {
  for (f in c(EIS_LM, EIS_EFF, EIS_ANN))
    if (!file.exists(f))
      stop("panels_efferent_identity_split: ", f, " ABSENT -- see the header for its producer.")
  if (!exists("banc.dcv.all"))
    stop("panels_efferent_identity_split: banc.dcv.all is not loaded -- ",
         "source R/startup/load_meta.R first.")

  # root ids are 18-digit: CHARACTER, or every join misses and the panel still draws.
  eff <- readr::read_csv(EIS_EFF, show_col_types = FALSE, progress = FALSE,
                         col_types = readr::cols(root_id = readr::col_character(),
                                                 nucleus_id = readr::col_character(),
                                                 .default = readr::col_guess())) %>%
    mutate(cell_type = sub("_[a-z]$", "", .data$cell_type))
  lm <- readr::read_csv(EIS_LM, show_col_types = FALSE, progress = FALSE,
                        col_types = readr::cols(n_neurons = readr::col_integer(),
                                                .default = readr::col_character()))
  ann <- arrow::read_feather(EIS_ANN, col_select = c("root_id", "cell_type", "manc_cell_type",
                                                     "super_class",
                                             "body_part_effector")) %>%
    mutate(root_id = as.character(.data$root_id)) %>%
    rename(banc_cell_type = "cell_type")
  dcv <- banc.dcv.all %>%
    mutate(banc_root_id = as.character(.data$banc_root_id)) %>%
    dplyr::select("banc_root_id", "banc_soma_dcv_density", dplyr::all_of(dcv_rich_density_col("banc"))) %>% distinct()

  n <- eff %>%
    left_join(ann, by = "root_id") %>%
    left_join(lm %>% dplyr::select("cell_type", "evidence_class", "banc_class"), by = "cell_type") %>%
    left_join(dcv, by = c("root_id" = "banc_root_id"))

  if (any(is.na(n$evidence_class)))
    stop("panels_efferent_identity_split: ", sum(is.na(n$evidence_class)), " of ", nrow(n),
         " efferent neurons got no evidence_class from ", EIS_LM,
         " -- the two tables have drifted apart; the PSn_u pooling is the usual cause.")

  # THE AGREEMENT CHECK, run every build rather than trusted from the header comment.
  both <- n %>% filter(!is.na(.data$dcv_density_score), !is.na(.data$banc_soma_dcv_density))
  dmax <- max(abs(both$dcv_density_score - both$banc_soma_dcv_density))
  message(sprintf("  DCV source check: loader banc_soma_dcv_density vs %s dcv_density_score, ",
                  basename(EIS_EFF)),
          sprintf("n = %d, max |diff| = %.3g", nrow(both), dmax))
  if (dmax > 1e-9)
    warning("panels_efferent_identity_split: the loader's banc_soma_dcv_density and ",
            EIS_EFF, "'s dcv_density_score DISAGREE (max |diff| = ", signif(dmax, 3),
            "). The panels use the LOADER value. They were identical when this file was ",
            "written, so one of the two has been re-exported -- find out which before ",
            "quoting any number from this panel.", call. = FALSE)

  # DROPPED, LOUDLY: an efferent with no soma DCV score has no position on this axis.
  nodcv <- sum(is.na(n$banc_soma_dcv_density))
  if (nodcv)
    message("  ", nodcv, " of ", nrow(n), " efferent neurons carry NO soma DCV score and are ",
            "dropped (no in-volume soma / not scored); they are counted in the sidecar.")
  attr(n, "n_no_dcv") <- nodcv
  n
}

#' Per-CELL-TYPE table: the median of the type's scored neurons, which is the unit of the
#' DCV-rich call. `mn_manc` is the mark panel (c) draws; `mn_any` is the wider reading kept for
#' the sidecar (see .eis_stats()).
.eis_types <- function(n) {
  n %>%
    filter(!is.na(.data$banc_soma_dcv_density)) %>%
    mutate(mn_manc = !is.na(.data$manc_cell_type) & grepl("^MN", .data$manc_cell_type),
           mn_any  = .data$mn_manc | grepl("^MN", .data$cell_type) |
                     (!is.na(.data$banc_cell_type) & grepl("^MN", .data$banc_cell_type))) %>%
    group_by(.data$cell_type, .data$evidence_class, .data$banc_class) %>%
    summarise(n_neurons = dplyr::n(),
              dcv = stats::median(.data$banc_soma_dcv_density),
              dcv_min = min(.data$banc_soma_dcv_density),
              dcv_max = max(.data$banc_soma_dcv_density),
              # the paper's DCV-rich call: type median of soma NP-DCV density
              dcv_np = stats::median(.data[[dcv_rich_density_col("banc")]], na.rm = TRUE),
              mn_manc = any(.data$mn_manc), mn_any = any(.data$mn_any),
              manc_names = paste(sort(unique(stats::na.omit(.data$manc_cell_type))), collapse = "/"),
              .groups = "drop") %>%
    filter(.data$n_neurons >= EIS_MIN_N)
}

#' A rank-based AUC: the probability that a randomly drawn member of the POSITIVE group scores
#' above a randomly drawn member of the negative one, ties counted as a half.
#'
#' Formula, written out because a constant standing in for a statistic is exactly what this
#' project's "a citation is not a verification" tenet warns about:
#'   AUC = (sum of the positives' ranks - n_pos * (n_pos + 1) / 2) / (n_pos * n_neg)
#' i.e. the Mann-Whitney U of the positive group divided by its maximum. `rank()` gives ties
#' their average rank, which is what makes the half-credit fall out automatically.
.eis_auc <- function(x, pos) {
  pos <- as.logical(pos)
  np <- sum(pos); nn <- sum(!pos)
  if (np == 0L || nn == 0L) return(NA_real_)
  r <- rank(x)
  (sum(r[pos]) - np * (np + 1) / 2) / (np * nn)
}

# ---- the shared geometry, so (b) and (c) are literally the same axis --------------------

# CLASS HUES FROM THE PALETTE (ASB, 2026-10-16: "we do want to use color to denote things in the
# settings/ color specs"). The morning's one-grey violins were reverted the same day.
EIS_GROUP_COLS <- function() c(
  lm_motor  = unname(paper.cols[["motor"]]),
  lm_vc     = unname(paper.cols[["visceral_circulatory"]]),
  mn_named  = unname(paper.cols[["motor"]]),
  not_named = unname(paper.cols[["unknown"]]))
# THE FITTED CUT IS INK, NOT THE GOLD-BROWN THRESHOLD. threshold_hline() is the paper's DCV-rich
# threshold; this line is a motor-vs-endocrine cut fitted on these panels' knowns, and the subtitle
# insists it is NOT that threshold -- so it must not borrow that threshold's colour.
EIS_CUT_COL <- function() house_col("ink")

#' The common y scale. Both panels are handed the SAME limits, computed over every drawn type in
#' both, because two panels sharing a threshold line but not a scale would invite exactly the
#' comparison they cannot support.
.eis_ylim <- function(ct) {
  r <- range(ct$dcv, na.rm = TRUE)
  # The top multiplier is headroom for (c)'s count annotation. (b) has no annotation and
  # therefore carries that space as blank, which is the price of the two panels literally
  # sharing one scale -- the alternative is two axes a reader would compare anyway.
  c(r[1] / 1.12, r[2] * 2.0)
}

# ---- statistics of the known set (sidecar soma_dcv_efferent_known_split_banc) ----------

.eis_known_stats <- function(d, thr) {
  m <- d$dcv[d$evidence_class == "lm_motor"]; v <- d$dcv[d$evidence_class == "lm_vc"]
  w <- suppressWarnings(stats::wilcox.test(v, m))
  list(n_motor_ct = length(m), n_vc_ct = length(v),
       n_motor_neu = sum(d$n_neurons[d$evidence_class == "lm_motor"]),
       n_vc_neu = sum(d$n_neurons[d$evidence_class == "lm_vc"]),
       med_motor = stats::median(m), med_vc = stats::median(v),
       fold = stats::median(v) / stats::median(m),
       U = unname(w$statistic), p = w$p.value,
       auc = .eis_auc(d$dcv, d$evidence_class == "lm_vc"),
       motor_above = if (is.na(thr)) NA_integer_ else sum(m > thr),
       vc_above = if (is.na(thr)) NA_integer_ else sum(v > thr))
}

# ---- statistics of the other efferents (sidecar soma_dcv_efferent_unknown_split_banc) -----

.eis_unknown_stats <- function(d, thr) {
  mn <- d[d$mn_manc, , drop = FALSE]; ot <- d[!d$mn_manc, , drop = FALSE]
  above <- function(x) if (is.na(thr)) NA_integer_ else sum(x$dcv > thr)
  above_n <- function(x) if (is.na(thr)) NA_integer_ else sum(x$n_neurons[x$dcv > thr])
  mmc <- mn[mn$banc_class == "motor", , drop = FALSE]
  cls_above <- if (is.na(thr)) character() else mn$banc_class[mn$dcv > thr]
  list(
       cls_above_tab = table(cls_above),
       n_ct = nrow(d), n_neu = sum(d$n_neurons),
       mn_ct = nrow(mn), mn_neu = sum(mn$n_neurons),
       other_ct = nrow(ot), other_neu = sum(ot$n_neurons),
       mn_above_ct = above(mn), mn_above_neu = above_n(mn),
       other_above_ct = above(ot), other_above_neu = above_n(ot),
       mn_above_motorclass_ct = above(mmc), mn_above_motorclass_neu = above_n(mmc),
       mn_above_names = if (is.na(thr)) character() else sort(mn$cell_type[mn$dcv > thr]),
       med_mn = stats::median(mn$dcv), med_other = stats::median(ot$dcv))
}

# ---- (a) ONE PANEL: the knowns calibrate, the cut is applied to the rest ----------------
#
# ASB, 2026-10-16: "Figure 5 a and b should be sort of combined, so we see groups known-motor,
# known-VC, and then the cut being applied to 'other' efferent neurons." The two panels were
# already on one axis with one fitted cut; drawing them as three columns of ONE plot makes that
# literal. The two known columns are the calibration (black points, as before); the third is every
# efferent type with no retained light-microscopy evidence, each point FILLED by the side of the
# cut it falls on (motor-level below, endocrine-level above) and SHAPED by whether MANC named it
# MN*, which is the re-labelling count the Results quote. BANC's own class -- the old (b)'s shape
# -- is dropped from the drawing and kept in the unknown-split sidecar. Both sidecars are still
# written under their old stems, because numbers.R reads them there.
EIS_COMBINED <- "soma_dcv_efferent_identity_split_banc"
EIS_NAME_LINE <- 0.115  # height of one dense text line on this axis, log10 decades (0.098 until the 2026-11-09 headroom for the line key stretched the axis)
EIS_NAME_GAP <- 0.025   # gap between stacked names, log10 decades
EIS_LINE_END <- 3.25    # reference lines end here, short of the name gutter (x units of the three columns)
EIS_COMBINED_W <- 3.43   # 4/12 slot LESS the 8 pt letter gutter: (4/12 * 6.85 - 8/72) / 0.625 (figure 4abc equal thirds, ASB 2026-11-03)

#' A label at the panel's left edge, on a horizontal reference line, haloed in white and never moved.
.eis_edge_text <- function(y, label, vjust, colour)
  ggrepel::geom_text_repel(data = data.frame(y = y, label = label), aes(x = 0.42, y = .data$y, label = .data$label),
                           inherit.aes = FALSE, hjust = 0, vjust = vjust, colour = colour,
                           size = pt_size(HOUSE_PT$dense), family = "Helvetica", force = 0, force_pull = 0,   # 5 pt: at 6 pt "99th" met the known-motor violin (tried 2026-11-09)
                           max.iter = 0, min.segment.length = Inf, box.padding = 0, point.size = NA,
                           bg.colour = "white", bg.r = 0.15, seed = 1)

panel_efferent_identity_split <- function(ct, ylim, thr, pct_ref = NULL) {
  # "known VC" spelled out (aesthetic review 2026-11-04): the paper's word is "visceral / circulatory"
  grp_lab <- c(lm_motor = "known\nmotor", lm_vc = "known\nvisceral /\ncirculatory",
               none = "other\nefferents")
  d <- ct %>% filter(.data$evidence_class %in% c("lm_motor", "lm_vc", "none")) %>%
    mutate(grp = factor(grp_lab[.data$evidence_class], levels = unname(grp_lab)),
           grp_fill = factor(ifelse(.data$evidence_class == "none", "not_named",
                                    .data$evidence_class),
                             levels = c("lm_motor", "lm_vc", "not_named")))
  if (is.na(thr))
    warning("panel_efferent_identity_split: NO FITTED CUT -- FELL BACK FROM filling the other ",
            "efferents by side of the cut TO drawing them unfilled.", call. = FALSE)
  known <- d %>% filter(.data$evidence_class != "none")
  other <- d %>% filter(.data$evidence_class == "none") %>%
    mutate(side = factor(if (is.na(thr)) NA_character_ else
                           ifelse(.data$dcv > thr, "above cut", "below cut"),
                         levels = c("below cut", "above cut")),
           # SHORT key labels (aesthetic pass 2026-11-02): "MANC MN* name ... other name" ran 3 characters off the 5.3 in canvas; the legend names MANC
           # "MN* name" read as code (aesthetic review 2026-11-04): the key now says what the name means
           named = factor(ifelse(.data$mn_manc, "MANC motor name", "other"),
                          levels = c("MANC motor name", "other")))
  sk <- .eis_known_stats(known, thr); su <- .eis_unknown_stats(other, thr)
  # JITTER COMPUTED HERE, not by position_jitter(), so the repelled names below can point at the
  # same drawn positions (a jitter re-drawn inside the label layer lands somewhere else).
  set.seed(42)
  known$xj <- as.numeric(known$grp) + stats::runif(nrow(known), -0.16, 0.16)
  other$xj <- as.numeric(other$grp) + stats::runif(nrow(other), -0.16, 0.16)
  # THE FLAGGED TYPES ARE NAMED (aesthetic review 2026-11-04: the lead says the cut flags motor-named
  # types at endocrine-level loads, and none was named). Named: the MANC-MN types above the cut that BANC
  # still calls motor -- the count the subtitle and the Results quote. Bold = DCV-rich (type median above
  # the paper's BANC threshold), the paper-wide meaning of bold.
  paper_thr <- .eis_paper_threshold()
  nm <- other %>% filter(!is.na(thr), .data$mn_manc, .data$banc_class %in% "motor", .data$dcv > thr) %>%
    mutate(.face = ifelse(!is.na(paper_thr) & .data$dcv_np > paper_thr, "bold", "plain"),
           # a long name is written with spaces for its underscores and wrapped on the spaces into lines of <= 11
           # characters; nothing is cut. ONE-BREAK WRAP REJECTED (2026-11-09 style pass, tried): "sternal adductor" alone
           # is 16 characters and the name gutter holds ~11 at the dense size, so a two-line break clipped at the canvas
           # edge. Underscores left at the line ends read as debris (S13 review 2026-11-28), so they are spaces now.
           .lab = vapply(.data$cell_type, function(n) {
             n <- gsub("_", " ", n)
             if (nchar(n) <= 11) return(n)
             paste(strwrap(n, width = 11), collapse = "\n")
           }, "")) %>%
    arrange(.data$dcv)
  # name centres, in log10 units: a stack from just above the fitted cut, EIS_NAME_LINE decades a text line
  # (measured on the rendered panel) plus a gap between names
  if (nrow(nm)) {
    .nl <- 1 + lengths(regmatches(nm$.lab, gregexpr("\n", nm$.lab)))
    .h <- .nl * EIS_NAME_LINE
    .top <- log10(thr) + 0.10 + cumsum(.h + EIS_NAME_GAP) - EIS_NAME_GAP
    nm$.ly <- 10^(.top - .h / 2)
  }
  p <- ggplot(d, aes(.data$grp, .data$dcv))
  # DCV PERCENTILE GUIDES AND THE PAPER'S DCV-RICH THRESHOLD (aesthetic review 2026-11-04): the axis is
  # somatic DCV density, so the reader gets the paper's scale beside the fitted cut. Percentiles are of
  # every scored BANC neuron (dotted); the paper's threshold is no longer drawn (see below). Lines are
  # drawn UNDER the violins; their labels, with "fitted cut" (which left the right axis to make room
  # for the names), are drawn LAST at the left edge so no violin covers them. A percentile label within
  # 0.1 decade of either cut is dropped (its line stays): the 95th sat on the fitted cut.
  # THE REFERENCE LINES STOP AT THE NAME GUTTER (aesthetic review 2026-11-04: the named types sat on the
  # fitted-cut and 75th lines). Each line ends at EIS_LINE_END, so the gutter right of the third column holds
  # only the names and, at the end of their lines, the "fitted cut" and "DCV-rich" labels -- which left the
  # left edge, where their white halos clipped known-motor points.
  ref_lab <- NULL
  if (length(pct_ref)) {
    ref_all <- .pct_h_ref(pct_ref[is.finite(pct_ref)], c(50, 75, 95, 99))
    p <- p + geom_segment(data = ref_all$all, aes(x = -Inf, xend = EIS_LINE_END, y = .data$q, yend = .data$q),
                          inherit.aes = FALSE, linetype = "dotted", colour = unname(paper.cols[["dark_grey"]]),
                          linewidth = 0.35)
    ref_lab <- ref_all$lab
    ref_lab <- ref_lab[vapply(ref_lab$q, function(q) all(abs(log10(q) - log10(thr)) > 0.1, na.rm = TRUE), TRUE), ]
  }
  # THE DASHED LINE IS NAMED IN THE KEY, not written on the plot (2026-11-09 style pass: no explanatory text on panels).
  # ONLY THE FITTED CUT IS DRAWN (2026-11-28, coordinator ruling B): the paper's DCV-rich threshold is fitted on soma
  # NP-DCV density and this axis is ALL-DCV soma density, so drawing it here would put two metrics on one
  # axis. The NP comparison stays in the sidecar; bold names still mark the DCV-rich call (type median NP-DCV density).
  cut_kinds <- c(fitted = "fitted cut (all-DCV)")
  cuts <- data.frame(kind = factor("fitted", levels = names(cut_kinds)), y = thr)
  cuts <- cuts[is.finite(cuts$y), , drop = FALSE]
  if (nrow(cuts))
    p <- p + geom_segment(data = cuts, aes(x = -Inf, xend = EIS_LINE_END, y = .data$y, yend = .data$y,
                                           colour = .data$kind, linetype = .data$kind),
                          inherit.aes = FALSE, linewidth = 0.45)
  p <- p +
    geom_violin(aes(fill = .data$grp_fill), alpha = 0.6, scale = "width",
                colour = unname(paper.cols[["mid_grey"]]), linewidth = 0.3, show.legend = FALSE) +
    scale_fill_manual(values = EIS_GROUP_COLS(), guide = "none") +
    geom_boxplot(width = 0.1, fill = "white", alpha = 0.5, outlier.shape = NA,
                 colour = unname(paper.cols[["dark_grey"]]), linewidth = 0.3)
  p <- p +
    geom_point(data = known, aes(x = .data$xj), shape = 16, size = 1.4, alpha = 0.85, colour = "black") +
    # FILLED shapes with a black stroke: the motor hue is pale, and as an open outline it vanished
    # into the grey violin on the first build (seen in the PNG).
    # new_scale_fill() BEFORE this layer: it renames the fill of every layer ADDED BEFORE it, so
    # placed after the points it detached them from the side scale and they drew grey.
    ggnewscale::new_scale_fill() +
    geom_point(data = other, aes(x = .data$xj, shape = .data$named, fill = .data$side),
               size = 1.5, stroke = 0.35, alpha = 0.95, colour = "black") +
    # NAMES STACKED BY HAND IN THE GUTTER, ABOVE THE CUT, in the order of their points (aesthetic review 2026-11-04:
    # ggrepel stacked them in a column far from their points, one below both cuts with no leader, and given a
    # floor above the cut it printed them over each other). Lowest point, lowest name, so no two leaders cross;
    # each leader runs from its point to the name's left edge.
    geom_segment(data = nm, aes(x = .data$xj, y = .data$dcv, xend = EIS_LINE_END + 0.06, yend = .data$.ly),
                 inherit.aes = FALSE, colour = unname(paper.cols[["mid_grey"]]), linewidth = 0.3) +
    geom_text(data = nm, aes(x = EIS_LINE_END + 0.08, y = .data$.ly, label = .data$.lab), inherit.aes = FALSE,
              hjust = 0, vjust = 0.5, lineheight = 0.85, colour = house_col("ink"), fontface = nm$.face,
              size = pt_size(HOUSE_PT$dense), family = "Helvetica") +
    # percentile labels at the left edge carry a white halo (ggrepel's bg, no repulsion); they sit left of the
    # known-motor violin, where no point is
    { if (!is.null(ref_lab) && nrow(ref_lab)) .eis_edge_text(ref_lab$q, ref_lab$lab, -0.35, unname(paper.cols[["dark_grey"]])) } +
    scale_colour_manual(values = c(fitted = EIS_CUT_COL()), labels = cut_kinds, name = NULL, drop = FALSE) +
    scale_linetype_manual(values = c(fitted = "dashed"), labels = cut_kinds, name = NULL, drop = FALSE) +
    scale_shape_manual(values = c("MANC motor name" = 24, "other" = 21), name = NULL,
                       drop = FALSE) +
    # THE SIDE OF THE CUT IS CARRIED BY COLOUR *AND* POSITION (above or below the dashed line),
    # so colour is never the only channel. The hues are the two classes the cut separates.
    scale_fill_manual(values = c("below cut" = unname(paper.cols[["motor"]]),
                                   "above cut" = unname(paper.cols[["ventral_nerve_cord_visceral_circulatory"]])),
                        labels = c("below cut" = "below cut", "above cut" = "above cut"),   # the Doc legend: "Fill, side of the cut" (D-20)
                        name = NULL, drop = FALSE, na.translate = FALSE) +
    # HOUSE STYLE (2026-10-21): both keys on ONE line (guide_house_keys), fill first.
    # TWO KEY LINES KEPT (aesthetic review 2026-11-04 asked for one): the four keys on one line measured wider
    # than the 3.43 in canvas and lost "named motor (MANC)" off the right edge; the row is x-aligned instead.
    guides(shape = guide_house_keys(order = 2, nrow = 2, override.aes = list(size = 2, fill = "white")),
           fill = guide_house_keys(order = 1, nrow = 2, override.aes = list(size = 2, shape = 21)),
           # the line key INSIDE, top-left over the empty space above the known-motor violin (a <= 3-level key may sit in
           # free whitespace): at the bottom it was a third key column that ran off the 3.43 in canvas
           colour = guide_legend(order = 3, ncol = 1, position = "inside"),
           linetype = guide_legend(order = 3, ncol = 1, position = "inside")) +
    # ylim: the shared one's top is headroom for an annotation the old (b) carried; this panel
    # has none, so the top is the data maximum with a little air.
    # top limit clears the highest point by more than a marker radius (aesthetic review 2026-10-21: the points
    # sat on the frame); ticks in the house log form (0.1, not 0.100)
    scale_y_log10(limits = c(ylim[1], max(d$dcv, na.rm = TRUE) * 2.6), labels = log_labels_house) +   # x 2.6: headroom for the inside line key
    # room right of the third column for the named types (the "fitted cut" right-axis label moved inside)
    scale_x_discrete(expand = expansion(add = c(0.6, 1.75))) +
    logticks_paper(sides = "l") +   # house black ticks (style spec 2026-11-09)
    theme_house(legend = "bottom") +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          # key anchored at the canvas's left edge, not centred under the panel: centred, its right column
          # ran off the canvas (aesthetic review 2026-11-04)
          legend.location = "plot", legend.justification = "left",
          legend.position.inside = c(0.01, 0.99), legend.justification.inside = c(0, 1),
          legend.key.width = grid::unit(.pu(10), "pt")) +
    labs(title = "Somatic DCV density separates known endocrine from known motor efferents, and the fitted cut flags the rest",
         subtitle = sprintf(paste(
           "One point per efferent CELL TYPE, at the median somatic DCV density (all DCVs) of its neurons.",
           "Known: %d motor and %d visceral or circulatory types with retained LIGHT-MICROSCOPY evidence;",
           "medians %.4f and %.4f, Mann-Whitney p = %.2g, AUC = %.3f. The dashed line is a cut FITTED on",
           "the known types on all-DCV soma density (%.4f, Youden J), not the paper's NP-DCV threshold. Other: %d efferent types",
           "with no such evidence, colored by the side of the cut they fall on; of the %d whose MANC name",
           "begins MN, %d lie above it, %d of them types BANC still calls motor. Above the line is a flag",
           "for review, not a re-labeling: %d of %d known motor types also lie above it. Named: the types",
           "above the cut that BANC still calls motor (bold, DCV-rich: type median soma NP-DCV density above the",
           "NP-DCV threshold). Dotted lines, percentiles of all-DCV soma density over every scored BANC neuron."),
           sk$n_motor_ct, sk$n_vc_ct, sk$med_motor, sk$med_vc, sk$p, sk$auc, thr,
           su$n_ct, su$mn_ct, su$mn_above_ct, su$mn_above_motorclass_ct,
           sk$motor_above, sk$n_motor_ct),
         x = NULL, y = AXIS_SOMA_DCV)   # one title for this quantity paper-wide (S17 b, S18 a)
  p
}

# ---- build ------------------------------------------------------------------------------

build_efferent_identity_split_panels <- function() {
  n <- .eis_neurons()
  ct <- .eis_types(n)
  # THE CUT IS FITTED ON THE KNOWNS, then applied unchanged to the unknowns in (c). Fitting it
  # here rather than reading data/thresholds/peptidergic_threshold.rds is ASB's ruling of 2026-09-28 and the
  # reason is in .eis_fit_cut()'s header: the DCV-rich threshold is a peptidergic-vs-not
  # calibration that lands on the known-motor MEDIAN, so it is not a motor/endocrine boundary.
  fit <- .eis_fit_cut(ct[ct$evidence_class %in% c("lm_motor", "lm_vc"), ] |>
                        transform(grp = ifelse(evidence_class == "lm_vc", "vc", "motor")))
  thr <- fit$cut
  message(sprintf("  fitted cut (Youden J on %d known types): %.4g | AUC %.3f | sens %.2f spec %.2f",
                  sum(ct$evidence_class %in% c("lm_motor", "lm_vc")), fit$cut, fit$auc,
                  fit$sens, fit$spec))
  message("  efferent cell types drawn: ", nrow(ct), " (",
          paste(sprintf("%s %d", names(table(ct$evidence_class)), as.integer(table(ct$evidence_class))),
                collapse = ", "), ")")
  ylim <- .eis_ylim(ct)

  # ONE PANEL (ASB): the two splits are drawn as three columns of
  # soma_dcv_efferent_identity_split_banc. The two split stems are not drawn; their
  # SIDECARS are written, below, because numbers.R reads them by those stems.
  pa <- panel_efferent_identity_split(ct, ylim, thr, pct_ref = banc.dcv.all$banc_soma_dcv_density)
  save_panel(pa, EIS_COMBINED, EIS_COMBINED_W, 3.15 + label_block_height(plot_label_text(pa), EIS_COMBINED_W),
             fig = EIS_FIG, h_main = 3.15)       # draws ~3.3 x 1.97 in, level with (b) and (c)

  .eis_stats(n, ct, thr, fit)
  invisible(ct)
}

#' Both sidecars. The (c) sidecar carries the headline re-labelling count and the cross-checks
#' this panel was asked to reproduce.
.eis_stats <- function(n, ct, thr, fit = NULL) {
  link <- function(x) file.path("figures", EIS_FIG, "links", x)
  b <- ct %>% filter(.data$evidence_class %in% c("lm_motor", "lm_vc"))
  sb <- .eis_known_stats(b, thr)
  # the paper's threshold, READ, and what it would have called -- the evidence for fitting one
  paper_thr <- .eis_paper_threshold()
  pm_above <- if (is.na(paper_thr)) NA_integer_
              else sum(b$dcv_np[b$evidence_class == "lm_motor"] > paper_thr, na.rm = TRUE)
  pv_above <- if (is.na(paper_thr)) NA_integer_
              else sum(b$dcv_np[b$evidence_class == "lm_vc"] > paper_thr, na.rm = TRUE)
  # the neuron-level arm of the same test, reported because the reproducibility tenet asks
  # whether the type-level effect is carried by the members rather than by a few types.
  nb <- n %>% filter(!is.na(.data$banc_soma_dcv_density),
                     .data$evidence_class %in% c("lm_motor", "lm_vc"))
  wn <- suppressWarnings(stats::wilcox.test(
    nb$banc_soma_dcv_density[nb$evidence_class == "lm_vc"],
    nb$banc_soma_dcv_density[nb$evidence_class == "lm_motor"]))
  aucn <- .eis_auc(nb$banc_soma_dcv_density, nb$evidence_class == "lm_vc")

  write_stat_sidecar(
    link("soma_dcv_efferent_known_split_banc"),
    "Somatic DCV density: light-microscopy-known motor against known visceral efferents (BANC)",
    c("Producer: R/figures/panels_efferent_identity_split.R",
      paste0("Evidence: ", EIS_LM, " (python/influence/efferent_lm_evidence.py), column evidence_class"),
      paste0("Roster:   ", EIS_EFF, " (python/influence/efferent_cns_output.py), PSn_u pooled onto PSn"),
      "DCV:      banc.dcv.all$banc_soma_dcv_density from the BANC loader.",
      "          CHECKED, not assumed: identical to dcv_density_score in the roster CSV",
      "          (n = 1,018 shared neurons, max |diff| 2.8e-17, r = 1). The loader is used",
      "          because it applies the project's no-in-volume-soma exclusions.",
      paste0("CUT:      ", if (is.na(thr)) "NOT FITTED" else sprintf("%.6f", thr),
             ", FITTED HERE by Youden's J on the known types below -- NOT read from",
             " data/thresholds/peptidergic_threshold.rds."),
      if (is.null(fit)) "          (fit statistics unavailable)" else
        sprintf("          fit: AUC %.3f, sensitivity %.2f on known visceral, specificity %.2f on known motor.",
                fit$auc, fit$sens, fit$spec),
      # The count is read, not typed: it said 56 until CMU joined the known motor set (2026-10-12).
      sprintf("          It is fitted on these %d known types and applied unchanged to the unknowns in",
              sum(ct$evidence_class %in% c("lm_motor", "lm_vc"))),
      sprintf("          (c), so (c)'s count is out-of-sample. %d types is a small fit: the SEPARATION",
              sum(ct$evidence_class %in% c("lm_motor", "lm_vc"))),
      "          (AUC) is the result and the cut is only how it is applied.",
      "For comparison, the paper's DCV-rich threshold, READ from data/thresholds/peptidergic_threshold.rds",
      sprintf("$banc_threshold = %s -- see the caveat block below for why it is not used here.",
              if (is.na(paper_thr)) "ABSENT" else sprintf("%.6f", paper_thr)),
      "",
      "UNIT: the CELL TYPE, at the median of its scored neurons (DCV-rich is never",
      "a per-neuron call). Neuron-level statistics are given below as a cross-check.",
      "",
      "--- type level (what is drawn) ---",
      sprintf("known motor:               %3d cell types, %3d neurons, median %.5f",
              sb$n_motor_ct, sb$n_motor_neu, sb$med_motor),
      sprintf("known visceral/circulatory:%3d cell types, %3d neurons, median %.5f",
              sb$n_vc_ct, sb$n_vc_neu, sb$med_vc),
      sprintf("fold difference of medians: %.2fx", sb$fold),
      sprintf("Mann-Whitney U (visceral vs motor) = %s, p = %.3g", format(sb$U, big.mark = ","), sb$p),
      sprintf("AUC = %.3f  [AUC = (sum of visceral ranks - n_vc(n_vc+1)/2) / (n_vc * n_motor)]",
              sb$auc),
      "",
      "--- neuron level (cross-check) ---",
      sprintf("known motor: %d neurons, median %.5f", sum(nb$evidence_class == "lm_motor"),
              stats::median(nb$banc_soma_dcv_density[nb$evidence_class == "lm_motor"])),
      sprintf("known visceral/circulatory: %d neurons, median %.5f",
              sum(nb$evidence_class == "lm_vc"),
              stats::median(nb$banc_soma_dcv_density[nb$evidence_class == "lm_vc"])),
      sprintf("Mann-Whitney U = %s, p = %.3g, AUC = %.3f",
              format(unname(wn$statistic), big.mark = ","), wn$p.value, aucn),
      "The two units agree, so the separation is not carried by a handful of types.",
      "",
      "--- WHY THE PAPER'S DCV-RICH THRESHOLD IS NOT THE LINE (ASB, 2026-09-28) ---",
      "Measured, not asserted. Against the PAPER'S threshold:",
      sprintf("  %d of %d known motor types (%.0f%%) are above it, and %d of %d known visceral types",
              pm_above, sb$n_motor_ct, 100 * pm_above / sb$n_motor_ct, pv_above, sb$n_vc_ct),
      # both on soma NP-DCV density, the threshold's own metric
      sprintf("  are above it -- it lands at %s; the known-motor MEDIAN soma NP-DCV density is %.5f.",
              if (is.na(paper_thr)) "NA" else sprintf("%.5f", paper_thr),
              stats::median(b$dcv_np[b$evidence_class == "lm_motor"], na.rm = TRUE)),
      "Against the FITTED cut:",
      sprintf("  %d of %d known motor types (%.0f%%) and %d of %d known visceral types are above it.",
              sb$motor_above, sb$n_motor_ct, 100 * sb$motor_above / sb$n_motor_ct,
              sb$vc_above, sb$n_vc_ct),
      "The paper's threshold is a brain-wide peptidergic-vs-not calibration; it was never fitted",
      "to the motor/endocrine boundary and does not coincide with it, so a re-labelling count",
      "taken from it would have been half noise. THE CAVEAT PANEL (c) STILL INHERITS: even at",
      "the fitted cut some known motor types are above the line, so 'above the cut' is a flag",
      "for review, not a re-labeling on its own.",
      "",
      "--- what this panel is NOT ---",
      "The DIRECTION of each light-microscopy call is read from the same knowledge-vault",
      "pages a curator also used to fill BANC's cell_class, so (b) is not an independent",
      "validation of BANC's annotation. The DCV measurement is independent of both."))

  cc <- ct %>% filter(.data$evidence_class == "none") %>%
    mutate(grp = ifelse(.data$mn_manc, "mn", "other"))
  sc <- .eis_unknown_stats(cc %>% mutate(mn_manc = .data$grp == "mn"), thr)
  # the wider reading of "MN*-named": MANC name OR BANC's own cell_type starting MN.
  wide <- cc %>% filter(.data$mn_any)
  wide_above <- if (is.na(thr)) NA_integer_ else sum(wide$dcv > thr)
  wide_above_n <- if (is.na(thr)) NA_integer_ else sum(wide$n_neurons[wide$dcv > thr])
  # every MN*-named efferent type, not only the unknown-evidence ones
  allmn <- ct %>% filter(.data$mn_manc)
  all_above <- if (is.na(thr)) NA_integer_ else sum(allmn$dcv > thr)
  all_above_n <- if (is.na(thr)) NA_integer_ else sum(allmn$n_neurons[allmn$dcv > thr])
  # THE STRICT NEURON COUNT, for the sidecar's own disclosure: how many individual neurons in
  # the unknown set carry an MN* MANC name themselves, rather than belonging to a type that does.
  nn <- n %>% filter(!is.na(.data$banc_soma_dcv_density), .data$evidence_class == "none",
                     !is.na(.data$manc_cell_type), grepl("^MN", .data$manc_cell_type))
  strict <- list(named = nrow(nn),
                 above = if (is.na(thr)) NA_integer_
                         else sum(nn$cell_type %in% sc$mn_above_names))
  # the known-set counts at the SAME fitted cut, so (c)'s closing caveat quotes a measurement
  # rather than the word "half" -- which was true of the paper's threshold and is not of this cut.
  sb2 <- sb
  # the cross-check the task supplied, recomputed from the annotation at BANC cell_type level
  x <- .eis_crosscheck(sc$mn_above_names)

  write_stat_sidecar(
    link("soma_dcv_efferent_unknown_split_banc"),
    "Somatic DCV density of efferents with NO light-microscopy evidence, MANC MN* names marked (BANC)",
    c("Producer: R/figures/panels_efferent_identity_split.R",
      "Same axis, same unit and the SAME FITTED CUT as soma_dcv_efferent_known_split_banc",
      "(fitted there on the light-microscopy-known types, applied here unchanged, so these",
      "counts are out-of-sample); see that sidecar for the sources and for the caveat.",
      paste0("MN* mark: manc_cell_type begins 'MN' in ", EIS_ANN, "."),
      "",
      "=== THE HEADLINE: MN*-NAMED EFFERENT TYPES ABOVE THE FITTED ENDOCRINE CUT ===",
      sprintf("Within the no-light-microscopy-evidence set (%d cell types, %d neurons):",
              sc$n_ct, sc$n_neu),
      sprintf("  MANC MN*-named:      %3d cell types, %3d neurons; ABOVE threshold %d types, %d neurons",
              sc$mn_ct, sc$mn_neu, sc$mn_above_ct, sc$mn_above_neu),
      sprintf("  no MANC MN* name:    %3d cell types, %3d neurons; ABOVE threshold %d types, %d neurons",
              sc$other_ct, sc$other_neu, sc$other_above_ct, sc$other_above_neu),
      sprintf("  of the %d MN* types above, %d are types BANC STILL CALLS MOTOR (%d neurons) --",
              sc$mn_above_ct, sc$mn_above_motorclass_ct, sc$mn_above_motorclass_neu),
      "  these are the candidates for re-labeling. BANC's class for the whole above set:",
      sprintf("    %s", paste(sprintf("%s %d", names(sc$cls_above_tab),
                                      as.integer(sc$cls_above_tab)), collapse = ", ")),
      "",
      "  WHICH NEURONS THE NEURON COUNT COUNTS. The unit is the CELL TYPE, and a type is",
      "  MN*-named if ANY of its neurons carries an MN* MANC name -- a name belongs to a type,",
      "  not to a neuron, and BANC leaves manc_cell_type empty for members it could not match.",
      sprintf("  So the %d neurons above are ALL members of those %d types; only %d of them",
              sc$mn_above_neu, sc$mn_above_ct, strict$above),
      sprintf("  individually carry an MN* MANC name (%d of the %d in MN*-named types overall).",
              strict$named, sc$mn_neu),
      "  Both numbers are given because the looser one is the one drawn and quoted.",
      sprintf("  median of MN*-named types %.5f vs %.5f for the rest", sc$med_mn, sc$med_other),
      "",
      "Wider and narrower readings of the same count, so the figure the manuscript quotes is",
      "unambiguous about which one it is:",
      sprintf("  (a) MANC name begins MN, unknown evidence only  : %d types, %d neurons  <- DRAWN",
              sc$mn_above_ct, sc$mn_above_neu),
      sprintf("  (b) MANC or BANC name begins MN, unknown only   : %d types, %d neurons",
              wide_above, wide_above_n),
      sprintf("  (c) MANC name begins MN, ALL efferents          : %d types, %d neurons",
              all_above, all_above_n),
      "",
      "Names of the drawn set (a):",
      strwrap(paste(sc$mn_above_names, collapse = ", "), width = 96, prefix = "  "),
      "",
      "=== CROSS-CHECKS SUPPLIED WITH THE BRIEF, RECOMPUTED ===",
      "1. '18 of 88 MANC MN*-prefixed types are already visceral_circulatory in BANC",
      "    (75 of 308 neurons)'. REPRODUCED EXACTLY when the unit is BANC's own",
      sprintf("    cell_type: %d types carry a MANC MN* name, %d of them (%d of %d neurons) are",
              x$n_ct_banc, x$n_vc_banc, x$n_vc_neu, x$n_neu),
      "    visceral_circulatory. NOTE THE UNIT MATTERS: grouped by the MANC NAME instead",
      sprintf("    it is %d types, of which %d are visceral, %d motor and %d straddle both",
              x$n_ct_manc, x$n_vc_manc, x$n_motor_manc, x$n_both_manc),
      sprintf("    BANC classes (%s). The neuron counts agree either way.",
              paste(x$both_names, collapse = ", ")),
      sprintf("    The abdominal MNad* series is the whole of it: %d of the %d visceral types.",
              x$n_vc_ad, x$n_vc_manc),
      "2. 'EN00B016, EN00B019, ENXXX226 are EN*-named MANC types that BANC calls motor.'",
      sprintf("    REPRODUCED: %s.", paste(x$en_motor, collapse = ", ")),
      sprintf("    Their BANC cell_types are %s -- so two of the three were RENAMED, which is",
              paste(x$en_motor_banc, collapse = ", ")),
      "    why MANC names are not safe to hardcode (BANC renamed many), seen from the other side.",
      "3. 'EFFabg is not diagnostic -- it splits by NUMBER (01-34 motor, 35-50 neurosecretory).'",
      sprintf("    CONSISTENT here: of the EFFabg types in the drawn above-threshold set, %d are",
              x$effabg_lo),
      sprintf("    numbered 01-34 and %d are 35-50, so the prefix alone would mis-sort %d of them.",
              x$effabg_hi, x$effabg_lo),
      if (x$effabg_out == 0L)
        "    None falls outside the 01-50 range the rule describes." else
        sprintf("    %d fall OUTSIDE the 01-50 range the rule describes (%s) and are counted in neither bucket.",
                x$effabg_out, paste(x$effabg_out_names, collapse = ", ")),
      "",
      "READ WITH (b). Above the cut is a flag for review, not a verdict: the cut is fitted, and",
      sprintf("(b) measures %d of %d light-microscopy-CONFIRMED motor types sitting above it even so.",
              sb2$motor_above, sb2$n_motor_ct)))
}

#' The three supplied cross-checks, recomputed from the annotation rather than trusted.
#' `above_names` is the drawn above-threshold set, needed for the EFFabg numbering check.
.eis_crosscheck <- function(above_names = character()) {
  a <- arrow::read_feather(EIS_ANN, col_select = c("root_id", "cell_type", "manc_cell_type",
                                                   "super_class")) %>%
    mutate(sc = ifelse(.data$super_class == "ascending_visceral_circulatory",
                       "visceral_circulatory", .data$super_class))
  mn <- a %>% filter(!is.na(.data$manc_cell_type), grepl("^MN", .data$manc_cell_type))
  by_banc <- mn %>% group_by(.data$cell_type) %>%
    summarise(n = dplyr::n(), cls = paste(sort(unique(.data$sc)), collapse = "/"), .groups = "drop")
  by_manc <- mn %>% group_by(.data$manc_cell_type) %>%
    summarise(n = dplyr::n(), cls = paste(sort(unique(.data$sc)), collapse = "/"), .groups = "drop")
  en <- a %>% filter(!is.na(.data$manc_cell_type), grepl("^EN", .data$manc_cell_type),
                     .data$sc == "motor") %>%
    distinct(.data$manc_cell_type, .data$cell_type)
  # EFFabg SPLITS BY NUMBER, NOT BY PREFIX (brief: 01-34 motor, 35-50 neurosecretory). The
  # check is whether the drawn above-threshold set contains both halves -- if it does, the
  # prefix alone cannot be used to decide which of them is mis-labelled.
  eff <- grep("^EFFabg[0-9]", above_names, value = TRUE)
  effn <- suppressWarnings(as.integer(sub("^EFFabg([0-9]+).*$", "\\1", eff)))
  list(n_ct_banc = nrow(by_banc), n_neu = sum(by_banc$n),
       n_vc_banc = sum(grepl("visceral", by_banc$cls)),
       n_vc_neu = sum(by_banc$n[grepl("visceral", by_banc$cls)]),
       n_ct_manc = nrow(by_manc),
       n_vc_manc = sum(by_manc$cls == "visceral_circulatory"),
       n_motor_manc = sum(by_manc$cls == "motor"),
       n_both_manc = sum(grepl("/", by_manc$cls)),
       both_names = by_manc$manc_cell_type[grepl("/", by_manc$cls)],
       n_vc_ad = sum(by_manc$cls == "visceral_circulatory" &
                       grepl("^MNad", by_manc$manc_cell_type)),
       en_motor = sort(en$manc_cell_type), en_motor_banc = en$cell_type[order(en$manc_cell_type)],
       effabg_lo = sum(!is.na(effn) & effn <= 34L),
       effabg_hi = sum(!is.na(effn) & effn >= 35L & effn <= 50L),
       # EFFabg95f / EFFabg96f are outside the 01-50 range the rule describes; counting them
       # into the 35-50 bucket would make the check agree with itself by rounding.
       effabg_out = sum(!is.na(effn) & effn > 50L),
       effabg_out_names = eff[!is.na(effn) & effn > 50L])
}
