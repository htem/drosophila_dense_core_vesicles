#!/usr/bin/env Rscript
########################################################################
#### S3 (d-f): do some cell types show evidence they should be split? ####
########################################################################
# ASB, 2026-08-31, correcting what these three panels were built to say:
#   "The point is to ask, using DCV counts, do some cell types show evidence that they should be
#    split? The purpose of the cosine similarity scores is to see how similar the DCV+ and DCV-
#    populations are, within these candidate cell types. We ran a search for such types, and
#    identified several candidates. We are not actually interested in the left-right difference
#    here. The DCV+ / DCV- split within a named cell type might correlate with another split, in
#    connectivity or hemilineage for example, but does not have to."
#
# WHAT THE PREVIOUS VERSION DID WRONG, recorded because the panels looked entirely reasonable:
# it made the LEFT-RIGHT correspondence the subject. (d) screened cell types for whether their
# per-hemilineage DCV medians agreed between hemispheres, (e) drew PFNp as a left-versus-right
# paired dotplot, and (f) was a similarity matrix BETWEEN candidate types. Every one of those
# answers a question ASB did not ask. Hemisphere agreement is a reproducibility check that belongs
# inside a test, not a result to put on a page.
#
# THE THREE PANELS NOW, in the order a reader needs them:
#   (d) THE SEARCH -- every cell type whose DCV counts admit two modes, ranked by how separated
#       those modes are, with the candidate cut marked AND the empirical null stated. The null is
#       the reason the search yields CANDIDATES rather than conclusions.
#   (e) WHAT A CANDIDATE LOOKS LIKE -- the per-neuron DCV counts of four candidates with their
#       DCV+/DCV- partition drawn, so the reader can see the thing the search scored.
#   (f) THE INDEPENDENT TEST -- within each candidate, how similar the DCV+ and DCV- populations
#       are in who they talk to, against a null that permutes the DCV label among the same
#       neurons. This is the panel that is not downstream of the DCV distribution's shape.
#
# Inputs : data/dcv_split_bimodal.csv, data/dcv_split_bimodal_null.csv (R/analysis/dcv_split_bimodal*.R)
#          data/dcv_split_subgroup_cosine.csv                          (R/analysis/dcv_split_subgroup_cosine.R (removed in aeac5733bf))
#   Rscript R/figures/panels_dcv_typology_supplement.R
suppressMessages({ library(dplyr); library(ggplot2); library(mclust) })
source("R/startup/load_light.R")
if (!exists(".hx_fold")) source("R/figures/house_track_fig1_helpers.R")   # house migration local helpers

S3_PAGE_W    <- PAGE_W   # defined LOCALLY: a builder that does not source assemble_manuscript.R has
                       # no PAGE_W, and inheriting one silently would let a panel take a different
                       # page width from the page it lands on.

# `.pal()` moved to R/startup/get_colours.R as paper_col() when a second panel needed it.
C_GREY <- paper_col("line_grey")
# Underscores become spaces only in DESCRIPTIVE names (femur_reductor -> femur reductor), never in a
# cell-type identifier (m_NSC_DILP keeps its underscores; aesthetic review 2026-11-04). Descriptive =
# carries a lower-case word of four or more letters.
.descr_label <- function(x) ifelse(grepl("(^|_)[a-z]{4,}(_|$)", x), gsub("_", " ", x), x)

########################################################################
#### S4 (a-e), formerly S3b (d-h): the splittable-type analysis, ASB's 2026-08-31 spec  ####
########################################################################
# The panels follow his sentence order exactly, because that order IS the argument:
#   (d) the screen and its outliers -- within-side spread against left-right difference
#   (e) how far apart the DCV+ and DCV- pools are, in standard deviations
#   (f) neuron-to-neuron connectivity similarity WITHIN each pool and BETWEEN them
#   (g) the hemilineage composition of the two pools, for the candidates that have one
#   (h) the anatomy, DCV+ in purple over DCV- in dark grey
# Inputs are the four tables from R/analysis/dcv_split_candidates.R.
# Only (e) and (f) remain: the screen, hemilineage and anatomy panels were on no page and
# were retired on 2026-10-24.


########################################################################
#### (e) how far apart the two pools are                             ####
########################################################################
build_dcv_split_separation <- function(slot_in = S3_PAGE_W / 2) {
  s <- readr::read_csv("data/derived/dcv_split/dcv_split_candidate_sd.csv", show_col_types = FALSE) %>%
    dplyr::arrange(sd_diff) %>%
    dplyr::mutate(cell_type = factor(cell_type, levels = cell_type),
                  cord = dataset != "FAFB")
  p <- ggplot(s, aes(x = sd_diff, y = cell_type)) +
    geom_segment(aes(x = 0, xend = sd_diff, yend = cell_type), colour = C_GREY, linewidth = 0.3) +
    # DATASET COLOURS (colour restore, ASB 2026-10-16): each candidate's pools come from ONE
    # connectome, so FAFB red / BANC blue; shape carries the same variable and the two scales
    # share name and labels, so ggplot merges them into one key.
    geom_point(aes(shape = cord, colour = cord), size = 2) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 15),
                       labels = c(`FALSE` = "brain (FAFB)", `TRUE` = "nerve cord (BANC)"),
                       name = NULL) +
    scale_colour_manual(values = c(`FALSE` = unname(paper.cols[["fafb"]]),
                                   `TRUE` = unname(paper.cols[["banc"]])),
                        labels = c(`FALSE` = "brain (FAFB)", `TRUE` = "nerve cord (BANC)"),
                        name = NULL) +
    # fold-change labels CUT (ASB 2026-11-03, todo S5a): the x axis carries the value.
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.06))) +
    labs(title = "How far apart the DCV+ and DCV− pools are",
         subtitle = paste("Difference between the two pools' mean DCV count, in pooled standard",
                          "deviations, for each candidate. The partition is a two-component mixture on",
                          "log DCV count, fitted per cell type and blind to everything else."),
         # the on-mark value is NAMED (review polish S5 a: '5.1x' sat beside a 6.5 sd point with no key)
         # Named in words (style review 2026-11-09). The split stays on log DCV COUNT, a deliberate exception to the
         # one-metric rule: it is a per-type mixture, so soma size is roughly constant within a type, and refitting on
         # density would change the candidate set, which is a scientific change, not a style one.
         x = "separation of DCV-high and DCV-low neurons (pooled SD)", y = NULL) +
    # criterion 13: "femur_reductor" -> "femur reductor"
    scale_y_discrete(labels = .descr_label) +
    # KEY INSIDE, bottom right: the bottom rows are the shortest lollipops,
    # so the corner is empty, and the row S5 shares with (b) drops by the key's band.
    theme_house(legend = "inside") + house_legend("inside", pos = c(0.99, 0.02)) +
    # top margin = (b)'s facet-strip height, so the two panels' rows line up across the page (style review 2026-11-09)
    # 19 cell-type names at the dense 5 pt step: at 6 pt they touched once the top margin below took its height
    theme(panel.grid.major.y = element_blank(), axis.text.y = element_text(face = "plain", size = pt_theme(HOUSE_PT$dense)),
          plot.margin = margin(4 + 1.2 * HOUSE_PT$title / 0.625 + 4, 4, 4, 4))
  save_panel(p, "soma_dcv_split_separation_combined", w = .hx_w(slot_in), h = 4.9,
             fig = "figure_1", h_main = 2.95)   # 2.95 gives each of the 18 rows a clear gap
  invisible(p)
}

########################################################################
#### (f) neuron-to-neuron connectivity similarity                    ####
########################################################################
build_dcv_split_pair_cosine <- function(slot_in = S3_PAGE_W / 2) {
  d <- readr::read_csv("data/derived/dcv_split/dcv_split_pair_cosine.csv", show_col_types = FALSE)
  su <- readr::read_csv("data/derived/dcv_split/dcv_split_pair_cosine_summary.csv", show_col_types = FALSE) %>%
    dplyr::arrange(dplyr::desc(drop))
  # ROWS IN (a)'s ORDER: the two panels share a row and name the same candidates, so the reader
  # reads across one line. (a) orders by `sd_diff` ascending from the bottom.
  ord_a <- readr::read_csv("data/derived/dcv_split/dcv_split_candidate_sd.csv", show_col_types = FALSE) %>%
    dplyr::arrange(sd_diff) %>% dplyr::pull(cell_type)
  miss <- setdiff(unique(d$cell_type), ord_a)
  if (length(miss)) warning("build_dcv_split_pair_cosine: types not in (a), appended at the top: ",
                            paste(miss, collapse = ", "), call. = FALSE)
  d <- d %>% dplyr::mutate(cell_type = factor(cell_type, levels = c(ord_a, miss)),
                           cord = dataset != "FAFB",
                           comparison = factor(comparison,
                                               levels = c("within DCV+", "within DCV−", "between"),
                                               labels = c("within DCV-high", "within DCV-low", "between")))
  best <- su$cell_type[1]
    # HOUSE ROLES (2026-10-16): DCV+ the accent, DCV- dark grey, and the BETWEEN pairs -- the
    # contrast the panel tests -- pale grey with a mid-grey outline, not the FAFB-looking red.
  # THREE FACETS, ONE BOX PER ROW (review must-fix S5 b: three dodged boxes per type overlapped and their fills
  # were hard to separate). house_box(), horizontal, the comparisons as facet strips; same row order as (a).
  # VIOLIN + NARROW WHITE BOX (aesthetic review 2026-11-04: bare boxes hid each distribution's shape),
  # the house violin recipe. Points are overlaid only for cells of <= 30 pairs: most cells hold
  # 50-2,000 pairs, and a jittered cloud that dense in an 0.12 in row would hide the violin.
  .np <- d %>% dplyr::count(cell_type, comparison)
  .few <- d %>% dplyr::semi_join(dplyr::filter(.np, n <= 30), by = c("cell_type", "comparison"))
  p <- ggplot(d, aes(cell_type, cosine)) +
    geom_violin(alpha = 0.6, scale = "width", width = 0.85, fill = house_col("context"),
                colour = NA) +
    geom_boxplot(width = 0.22, fill = "white", alpha = 0.5, outlier.shape = NA,
                 linewidth = 0.25, colour = "grey20") +
    geom_point(data = .few, position = position_jitter(width = 0.15, height = 0, seed = 1),
               size = 0.35, colour = house_col("ink"), alpha = 0.7) +
    scale_y_continuous(labels = house_minus) + theme_house(legend = "none") +
    coord_flip(ylim = c(-0.04, 1.04)) +
    facet_wrap(~ comparison, nrow = 1) +
    labs(title = "Do the two pools talk to different partners?",
         subtitle = sprintf(paste("Every neuron-to-neuron connectivity cosine inside a candidate",
                                  "type, split by whether the pair sits in the same DCV pool or",
                                  "straddles the two. If the DCV division were also a wiring",
                                  "division, the 'between' box would sit left of the other two.",
                                  "For %s it does, by %.2f in the median; for most candidates it",
                                  "barely moves, as for PFNp/m (PFNp and PFNm pooled), so a DCV",
                                  "split need not be a connectivity split. Brain types use FAFB",
                                  "connectivity, nerve-cord types BANC."),
                            best, su$drop[1]),
         # 54 characters against the 32 this 5.48 in canvas holds on one line, so it
         # wrapped to two every build (aesthetic review criterion 1, ASB 2026-09-21). NB the
         # budget is chars((w - 1.00) * 0.95) = 33 and strwrap breaks AT the width, so 33
         # characters still wraps -- an earlier attempt at exactly 33 did, and was caught by
         # re-reading the build log rather than the source. The
         # full reading -- that each value is one neuron-to-neuron pair inside a candidate
         # type -- is the first sentence of the subtitle and of the legend.
         y = "connectivity cosine similarity between neuron pairs", x = NULL) +   # aesthetics named before house_box's coord_flip
    # compact_legend(): no corner of this panel is empty (whiskers span 0.04-0.98 on every row),
    # so the key stays at the bottom and only its dead band goes.
    # NO ROW LABELS (style review 2026-11-09): the rows are (a)'s, in (a)'s order, beside it on the page
    scale_x_discrete(labels = NULL) +
    scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +   # three ticks per narrow facet
    theme(panel.grid.major.y = element_blank(), axis.ticks.y = element_blank(),
          panel.spacing.x = grid::unit(.pu(6), "pt"))
  save_panel(p, "soma_dcv_split_pair_cosine_combined", w = .hx_w(slot_in), h = 5.1,
             fig = "figure_1", h_main = 2.95)   # 2.95 gives each of the 18 rows a clear gap
  invisible(p)
}


if (identical(environment(), globalenv())) {
  invisible(build_dcv_split_separation())
  invisible(build_dcv_split_pair_cosine())
}


