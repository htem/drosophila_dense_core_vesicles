########################################################################
####  Do brain and cord members of a class share their sensory drive? ####
########################################################################
# ASB, 2026-09-23: "A clear test of neuroendocrine cells having more similar sensory influences
# than brain-nerve cord motor pairs is missing (could just be a stats test over a strip plot)."
#
# WHY THIS PANEL EXISTS AND THE RANK-CORRELATION ONE DOES NOT ANSWER IT. The correlation panels
# give ONE number per efferent class (rho +0.69 endocrine, +0.06 motor), so there is nothing to
# plot and nothing to test -- two numbers cannot carry an interval a reader can see. This puts one
# point per SENSORY SUB-CLASS on the axis: how differently that sub-class ranks between a class's
# brain members and its cord members. Small = the two ganglia agree about that sense.
#
#   agreement_i = |rank_brain(i) - rank_cord(i)|,  over the 107 sensory sub-classes
#
# Paired by sub-class, so the same sensory populations are compared for both efferent classes and
# a Wilcoxon SIGNED-RANK test is the right one -- unpaired would throw away the pairing that makes
# the comparison fair.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_efferent_agreement_test.R")
#   build_efferent_agreement_test()
# select() QUALIFIED 2026-09-28: startup.R attaches MASS after dplyr and warns at load that bare
# select() "will fail with unused arguments" and that library(dplyr) will NOT fix it. This file
# ran fine from load_light.R, which does not attach MASS, and died the first time it was built
# from startup.R -- so the defect was latent in the entry point, not in the code path.
suppressMessages({ library(dplyr); library(ggplot2) })

EAT_FIG <- "figure_4"
# FULL-GRAPH INFLUENCE. Every influence calculation in the paper uses the full graph, not a hop
# limit. The table is written by `R/process/efferent_sensory_influence_calculator.R`, the
# `influencer` linear solve over the whole graph, not the hop-restricted estimator of
# `python/influence/efferent_sensory_influence.py` (V = x + gJx + g^2J^2x + g^3J^3x, g = 0.5, K = 3).
#
# IT IS A TRUE DROP-IN AND THAT IS BY CONSTRUCTION, NOT BY LUCK. The calculator script copies the
# row set and every metadata column from the hop table on purpose, so the ONLY thing that differs
# is the influence VALUES -- checked here: identical column names, 986 rows both.
#
# THE NUMBERS ON THE PANEL AND IN ITS LEGEND MOVE, and ASB accepted that when he ruled:
#   3-hop     107 sub-classes | endocrine 11.0, motor 35.0 | P = 5.49e-09
#   calculator 107 sub-classes | endocrine  3.0, motor  5.0 | P = 0.00295
# Direction agrees, so the CLAIM survives; the 3-hop estimator exaggerates the gap about twofold.
# Do not "restore" the hop table to recover the smaller p-value.
EAT_SRC <- "data/banc/efferent_sensory_influence_cell_sub_class_calculator_silenced.csv"

.eat_data <- function() {
  d <- readr::read_csv(EAT_SRC, show_col_types = FALSE, progress = FALSE)
  ic <- grep("^inf_", names(d), value = TRUE)
  .assert_adjusted_influence(d[ic], EAT_SRC)
  # SEED-NORMALISE, as figures 4(e) and 5(e) now do -- one rule for the paper, not three
  # (R/startup/influence_norm.R). MEASURED IMPACT, because this panel's numbers are
  # in the manuscript: the medians do NOT move (endocrine 2.0, motor 4.0 both ways) and the test
  # STRENGTHENS, P = 4.71e-05 -> 3.19e-06. That is expected rather than lucky -- the correction
  # subtracts the same per-sub-class offset from the brain and the cord side, so a gap between
  # the two rankings is largely preserved while the size artefact that was blurring both is not.
  sn <- sensory_seed_counts()
  nm <- sub("^inf_", "", ic)
  miss <- nm[is.na(sn[nm])]
  if (length(miss))
    stop("panels_efferent_agreement_test: no seed count for ", length(miss), " sensory column(s): ",
         paste(utils::head(miss, 5), collapse = ", "), ". REFUSING to seed-normalize part of the ",
         "table -- the rest would stay on a different scale and the ranks would be meaningless.")
  for (i in seq_along(ic)) d[[ic[i]]] <- d[[ic[i]]] - log(as.numeric(sn[nm[i]]))
  # LOG1P ON THE CALCULATOR TABLE, keyed on the FILENAME (log1p everywhere). The hop producer writes `np.log1p(M)` INTO its csv; the
  # calculator producer does not, so the two tables are on different transforms -- values to
  # 63.2 here against 0.24 there. Same idiom as `panels_neuroendocrine_cocontrol.R:222`, keyed
  # the same way, so the paper has ONE rule and not two hand-set booleans.
  #
  # AND IT MOVES THE PUBLISHED NUMBERS, which is why it needed a ruling rather than a fix.
  # A rank is invariant under a monotone transform, but this builder takes a MEAN across
  # neurons BEFORE it ranks, and a mean is not -- so sub-classes with close means reorder:
  #     raw    endocrine 3.0 | motor 5.0 | P = 0.00295   <- what was published
  #     log1p  endocrine 3.0 | motor 4.0 | P = 0.00121   <- this
  # The claim and its direction survive and strengthen slightly. Do not "restore" the raw
  # numbers to match an older caption; fix the caption.
  d %>% tidyr::pivot_longer(all_of(ic), names_to = "sens", values_to = "inf") %>%
    group_by(.data$klass, .data$region, .data$sens) %>%
    summarise(inf = mean(.data$inf, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = "region", values_from = "inf") %>%
    filter(!is.na(.data$central_brain), !is.na(.data$ventral_nerve_cord)) %>%
    group_by(.data$klass) %>%
    mutate(rb = rank(.data$central_brain), rc = rank(.data$ventral_nerve_cord),
           gap = abs(.data$rb - .data$rc)) %>% ungroup()
}

# THE DEFAULT MUST MATCH THE SLOT THE PAGE GIVES IT, and it did not: this said `6 / 12` while
# `assemble_manuscript.R:3526` places the panel at `3 / 12 * PAGE_W` (it moved into row 1 as one of
# four panels and the default was never followed). Calling the builder with no argument therefore
# saved a panel at 5.47 in for a 2.74 in slot, which halves its apparent text size and moved the
# whole page from 8.95 in to 8.22 in -- with no error anywhere, because a panel that does not fill
# its slot is legitimate. Text scale is a contract with two ends: saved width and placed slot.
# P value as plotmath: "P = 2.8 x 10^-10", italic P (house notation; local helper, see the migration report). The
# exponent is set in textstyle(): a default plotmath superscript is 0.7 x, i.e. 4.2 pt under a 6 pt label, below
# the 5 pt floor (Helvetica has no Unicode superscript minus or digits 0, 4-9, so those cannot stand in).
.hx_p_plotmath <- function(p, digits = 2) {
  if (p >= 1e-3) return(sprintf("italic(P) == '%s'", formatC(p, digits = digits, format = "fg")))
  e <- floor(log10(p)); m <- signif(p / 10^e, digits)
  sprintf("italic(P) == '%s' %%*%% 10^textstyle('\u2212%d')", format(m, nsmall = digits - 1), abs(e))
}

build_efferent_agreement_test <- function(slot_in = 3 / 12 * PAGE_W) {
  d <- .eat_data()
  w <- d %>% dplyr::select(klass, sens, gap) %>%
    tidyr::pivot_wider(names_from = "klass", values_from = "gap") %>%
    filter(!is.na(.data$endocrine), !is.na(.data$motor))
  tst <- suppressWarnings(stats::wilcox.test(w$endocrine, w$motor, paired = TRUE))
  med <- d %>% group_by(klass) %>% summarise(m = median(.data$gap), .groups = "drop")
  message(sprintf("  %d sensory sub-classes paired | median rank gap: endocrine %.1f, motor %.1f | signed-rank P = %.3g",
                  nrow(w), med$m[med$klass == "endocrine"], med$m[med$klass == "motor"], tst$p.value))
  # ONE CLASS NAME WITH FIGURE 4d (2026-11-09 style pass): the klass "endocrine" is the visceral / circulatory class
  # figure 4d names, so it is labelled the same way here.
  lab <- c(endocrine = "visceral /\ncirculatory", motor = "motor")
  d <- d %>% mutate(kl = factor(unname(lab[.data$klass]), levels = unname(lab)))
  # HOUSE VIOLIN (style spec 2026-11-09): grey25 outline, white box, no raw points (each class has > 30 sub-classes).
  # NO BRACKET AND NO P ON THE PANEL (ASB 2026-11-09: statistics only on figures 4d and 6b); the Wilcoxon signed-rank
  # P is in the subtitle, the stats sidecar and the legend.
  p <- house_violin(d, kl, gap, fill = kl) +
    # CLASS HUES FROM THE PALETTE (ASB, 2026-10-16: restore category colours; the morning's
    # one-grey version was reverted the same day).
    scale_fill_manual(values = stats::setNames(c(unname(paper.cols[["visceral_circulatory"]]), unname(paper.cols[["motor"]])),
                                               unname(lab)), guide = "none") +
    labs(title = "Brain and cord agree about sensory drive for endocrine cells, not for motor neurons",
         subtitle = sprintf(paste(
           "One point per sensory sub-class (%d): how far apart that sub-class ranks between a",
           "class's BRAIN members and its CORD members. Small = the two ganglia are driven alike.",
           "Median gap %.0f for visceral / circulatory against %.0f for motor; paired by sub-class, so the",
           "same sensory populations are compared on both sides. Wilcoxon signed-rank P = %.2g."),
           # THE P IS IN THE SUBTITLE AS WELL AS DRAWN: a
           # number a panel COMPUTES and draws INSIDE the plot reaches no artefact unless the
           # subtitle carries it, because `_main` strips the drawn text from what the page uses and
           # the `.labs.tsv` is built from the labels. Without it the legend would quote a P that
           # exists only as pixels.
           nrow(w), med$m[med$klass == "endocrine"], med$m[med$klass == "motor"], tst$p.value),
         x = NULL, y = "brain\u2013cord \u0394rank") +   # one line, unit in the symbol (S18 aesthetic review 2026-11-04: "brain-cord rank gap" and "brain-cord gap (ranks)" both wrapped at this height)
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(lineheight = 0.9))
  # SAVE WIDTH (lead, 2026-10-21): (slot - 8 pt tag gutter) / 0.625, so the panel is not shrunk at placement
  ww <- (slot_in - 8 / 72) / 0.625
  # Row 1 is four 3/12 panels; this one matches its row-mates' height (ASB: "a-d can have less height").
  EAT_H <- 2.4   # cut a third time with its row-mates, ASB 2026-09-30 ('a-d can further lose
                 # some height'); drawn 1.50 in. The strip points still separate at this height --
                 # checked on the assembled page, which is the only place it can be judged.
  save_panel(p, "soma_dcv_efferent_agreement_test_banc", ww,
             EAT_H + label_block_height(plot_label_text(p), ww), fig = EAT_FIG, h_main = EAT_H,
             axis_one_line = TRUE)
  .eat_write_stats(nrow(w), med, tst)
  invisible(list(test = tst, medians = med))
}

#' Write the agreement test's own stats sidecar
#'
#' THIS PANEL HAD NO SIDECAR UNTIL 2026-10-02, and it is the one statistic in the whole
#' brain-vs-cord thread that SURVIVES the full-graph estimator. `numbers.csv`'s
#' `efferent_nmatched_null_banc` description says so in as many words -- *"The SURVIVING statistic
#' is the rank gap on figure 5's agreement test ... Prefer that"* -- while the pair the Doc's
#' Results sentence actually quotes (+0.69 against +0.06) is the hop-truncated series the paper has
#' moved off. So the number the paper SHOULD lean on existed only as pixels and as a prose subtitle,
#' and `numbers.R` could not read it; the one it does lean on has no live producer at all.
#'
#' The sibling file records the same defect twice (`.en_write_cross_neck_stats`, and the note above
#' `.en_efferent_rich_data()`); this is its third instance, and the format here deliberately mirrors
#' theirs so one parser shape serves all three. The subtitle is NOT a substitute: it rounds the
#' medians with `%.0f` and the P with `%.2g`, and a `numbers.R` row parsing prose is a fragile
#' key -- the key has to be written FOR being parsed.
.eat_write_stats <- function(n_pairs, med, tst) {
  p <- file.path("figures", EAT_FIG, "links",
                 "soma_dcv_efferent_agreement_test_banc_stats.txt")
  gm <- function(k) med$m[med$klass == k]
  writeLines(c(
    "Brain-vs-cord rank-gap agreement test, neuroendocrine against motor (BANC)",
    strrep("-", 74), "",
    paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    "Producer: R/figures/panels_efferent_agreement_test.R",
    paste("Source:", EAT_SRC),
    "Panel: soma_dcv_efferent_agreement_test_banc", "",
    "=== THE SURVIVING STATISTIC ===", "",
    sprintf("  sensory sub-classes paired: %d", n_pairs),
    sprintf("  median rank gap endocrine %.1f, motor %.1f", gm("endocrine"), gm("motor")),
    sprintf("  Wilcoxon signed-rank P = %.3g", tst$p.value),
    "",
    "WHY THIS ONE AND NOT THE RHO PAIR. A rank gap is computed WITHIN a class before the two",
    "classes are compared, so the global reachability term that a full-graph influence solve puts",
    "into every class's mean profile is subtracted out. The correlation of mean PROFILES is not:",
    "on the truncated series (K = 3, g = 0.5) it gave +0.69 endocrine against +0.06 motor, and on",
    "the full graph the paper uses, the same statistic saturates to",
    "+0.974 against +0.951 -- a difference of 0.023, and the separation dies. Quote the rank gap.",
    "",
    "NB the unit is the SENSORY SUB-CLASS, not the neuron: each point is one sub-class, paired",
    "between a class's brain members and its cord members, so n is the number of sub-classes."
  ), p)
  message("  wrote ", basename(p))
  invisible(p)
}
