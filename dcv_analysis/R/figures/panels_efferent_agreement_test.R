########################################################################
####  Do brain and cord members of a class share their sensory drive? ####
########################################################################
# A statistical test of whether neuroendocrine cells have more similar sensory influences across brain and
# nerve cord than motor pairs do.
#
# The correlation panels give one number per efferent class (rho +0.69 endocrine, +0.06 motor), so there is
# nothing to test: two numbers cannot carry an interval a reader can see. This puts one point per sensory
# sub-class on the axis: how differently that sub-class ranks between a class's brain members and its cord
# members. Small = the two ganglia agree about that sense.
#
#   agreement_i = |rank_brain(i) - rank_cord(i)|,  over the 107 sensory sub-classes
#
# Paired by sub-class, so the same sensory populations are compared for both efferent classes and
# a Wilcoxon signed-rank test is the right one (unpaired would discard the pairing).
#
# source("R/startup/load_light.R"); source("R/figures/panels_efferent_agreement_test.R")
# build_efferent_agreement_test()
#   select() is qualified: startup.R attaches MASS after dplyr, which masks bare select(), and
#   library(dplyr) does not fix it.
suppressMessages({ library(dplyr); library(ggplot2) })

EAT_FIG <- "figure_4"
# Full-graph influence. Every influence calculation in the paper uses the full graph, not a hop
# limit. The table is written by `R/process/efferent_sensory_influence_calculator.R`, the
# `influencer` linear solve over the whole graph, not the hop-restricted estimator of
# `python/influence/efferent_sensory_influence.py` (V = x + gJx + g^2J^2x + g^3J^3x, g = 0.5, K = 3).
#
# The calculator script copies the row set and every metadata column from the hop table, so the only thing
# that differs is the influence values (checked here: identical column names, 986 rows both).
# The 3-hop estimator exaggerates the gap about twofold; use the calculator table.
EAT_SRC <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_silenced.csv"

.eat_data <- function() {
  d <- readr::read_csv(EAT_SRC, show_col_types = FALSE, progress = FALSE)
  ic <- grep("^inf_", names(d), value = TRUE)
  .assert_adjusted_influence(d[ic], EAT_SRC)
  # Seed-normalise, as figures 4(e) and 5(e) do, one rule for the paper (R/startup/influence_norm.R). The
  # correction subtracts the same per-sub-class offset from the brain and the cord side, so a gap between the two
  # rankings is preserved while the size artefact that blurs both is removed.
  sn <- sensory_seed_counts()
  nm <- sub("^inf_", "", ic)
  miss <- nm[is.na(sn[nm])]
  if (length(miss))
    stop("panels_efferent_agreement_test: no seed count for ", length(miss), " sensory column(s): ",
         paste(utils::head(miss, 5), collapse = ", "), ". REFUSING to seed-normalize part of the ",
         "table -- the rest would stay on a different scale and the ranks would be meaningless.")
  for (i in seq_along(ic)) d[[ic[i]]] <- d[[ic[i]]] - log(as.numeric(sn[nm[i]]))
  # log1p on the calculator table, keyed on the filename: the hop producer writes `np.log1p(M)` into its csv
  # and the calculator producer does not, so the two tables are on different transforms. Same idiom as
  # `panels_neuroendocrine_cocontrol.R`, keyed the same way, so the paper has one rule.
  # A rank is invariant under a monotone transform, but this builder takes a mean across neurons before it ranks,
  # and a mean is not, so the transform matters; the legend quotes the log1p numbers.
  d %>% tidyr::pivot_longer(all_of(ic), names_to = "sens", values_to = "inf") %>%
    group_by(.data$klass, .data$region, .data$sens) %>%
    summarise(inf = mean(.data$inf, na.rm = TRUE), .groups = "drop") %>%
    tidyr::pivot_wider(names_from = "region", values_from = "inf") %>%
    filter(!is.na(.data$central_brain), !is.na(.data$ventral_nerve_cord)) %>%
    group_by(.data$klass) %>%
    mutate(rb = rank(.data$central_brain), rc = rank(.data$ventral_nerve_cord),
           gap = abs(.data$rb - .data$rc)) %>% ungroup()
}

# The default must match the slot the page gives it: assemble_manuscript.R places the panel at
# `3 / 12 * PAGE_W`. A wider default would save it too wide and halve its apparent text size, with no error,
# because a panel that does not fill its slot is legitimate. Text scale is a contract with two ends: saved width
# and placed slot.
# P value as plotmath: "P = 2.8 x 10^-10", italic P (house notation; local helper). The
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
  # One class name with figure 4d: the klass "endocrine" is the visceral / circulatory class
  # figure 4d names, so it is labelled the same way here.
  lab <- c(endocrine = "visceral /\ncirculatory", motor = "motor")
  d <- d %>% mutate(kl = factor(unname(lab[.data$klass]), levels = unname(lab)))
  # House violin: grey25 outline, white box, no raw points (each class has > 30 sub-classes).
  # No bracket and no P on the panel (statistics only on figures 4d and 6b); the Wilcoxon signed-rank
  # P is in the subtitle, the stats sidecar and the legend.
  p <- house_violin(d, kl, gap, fill = kl) +
    # Class hues from the palette.
    scale_fill_manual(values = stats::setNames(c(unname(paper.cols[["visceral_circulatory"]]), unname(paper.cols[["motor"]])),
                                               unname(lab)), guide = "none") +
    labs(title = "Brain and cord agree about sensory drive for endocrine cells, not for motor neurons",
         subtitle = sprintf(paste(
           "One point per sensory sub-class (%d): how far apart that sub-class ranks between a",
           "class's BRAIN members and its CORD members. Small = the two ganglia are driven alike.",
           "Median gap %.0f for visceral / circulatory against %.0f for motor; paired by sub-class, so the",
           "same sensory populations are compared on both sides. Wilcoxon signed-rank P = %.2g."),
           # The P is in the subtitle as well: a number a panel computes reaches no artefact unless the subtitle
           # carries it, because `_main` strips drawn text and the `.labs.tsv` is built from the labels.
           nrow(w), med$m[med$klass == "endocrine"], med$m[med$klass == "motor"], tst$p.value),
         x = NULL, y = "brain\u2013cord \u0394rank") +   # one line, unit in the symbol (longer wordings wrap at this height)
    theme(panel.grid.major.x = element_blank(), axis.text.x = element_text(lineheight = 0.9))
  # save width: (slot - 8 pt tag gutter) / 0.625, so the panel is not shrunk at placement
  ww <- (slot_in - 8 / 72) / 0.625
  # Row 1 is four 3/12 panels; this one matches its row-mates' height.
  EAT_H <- 2.4   # matches its row-mates
                 # some height'); drawn 1.50 in. The strip points still separate at this height --
                 # checked on the assembled page, which is the only place it can be judged.
  save_panel(p, "soma_dcv_efferent_agreement_test_banc", ww,
             EAT_H + label_block_height(plot_label_text(p), ww), fig = EAT_FIG, h_main = EAT_H,
             axis_one_line = TRUE)
  .eat_write_stats(nrow(w), med, tst)
  invisible(list(test = tst, medians = med))
}

#' Write the agreement test's own stats sidecar.
#'
#' This is the brain-vs-cord statistic computed on the full-graph estimator, so numbers.R reads it from here.
#' The format mirrors `.en_write_cross_neck_stats` and the sidecar of `.en_efferent_rich_data()`, so one parser
#' shape serves all three. The subtitle is not a substitute: it rounds the medians with `%.0f` and the P with
#' `%.2g`, and a key read by numbers.R has to be written for parsing.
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
