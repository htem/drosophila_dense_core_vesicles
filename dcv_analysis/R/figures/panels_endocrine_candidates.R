########################################################################
#### Figure 5's endocrine-candidate corner: COMPUTE HELPERS ONLY       ####
########################################################################
# Kept for R/text/numbers.R (fig5 corner rows), via R/text/numbers_endocrine_candidates.R, which
# sys.sources this file and uses ECAND_SRC, ECAND_MIN_N, ECAND_LABEL_DECILE, .ecand_read(),
# .ecand_known() and .ecand_threshold() -- so a change to the corner here moves those numbers.
# One row per BANC cell type: somatic DCV density against CNS output partners; the
# corner is DCV-rich AND in the lowest output decile of its OWN ganglion. The candidate thresholds
# are ASB's open decision and live in R/analysis/endocrine_candidates.R (removed in aeac5733bf).
# x = UNTHRESHOLDED edgelist partner count (ASB, 2026-09-21): the annotation column
# output_connections is wrong, and thresholded counts leave endocrine cells with ~0 partners.
# Input: data/derived/influence/endocrine_candidate_stats.csv (python/influence/endocrine_candidate_stats.py),
#   data/thresholds/peptidergic_threshold.rds, banc.meta.all.
suppressMessages({ library(dplyr) })

ECAND_SRC   <- "data/derived/influence/endocrine_candidate_stats.csv"
ECAND_MIN_N <- 2      # the census recipe's floor: a one-neuron type has no central tendency
ECAND_LABEL_DECILE <- 0.10   # the corner: lowest output decile of the ganglion

# Classes the collaborator's mock separates, plus grey "other"; ascending_visceral_circulatory
# folds into visceral_circulatory (project convention).
ECAND_CLASSES <- c("motor", "visceral_circulatory", "ascending",
                   "ventral_nerve_cord_intrinsic", "central_brain_intrinsic", "other")

#' Known neurosecretory cell types, from the cell_sub_class ANNOTATION (a name pattern such as
#' "_NSC_" misses every nerve-cord one). The one definition used for both labels and statistics.
.ecand_known <- function(warn_stats = FALSE) {
  if (!exists("banc.meta.all")) {
    warning("panels_endocrine_candidates: banc.meta.all absent -- the known neurosecretory set is ",
            "EMPTY",
            if (warn_stats) ", so the enrichment odds are NA and numbers.R skips the known-type rows",
            ".", call. = FALSE)
    return(character(0))
  }
  m <- banc.meta.all
  unique(m$cell_type[grepl("neurosecretory", m$cell_sub_class %||% "", ignore.case = TRUE)])
}

# Read the producer table and fold super_class into ECAND_CLASSES.
.ecand_read <- function(path = ECAND_SRC) {
  if (!file.exists(path))
    stop("panels_endocrine_candidates: ", path, " absent. Rebuild it with ",
         "`python3 python/influence/endocrine_candidate_stats.py`; nothing is substituted for it.")
  readr::read_csv(path, show_col_types = FALSE) %>%
    mutate(class_folded = case_when(
      .data$super_class %in% c("visceral_circulatory", "ascending_visceral_circulatory")
                                                   ~ "visceral_circulatory",
      .data$super_class %in% ECAND_CLASSES         ~ .data$super_class,
      TRUE                                         ~ "other"),
      class_folded = factor(.data$class_folded, levels = ECAND_CLASSES))
}

# DCV-rich cut read from data/thresholds/peptidergic_threshold.rds (never typed); warns and returns NA if absent.
.ecand_threshold <- function() {
  p <- "data/thresholds/peptidergic_threshold.rds"
  if (!file.exists(p)) {
    warning("panels_endocrine_candidates: ", p, " ABSENT -- no DCV-rich threshold, so the ",
            "corner is undefined.", call. = FALSE)
    return(NA_real_)
  }
  dcv_rich_cut("banc", readRDS(p))$cut   # a cut on soma NP-DCV density; see .ecand_read() for the y column
}
