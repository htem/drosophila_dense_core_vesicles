# --- Figure 5's endocrine-candidate corner, COMPUTED (not parsed). Sourced by R/text/numbers.R (local = TRUE).
# Defines `.nr_ecand()` only; sourcing it writes nothing and adds no rows.
#
# Until 2026-10-25 numbers.R grepped these five values out of
# figures/figure_5/links/soma_dcv_endocrine_candidates_banc_stats.txt, which kept two panels that are on
# no page (soma_dcv_endocrine_candidates_{brain,cord}_banc, retired 2026-10-25) built only to feed it. The corner is a
# decile of the panel's OWN retained set, so the definition must not be copied: this sources
# R/figures/panels_endocrine_candidates.R (constants and functions only -- no build, no save at top
# level) and uses its ECAND_MIN_N, ECAND_LABEL_DECILE, `.ecand_read()`, `.ecand_known()` and
# `.ecand_threshold()`, so a change to the corner there moves these numbers with it. The few lines
# below were `.ecand_stats()`'s arithmetic without its writeLines(); since the two panels retired
# (2026-10-25) they are the only implementation.
#
# Returns list(brain = ..., cord = ...) with n_drawn, corner, known_in, known_n, odds_rich (the
# DCV-rich-conditioned Fisher odds), or NULL with a warning when an input is missing.
.nr_ecand <- function(stat = "median") {
  pe <- new.env()
  # rlang's NULL-default `%||%`, which the panel file is written against (load_light.R attaches
  # rlang). numbers.R defines a scalar `%||%` of its own in the global env, and without this the
  # panel's `m$cell_sub_class %||% ""` resolves to THAT one and warns on a length-188k vector
  # (an ERROR from R 4.3 on).
  pe$`%||%` <- rlang::`%||%`
  sys.source("R/figures/panels_endocrine_candidates.R", envir = pe)
  if (!file.exists(pe$ECAND_SRC)) {
    warning("numbers.R: ", pe$ECAND_SRC, " ABSENT -- the figure-5 corner rows are SKIPPED. ",
            "Rebuild it with python3 python/influence/endocrine_candidate_stats.py.", call. = FALSE)
    return(NULL)
  }
  d   <- pe$.ecand_read()
  thr <- pe$.ecand_threshold()          # warns itself when the threshold file is absent
  if (is.na(thr)) {
    warning("numbers.R: no BANC DCV-rich threshold -- the corner is undefined, rows SKIPPED.",
            call. = FALSE)
    return(NULL)
  }
  # warn_stats = TRUE: if banc.meta.all is absent the known set is EMPTY, and it says so.
  known_ct <- pe$.ecand_known(warn_stats = TRUE)
  ycol <- paste0("dcv_", stat); xcol <- paste0("out_conn_", stat)
  # the DCV-rich call reads the type's soma NP-DCV density (ROADMAP §790), the metric the cut is fitted on
  npcol <- paste0("np_dcv_", stat)
  if (!npcol %in% names(d)) stop("numbers_endocrine_candidates: ", pe$ECAND_SRC, " has no `", npcol,
                                 "` -- rebuild it with python3 python/influence/endocrine_candidate_stats.py.", call. = FALSE)
  out <- list()
  for (gg in c("brain", "cord")) {
    g <- d[d$ganglion == gg & d$n_neurons >= pe$ECAND_MIN_N &
             !is.na(d[[ycol]]) & !is.na(d[[xcol]]) & d[[xcol]] > 0, , drop = FALSE]
    cut_x  <- stats::quantile(g[[xcol]], pe$ECAND_LABEL_DECILE, names = FALSE)
    rich   <- !is.na(g[[npcol]]) & g[[npcol]] > thr       # strict, as compute_threshold.R calls a type DCV-rich (med > thr)
    lo     <- g[[xcol]] <= cut_x
    corner <- rich & lo
    known  <- g$cell_type %in% known_ct
    odds <- if (length(known_ct) && any(known))
      unname(stats::fisher.test(matrix(c(sum(known & rich & lo), sum(known & rich & !lo),
                                         sum(!known & rich & lo), sum(!known & rich & !lo)),
                                       2, 2, byrow = TRUE), alternative = "greater")$estimate)
      else NA_real_
    out[[gg]] <- list(n_drawn = nrow(g), cut_x = cut_x, corner = sum(corner),
                      known_in = sum(known & corner), known_n = sum(known), odds_rich = odds)
  }
  out
}
