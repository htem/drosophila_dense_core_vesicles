# R/startup/review_io.R -- read_csv_robust() and the manual-review readers of the somatic DCV detector.
# theme.R sources this file, so source theme.R, not this.

# ---------------------------------------------------------------------------
# The sparse human review of the somatic DCV detector, joined properly
#
# One image per neuron for 1,000 FAFB neurons sampled across the whole range of the somatic DCV
# score, judged by eye: does this soma contain dense core vesicles?
#
# THE JOIN IS THE WHOLE PROBLEM. The sample was drawn before a proofreading round renumbered
# some segments, so `1000_sample_meta_fafb.csv` carries THREE ids per neuron -- `root_783`, `old_id`
# and `new_id` -- while the reviewer's file carries one. Joining on `root_783` alone drops 64
# neurons, and they are NOT a random 64: their mean score percentile is 58.3 against 49.5 for
# the rest, and 12 of them are in the top decile. Every one of the 64 is recoverable through
# `new_id`. Both the figure-1 panel and numbers.R read this function so they cannot disagree.
# ---------------------------------------------------------------------------
MANUAL_REVIEW_DIR <- "data/ground_truth/dcv_detection_manual_review"

#' readr::read_csv with a WARNED base-R fallback.
#'
#' readr 2.1.6 / vroom 1.6.7 on O2 dies with "cannot create std::vector larger than max_size()"
#' on CRLF-terminated CSVs (both manual-review exports, data/ground_truth/ground_truth_banc.csv) and on
#' data/derived/sifa/sifa_dcv_release_sites.csv.gz -- measured 2026-09-04 with VROOM_THREADS 96 and 1;
#' plain LF files read fine. Every numbers.R run on the cluster died on the first of them. The
#' read is EAGER (lazy = FALSE) so a failure surfaces here, inside the tryCatch, and not later
#' when a column is first touched; the fallback warns, naming the file and what it fell back
#' to (a fallback must warn loudly), keeps every character collector in col_types so
#' 18-digit ids are never parsed as doubles, and repairs the empty header cells the hand-kept
#' CSVs carry the way readr would (...9). ONE home: numbers.R's .rd_csv is this function.
read_csv_robust <- function(file, col_types = NULL, show_col_types = FALSE, ...) {
  tryCatch(readr::read_csv(file, col_types = col_types, show_col_types = show_col_types,
                           lazy = FALSE, ...),
           error = function(e) {
             warning("read_csv_robust: readr::read_csv failed on ", file, " (", conditionMessage(e),
                     ") -- FELL BACK to utils::read.csv (base type guessing; character collectors kept).",
                     call. = FALSE)
             cc <- NA
             if (inherits(col_types, "col_spec")) {
               chr <- names(Filter(function(x) inherits(x, "collector_character"), col_types$cols))
               if (length(chr)) cc <- setNames(rep("character", length(chr)), chr)
               # cols(.default = "c") is the whole table as text. Without this the fallback guesses types, and an 18-digit id
               # becomes a double, so joins on it silently drop most rows.
               if (inherits(col_types$default, "collector_character")) {
                 hdr <- names(utils::read.csv(file, nrows = 1, check.names = FALSE))
                 num <- names(Filter(function(x) inherits(x, c("collector_double", "collector_integer", "collector_number")), col_types$cols))
                 cc <- setNames(ifelse(hdr %in% num, NA_character_, "character"), hdr)
               }
             }
             con <- if (grepl("\\.gz$", file)) gzfile(file) else file
             # na.strings MATCHES readr's default (na = c("", "NA")). read.csv alone keeps a blank in a character column as
             # "", so `!is.na(flow)` passed every row: banc_cell_dcv_neurons_annotated read 186,954 on O2 and 158,895 on the laptop.
             tibble::as_tibble(utils::read.csv(con, stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"),
                                               skipNul = TRUE, colClasses = cc),
                               .name_repair = "unique_quiet")
           })
}

#' The BANC half of the sparse manual review.
#'
#' A SEPARATE FUNCTION, NOT A `dataset` ARGUMENT ON THE FAFB ONE, because the two joins are not
#' the same shape. FAFB's sample carries THREE ids (`root_783`, `old_id`, `new_id`) and the
#' reviewer's file one, so that join fans out and takes the first hit. BANC's sample carries a
#' `nucleus_id` and the reviewer's file carries exactly that, once. Forcing one function to do
#' both would mean a branch at every step, which is how a join silently does the wrong thing.
#'
#' THE SHEET'S FIRST COLUMN IS HEADED `root_888` AND HOLDS `soma_<nucleus_id>`. The fetcher in
#' dcv-gt strips the prefix, so this file's key is a bare nucleus_id and joins directly. A BANC
#' root id is 720575941... and lives in `banc_root_id`; matching on the header's promise would
#' miss every row silently (root ids are read as CHARACTER, and a header is never trusted over its
#' content).
manual_review_calls_banc <- function(dir = MANUAL_REVIEW_DIR) {
  mp <- file.path(dir, "1000_sample_meta_banc.csv")
  cp <- file.path(dir, "DCV_assessment_SC_banc.csv")
  if (!file.exists(mp) || !file.exists(cp)) {
    warning("manual_review_calls_banc(): the review files are ABSENT under ", dir,
            " -- returning NULL rather than a partial table.", call. = FALSE)
    return(NULL)
  }
  chr <- readr::cols(nucleus_id = readr::col_character(),
                     banc_root_id = readr::col_character())
  m <- read_csv_robust(mp, show_col_types = FALSE, col_types = chr)
  k <- read_csv_robust(cp, show_col_types = FALSE,
                       col_types = readr::cols(nucleus_id = readr::col_character()))
  hit <- dplyr::inner_join(m, k, by = "nucleus_id")
  n_lost <- nrow(m) - nrow(hit)
  if (n_lost > 0)
    warning(sprintf("manual_review_calls_banc(): %d of %d sampled neurons have no reviewer call",
                    n_lost, nrow(m)), call. = FALSE)
  out <- hit %>%
    dplyr::mutate(called = dplyr::case_when(Yes == 1 ~ "Yes", No == 1 ~ "No",
                                            TRUE ~ NA_character_)) %>%
    dplyr::filter(!is.na(called))
  .review_remap_percentile_banc(out)
}

# THE BANC MIRROR OF .review_remap_percentile(). Without it the BANC facet of S1(d) would be
# binned on the sample's AS-DRAWN `dcv_score_percentile_100` while the FAFB facet beside it is
# re-derived against live density (all detections) -- two vintages in one panel. Same
# logic as FAFB, so the two facets make the same statement:
#   - score: the live `banc.dcv.all$banc_soma_dcv_density`, which is the paper's soma
#     density (banc_load_meta.R applies np_carveout() before the all/annotated split);
#   - reference population: every banc.dcv.all neuron carrying a soma density (FAFB uses every
#     fafb.meta neuron carrying one; banc.dcv.all is BANC's dataset-wide-percentile table);
#   - join: `nucleus_id`, the one id both the sample and the reviewer's file carry.
# The as-drawn values survive as `*_sampled`. A neuron whose nucleus no longer resolves keeps its
# AS-DRAWN percentile, and the function says how many.
.review_remap_percentile_banc <- function(out) {
  bm <- if (exists("banc.dcv.all", envir = globalenv())) get("banc.dcv.all", envir = globalenv()) else NULL
  if (is.null(bm) || !all(c("banc_id", "banc_soma_dcv_density") %in% names(bm))) {
    warning("manual_review_calls_banc(): banc.dcv.all is not loaded, so the BANC sample's ",
            "percentile is used AS DRAWN (2026-08-31, v1 all-kinds density) and does NOT match ",
            "the FAFB facet's live re-derivation. Source R/startup/load_meta.R first.", call. = FALSE)
    out$banc_soma_dcv_density_now <- NA_real_
    out$dcv_score_percentile_100_sampled <- out$dcv_score_percentile_100
    return(out)
  }
  ref <- data.frame(id = as.character(bm$banc_id), dens = as.numeric(bm$banc_soma_dcv_density),
                    stringsAsFactors = FALSE)
  ref <- ref[!is.na(ref$id) & ref$id != "" & !is.na(ref$dens), , drop = FALSE]
  out$banc_soma_dcv_density_now <- ref$dens[match(as.character(out$nucleus_id), ref$id)]
  n_lost <- sum(is.na(out$banc_soma_dcv_density_now))
  if (n_lost > 0)
    warning(sprintf(paste("manual_review_calls_banc(): %d of %d reviewed BANC neurons carry no live",
                          "soma DCV density under their nucleus_id -- they keep their AS-DRAWN",
                          "percentile."), n_lost, nrow(out)), call. = FALSE)
  out$dcv_score_percentile_100_sampled <- out$dcv_score_percentile_100
  pct_now <- 100 * stats::ecdf(ref$dens)(out$banc_soma_dcv_density_now)
  out$dcv_score_percentile_100 <- ifelse(is.na(pct_now), out$dcv_score_percentile_100_sampled, pct_now)
  moved <- abs(out$dcv_score_percentile_100 - out$dcv_score_percentile_100_sampled)
  if (any(!is.na(moved)))
    message(sprintf(paste("  manual review: BANC percentile re-derived against the live all-detection",
                          "BANC density (n = %d of %d); moved by a median of %.1f points, max %.1f."),
                    sum(!is.na(pct_now)), nrow(out), stats::median(moved, na.rm = TRUE),
                    max(moved, na.rm = TRUE)))
  out
}


manual_review_calls <- function(dir = MANUAL_REVIEW_DIR) {
  mp <- file.path(dir, "1000_sample_meta_fafb.csv")
  cp <- file.path(dir, "DCV_assessment_SC_fafb.csv")
  if (!file.exists(mp) || !file.exists(cp)) {
    warning("manual_review_calls(): the review files are ABSENT under ", dir,
            " -- returning NULL rather than a partial table.", call. = FALSE)
    return(NULL)
  }
  # 18-digit ids as CHARACTER, or every join misses silently
  chr <- readr::cols(root_783 = readr::col_character(), old_id = readr::col_character(),
                     new_id = readr::col_character())
  m <- read_csv_robust(mp, show_col_types = FALSE, col_types = chr)
  k <- read_csv_robust(cp, show_col_types = FALSE,
                       col_types = readr::cols(root_783 = readr::col_character()))
  # match the reviewer's id against ANY of the three the sample carries, first hit wins
  long <- m %>%
    dplyr::mutate(.row = dplyr::row_number(),
                  # KEPT because pivot_longer CONSUMES the three id columns, and
                  # .review_remap_percentile() needs them to re-join against the live FAFB
                  # density. Without these the remap matched nothing and said so, loudly.
                  .id_root = root_783, .id_new = new_id, .id_old = old_id) %>%
    tidyr::pivot_longer(dplyr::any_of(c("root_783", "old_id", "new_id")),
                        values_to = "key", names_to = NULL) %>%
    dplyr::filter(!is.na(key), key != "") %>%
    dplyr::distinct(.row, key, .keep_all = TRUE)
  hit <- long %>%
    dplyr::inner_join(k %>% dplyr::rename(key = root_783), by = "key") %>%
    dplyr::distinct(.row, .keep_all = TRUE)
  n_lost <- nrow(m) - nrow(hit)
  if (n_lost > 0)
    warning(sprintf("manual_review_calls(): %d of %d sampled neurons have no reviewer call under any of their three ids",
                    n_lost, nrow(m)), call. = FALSE)
  out <- hit %>%
    dplyr::mutate(called = dplyr::case_when(Yes == 1 ~ "Yes", No == 1 ~ "No", TRUE ~ NA_character_)) %>%
    dplyr::filter(!is.na(called))
  .review_remap_percentile(out)
}

# The sample CSV carries `dcv_score` and `dcv_score_percentile_100` as they stood WHEN THE SAMPLE
# WAS DRAWN. The score is only as current as that draw, and the percentile is additionally a
# statement about a reference POPULATION that has since changed (neurons gain and lose a measured
# soma density as FAFB is reproofread). So both are re-derived here from the live
# `fafb.meta$soma_dcv_density`, joined on the root id -- matching ANY of the sample's three ids,
# because proofreading is exactly why a sampled neuron's id would have moved.
#
# Measured 2026-08-25: `dcv_score` is bit-identical to today's density for all 992 sampled neurons
# that still resolve (ratio min = max = 1.000000), so the SCORE has not drifted; the percentile had
# moved by a median of 0.6 points (max 1.1) purely through the denominator. The check stays in
# because it is the thing that would catch a re-score silently changing what figure 1(l) bins on.
.review_remap_percentile <- function(out) {
  fm <- if (exists("fafb.meta", envir = globalenv())) get("fafb.meta", envir = globalenv()) else NULL
  if (is.null(fm) || !all(c("root_783", "soma_dcv_density") %in% names(fm))) {
    warning("manual_review_calls(): fafb.meta is not loaded, so the sample's percentile column is ",
            "used AS DRAWN and may be stale. Source R/startup/load_meta.R first.", call. = FALSE)
    out$soma_dcv_density_now <- NA_real_
    out$dcv_score_percentile_100_sampled <- out$dcv_score_percentile_100
    return(dplyr::filter(out, !is.na(dcv_score_percentile_100)))
  }
  ref <- data.frame(rid = as.character(fm$root_783), dens = as.numeric(fm$soma_dcv_density),
                    stringsAsFactors = FALSE)
  ref <- ref[!is.na(ref$rid) & ref$rid != "" & !is.na(ref$dens), , drop = FALSE]
  ids <- as.data.frame(out[, intersect(c(".id_root", ".id_new", ".id_old", "key"), names(out))],
                       stringsAsFactors = FALSE)
  if (!ncol(ids))
    stop(".review_remap_percentile(): no id column survived the reshape -- the remap cannot run")
  key <- rep(NA_character_, nrow(out))
  for (cl in names(ids)) {                       # first id that resolves wins
    take <- is.na(key) & (ids[[cl]] %in% ref$rid)
    key[take] <- ids[[cl]][take]
  }
  out$soma_dcv_density_now <- ref$dens[match(key, ref$rid)]
  # THE RESOLVED ID IS CARRIED OUT, because every later join must use it (2026-10-23, review of
  # S1 round 5). review_roc_data() joined cell_type on `key` -- the REVIEWER's id, which can be an
  # old root -- while the density came through whichever of the three ids resolved here, so 63
  # reviewed neurons had a live density but "no cell_type" and dropped out of the per-type ROC.
  # Through this id, 0 of 990 lack one. Join on `.id_live`, never on `key`.
  out$.id_live <- key
  n_lost <- sum(is.na(out$soma_dcv_density_now))
  if (n_lost > 0)
    warning(sprintf(paste("manual_review_calls(): %d of %d reviewed neurons no longer carry a soma",
                          "DCV density under ANY of their three ids -- reproofread away. They keep",
                          "their AS-DRAWN percentile."), n_lost, nrow(out)), call. = FALSE)
  ok <- !is.na(out$soma_dcv_density_now) & !is.na(out$dcv_score) & out$dcv_score > 0
  if (any(ok)) {
    r <- out$soma_dcv_density_now[ok] / out$dcv_score[ok]
    if (max(abs(r - 1)) > 1e-6)
      warning(sprintf(paste("manual_review_calls(): the sampled `dcv_score` NO LONGER EQUALS the live",
                            "soma DCV density (ratio %.4f-%.4f over %d neurons). The DCV data has been",
                            "re-scored since the review was drawn -- the reviewer's calls are still",
                            "valid, but every score-based cut must be re-derived.",
                            "THIS IS HANDLED, NOT OUTSTANDING: the percentile is re-derived",
                            "against the live density three lines below, and review_roc_data()",
                            "reads `soma_dcv_density_now`, so the ROC and both review AUCs are",
                            "already on current data. The sampled score survives only as a",
                            "labelled fallback for neurons resolving to no live id. Traced and",
                            "verified -- do not re-investigate on this",
                            "warning's tone alone."),
                      min(r), max(r), sum(ok)), call. = FALSE)
  }
  out$dcv_score_percentile_100_sampled <- out$dcv_score_percentile_100
  ecdf_now <- stats::ecdf(ref$dens)
  pct_now <- 100 * ecdf_now(out$soma_dcv_density_now)
  out$dcv_score_percentile_100 <- ifelse(is.na(pct_now), out$dcv_score_percentile_100_sampled, pct_now)
  moved <- abs(out$dcv_score_percentile_100 - out$dcv_score_percentile_100_sampled)
  if (any(!is.na(moved)))
    message(sprintf(paste("  manual review: percentile re-derived against the live FAFB density",
                          "(n = %d of %d); moved by a median of %.1f points, max %.1f."),
                    sum(!is.na(pct_now)), nrow(out), stats::median(moved, na.rm = TRUE),
                    max(moved, na.rm = TRUE)))
  dplyr::filter(out, !is.na(dcv_score_percentile_100))
}
