#!/usr/bin/env Rscript
########################################################################
#### A BANC review sample matched to the FAFB 1,000-neuron review    ####
########################################################################
# ASB, 2026-08-31: "We have had a human review of FAFB DCV somas, correct? We need to do the same
# 1k review for BANC neurons, choosing neurons with the same cell types as our FAFB sample, so the
# samples are as best matched as they can be (same cell types and sides). This list needs to be
# added and committed to dcv-gt."
#
# WHY MATCH ON IDENTITY AND NOT ON SCORE. The FAFB sample was stratified by DCV percentile (100
# blocks of ten). Reproducing that stratification in BANC would produce a sample matched on the
# very quantity the review is meant to judge, so agreement between the two reviews could not be
# read as agreement about neurons. Matching on (cell type, side) instead lets the BANC DCV
# distribution fall where it falls, which is the comparison worth having.
#
# TWO JOIN KEYS, IN ORDER, AND EVERY ROW RECORDS WHICH ONE MATCHED IT.
#  1. `fafb_cell_type` on the BANC meta. CLAUDE.md: this is VERIFIED -- it agrees with the
#     per-neuron `fafb_match` ground truth 100% of the time (n = 57,029), where BANC's own
#     `cell_type` agrees only 91.3%. So it is the key, and `cell_type` is never used here.
#  2. `fafb_alignment_cell_type` from the SeaTable, for whatever key 1 leaves short. CLAUDE.md
#     says much of the OPTIC-LOBE typology lives only there, and that is exactly what happened:
#     key 1 left 100 neurons unmatched and 39 of them were LAMINA MONOPOLARS L1-L5, a population
#     the SeaTable carries 6,771 of. A FAFB sample that is 61% optic-lobe intrinsic cannot be
#     matched without it.
#
# WHAT THIS SCRIPT DOES NOT DO: it does not pick "good" neurons. Within a (cell type, side) cell
# the choice is a seeded random draw, because any preference -- highest DCV, best reconstructed,
# nearest the FAFB partner in score -- would bias the very thing a reviewer is being asked to
# judge.
#
# Inputs : data/dcv_detection_manual_review/1000_sample_meta_fafb.csv   (the FAFB sample, from dcv-gt)
#          fafb.meta, banc.dcv                                     (loaders)
#          the BANC SeaTable, cached to data/banc/banc_seatable_alignment.csv
# Output : data/dcv_detection_manual_review/1000_sample_meta_banc.csv, copied to dcv-gt
#   Rscript R/process/build_banc_review_sample.R
suppressMessages({ library(dplyr) })
source("R/startup/load_light.R")

SEED     <- 42L
FAFB_IN  <- "data/dcv_detection_manual_review/1000_sample_meta_fafb.csv"
SEAT     <- "data/banc/banc_seatable_alignment.csv"
OUT      <- "data/dcv_detection_manual_review/1000_sample_meta_banc.csv"

# ---- the FAFB sample, and what it is made of ------------------------------------------------
fs <- readr::read_csv(FAFB_IN, show_col_types = FALSE,
                      col_types = readr::cols(root_783 = readr::col_character(),
                                              old_id   = readr::col_character(),
                                              new_id   = readr::col_character(),
                                              .default = readr::col_guess()))
fs <- fs %>% dplyr::left_join(
  fafb.meta %>% dplyr::transmute(root_783 = as.character(root_783), cell_type, side, super_class),
  by = "root_783")
n_no_type <- sum(is.na(fs$cell_type) | fs$cell_type == "")
n_no_side <- sum(!fs$side %in% c("left", "right"))
if (n_no_type || n_no_side)
  warning("BANC review sample: ", n_no_type, " FAFB neurons have no cell type and ", n_no_side,
          " have no left/right side; they CANNOT be matched and are excluded from the request. ",
          "The output is short of 1,000 by at least this much, and says so.", call. = FALSE)
req <- fs %>%
  dplyr::filter(!is.na(cell_type), cell_type != "", side %in% c("left", "right")) %>%
  dplyr::count(cell_type, side, name = "need")
message(sprintf("FAFB sample: %d neurons, %d matchable, %d (cell type, side) cells over %d types",
                nrow(fs), sum(req$need), nrow(req), dplyr::n_distinct(req$cell_type)))

# ---- the BANC pool, key 1 --------------------------------------------------------------------
pool1 <- banc.dcv %>%
  dplyr::filter(!is.na(fafb_cell_type), fafb_cell_type != "", side %in% c("left", "right"),
                !is.na(banc_root_id), banc_root_id != "", !is.na(banc_id), banc_id != "",
                !is.na(banc_soma_dcv_density)) %>%
  dplyr::transmute(banc_root_id = as.character(banc_root_id), nucleus_id = as.character(banc_id),
                   matched_type = as.character(fafb_cell_type), side,
                   banc_cell_type = as.character(cell_type), super_class, banc_region,
                   nucleus_x_nm, nucleus_y_nm, nucleus_z_nm,
                   banc_soma_dcv_density, banc_soma_dcv_count, soma_voxels, dcv_voxels,
                   match_key = "fafb_cell_type")
message(sprintf("BANC pool on fafb_cell_type: %d neurons, %d types",
                nrow(pool1), dplyr::n_distinct(pool1$matched_type)))

# ---- the BANC pool, key 2: the SeaTable alignment typology -----------------------------------
# CACHED. The query walks 188,760 rows and takes minutes; delete the CSV to refresh it.
if (!file.exists(SEAT)) {
  if (!nzchar(Sys.getenv("BANCTABLE_TOKEN")))
    warning("BANC review sample: BANCTABLE_TOKEN is unset and ", SEAT, " is absent, so the ",
            "alignment typology is NOT available. Optic-lobe types will be under-matched -- ",
            "this is a DEGRADED run and the shortfall report will show it.", call. = FALSE)
  st <- tryCatch(bancr::banctable_query(
                   "SELECT root_id, fafb_alignment_cell_type FROM banc_meta"),
                 error = function(e) { warning("BANC review sample: SeaTable query FAILED (",
                   conditionMessage(e), ") -- proceeding on fafb_cell_type alone.",
                   call. = FALSE); NULL })
  if (!is.null(st)) {
    st <- st %>% dplyr::transmute(banc_root_id = as.character(root_id),
                                  fafb_alignment_cell_type = as.character(fafb_alignment_cell_type))
    readr::write_csv(st, SEAT)
    message("cached ", SEAT, " (", nrow(st), " rows)")
  }
}
pool2 <- NULL; st <- NULL
if (file.exists(SEAT)) {
  st <- readr::read_csv(SEAT, show_col_types = FALSE,
                        col_types = readr::cols(banc_root_id = readr::col_character(),
                                                fafb_alignment_cell_type = readr::col_character()))
  pool2 <- banc.dcv %>%
    dplyr::filter(side %in% c("left", "right"), !is.na(banc_root_id), banc_root_id != "",
                  !is.na(banc_id), banc_id != "", !is.na(banc_soma_dcv_density)) %>%
    dplyr::transmute(banc_root_id = as.character(banc_root_id), nucleus_id = as.character(banc_id),
                     side, banc_cell_type = as.character(cell_type), super_class, banc_region,
                     nucleus_x_nm, nucleus_y_nm, nucleus_z_nm,
                     banc_soma_dcv_density, banc_soma_dcv_count, soma_voxels, dcv_voxels) %>%
    dplyr::inner_join(st, by = "banc_root_id") %>%
    dplyr::filter(!is.na(fafb_alignment_cell_type), fafb_alignment_cell_type != "") %>%
    dplyr::mutate(matched_type = fafb_alignment_cell_type,
                  match_key = "fafb_alignment_cell_type") %>%
    dplyr::select(-fafb_alignment_cell_type)
  message(sprintf("BANC pool on fafb_alignment_cell_type: %d neurons, %d types",
                  nrow(pool2), dplyr::n_distinct(pool2$matched_type)))
}

# ---- draw, key 1 first, then top up from key 2 ------------------------------------------------
set.seed(SEED)
.draw <- function(pool, ct, sd, k, exclude) {
  if (is.null(pool) || k <= 0) return(NULL)
  cand <- pool[pool$matched_type == ct & pool$side == sd & !(pool$banc_root_id %in% exclude), ,
               drop = FALSE]
  if (!nrow(cand)) return(NULL)
  cand[sample.int(nrow(cand), min(k, nrow(cand))), , drop = FALSE]
}
picked <- list(); taken <- character(0); short <- list()
for (i in seq_len(nrow(req))) {
  ct <- req$cell_type[i]; sd <- req$side[i]; k <- req$need[i]
  a <- .draw(pool1, ct, sd, k, taken)
  if (!is.null(a)) { picked[[length(picked) + 1L]] <- a; taken <- c(taken, a$banc_root_id) }
  got <- if (is.null(a)) 0L else nrow(a)
  if (got < k) {
    b <- .draw(pool2, ct, sd, k - got, taken)
    if (!is.null(b)) { picked[[length(picked) + 1L]] <- b; taken <- c(taken, b$banc_root_id)
                       got <- got + nrow(b) }
  }
  if (got < k) short[[length(short) + 1L]] <-
    data.frame(cell_type = ct, side = sd, need = k, got = got, stringsAsFactors = FALSE)
}
out <- dplyr::bind_rows(picked)
shortdf <- dplyr::bind_rows(short)

# ---- report, loudly, before anything is written ----------------------------------------------
message(sprintf("matched %d of %d requested neurons (%.1f%%)",
                nrow(out), sum(req$need), 100 * nrow(out) / sum(req$need)))
message(sprintf("  by fafb_cell_type: %d | by fafb_alignment_cell_type: %d",
                sum(out$match_key == "fafb_cell_type"),
                sum(out$match_key == "fafb_alignment_cell_type")))
if (nrow(shortdf)) {
  # WHY a cell could not be filled, not just THAT it could not. "BANC has 6,771 of these and 10 of
  # them carry a soma DCV score" is a finding about the dataset; "we found none" reads like a bug
  # in this script, and the next person re-derives the answer from scratch. Both counts are taken
  # over the same identity keys used above, ignoring side and score, so the three numbers isolate
  # exactly which requirement bites.
  .anytype <- function(ct) {
    n1 <- sum(banc.dcv$fafb_cell_type == ct, na.rm = TRUE)
    n2 <- if (!is.null(pool2)) length(unique(st$banc_root_id[st$fafb_alignment_cell_type == ct])) else 0L
    max(n1, n2)
  }
  shortdf$banc_named   <- vapply(shortdf$cell_type, .anytype, integer(1))
  shortdf$banc_scored  <- vapply(seq_len(nrow(shortdf)), function(i)
    sum(pool1$matched_type == shortdf$cell_type[i], na.rm = TRUE) +
    (if (is.null(pool2)) 0L else sum(pool2$matched_type == shortdf$cell_type[i], na.rm = TRUE)),
    integer(1))
  shortdf$banc_scored_this_side <- vapply(seq_len(nrow(shortdf)), function(i)
    sum((pool1$matched_type == shortdf$cell_type[i] & pool1$side == shortdf$side[i]), na.rm = TRUE) +
    (if (is.null(pool2)) 0L else
       sum(pool2$matched_type == shortdf$cell_type[i] & pool2$side == shortdf$side[i], na.rm = TRUE)),
    integer(1))
  warning("BANC review sample: ", nrow(shortdf), " (cell type, side) cell(s) could not be filled, ",
          sum(shortdf$need - shortdf$got), " neurons short. The sample is smaller than the FAFB ",
          "one by that much AND IS NOT BACKFILLED from other types: padding it would break the ",
          "matching that is the whole point. The sidecar gives, per cell, how many neurons BANC ",
          "NAMES with that type against how many carry a soma DCV score -- which is where the ",
          "lamina monopolars go: BANC names thousands and scores about ten.", call. = FALSE)
  print(utils::head(shortdf[order(-(shortdf$need - shortdf$got)), ], 15), row.names = FALSE)
}

# percentile within BANC, on the whole scored population -- not within this sample
ref <- banc.dcv$banc_soma_dcv_density; ref <- ref[is.finite(ref) & ref > 0]
out$dcv_score_percentile_100 <- floor(100 * stats::ecdf(ref)(out$banc_soma_dcv_density))
out <- out %>%
  dplyr::left_join(req %>% dplyr::rename(matched_type = cell_type, fafb_n = need),
                   by = c("matched_type", "side")) %>%
  dplyr::arrange(matched_type, side, banc_root_id)
readr::write_csv(out, OUT)
message("wrote ", OUT, " (", nrow(out), " rows, ", ncol(out), " columns)")

sc <- sub("\\.csv$", "_shortfall.csv", OUT)
readr::write_csv(if (nrow(shortdf)) shortdf else
                 data.frame(cell_type = character(), side = character(),
                            need = integer(), got = integer()), sc)
message("wrote ", sc, " (", nrow(shortdf), " rows)")
