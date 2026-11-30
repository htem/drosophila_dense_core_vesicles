#!/usr/bin/env Rscript
# ============================================================================================
# export_ssl_label_tables.R -- label tables for the self-supervised DCV encoder
#
# Writes three small committed tables that define positives, negatives and held-out cell types:
#   data/derived/dcv_appearance/ssl_labels_banc.parquet   one row per DCV-scored BANC neuron
#   data/derived/dcv_appearance/ssl_labels_fafb.parquet   the same for FAFB (cross-dataset readout (d) only)
#   data/derived/dcv_appearance/ssl_split.csv             cell_type -> train / val / heldout_* / excluded
# (ssl_matched_type_pairs.parquet comes from python/process/build_matched_type_pairs.py.)
# Run locally (needs the R metadata stack), then sync data/derived/dcv_appearance/ssl_* to O2:
#   Rscript R/process/export_ssl_label_tables.R
#
# Rules this script enforces:
# 1. Soma position = median of the neuron's own detections (python/process/build_ssl_soma_positions.py),
#    never `pos_*_nm`, which sits a median 38 um from the soma against 15 um match tolerances.
# 2. `is_rich` is a cell-type call on the median density, threshold from
#    data/thresholds/peptidergic_threshold.rds (never recomputed here).
# 3. Stratification columns for the shuffled-label null are committed, so every rerun uses the
#    same null. `z_bin` is a fixed 5 um bin, finer than the 9.9 um within-type SD of soma z;
#    equal-count z deciles are 20-70 um wide, so a depth-only model would beat a decile null.
# 4. The split is per cell type and is also carried per neuron, so the permutation null can
#    stratify on it and never move held-out names onto training neurons.
# ============================================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(arrow)
})

source("R/startup/startup.R")
source("R/startup/load_meta.R")

OUT_DIR <- "data/derived/dcv_appearance"
SEED <- 42
Z_BIN_UM <- 5           # fixed z bin, finer than the 9.9 um within-type SD of soma z
MIN_NEURONS_PER_TYPE <- 2

set.seed(SEED)

# Warn naming what we fell back FROM and TO.
loud <- function(from, to, why) {
  warning(sprintf("FALLBACK: %s -> %s. %s", from, to, why), call. = FALSE, immediate. = TRUE)
}

stopifnot(dir.exists(OUT_DIR))

thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
# OPTION A (ASB 2026-11-28): the encoder's label population stays on the ALL-DCV cut it was trained with.
# The exported $threshold / $banc_threshold are now NP-DCV cuts; this script labels all-DCV soma density, so it reads
# the kept all-DCV fit. Stops if the RDS has no $all_dcv_threshold_* fields.
if (is.null(thr$all_dcv_threshold_fafb) || is.null(thr$all_dcv_threshold_banc))
  stop("export_ssl_label_tables: the threshold RDS has no all_dcv_threshold_* fields.")
thr$threshold <- thr$all_dcv_threshold_fafb; thr$banc_threshold <- thr$all_dcv_threshold_banc
message(sprintf("ALL-DCV thresholds (Option A) from data/thresholds/peptidergic_threshold.rds: FAFB %.3e  BANC %.3e",
                thr$threshold, thr$banc_threshold))

# ============================================================================================
# per-dataset builder (one implementation, called for BANC and FAFB): returns one row per neuron
# ============================================================================================

build_labels <- function(dataset) {

  soma_path <- file.path(OUT_DIR, sprintf("ssl_soma_positions_%s.csv", dataset))
  if (!file.exists(soma_path)) {
    stop(sprintf(paste0(
      "%s does not exist. It carries the per-neuron soma position (median of the neuron's ",
      "OWN detections) that every depth-matching decision depends on. Build ",
      "it with:\n    python3 python/process/build_ssl_soma_positions.py %s\n",
      "Do NOT substitute pos_*_nm: it is a median 38.3 um from the soma and the tolerances ",
      "here are 15 um."), soma_path, dataset))
  }
  soma <- readr::read_csv(soma_path, show_col_types = FALSE,
                          col_types = readr::cols(nucleus_id = readr::col_character(),
                                                  root_id = readr::col_character()))

  if (dataset == "banc") {
    meta <- banc.dcv
    key_col <- "banc_id"                      # == nucleus_id
    density_col <- "banc_soma_dcv_density"
    rid_col <- "banc_root_id"
  } else {
    # the FAFB metadata object is `fafb.meta` (also called `fw.meta`)
    meta <- fafb.meta
    key_col <- "root_783"                     # FAFB is keyed on root id, not nucleus id
    density_col <- "soma_dcv_density"
    rid_col <- "root_783"
  }

  need <- c(key_col, density_col)
  miss <- setdiff(need, colnames(meta))
  if (length(miss)) stop(sprintf("%s metadata lacks %s", dataset, paste(miss, collapse = ", ")))

  m <- meta %>%
    dplyr::mutate(.key = as.character(.data[[key_col]]),
           .rid = as.character(.data[[rid_col]]),
           density = as.numeric(.data[[density_col]])) %>%
    dplyr::select(.key, .rid, density,
           dplyr::any_of(c("cell_type", "side", "region", "super_class",
                           "known_peptides", "known_peptides_evidence",
                           "fafb_cell_type"))) %>%
    dplyr::filter(!is.na(.key), .key != "")

  # FAFB lacks `region` and `fafb_cell_type`; supply them so no column silently drops.
  if (!"region" %in% colnames(m)) {
    loud("BANC's `region` column", "a single region 'brain' for every FAFB neuron",
         "FAFB is a brain volume, so region matching is a no-op there. Cross-region pair ",
         "masking is therefore inactive in FAFB, which only affects readout (d).")
    m$region <- "brain"
  }
  if (!"fafb_cell_type" %in% colnames(m)) m$fafb_cell_type <- m$cell_type
  if (!"super_class" %in% colnames(m)) m$super_class <- NA_character_
  for (cc in c("known_peptides", "known_peptides_evidence")) {
    if (!cc %in% colnames(m)) m[[cc]] <- NA_character_
  }

  # -- the join. Detections are keyed on nucleus_id in BANC and on root_id in FAFB ---------
  if (dataset == "banc") {
    joined <- soma %>% dplyr::inner_join(m, by = c("nucleus_id" = ".key"))
  } else {
    joined <- soma %>% dplyr::inner_join(m, by = c("root_id" = ".rid"))
    joined$.rid <- joined$root_id
  }
  join_frac <- nrow(joined) / nrow(soma)
  message(sprintf("[%s] %d of %d detected neurons joined to metadata (%.1f%%)",
                  dataset, nrow(joined), nrow(soma), 100 * join_frac))
  if (join_frac < 0.30) {
    stop(sprintf(paste0("only %.1f%% of %s neurons with detections joined to metadata. ",
                        "That is the recurring 18-digit-id-as-double defect, not biology -- ",
                        "check that both sides are character."), 100 * join_frac, dataset))
  }

  lab <- joined %>%
    dplyr::filter(!is.na(cell_type), cell_type != "", !is.na(density), density > 0) %>%
    dplyr::transmute(
      nucleus_id = nucleus_id,
      root_id    = dplyr::coalesce(.rid, root_id),
      cell_type  = as.character(cell_type),
      side       = tolower(as.character(side)),
      region     = as.character(region),
      super_class = as.character(super_class),
      soma_x_nm = as.numeric(soma_x_nm),
      soma_y_nm = as.numeric(soma_y_nm),
      soma_z_nm = as.numeric(soma_z_nm),
      n_detections = as.integer(n_detections),
      log10_detections = as.numeric(log10_detections),
      median_equiv_diam_px16 = as.numeric(median_equiv_diam_px16),
      density = density,
      known_peptides = clean_peptides(known_peptides),
      known_peptides_evidence = as.character(known_peptides_evidence),
      fafb_cell_type = as.character(fafb_cell_type)
    )

  # -- type-level calls: DCV-rich is a MEDIAN on the type, never per neuron ---------------
  threshold <- if (dataset == "banc") thr$banc_threshold else thr$threshold
  type_stats <- lab %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(n_neurons = dplyr::n(),
              median_density = median(density, na.rm = TRUE),
              median_log10_det = median(log10_detections, na.rm = TRUE),
              .groups = "drop")
  bottom_cut <- quantile(type_stats$median_density, 0.10, na.rm = TRUE)
  type_stats <- type_stats %>%
    dplyr::mutate(is_rich = median_density > threshold,
           is_bottom_decile = median_density <= bottom_cut)
  message(sprintf("[%s] %d cell types; %d DCV-rich (> %.3e), %d bottom-decile (<= %.3e)",
                  dataset, nrow(type_stats), sum(type_stats$is_rich), threshold,
                  sum(type_stats$is_bottom_decile), bottom_cut))

  lab <- lab %>%
    dplyr::left_join(type_stats %>% dplyr::select(cell_type, n_neurons, is_rich, is_bottom_decile,
                                    type_median_density = median_density,
                                    type_median_log10_det = median_log10_det),
              by = "cell_type")

  # -- stratification columns, COMMITTED (see header note 3) ------------------------------
  rank_decile <- function(v) {
    out <- rep(-1L, length(v)); ok <- is.finite(v)
    if (any(ok)) out[ok] <- as.integer(pmin(9L, floor(rank(v[ok], ties.method = "average") /
                                                        sum(ok) * 10)))
    out
  }
  lab$z_decile        <- rank_decile(lab$soma_z_nm)
  lab$density_decile  <- rank_decile(lab$density)
  lab$crowding_decile <- rank_decile(lab$log10_detections)
  lab$z_bin <- as.integer(floor(lab$soma_z_nm / (Z_BIN_UM * 1000)))

  names(lab)[names(lab) == "density"] <-
    if (dataset == "banc") "banc_soma_dcv_density" else "soma_dcv_density"
  lab
}

banc_lab <- build_labels("banc")
fafb_lab <- build_labels("fafb")

# ============================================================================================
# the split -- by cell type, not neuron
# ============================================================================================
# Held out: every protein-evidence ground-truth type (readout (b)); DCV-rich and bottom-decile
# types (readout (a)); types shared with FAFB (readout (d)); a random top-up to 900. Then 300 val.
# Invariant: no held-out type shares a `fafb_cell_type` with a train/val type (same biological
# type under two BANC labels would leak).

eligible <- banc_lab %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(n_neurons = dplyr::n(),
            is_rich = dplyr::first(is_rich),
            is_bottom_decile = dplyr::first(is_bottom_decile),
            protein_gt = any(known_peptides_evidence %in% "protein_expression" &
                               !is.na(known_peptides) & known_peptides != ""),
            # first NON-NA fafb_cell_type; taking the first row let leaks past the check below
            fafb_cell_type = {
              .v <- fafb_cell_type[!is.na(fafb_cell_type) & fafb_cell_type != ""]
              if (length(.v)) .v[1] else NA_character_
            },
            .groups = "drop") %>%
  dplyr::filter(n_neurons >= MIN_NEURONS_PER_TYPE)

shared_fafb <- intersect(
  na.omit(unique(eligible$fafb_cell_type[eligible$fafb_cell_type != ""])),
  na.omit(unique(fafb_lab$cell_type))
)

pick <- function(pool, n) {
  pool <- setdiff(pool, held)
  if (!length(pool)) return(character(0))
  sample(pool, min(n, length(pool)))
}

held <- character(0)
gt_types <- eligible$cell_type[eligible$protein_gt]
held <- unique(c(held, gt_types))
n_gt <- length(gt_types)

xd_types <- pick(eligible$cell_type[eligible$fafb_cell_type %in% shared_fafb], 300)
held <- unique(c(held, xd_types))

rich_types <- pick(eligible$cell_type[eligible$is_rich], 300)
held <- unique(c(held, rich_types))
poor_types <- pick(eligible$cell_type[eligible$is_bottom_decile], 300)
held <- unique(c(held, poor_types))

random_types <- pick(eligible$cell_type, max(0, 900 - length(held)))
held <- unique(c(held, random_types))

val_types <- pick(eligible$cell_type, 300)

split_of <- rep("train", nrow(eligible))
names(split_of) <- eligible$cell_type
split_of[random_types] <- "heldout_random"
split_of[poor_types]   <- "heldout_richpoor"
split_of[rich_types]   <- "heldout_richpoor"
split_of[xd_types]     <- "heldout_xdataset"
split_of[gt_types]     <- "heldout_gt"
split_of[val_types]    <- "val"

# -- close the fafb_cell_type leak ------------------------------------------------------
# Train/val types sharing a fafb_cell_type with a held-out type become `excluded`, keeping the
# held-out set (and its planned n) intact.
fct <- eligible$fafb_cell_type
fct[is.na(fct) | fct == ""] <- NA_character_
held_fct <- unique(na.omit(fct[split_of[eligible$cell_type] != "train" &
                                 split_of[eligible$cell_type] != "val"]))
leaky <- eligible$cell_type[!is.na(fct) & fct %in% held_fct &
                              split_of[eligible$cell_type] %in% c("train", "val")]
if (length(leaky)) {
  message(sprintf("[split] %d train/val types share a fafb_cell_type with a held-out type; ",
                  length(leaky)), "moving them to `excluded` so the held-out set stays clean.")
  split_of[leaky] <- "excluded"
}

split_tbl <- tibble::tibble(cell_type = names(split_of),
                            dataset = "banc",
                            split = unname(split_of))
message("[split] ", paste(sprintf("%s=%d", names(table(split_tbl$split)),
                                  as.integer(table(split_tbl$split))), collapse = "  "))

# per-neuron split (see header note 4)
banc_lab <- banc_lab %>%
  dplyr::left_join(split_tbl %>% dplyr::select(cell_type, split), by = "cell_type") %>%
  dplyr::mutate(split = ifelse(is.na(split), "excluded", split))

# FAFB neurons exist only for readout (d): every FAFB type whose name matches a held-out
# BANC type's fafb_cell_type is heldout_xdataset; everything else is unused.
heldout_fct <- eligible %>%
  dplyr::filter(split_of[cell_type] %in% c("heldout_gt", "heldout_richpoor",
                                    "heldout_xdataset", "heldout_random")) %>%
  dplyr::pull(fafb_cell_type) %>% na.omit() %>% unique()
fafb_lab <- fafb_lab %>%
  dplyr::mutate(split = ifelse(cell_type %in% heldout_fct, "heldout_xdataset", "excluded"))
message(sprintf("[split] FAFB: %d neurons in %d types marked heldout_xdataset",
                sum(fafb_lab$split == "heldout_xdataset"),
                dplyr::n_distinct(fafb_lab$cell_type[fafb_lab$split == "heldout_xdataset"])))

split_tbl <- dplyr::bind_rows(
  split_tbl,
  fafb_lab %>% dplyr::distinct(cell_type, split) %>% dplyr::mutate(dataset = "fafb") %>%
    dplyr::select(cell_type, dataset, split)
)

# ============================================================================================
# write
# ============================================================================================
# nucleus_id / root_id are 18-digit integers: write as int64, never double.
as_i64 <- function(v) bit64::as.integer64(as.character(v))

for (nm in c("banc", "fafb")) {
  lab <- if (nm == "banc") banc_lab else fafb_lab
  lab$nucleus_id <- as_i64(lab$nucleus_id)
  lab$root_id    <- as_i64(lab$root_id)
  out <- file.path(OUT_DIR, sprintf("ssl_labels_%s.parquet", nm))
  arrow::write_parquet(lab, out)
  message(sprintf("wrote %s  (%d rows, %d cols, %.1f MB)", out, nrow(lab), ncol(lab),
                  file.size(out) / 1e6))
}

readr::write_csv(split_tbl, file.path(OUT_DIR, "ssl_split.csv"))
message("wrote ", file.path(OUT_DIR, "ssl_split.csv"), "  (", nrow(split_tbl), " rows)")

message("\nNEXT: python3 python/process/build_matched_type_pairs.py   (writes ssl_matched_type_pairs.parquet)")
