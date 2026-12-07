# cell_dcv_source.R -- the one place that names the FAFB whole-cell DCV detection table (v2,
# reannot_v2 export), so callers never hardcode its path. Details: FAFB_CELL_DCV_V2.md.
#   data/fafb/fafb_783_cell_dcv_v2_detections.parquet: typed, `root_783` character, x/y/z in nm
#   (FlyWire space); no `size`, `supervoxel_id` or `neuropil`.
# Callers must handle: (1) there is no `size`; `n_voxels_16nm` and `area_sum_px8` (2D area, not a
# volume) are different quantities, so neither is renamed to `size`; (2) neuropil comes from
# cell_dcv_neuropil() (python/process/assign_cell_dcv_v2_neuropil.py).   source("R/startup/cell_dcv_source.R")

# env DCV_CELL_DCV_V2 points the readers at another table of the same schema (the NP-only table of an O2 run, where the repo
# path holds every detection); the Python twin python/common/cell_dcv_source.py reads the same variable.
CELL_DCV_V2 <- if (nzchar(Sys.getenv("DCV_CELL_DCV_V2"))) Sys.getenv("DCV_CELL_DCV_V2") else "data/fafb/fafb_783_cell_dcv_v2_detections.parquet"
if (nzchar(Sys.getenv("DCV_CELL_DCV_V2"))) message("cell_dcv_source: detections from DCV_CELL_DCV_V2 = ", CELL_DCV_V2)
CELL_DCV_V2_NEUROPIL <- "data/fafb/fafb_783_cell_dcv_v2_neuropil.parquet"

#' The cell-DCV model in use: always "v2". Stops if DCV_CELL_MODEL asks for another.
#' Kept as a function because thresholds and caches are stamped with it.
cell_dcv_version <- function() {
  want <- Sys.getenv("DCV_CELL_MODEL", "v2")
  if (!identical(want, "v2"))
    stop("DCV_CELL_MODEL=", want, " is not supported: only the v2 cell DCV export is kept. ",
         "Unset DCV_CELL_MODEL.", call. = FALSE)
  "v2"
}

cell_dcv_path <- function(v = cell_dcv_version()) {
  if (!identical(v, "v2")) stop("cell DCV model ", v, " is not supported; only v2.", call. = FALSE)
  CELL_DCV_V2
}

#' The detection table as an arrow Dataset (not collected: 142-200 million rows; filter first).
cell_dcv_open <- function(v = cell_dcv_version()) {
  p <- cell_dcv_path(v)
  if (!file.exists(p))
    stop("cell DCV detections absent: ", p,
         "\nBuild with: python3 python/process/build_fafb_cell_dcv_v2_detections.py")
  arrow::open_dataset(p, format = "parquet")
}

#' group_id -> neuropil for v2, the label v2 itself does not carry.
cell_dcv_neuropil <- function() {
  if (!file.exists(CELL_DCV_V2_NEUROPIL))
    stop("cell DCV v2 neuropil map absent: ", CELL_DCV_V2_NEUROPIL,
         "\nBuild with: python3 python/process/assign_cell_dcv_v2_neuropil.py --cube-nm 2000")
  arrow::open_dataset(CELL_DCV_V2_NEUROPIL, format = "parquet")
}

#' The cell-DCV threshold a sensory analysis reads (production cut, per dataset); warns if it holds
#' few sensory types.
cell_dcv_sensory_threshold <- function(dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset)
  # Each dataset has its own cut; never apply one dataset's cut to the other's densities.
  p <- if (dataset == "banc") "data/thresholds/cell_dcv_threshold_banc.rds" else "data/thresholds/cell_dcv_threshold.rds"
  if (!file.exists(p)) stop(p, " absent -- build it with ",
                            if (dataset == "banc") "O2 script banc_cell_compartments.py" else
                              "R/process/axonal_dcv_density.R",
                            " then compute_cell_dcv_threshold(\"", dataset, "\") in R/process/cell_dcv_threshold.R")
  t <- readRDS(p)
  n <- if (is.null(t$sensory_types)) 0L else nrow(t$sensory_types)
  if (n < 50)
    warning(p, " carries only ", n, " sensory types (the v1 fit carried 169). Its axonal table was ",
            "probably built before the afferent-bearing export; re-run axonal_dcv_density.R.", call. = FALSE)
  t
}

#' Stop if a cell-DCV threshold was fitted on a different model from the one in use. Dataset-aware:
#' a BANC cut is stamped "banc_v2" (compute_cell_dcv_threshold), a FAFB cut with cell_dcv_version().
assert_cell_dcv_model <- function(obj, what = "this artefact") {
  got <- obj$cell_dcv_model
  want <- if (identical(obj$dataset, "banc")) "banc_v2" else cell_dcv_version()
  if (is.null(got) || is.na(got))
    warning(what, " carries no `cell_dcv_model` stamp, so its model vintage cannot be checked. ",
            "Refit it before trusting any DCV-rich call made from it.", call. = FALSE)
  else if (!identical(got, want))
    stop(what, " was fitted on cell DCV ", got, " but this session is using ", want,
         ". A threshold from one model applied to the other's densities silently changes every ",
         "DCV-rich call. Refit with compute_cell_dcv_threshold() in R/process/cell_dcv_threshold.R.")
  invisible(TRUE)
}

# --------------------------------------------------------------------------------------------------------------------
# Whole-cell DCV EXPORTS (one row per 2D section). Only the sub-pixel exports are read (the
# deposit ships one version); mirrors python/common/cell_dcv_source.py. Same rows, order and row groups as the plain
# exports; 16 nm binary-mask shape values are crop_<name>, sub-pixel values take the plain names (area,
# perimeter, equivalent_diameter_area, axis lengths, eccentricity, core_area, max_diameter_px). Count DCVs with
# is_rep_subpixel, never is_rep. The deposit splits each export into <stem>_partNN.parquet.
CELL_DCV_EXPORT <- c(fafb = "fafb_783_cell_dcv_reannot_v2_subpixel.parquet",
                     banc = "banc_888_cell_dcv_v2_subpixel.parquet")
CELL_DCV_REP <- "is_rep_subpixel"

#' Files making up one export, in order: a parquet file, a folder of parts, or <stem>.parquet whose deposit parts
#' <stem>_partNN.parquet sit beside it. arrow::open_dataset() takes the result directly.
cell_dcv_export_files <- function(where) {
  where <- sub("/+$", "", where)
  if (file.exists(where) && !dir.exists(where)) return(where)
  stem <- sub("\\.parquet$", "", where)
  for (d in unique(c(where, stem))) if (dir.exists(d)) {
    f <- sort(list.files(d, pattern = "\\.parquet$", full.names = TRUE))
    if (length(f)) return(f)
  }
  f <- sort(Sys.glob(paste0(stem, "_part*.parquet")))
  if (length(f)) return(f)
  stop("whole-cell export absent: ", where, " (no file, no folder of parts, no ", basename(stem), "_partNN.parquet)")
}

#' The one-row-per-DCV flag: is_rep_subpixel; is_rep only for a table cut before the sub-pixel export, with a warning.
cell_dcv_rep_column <- function(names, what = "detection table") {
  if (CELL_DCV_REP %in% names) return(CELL_DCV_REP)
  if ("is_rep" %in% names) {
    warning(what, " has no ", CELL_DCV_REP, " -- FALLING BACK to is_rep (the 16 nm widest section). It was cut from ",
            "the plain whole-cell export; regenerate it from the sub-pixel export. Positions differ for ~12-13% of DCVs.",
            call. = FALSE)
    return("is_rep")
  }
  NA_character_
}
