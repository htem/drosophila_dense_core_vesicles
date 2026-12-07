#!/usr/bin/env Rscript
########################################################################
#### Axonal DCV density (per um of cable and per um^3) for FAFB neurons  ####
########################################################################
# Per neuron: axonal cell-DCV count divided by axonal cable length (um) and by axonal volume
# (um^3), for three groups -- neurons of DCV-rich types, of clearly DCV-poor types, and all
# sensory/afferent neurons. Used to calibrate the cell-DCV threshold and for the sensory panels.
# Density, not "coverage" (fraction of axonal presynapses near a DCV), which is confounded by presynapse density.
# DCVs are assigned to axon or dendrite by nearest node of the SPLIT SWC skeleton (Label 2 = axon),
# not pro-rated by cable. For an afferent the axon is nearly the whole in-volume neuron.
# Inputs: data/fafb/fafb_783_axonal_dcv_coverage.csv (neuron set), split SWCs (GCS, cached in
#   data/fafb/swc_cache), cell-DCV detections, fafb.meta volume_nm3, data/thresholds/peptidergic_threshold.rds.
#   Rscript R/process/axonal_dcv_density.R
# Output: data/fafb/fafb_783_axonal_dcv_density.csv

suppressMessages({ library(dplyr); library(arrow); library(nat) })
source("R/startup/load_light.R")

IN_CACHE  <- "data/fafb/fafb_783_axonal_dcv_coverage.csv"   # supplies the neuron set + grp
OUT       <- Sys.getenv("DCV_AXONAL_OUT", "data/fafb/fafb_783_axonal_dcv_density.csv")   # cell DCV; env: a rerun beside it
# DCV_FAFB_SWC_DIR points at an existing split-SWC set instead of the download cache (on O2:
# $DCV_CONNECTOMES/fafb/fafb_fafb_space_swc, the same GCS set already copied).
SWC_DIR   <- Sys.getenv("DCV_FAFB_SWC_DIR", "data/fafb/swc_cache")
SWC_GCS   <- "brain-and-nerve-cord_exports/processed_data/fafb/fafb_fafb_space_swc"
# The threshold ROC uses only the dcv_rich/dcv_poor groups; `sensory` is carried alongside for
# the sensory panels. If the detection export lacks afferents, only that arm empties (warned below).
if (!exists("cell_dcv_open")) source("R/startup/cell_dcv_source.R")
DCV_FEA   <- cell_dcv_path()
AXON_LABEL <- 2

if (!exists("fafb.meta")) source("R/startup/load_light.R")
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
stopifnot(file.exists(IN_CACHE), file.exists(DCV_FEA))   # DCV_FEA = cell_dcv_path(), set above
dir.create(SWC_DIR, showWarnings = FALSE, recursive = TRUE)

set <- readr::read_csv(IN_CACHE, show_col_types = FALSE,
                       col_types = readr::cols(id = "c", .default = readr::col_guess()))
# Re-derive the groups on the paper's soma threshold (IN_CACHE's `grp` labels are not used):
# DCV-rich = type median soma density above the cut, DCV-poor = below half of it (types with
# n >= 2, at most 3,000 neurons each), sensory = every sensory/afferent neuron. Same rule as
# build_cell_dcv_coverage() in cell_dcv_threshold.R. Neurons already in IN_CACHE are sampled
# first because their SWCs are cached.
# The soma metric is NP-DCV density: cut and column both from dcv_rich_cut(). Run on O2 against the
# pinned whole-cell detections.
.rc  <- dcv_rich_cut("fafb")
.thr <- .rc$cut
if (!.rc$col %in% names(fafb.meta)) stop("axonal_dcv_density: fafb.meta has no `", .rc$col, "` (NP-DCV soma density).")
.ct <- fafb.meta %>%
  dplyr::filter(!is.na(.data[[.rc$col]]), .data[[.rc$col]] > 0, !is.na(cell_type), cell_type != "") %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(md = stats::median(.data[[.rc$col]]), n = dplyr::n(), .groups = "drop") %>%
  dplyr::filter(n >= 2)
.base <- fafb.meta %>% dplyr::mutate(id = as.character(root_783)) %>% dplyr::filter(!is.na(id), id != "")
set.seed(42)
.pick <- function(d, n) {
  d <- d[order(!d$id %in% set$id, stats::runif(nrow(d))), ]
  utils::head(d, n)
}
.old_n <- table(set$grp); .old_ids <- set$id
set <- dplyr::bind_rows(
  .pick(.base %>% dplyr::filter(cell_type %in% .ct$cell_type[.ct$md > .thr]), 3000) %>%
    dplyr::transmute(id, cell_type, grp = "dcv_rich"),
  .pick(.base %>% dplyr::filter(cell_type %in% .ct$cell_type[.ct$md < .thr / 2]), 3000) %>%
    dplyr::transmute(id, cell_type, grp = "dcv_poor"),
  .base %>% dplyr::filter(grepl("sensory", super_class) | flow %in% "afferent") %>%
    dplyr::transmute(id, cell_type, grp = "sensory")) %>%
  dplyr::distinct(id, .keep_all = TRUE)
message(sprintf("groups re-derived on the current soma cut %.4g: %s (IN_CACHE had %s); %s of %s already cached",
                .thr, paste(names(table(set$grp)), table(set$grp), collapse = ", "),
                paste(names(.old_n), .old_n, collapse = ", "),
                format(sum(set$id %in% .old_ids), big.mark = ","),
                format(nrow(set), big.mark = ",")))
ids <- unique(set$id)
message(sprintf("calibration/measurement set: %s neurons", format(length(ids), big.mark = ",")))

# ---- fetch any split SWCs we do not already have --------------------------
have <- sub("\\.swc$", "", list.files(SWC_DIR, pattern = "\\.swc$"))
todo <- setdiff(ids, have)
message(sprintf("split SWCs: %s cached, %s to fetch", format(length(have), big.mark = ","),
                format(length(todo), big.mark = ",")))
if (length(todo) && nzchar(Sys.getenv("DCV_FAFB_SWC_DIR"))) {
  # a complete local set was named: nothing to fetch, and its gaps are absences, not a cache miss
  warning(sprintf("axonal_dcv_density: %s of %s neurons have no SWC in DCV_FAFB_SWC_DIR (%s) -- NOT fetched; ",
                  format(length(todo), big.mark = ","), format(length(ids), big.mark = ","), SWC_DIR),
          "they drop out as 'no usable split SWC'.", call. = FALSE)
} else if (length(todo)) {
  fs <- reticulate::import("gcsfs")$GCSFileSystem(token = "google_default")
  got <- 0L; miss <- 0L
  for (i in seq_along(todo)) {
    dst <- file.path(SWC_DIR, paste0(todo[i], ".swc"))
    ok <- tryCatch({ fs$get(sprintf("%s/%s.swc", SWC_GCS, todo[i]), dst); TRUE },
                   error = function(e) FALSE)
    if (ok) got <- got + 1L else miss <- miss + 1L
    if (i %% 500 == 0) message(sprintf("  ... %d/%d (%d fetched, %d absent)", i, length(todo), got, miss))
  }
  message(sprintf("fetched %d, absent on GCS %d", got, miss))
}

# ---- all cell-DCV detections for these neurons, in one query ---------------
message("reading cell-DCV detections ...")
dcv <- cell_dcv_open() %>%
  dplyr::filter(root_783 %in% ids) %>%
  dplyr::select(root_783, x, y, z) %>% dplyr::collect() %>%
  dplyr::mutate(root_783 = as.character(root_783),
                dplyr::across(c(x, y, z), as.numeric))
message(sprintf("  %s detections across %s neurons",
                format(nrow(dcv), big.mark = ","),
                format(dplyr::n_distinct(dcv$root_783), big.mark = ",")))
dsplit <- split(dcv[, c("x", "y", "z")], dcv$root_783)

#' Cable length (um) of the nodes carrying `label`, from a split SWC.
.cable_um <- function(n, label) {
  d <- n$d
  keep <- d$Label %in% label & d$Parent > 0
  if (!any(keep)) return(0)
  pi_ <- match(d$Parent[keep], d$PointNo)
  ok <- !is.na(pi_)
  if (!any(ok)) return(0)
  a <- d[keep, c("X", "Y", "Z")][ok, , drop = FALSE]
  b <- d[pi_[ok], c("X", "Y", "Z")]
  sum(sqrt(rowSums((as.matrix(a) - as.matrix(b))^2))) / 1000   # nm -> um
}

#' Fraction of a neuron's VOLUME that lies in the axon, from a split SWC (frustum volumes).
#' Per-volume density corrects for axon calibre, which varies several-fold.
#' Only the RATIO is used: SWC radii are L2-chunk proxies with a wrong absolute scale, so the
#' absolute volume comes from `volume_nm3`. Volume, not cable fraction, because axons are thicker
#' per um than dendrites. Returns 1 for an all-axon neuron (every afferent), NA if no radii.
.axon_volume_fraction <- function(n) {
  d <- n$d
  ok <- d$Parent > 0
  if (!any(ok)) return(NA_real_)
  i <- match(d$Parent[ok], d$PointNo)
  ok[ok] <- !is.na(i); i <- i[!is.na(i)]
  if (!any(ok)) return(NA_real_)
  r1 <- d$W[ok] / 2; r2 <- d$W[i] / 2                      # nat's W is the DIAMETER
  len <- sqrt((d$X[ok] - d$X[i])^2 + (d$Y[ok] - d$Y[i])^2 + (d$Z[ok] - d$Z[i])^2)
  v <- pi / 3 * len * (r1^2 + r1 * r2 + r2^2)
  tot <- sum(v, na.rm = TRUE)
  if (!is.finite(tot) || tot <= 0) {
    warning(".axon_volume_fraction: all radii are zero or absent -- returning NA rather than a ",
            "fraction of nothing, so the neuron drops out of the per-volume metric instead of ",
            "silently scoring 0 or 1.")
    return(NA_real_)
  }
  sum(v[d$Label[ok] %in% AXON_LABEL], na.rm = TRUE) / tot
}

rows <- lapply(seq_along(ids), function(k) {
  id <- ids[k]
  f <- file.path(SWC_DIR, paste0(id, ".swc"))
  if (!file.exists(f)) return(NULL)
  n <- tryCatch(nat::read.neuron(f), error = function(e) { warning("axonal_dcv_density.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(n)) return(NULL)
  if (swc_prune_um() > 0) n <- nat::as.neuron(swc_prune_table(n$d, c("PointNo", "X", "Y", "Z", "Parent")))
  ax_um <- .cable_um(n, AXON_LABEL)
  all_um <- .cable_um(n, unique(n$d$Label))
  D <- dsplit[[id]]
  if (is.null(D) || !nrow(D) || ax_um <= 0) return(NULL)
  nn <- nabor::knn(nat::xyzmatrix(n$d), as.matrix(D), k = 1)$nn.idx[, 1]
  lab <- n$d$Label[nn]
  n_ax <- sum(lab %in% AXON_LABEL)
  data.frame(id = id, n_dcv_total = nrow(D), n_dcv_axon = n_ax,
             axon_um = ax_um, cable_um = all_um,
             axon_vol_frac = .axon_volume_fraction(n),
             dcv_per_um_axon = n_ax / ax_um,
             dcv_per_um_cable = nrow(D) / max(all_um, 1e-9))
}) %>% dplyr::bind_rows()

out <- set %>% dplyr::select(id, cell_type, grp) %>% dplyr::inner_join(rows, by = "id")

# ---- DCV per um^3 of AXON -------------------------------------------------
# Axonal count over AXONAL volume: whole-neuron volume would penalise central neurons for their
# soma and dendrites but not afferents.
.vol <- fafb.meta %>% dplyr::transmute(id = as.character(root_783), volume_nm3 = volume_nm3)
out <- out %>% dplyr::left_join(.vol, by = "id") %>%
  dplyr::mutate(axon_um3 = volume_nm3 * axon_vol_frac / 1e9,
                dcv_per_um3_axon = ifelse(is.finite(axon_um3) & axon_um3 > 0,
                                          n_dcv_axon / axon_um3, NA_real_))
.miss <- sum(is.na(out$volume_nm3))
if (.miss)
  warning(sprintf(paste("axonal_dcv_density: %d of %d neurons have NO volume_nm3 in fafb.meta,",
                        "so dcv_per_um3_axon is NA for them and they will drop out of any",
                        "per-volume threshold. dcv_per_um_axon is unaffected."),
                  .miss, nrow(out)))
message(sprintf("per-volume metric: %s of %s neurons measurable (median %.2f DCV/um^3)",
                format(sum(!is.na(out$dcv_per_um3_axon)), big.mark = ","),
                format(nrow(out), big.mark = ","),
                stats::median(out$dcv_per_um3_axon, na.rm = TRUE)))
# Neurons can drop for two separate reasons, counted separately: no detections in the cell-DCV
# export, or no usable split SWC.
.n_no_det <- length(setdiff(ids, unique(dcv$root_783)))
.n_no_swc <- length(ids) - nrow(out) - .n_no_det
message(sprintf("computed for %s of %s neurons (%s had no detection in cell DCV %s, %s had no usable split SWC)",
                format(nrow(out), big.mark = ","), format(length(ids), big.mark = ","),
                format(.n_no_det, big.mark = ","), cell_dcv_version(),
                format(max(.n_no_swc, 0), big.mark = ",")))
if (cell_dcv_version() == "v2" && .n_no_det > 0)
  warning(sprintf("%s of %s cohort neurons have NO cell-DCV v2 detections -- these are the ",
                  format(.n_no_det, big.mark = ","), format(length(ids), big.mark = ",")),
          "afferents the thr0.5 export lacked; the reannot_v2 export covers them, so on it this ",
          "should be a handful. If it is thousands, the detection table is the old export.", call. = FALSE)
if (max(.n_no_swc, 0) > 0.5 * length(ids))
  warning("more than half the neurons that HAVE detections resolved no split SWC -- check the SWC ",
          "fetch before using this.", call. = FALSE)
readr::write_csv(out, OUT)
message("wrote ", OUT)
