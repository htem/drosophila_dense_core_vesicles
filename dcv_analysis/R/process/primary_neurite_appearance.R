########################################################################
#### primary_neurite_appearance.R -- size and darkness of every NP-DCV  ####
#### on the primary neurite, for the within-packet similarity test    ####
#### (figure 3 row 2)                                                ####
########################################################################
#
# Per primary-neurite NP-DCV (the neurite_trunk PN tables, X_pn 0.03), the appearance variables of kind_placement
# (R/process/kind_placement_measure.R, stage vox): size = log(equivalent diameter x 8 nm), darkness = -mean_intensity,
# contrast = contrast_mean, and (BANC only) ring = -ring_mean_intensity (the surround annulus; FAFB's final NP table
# lacks it). One row per detection: FAFB NP table (one row per detection) joined on group_id, which the FAFB PN
# trunk table carries; BANC NP table is_rep_subpixel rows (the detection's largest sub-pixel section) joined on
# (root, x, y, z): the trunk table's x, y, z ARE the NP table's global_*_nm of that rep row
# (R/process/neurite_trunk_measure_banc.R, stage dcvkey, which picks the flag the same way).
# NP-DCVs only: np_dcv_table(ds), the triage NP-DCV call (settings/np_dcv_source.csv; np_dcv_check_table).
# Sub-pixel exports only. Size reads the PLAIN column names, which in a table cut from the
# sub-pixel export are the sub-pixel values (BANC equivalent_diameter_area; FAFB equiv_diam_px8 as
# python/process/build_fafb_cell_dcv_v2_detections.py writes it); in a table cut from the plain export the same names hold
# the 16 nm binary-mask values. BANC: is_rep_subpixel picks the row; a table without it falls back to is_rep with a
# warning (cell_dcv_rep_column). FAFB's table carries no flag, so its source cannot be read from the schema (the
# counts json names its source export). The trunk table must come from the same rep flag as the
# NP table read here, or ~12% of BANC keys miss (the coverage warning below fires).
#
#   Rscript R/process/primary_neurite_appearance.R <ds> <trunk_dcv_<ds>.parquet> <out.csv.gz>
# Writes id, s_um, x, y, z, group_id (text), size, dark, con, ring (BANC) and prints the join coverage.

source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
args <- commandArgs(TRUE)
ds <- args[1]; FD <- args[2]; OUT <- args[3]
suppressPackageStartupMessages({ library(data.table); library(arrow) })
source("R/startup/cell_dcv_source.R")   # cell_dcv_rep_column(): is_rep_subpixel, is_rep only with a warning
D1 <- dcv_o2_root()
DET <- np_dcv_table(ds)
np_dcv_check_table(ds, DET)
t0 <- Sys.time()
d <- as.data.table(arrow::read_parquet(FD))
d[, id := as.character(id)]
d <- d[in_cohort == TRUE]
ids <- unique(d$id)
pf <- arrow::ParquetFileReader$create(DET); nm <- names(pf$GetSchema())
rep_col <- if (ds == "banc") cell_dcv_rep_column(nm, DET) else NA_character_
if (ds == "banc" && is.na(rep_col)) stop("primary_neurite_appearance: BANC NP table has neither is_rep_subpixel nor is_rep")
cols <- if (ds == "fafb") c("group_id", "root_783", "equiv_diam_px8", "mean_intensity", "contrast_mean") else
  c("group_id", "root_id", rep_col, "global_x_nm", "global_y_nm", "global_z_nm", "equivalent_diameter_area",
    "mean_intensity", "contrast_mean", "ring_mean_intensity")
idx <- match(cols, nm) - 1L
if (anyNA(idx)) stop("primary_neurite_appearance: NP table lacks ", paste(cols[is.na(idx)], collapse = ", "))
if (ds == "fafb") {
  if (!"group_id" %in% names(d) || anyNA(d$group_id)) stop("FAFB trunk table needs a complete group_id column")
  gid <- as.numeric(d$group_id)
  stopifnot(max(gid) < 2^53)                       # exact as a double (checked: max 3.5e10)
  keys <- unique(gid)
}
L <- vector("list", pf$num_row_groups)
for (i in seq_len(pf$num_row_groups) - 1L) {
  t <- pf$ReadRowGroup(i, column_indices = idx)
  t[[cols[2]]] <- t[[cols[2]]]$cast(arrow::utf8())
  if (ds == "fafb") {
    t$group_id <- t$group_id$cast(arrow::float64())    # exact below 2^53
    x <- as.data.table(as.data.frame(t))
    x <- x[group_id %in% keys]
    L[[i + 1L]] <- x[, .(gkey = sprintf("%.0f", group_id), size = log(as.numeric(equiv_diam_px8) * 8),
                        dark = -as.numeric(mean_intensity), con = as.numeric(contrast_mean))]
  } else {
    t$group_id <- t$group_id$cast(arrow::utf8())
    x <- as.data.table(as.data.frame(t))[get(rep_col) == TRUE & root_id %chin% ids]
    L[[i + 1L]] <- x[, .(id = root_id, xr = round(as.numeric(global_x_nm)), yr = round(as.numeric(global_y_nm)),
                         zr = round(as.numeric(global_z_nm)), gkey = group_id,
                         size = log(as.numeric(equivalent_diameter_area) * 8), dark = -as.numeric(mean_intensity),
                         con = as.numeric(contrast_mean), ring = -as.numeric(ring_mean_intensity))]
  }
  if ((i + 1L) %% 100 == 0) message(sprintf("  %s row group %d / %d", ds, i + 1L, pf$num_row_groups))
}
A <- rbindlist(L); rm(L); gc()
if (ds == "fafb") {
  A <- unique(A, by = "gkey")
  d[, gkey := sprintf("%.0f", as.numeric(group_id))]
  o <- A[d, on = "gkey"]
  o[, ring := NA_real_]
} else {
  dup <- A[, .N, by = .(id, xr, yr, zr)][N > 1]
  if (nrow(dup)) warning(sprintf("primary_neurite_appearance: %d (root, x, y, z) keys repeat in the BANC NP table -- the first is KEPT", nrow(dup)), call. = FALSE)
  A <- unique(A, by = c("id", "xr", "yr", "zr"))
  d[, `:=`(xr = round(as.numeric(x)), yr = round(as.numeric(y)), zr = round(as.numeric(z)))]
  o <- A[d, on = c("id", "xr", "yr", "zr")]
}
o <- o[, .(id, s_um, x, y, z, group_id = gkey, size, dark, con, ring)]
cov <- mean(is.finite(o$size) & is.finite(o$dark))
message(sprintf("appearance %s: %s PN NP-DCVs of %d cohort neurons, %.4f%% with size and darkness (%.1f min)", ds,
                format(nrow(o), big.mark = ","), length(ids), 100 * cov, as.numeric(Sys.time() - t0, units = "mins")))
if (cov < 0.99) warning(sprintf("primary_neurite_appearance: only %.2f%% of PN NP-DCVs joined to the NP table", 100 * cov), call. = FALSE)
fwrite(o, OUT)
