########################################################################
#### primary_neurite_packets.R -- per-packet table of the primary       ####
#### neurite (packet context for phase 2: how packets arise, transit)  ####
########################################################################
#
# Export only, no new statistics. Packets are the primary rule of R/analysis/neurite_trunk_waves.R (Gaussian KDE SD 0.5 um,
# peak >= 3x the trunk mean, >= 5 NP-DCVs; trunk_waves_packets_<ds>.csv). Per packet:
#   s / extent      centre_um (mean member position), lo_um, hi_um, extent_um, peak_um, n_dcv: s from the soma exclusion edge
#   side branch     dist_side_branch_um: |s| to the nearest piece flagged side_branch_here (any branch point, incl. sub-X
#                   ones); NA when the primary neurite has none
#   calibre         radius_swc_nm / radius_mesh_nm: median over the pieces in [lo, hi] (nearest piece if none);
#                   regional_*: median over pieces within +- 5 um of the centre; rel_* = local / regional. Mesh radius
#                   exists only where $DCV_SSL_DATA1/varicosity/fafb_verts has the neuron (NA otherwise; BANC: NA)
#   mito            any piece in [lo - 0.25, hi + 0.25] flagged mito (piece centre within 0.5 um of an own mitochondrion's
#                   bounding box; BANC: NA unless a BANC table is added)
#   presynapses     presyn_1um_max: max over those pieces of own presynapse rows within 1 um of the piece centre
#   members         member_keys: ';'-joined detection keys (FAFB NP-table group_id) of the NP-DCVs with s in [lo, hi];
#                   x_y_z (nm) when no key exists
#   Rscript R/analysis/primary_neurite_packets.R <ds> <dir> [<outdir>]
#     dir: trunk_waves_packets_<ds>.csv, trunk_dcv_<ds>.parquet, trunk_cable_<ds>.parquet
# Writes trunk_pn_packets_<ds>.csv.gz.

args <- commandArgs(TRUE)
ds <- args[1]; DIR <- args[2]; OUTD <- if (length(args) > 2) args[3] else DIR
CORES <- as.integer(Sys.getenv("F3R_PK_CORES", "1"))
suppressPackageStartupMessages({ library(data.table); library(arrow) })
P <- fread(file.path(DIR, sprintf("trunk_waves_packets_%s.csv", ds)), colClasses = c(id = "character"))
ids <- unique(P$id)
dcv <- as.data.table(arrow::open_dataset(file.path(DIR, sprintf("trunk_dcv_%s.parquet", ds))) |>
  dplyr::filter(id %in% ids) |> dplyr::collect())
cab <- as.data.table(arrow::open_dataset(file.path(DIR, sprintf("trunk_cable_%s.parquet", ds))) |>
  dplyr::filter(id %in% ids) |> dplyr::collect())
dcv[, id := as.character(id)]; cab[, id := as.character(id)]
if (!"group_id" %in% names(dcv)) {
  warning("primary_neurite_packets: trunk_dcv has no group_id -- member keys FALL BACK to x_y_z", call. = FALSE)
  dcv[, group_id := NA_real_]
}
dcv[, key := ifelse(is.na(group_id), sprintf("%.0f_%.0f_%.0f", x, y, z), format(group_id, scientific = FALSE, trim = TRUE))]
dl <- split(dcv, dcv$id); cl <- split(cab, cab$id); pl <- split(P, P$id)
md <- function(v) if (length(v) && any(is.finite(v))) as.numeric(stats::median(v, na.rm = TRUE)) else NA_real_
one <- function(rid) {
  pk <- pl[[rid]]; d <- dl[[rid]]; cb <- cl[[rid]]
  if (is.null(cb) || is.null(d)) return(NULL)
  br <- cb$s_um[cb$side_branch_here]
  rbindlist(lapply(seq_len(nrow(pk)), function(i) {
    p <- pk[i]
    inr <- cb$s_um >= p$lo_um & cb$s_um <= p$hi_um
    if (!any(inr)) inr <- seq_len(nrow(cb)) == which.min(abs(cb$s_um - p$centre_um))
    reg <- abs(cb$s_um - p$centre_um) <= 5
    span <- cb$s_um >= p$lo_um - 0.25 & cb$s_um <= p$hi_um + 0.25
    rs <- md(cb$radius_swc[inr]); rm <- md(cb$radius_mesh[inr])
    gs <- md(cb$radius_swc[reg]); gm <- md(cb$radius_mesh[reg])
    mem <- d[s_um >= p$lo_um - 0.025 & s_um <= p$hi_um + 0.025]
    data.table(id = rid, packet = p$packet, n_dcv = p$n_dcv, n_members = nrow(mem), centre_um = p$centre_um,
               peak_um = p$peak_um, lo_um = p$lo_um, hi_um = p$hi_um, extent_um = p$extent_um,
               dist_side_branch_um = if (length(br)) min(abs(br - p$centre_um)) else NA_real_,
               radius_swc_nm = rs, regional_swc_nm = gs, rel_swc = rs / gs,
               radius_mesh_nm = rm, regional_mesh_nm = gm, rel_mesh = rm / gm,
               mito = if (all(is.na(cb$mito[span]))) NA else any(cb$mito[span] %in% TRUE),
               presyn_1um_max = max(cb$n_own_presyn_1um[span], 0L, na.rm = TRUE),
               member_keys = paste(mem$key, collapse = ";"))
  }))
}
R <- rbindlist(if (CORES > 1) parallel::mclapply(ids, one, mc.cores = CORES) else lapply(ids, one), fill = TRUE)
fwrite(R, file.path(OUTD, sprintf("trunk_pn_packets_%s.csv.gz", ds)))
message(sprintf("pn packets %s: %d packets in %d neurons; member count = n_dcv in %.3f; mesh radius in %.3f",
                ds, nrow(R), uniqueN(R$id), mean(R$n_members == R$n_dcv), mean(!is.na(R$radius_mesh_nm))))
