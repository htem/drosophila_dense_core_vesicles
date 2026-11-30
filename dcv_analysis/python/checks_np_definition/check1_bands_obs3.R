########################################################################
# Check 1 (sensitivity, 2026-11-29): observed band counts around a neuron's own T-bars for THREE DCV sets of the capped
# triage sample (tri_np, core3_np, all), with EXACTLY the geometry of R/process/f3r_bands_measure.R (origin/main):
# same T-bar sites (f3r_tbar_sites 200 nm, medoid), same soma exclusion, same compartment labels, same 5 distance bins.
# Only the observed counts are measured here; the uniform-VOLUME null is NOT redrawn: it does not depend on which DCVs
# are counted, so the published per-neuron null counts (f3r_bands_counts_<ds>.csv.gz, src == "vol") are reused.
# Usage (from a dir holding R/process/f3r_bands_measure.R, R/process/f3r_synapse_dcv_load.R, R/startup/*.R,
#   data/derived/f3r_pools_cohort.csv):
#   Rscript check1_bands_obs3.R obs3 <ds> <task> <ntask> <det3.parquet> <syn.parquet> <outdir>
########################################################################
a <- commandArgs(TRUE)
ds <- a[2]; task <- as.integer(a[3]); ntask <- as.integer(a[4]); fdet <- a[5]; fsyn <- a[6]; outd <- a[7]
# define the producer's functions without running a stage (its last line stops on an unknown stage)
tryCatch(source("R/process/f3r_bands_measure.R"), error = function(e) message("sourced producer functions (", conditionMessage(e), ")"))
source("R/process/f3r_synapse_dcv_load.R")
suppressPackageStartupMessages({ library(data.table); library(arrow) })
ids <- cohort_ids(ds); ids <- ids[(seq_along(ids) - 1L) %% ntask == task - 1L]
det <- arrow::open_dataset(fdet) |> dplyr::filter(root %in% ids) |>
  dplyr::select(root, x, y, z, tri_np, core3_np) |> dplyr::collect() |> data.table::as.data.table()
syn <- arrow::open_dataset(fsyn) |> dplyr::filter(pre %in% ids) |> dplyr::select(pre, post, x, y, z) |>
  dplyr::collect() |> data.table::as.data.table()
syn[, pre := as.character(pre)]
message(sprintf("obs3 %s task %d/%d: %d neurons, %s capped DCVs, %s presynapse rows", ds, task, ntask, length(ids),
                format(nrow(det), big.mark = ","), format(nrow(syn), big.mark = ",")))
dsplit <- split(seq_len(nrow(det)), det$root); ssplit <- split(seq_len(nrow(syn)), syn$pre)
SETS <- c("tri_np", "core3_np", "all")
one <- function(rid) {
  sy <- syn[ssplit[[rid]]]; Di <- det[dsplit[[rid]]]
  if (is.null(ssplit[[rid]]) || nrow(sy) < MIN_ROWS) return(data.table(id = rid, status = "few rows"))
  if (is.null(dsplit[[rid]]) || !nrow(Di)) return(data.table(id = rid, status = "no dcv"))
  p <- file.path(SWC[[ds]]$dir, sprintf(SWC[[ds]]$fmt, rid)); if (!file.exists(p)) return(data.table(id = rid, status = "no swc"))
  S <- read_swc(p); G <- geometry(S)
  rxyz <- S$xyz[S$root, ]
  keep <- G$pc$geo > PERI_UM & sqrt(colSums((t(G$pc$xyz) - rxyz)^2)) / 1000 > SOMA_EUC_UM
  kidx <- which(keep)
  if (length(kidx) < 4) return(data.table(id = rid, status = "no cable"))
  s <- f3r_tbar_sites(as.data.frame(sy), cut_nm = 200)
  s <- data.table::as.data.table(s)[, i := .I]
  med <- medoid_rows(s)
  SITES <- as.matrix(s[med$i, .(x, y, z)]); ROWS <- unique(as.matrix(sy[, .(x, y, z)]))
  rbindlist(lapply(SETS, function(st) {
    sel <- if (st == "all") rep(TRUE, nrow(Di)) else Di[[st]]
    P <- as.matrix(Di[sel, .(x, y, z)])
    M <- comp_counts(classify(P, G, S, kidx, SITES, ROWS)$site)
    data.table(id = rid, status = "ok", set = st, comp = names(COMPS), n_capped = nrow(Di), n_set = nrow(P), n = rowSums(M),
               b0 = M[, 1], b1 = M[, 2], b2 = M[, 3], b3 = M[, 4], b4 = M[, 5])
  }))
}
t0 <- Sys.time()
out <- rbindlist(lapply(seq_along(ids), function(ii) {
  if (ii %% 50 == 0) message(sprintf("  %d / %d (%.0f s)", ii, length(ids), as.numeric(Sys.time() - t0, units = "secs")))
  tryCatch(one(ids[ii]), error = function(e) { warning(ids[ii], " FAILED: ", conditionMessage(e)); data.table(id = ids[ii], status = paste("error:", conditionMessage(e))) })
}), fill = TRUE)
dir.create(outd, showWarnings = FALSE, recursive = TRUE)
fwrite(out, file.path(outd, sprintf("%s_obs3_%03d.csv.gz", ds, task)))
message(sprintf("task %d done: %d neurons, %d ok, %.0f s", task, length(ids), uniqueN(out[status == "ok"]$id), as.numeric(Sys.time() - t0, units = "secs")))
