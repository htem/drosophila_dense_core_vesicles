#!/usr/bin/env Rscript
########################################################################
#### al_glom_lr_dcvsets.R -- load at every uniglomerular-PN dendritic ####
#### T-bar site from three vesicle sets: NP-DCVs, ALL DCV detections,  ####
#### and non-NP DCVs only (O2)                                        ####
########################################################################
# Asks whether the AL analysis is more stable on all DCVs than on NP-DCVs only. Same detector chain (run_final_20261107: the pinned export,
# one row per 3D detection at its largest section, f3r_read_detections(np = FALSE)), same NP call (triage, settings/np_dcv_source.csv) to split the
# sets, same T-bar sites (medoid points of R/process/al_tbar_load_load_measure.R) and the same load definition:
#   load_250 = sum over the k = 256 nearest own detections of the set of exp(-d / 250 nm); n_200 = own detections of the set
#   within 200 nm (radius search, not truncated by k); trunc = distance of the 256th.
# The np columns must reproduce the cached al_tbar_load load_250 / n_200 (checked locally after the run).
#   Rscript al_glom_lr_dcvsets.R --sites glr_sites.csv.gz --dataset fafb|banc --out DIR
#   -> DIR/al_glom_lr_dcvsets_<ds>.csv.gz  dataset, pre, tbar_id, {load,n200,trunc}_{np,all,non}
#      DIR/al_glom_lr_dcvsets_<ds>_pn.csv  per PN: n_all, n_np, n_non
suppressMessages({ library(dplyr); library(arrow); library(data.table) })
source(Sys.getenv("F3R_HELPER", "R/process/synapse_dcv_load.R"))
args <- commandArgs(trailingOnly = TRUE); .arg <- function(k, d = NULL) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
DS <- .arg("dataset"); OUT <- .arg("out", "."); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
K <- 256L; LAMBDA <- 250; R_AZ <- 200
s <- fread(.arg("sites"), colClasses = list(character = c("pre", "tbar_id")))[dataset == DS]
stopifnot(nrow(s) > 0)
det <- as.data.table(f3r_read_detections(DS, unique(s$pre), np = FALSE))
message(DS, ": ", nrow(det), " detections, ", sum(det$is_np), " NP, over ", uniqueN(det$root), " of ", uniqueN(s$pre), " PNs")
one_set <- function(D, Q) {
  if (!nrow(D)) return(list(load = rep(0, nrow(Q)), n200 = rep(0L, nrow(Q)), trunc = rep(NA_real_, nrow(Q))))
  k <- min(K, nrow(D)); nn <- nabor::knn(D, Q, k = k)
  az <- nabor::knn(D, Q, k = min(nrow(D), 2000L), radius = R_AZ)$nn.idx
  list(load = rowSums(exp(-nn$nn.dists / LAMBDA)), n200 = rowSums(az > 0), trunc = nn$nn.dists[, k]) }
res <- rbindlist(lapply(split(s, s$pre), function(q) { d <- det[root == q$pre[1]]; Q <- as.matrix(q[, .(x, y, z)])
  o <- lapply(list(np = d[is_np %in% TRUE], all = d, non = d[!(is_np %in% TRUE)]), function(x) one_set(as.matrix(x[, .(x, y, z)]), Q))
  data.table(q[, .(dataset, pre, tbar_id)], load_np = o$np$load, load_all = o$all$load, load_non = o$non$load,
             n200_np = o$np$n200, n200_all = o$all$n200, n200_non = o$non$n200,
             trunc_np = o$np$trunc, trunc_all = o$all$trunc, trunc_non = o$non$trunc) }))
pn <- det[, .(n_all = .N, n_np = sum(is_np %in% TRUE), n_non = sum(!(is_np %in% TRUE))), by = .(pre = root)]
fwrite(res, file.path(OUT, sprintf("al_glom_lr_dcvsets_%s.csv.gz", DS))); fwrite(pn, file.path(OUT, sprintf("al_glom_lr_dcvsets_%s_pn.csv", DS)))
message(DS, ": ", nrow(res), " sites; mean n200 np/all/non ", paste(round(colMeans(res[, .(n200_np, n200_all, n200_non)]), 3), collapse = " / "))
