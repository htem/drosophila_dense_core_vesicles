#!/usr/bin/env Rscript
########################################################################
#### al_pn_load_rn_az_counts.R -- own DCVs within 150 / 200 / 300 nm of   ####
#### every AL PN dendritic T-bar, for NP-DCVs, all DCVs and non-NP    ####
#### DCVs (O2; figure 3p robustness forest)                          ####
########################################################################
# A robustness panel for the AL result in 3o (PN T-bars onto receptor neurons more often have an NP-DCV within
# 0.2 um). Same detector chain and flags as figure 3
# (f3r_read_detections(np = FALSE): pinned export, one row per 3D detection at its largest section, triage NP-DCV call), same T-bar
# sites (medoid points of R/process/al_tbar_load_load_measure.R; every AL PN >= 30 AL rows, dendritic sites with an identified partner).
#   Rscript al_pn_load_rn_az_counts.R --sites azr_sites.csv.gz --dataset fafb|banc --out DIR
#   -> DIR/al_pn_load_rn_az_counts_<ds>.csv.gz  dataset, pre, tbar_id, n{150,200,300}_{np,all,non}  (radius counts, not truncated)
suppressMessages({ library(dplyr); library(arrow); library(data.table) })
source(Sys.getenv("F3R_HELPER", "R/process/synapse_dcv_load.R"))
args <- commandArgs(trailingOnly = TRUE); .arg <- function(k, d = NULL) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
DS <- .arg("dataset"); OUT <- .arg("out", "."); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
R <- c(150, 200, 300); KMAX <- 2000L
s <- fread(.arg("sites"), colClasses = list(character = c("pre", "tbar_id")))[dataset == DS]; stopifnot(nrow(s) > 0)
det <- as.data.table(f3r_read_detections(DS, unique(s$pre), np = FALSE))
message(DS, ": ", nrow(det), " detections, ", sum(det$is_np), " NP, ", uniqueN(det$root), " of ", uniqueN(s$pre), " PNs")
cnt <- function(D, Q, r) if (!nrow(D)) rep(0L, nrow(Q)) else rowSums(nabor::knn(D, Q, k = min(nrow(D), KMAX), radius = r)$nn.idx > 0)
res <- rbindlist(lapply(split(s, s$pre), function(q) { d <- det[root == q$pre[1]]; Q <- as.matrix(q[, .(x, y, z)])
  sets <- list(np = d[is_np %in% TRUE], all = d, non = d[!(is_np %in% TRUE)])
  out <- q[, .(dataset, pre, tbar_id)]
  for (nm in names(sets)) { D <- as.matrix(sets[[nm]][, .(x, y, z)]); for (r in R) out[, paste0("n", r, "_", nm) := cnt(D, Q, r)] }
  out }))
fwrite(res, file.path(OUT, sprintf("al_pn_load_rn_az_counts_%s.csv.gz", DS)))
message(DS, ": ", nrow(res), " sites; occupancy <= 200 nm np/all/non ", paste(round(colMeans(res[, .(n200_np > 0, n200_all > 0, n200_non > 0)]), 3), collapse = " / "))
