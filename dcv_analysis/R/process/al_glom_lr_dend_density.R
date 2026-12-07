#!/usr/bin/env Rscript
########################################################################
#### al_glom_lr_dend_density.R -- dendritic NP-DCV density of every ####
#### uniglomerular AL PN, per um of cable and per um^3 (O2)          ####
########################################################################
# Unnormalised: asks whether the glomerular specificity follows how DCV-rich PN dendrites are. For each PN in the sites file:
#   dendrite  SWC edges whose child node carries label 3 (FAFB run_final_20261107 swc_cache, BANC banc_888 split SWC; as
#             R/process/al_glom_lr_calibre.R, radii <= 1 nm imputed from the nearest node with a radius).
#   cable     sum of edge lengths (um); volume = truncated cones pi L (r1^2 + r1 r2 + r2^2) / 3 (um^3).
#   NP-DCVs   f3r_read_detections(np = TRUE) (pinned export, triage NP-DCV call), each assigned to its nearest SWC node; a DCV is
#             dendritic when that node is label 3 and the DCV lies <= 2 um from it (d_cap; farther = off-skeleton, not counted).
#   Rscript al_glom_lr_dend_density.R --sites glr_sites.csv.gz --dataset fafb|banc --out DIR
#   -> DIR/al_glom_lr_dend_density_<ds>.csv  dataset, pre, cable_um, vol_um3, dend_cable_um, dend_vol_um3, n_np, n_np_dend,
#      n_np_offskel, dens_um = n_np_dend / dend_cable_um, dens_um3 = n_np_dend / dend_vol_um3, status
source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
suppressMessages({ library(dplyr); library(arrow); library(data.table) })
source(Sys.getenv("F3R_HELPER", "R/process/synapse_dcv_load.R"))
args <- commandArgs(trailingOnly = TRUE); .arg <- function(k, d = NULL) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
DS <- .arg("dataset"); OUT <- .arg("out", "."); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
D1 <- dcv_o2_root()
SWC_DIR <- list(fafb = Sys.getenv("F3R_FAFB_SWC", file.path(D1, "fig3_np_rebuild", "run_final_20261107", "wt", "data", "fafb", "swc_cache")),
                banc = dcv_connectome_path("banc/banc_888/banc_banc_space_split_swc"))
SWC_FMT <- c(fafb = "%s.swc", banc = "%s_split.swc"); D_CAP <- 2000
ids <- unique(fread(.arg("sites"), colClasses = list(character = c("pre", "tbar_id")))[dataset == DS, pre])
det <- as.data.table(f3r_read_detections(DS, ids, np = TRUE))
read_swc <- function(path) {
  l <- readLines(path, warn = FALSE); l <- l[!grepl("^\\s*#", l) & nzchar(trimws(l))]
  w <- fread(text = l, header = FALSE)[, 1:7]; setnames(w, c("node", "lab", "x", "y", "z", "r", "par")); w <- swc_prune_table(w)
  pi_ <- match(w$par, w$node); xyz <- as.matrix(w[, .(x, y, z)]); rad <- as.numeric(w$r); miss <- !is.finite(rad) | rad <= 1
  if (all(miss)) stop("no SWC radius on any node")
  if (any(miss)) rad[miss] <- rad[!miss][as.integer(nabor::knn(xyz[!miss, , drop = FALSE], xyz[miss, , drop = FALSE], k = 1)$nn.idx[, 1])]
  list(lab = as.integer(w$lab), xyz = xyz, rad = rad, pi = pi_) }
res <- rbindlist(lapply(ids, function(id) {
  f <- file.path(SWC_DIR[[DS]], sprintf(SWC_FMT[[DS]], id))
  if (!file.exists(f)) { warning("no SWC for ", id); return(data.table(dataset = DS, pre = id, status = "no_swc")) }
  S <- tryCatch(read_swc(f), error = function(e) NULL)
  if (is.null(S)) { warning("unreadable SWC ", id); return(data.table(dataset = DS, pre = id, status = "bad_swc")) }
  ch <- which(!is.na(S$pi)); a <- S$xyz[ch, , drop = FALSE]; b <- S$xyz[S$pi[ch], , drop = FALSE]
  L <- sqrt(rowSums((a - b)^2)) / 1000; r1 <- S$rad[ch] / 1000; r2 <- S$rad[S$pi[ch]] / 1000
  V <- pi * L * (r1^2 + r1 * r2 + r2^2) / 3; dend <- S$lab[ch] == 3L
  d <- det[root == id]; nd <- if (nrow(d)) nabor::knn(S$xyz, as.matrix(d[, .(x, y, z)]), k = 1) else NULL
  lab_d <- if (nrow(d)) S$lab[as.integer(nd$nn.idx[, 1])] else integer(0); dd <- if (nrow(d)) nd$nn.dists[, 1] else numeric(0)
  n_dend <- sum(lab_d == 3L & dd <= D_CAP)
  data.table(dataset = DS, pre = id, cable_um = sum(L), vol_um3 = sum(V), dend_cable_um = sum(L[dend]), dend_vol_um3 = sum(V[dend]),
             n_np = nrow(d), n_np_dend = n_dend, n_np_offskel = sum(dd > D_CAP),
             dens_um = n_dend / sum(L[dend]), dens_um3 = n_dend / sum(V[dend]), status = "ok") }), fill = TRUE)
fwrite(res, file.path(OUT, sprintf("al_glom_lr_dend_density_%s.csv", DS)))
message(DS, ": ", sum(res$status == "ok"), "/", nrow(res), " PNs; median dendritic NP-DCVs per um ", round(median(res$dens_um, na.rm = TRUE), 3),
        ", per um^3 ", round(median(res$dens_um3, na.rm = TRUE), 3))
