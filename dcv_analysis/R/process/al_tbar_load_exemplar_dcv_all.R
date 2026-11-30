#!/usr/bin/env Rscript
########################################################################
#### al_tbar_load_exemplar_dcv_all.R -- every DCV detection (NP and     ####
#### non-NP) of the figure 3d exemplar PNs, FAFB (O2)                ####
########################################################################
# ASB 2026-11-09 (figure 3d): draw the PN's own NON-NP DCVs beside its NP-DCVs. Same reader, pin and cut033 / core3 flags as
# R/process/al_tbar_load_load_measure.R (f3r_read_detections; x, y, z = the group's largest section, as the NP export).
#   Rscript R/process/al_tbar_load_exemplar_dcv_all.R --ids id1,id2 --out DIR
#   -> DIR/al_tbar_load_exemplar_dcv_all_fafb.csv.gz   root, group_id, x, y, z, is_np
suppressMessages({ library(dplyr); library(arrow); library(data.table) })
source("R/process/synapse_dcv_load.R")
args <- commandArgs(trailingOnly = TRUE); .arg <- function(k) { i <- match(paste0("--", k), args); if (is.na(i)) NULL else args[i + 1] }
OUT <- .arg("out"); ids <- strsplit(.arg("ids"), ",")[[1]]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
d <- as.data.table(f3r_read_detections("fafb", ids, np = FALSE))
fwrite(d[, .(root, group_id, x, y, z, is_np)], file.path(OUT, "al_tbar_load_exemplar_dcv_all_fafb.csv.gz"))
print(d[, .(n_all = .N, n_np = sum(is_np)), by = root])
