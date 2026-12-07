#!/usr/bin/env Rscript
########################################################################
#### al_tbar_load_glom_shell.R -- own NP-DCVs in a 2-5 um shell around  ####
#### each uniglomerular-PN dendritic T-bar site (O2)                 ####
########################################################################
# For the glomerulus-fold estimator with a neighbourhood control (R/analysis/al_tbar_load_glom_estimators.R, (e)): how DCV-rich the
# PN's own cable is around a site, outside the synapse. Same NP-DCVs as the load (f3r_read_detections, triage NP-DCV call).
#   Rscript R/process/al_tbar_load_glom_shell.R --sites sites.csv.gz --out DIR      (sites: dataset, pre, tbar_id, x, y, z in nm)
#   -> DIR/al_tbar_load_glom_shell.csv.gz  dataset, tbar_id, n_2um, n_5um, capped (5 um count reached the k cap)
suppressMessages({ library(dplyr); library(arrow); library(data.table) })
source("R/process/synapse_dcv_load.R")
args <- commandArgs(trailingOnly = TRUE); .arg <- function(k) { i <- match(paste0("--", k), args); if (is.na(i)) NULL else args[i + 1] }
OUT <- .arg("out"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
s <- fread(.arg("sites"), colClasses = list(character = c("pre", "tbar_id")))
K5 <- 6000L
res <- rbindlist(lapply(c("fafb", "banc"), function(DS) {
  ss <- s[dataset == DS]; det <- as.data.table(f3r_read_detections(DS, unique(ss$pre), np = TRUE))
  rbindlist(lapply(split(ss, ss$pre), function(q) { d <- det[root == q$pre[1]]
    if (!nrow(d)) return(q[, .(dataset, tbar_id, n_2um = 0L, n_5um = 0L, capped = FALSE)])
    D <- as.matrix(d[, .(x, y, z)]); Q <- as.matrix(q[, .(x, y, z)])
    n5 <- rowSums(nabor::knn(D, Q, k = min(K5, nrow(D)), radius = 5000)$nn.idx > 0)
    n2 <- rowSums(nabor::knn(D, Q, k = min(K5, nrow(D)), radius = 2000)$nn.idx > 0)
    q[, .(dataset, tbar_id, n_2um = n2, n_5um = n5, capped = n5 >= min(K5, nrow(D)) & nrow(D) > K5)] })) }))
fwrite(res, file.path(OUT, "al_tbar_load_glom_shell.csv.gz"))
message("sites ", nrow(res), "; capped ", sum(res$capped))
