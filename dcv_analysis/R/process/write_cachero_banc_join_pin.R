#!/usr/bin/env Rscript
# Writes the BANC x Cachero hemilineage join on the pinned BANC soma DCV, for machines whose atlas-directory copy predates
# the pin. python/single_cell/gene_dcv_size_control.py asserts the join's density against banc_hemilineage_soma_size.csv and
# fails on a stale copy. Uses cachero_banc_join() from panels_cachero_metric_comparison.R; only its definitions are
# evaluated, because sourcing the file whole runs a builder that needs per-cell atlas tables.
#   Rscript R/process/write_cachero_banc_join_pin.R
# To use it: copy the output to <singlecell_root>/cachero_2026_et_al/cachero_banc_hemilineage_metrics_join.csv, or
# on O2 set DCV_SINGLECELL_ROOT to a directory holding it under that name.
source("R/startup/load_light.R")
suppressMessages({ library(dplyr); library(readr) })
for (e in parse("R/figures/panels_cachero_metric_comparison.R"))
  if (identical(as.character(e[[1]]), "<-")) eval(e, globalenv())
OUT <- "data/derived/single_cell/cachero_banc_hemilineage_metrics_join_pin.csv"
m <- cachero_banc_join(20)
stopifnot(nrow(m) == 32L)
readr::write_csv(m, OUT)
message("wrote ", OUT, ": ", nrow(m), " hemilineages")
