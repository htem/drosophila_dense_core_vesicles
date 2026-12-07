#!/usr/bin/env Rscript
########################################################################
#### synapse_load_fafb_np_check.R -- reconcile two FAFB NP-DCV tables     ####
########################################################################
# Synapse-load audit. f3r_read_detections("fafb") (the pinned export reduced to one row per group_id + the
# cut033 flags) gives 7-11% FEWER NP-DCVs per AL neuron than the figure-3 run's NP table
# ($DCV_SSL_DATA1/fig3_np_rebuild/run_final_20261107/np/fafb_783_cell_dcv_v2_detections.parquet, which
# np_dcv_count_cable_per_neuron.csv.gz counts), while the BANC counts agree exactly over neurons with a reference count (class totals ratio 1.000; synapse_load_audit_banc_neurons.csv).
# Which detections differ? (Answer: the run used the fafbcellcore3 flags, not fafbcellv2; with core3 FAFB agrees exactly.)
# O2 only.   Rscript R/analysis/synapse_load_fafb_np_check.R --out DIR
# Writes DIR/synapse_load_fafb_np_check.csv (one row of counts) and prints it.
# A check of the core3 call: it pins DCV_NP_SOURCE=core3 so the loader and the run table are that call.
Sys.setenv(DCV_NP_SOURCE = "core3")
source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
suppressMessages({ library(dplyr); library(arrow) })
source("R/process/synapse_dcv_load.R")
args <- commandArgs(trailingOnly = TRUE); OUT <- if (length(args) >= 2) args[2] else "."
RUN_NP <- np_dcv_table("fafb")   # core3: run_final_20261107/np
p <- f3r_paths("fafb")
meta <- arrow::read_feather(p$meta, as_data_frame = FALSE) %>%
  dplyr::transmute(id = as.character(fafb_783_id), cell_class) %>% dplyr::collect()
ids <- meta$id[meta$cell_class %in% "antennal_lobe_projection_neuron"]
run <- arrow::open_dataset(RUN_NP) %>% dplyr::filter(root_783 %in% ids) %>%
  dplyr::transmute(root = root_783, group_id = as.character(group_id), x = as.numeric(x), y = as.numeric(y), z = as.numeric(z)) %>%
  dplyr::collect() %>% as.data.frame()
mine <- f3r_read_detections("fafb", ids, np = FALSE)
src_all <- file.path(dirname(dirname(RUN_NP)), "wt/data/fafb/fafb_783_cell_dcv_v2_detections.parquet")
whole <- arrow::open_dataset(RUN_NP) %>% dplyr::summarise(n = dplyr::n(), n_gid = dplyr::n_distinct(group_id)) %>% dplyr::collect()
key <- function(d) paste(d$group_id, d$root)
r <- data.frame(
  run_rows_pn = nrow(run), run_unique_gid_pn = dplyr::n_distinct(run$group_id),
  mine_all_pn = nrow(mine), mine_np_pn = sum(mine$is_np),
  run_gid_in_mine = sum(unique(run$group_id) %in% mine$group_id),
  run_gid_in_mine_np = sum(unique(run$group_id) %in% mine$group_id[mine$is_np]),
  run_gid_in_mine_not_np = sum(unique(run$group_id) %in% mine$group_id[!mine$is_np]),
  mine_np_not_in_run = sum(!(mine$group_id[mine$is_np] %in% run$group_id)),
  same_root_share = mean(run$root == mine$root[match(run$group_id, mine$group_id)], na.rm = TRUE),
  same_xyz_share = mean(run$x == mine$x[match(run$group_id, mine$group_id)] & run$y == mine$y[match(run$group_id, mine$group_id)], na.rm = TRUE),
  run_table_rows = whole$n, run_table_unique_gid = whole$n_gid,
  run_source = if (file.exists(src_all)) normalizePath(src_all) else NA_character_)
if (file.exists(src_all)) {
  s <- arrow::open_dataset(src_all) %>% dplyr::summarise(n = dplyr::n(), n_gid = dplyr::n_distinct(group_id)) %>% dplyr::collect()
  r$source_rows <- s$n; r$source_unique_gid <- s$n_gid
}
utils::write.csv(r, file.path(OUT, "synapse_load_fafb_np_check.csv"), row.names = FALSE)
print(t(r))
