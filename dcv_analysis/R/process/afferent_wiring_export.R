###########################################################################
####  Neuron tables for the afferent-wiring analysis (Figure 6)        ####
###########################################################################
# Writes one neuron table per connectome for python/connectivity/afferent_connectivity.py, which does the
# edge-list joins (13.5M BANC edges are faster in pandas). Everything the analysis needs that only
# the R loaders construct -- the NP-only soma DCV density (np_carveout) and the v888 id frame -- is
# taken from them here, so the Python step reads no DCV table of its own.
#
#   /Library/Frameworks/R.framework/Resources/bin/Rscript R/process/afferent_wiring_export.R
# Outputs: data/banc/afferent_wiring_neurons_banc.parquet, data/fafb/afferent_wiring_neurons_fafb.parquet
# Ids are written as CHARACTER (64-bit ids read as double collide).
suppressMessages(source("R/startup/load_light.R"))
suppressMessages(source("R/figures/panels_peptidergic_classes.R"))   # .sensory_function()

# ---- BANC: annotations (v888 root_id) + NP-only soma DCV density ---------------------------------
b <- banc.meta.all %>%
  dplyr::transmute(id = as.character(root_id), cell_type, super_class, flow, cell_class,
                   cell_function, body_part_sensory, nerve, region,
                   fafb_cell_type = as.character(fafb_cell_type)) %>%
  dplyr::filter(!is.na(id), id != "") %>% dplyr::distinct(id, .keep_all = TRUE)
# soma_dcv = soma NP-DCV density, the metric the partner DCV-rich cut is fitted on; soma_dcv_all = all-DCV
.rb <- dcv_rich_cut("banc"); .rf <- dcv_rich_cut("fafb")
bd <- banc.dcv %>%
  dplyr::transmute(id = as.character(banc_888_id), soma_dcv = .data[[.rb$col]], soma_dcv_all = banc_soma_dcv_density) %>%
  dplyr::filter(!is.na(id)) %>% dplyr::distinct(id, .keep_all = TRUE)
b <- b %>% dplyr::left_join(bd, by = "id")
message(sprintf("BANC: %d neurons, %d with NP soma DCV density", nrow(b), sum(!is.na(b$soma_dcv))))
arrow::write_parquet(b, "data/banc/afferent_wiring_neurons_banc.parquet")

# ---- FAFB: annotations (root_783) + NP-only soma DCV density -------------------------------------
f <- fafb.meta %>%
  dplyr::transmute(id = as.character(root_783), cell_type, super_class, flow, cell_class,
                   nerve = if ("nerve" %in% names(fafb.meta)) nerve else NA_character_,
                   fafb_function = .sensory_function(cell_class),
                   soma_dcv = as.numeric(.data[[.rf$col]]), soma_dcv_all = as.numeric(soma_dcv_density)) %>%
  dplyr::filter(!is.na(id), id != "") %>% dplyr::distinct(id, .keep_all = TRUE)
message(sprintf("FAFB: %d neurons, %d with NP soma DCV density", nrow(f), sum(!is.na(f$soma_dcv))))
arrow::write_parquet(f, "data/fafb/afferent_wiring_neurons_fafb.parquet")

# ---- the afferent DCV measure: type medians from the threshold RDS (single source) ---------------
for (ds in c("banc", "fafb")) {
  t <- cell_dcv_sensory_threshold(ds)
  st <- t$sensory_types %>% dplyr::mutate(threshold = t$threshold, metric = t$metric)
  readr::write_csv(st, sprintf("data/derived/connectivity/afferent_wiring_sensory_types_%s.csv", ds))
  writeLines(t$sensory_ids, sprintf("data/derived/connectivity/afferent_wiring_sensory_ids_%s.txt", ds))
  if (!is.null(t$dropped_sensory_ids))
    writeLines(t$dropped_sensory_ids, sprintf("data/derived/connectivity/afferent_wiring_dropped_ids_%s.txt", ds))
}
# ---- the partner (soma) DCV-rich cut, per convention: BANC = banc_threshold, FAFB = threshold ------
tp <- readRDS("data/thresholds/peptidergic_threshold.rds")
readr::write_csv(data.frame(dataset = c("banc", "fafb"), soma_threshold = c(tp$banc_threshold, tp$threshold),
                            density_col = c(dcv_rich_density_col("banc", tp), dcv_rich_density_col("fafb", tp))),
                 "data/thresholds/afferent_wiring_soma_thresholds.csv")
cat("done\n")
