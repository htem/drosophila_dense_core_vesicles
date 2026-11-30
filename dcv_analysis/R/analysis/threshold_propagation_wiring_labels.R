#### Threshold propagation (a), step 1 of 3: DCV-rich labels of the Figure 4a neurons at each threshold ####
# For every BANC intrinsic, DCV-scored neuron in Figure 4a's set (data/derived/dcv_appearance/banc_intrinsic_dcv_brackets.csv),
# its own soma DCV density, its cell type and that type's MEDIAN density (the paper's DCV-rich unit: scored
# neurons, density > 0, all BANC neurons of the type, as R/text/numbers.R ct_rich_frac). The cuts themselves are
# applied in step 2 (python/influence/threshold_propagation_wiring.py) from data/derived/influence/threshold_propagation_scenarios.csv.
#   Rscript R/analysis/threshold_propagation_wiring_labels.R  -> data/derived/influence/threshold_propagation_wiring_labels.csv
suppressMessages({ source("R/startup/load_light.R"); library(dplyr) })
src <- if (exists("banc.dcv.all")) banc.dcv.all else banc.dcv
br <- readr::read_csv("data/derived/dcv_appearance/banc_intrinsic_dcv_brackets.csv", col_types = readr::cols(.default = "c"))
rg <- readr::read_csv("data/derived/dcv_appearance/banc_intrinsic_dcv_regions.csv", col_types = readr::cols(.default = "c"))
tm <- banc.dcv %>% dplyr::filter(!is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0, !is.na(cell_type), cell_type != "") %>%
  dplyr::group_by(cell_type) %>% dplyr::summarise(type_median = stats::median(banc_soma_dcv_density), .groups = "drop")
nn <- src %>% dplyr::transmute(root_id = as.character(banc_root_id), cell_type, density = banc_soma_dcv_density) %>%
  dplyr::filter(!is.na(root_id), root_id != "") %>% dplyr::distinct(root_id, .keep_all = TRUE)
out <- br %>% dplyr::left_join(rg, by = "root_id") %>% dplyr::left_join(nn, by = "root_id") %>%
  dplyr::left_join(tm, by = "cell_type")
message(sprintf("%d bracketed neurons; %d with a density; %d with a typed median", nrow(out),
                sum(!is.na(out$density)), sum(!is.na(out$type_median))))
stopifnot(sum(!is.na(out$density)) > 0.99 * nrow(out))
readr::write_csv(out, "data/derived/influence/threshold_propagation_wiring_labels.csv")
