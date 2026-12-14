# Why are labelled BANC sensory neurons missing from the influence graph, and how DCV-laden are the CB0991 aorta
# neurons?
# MISSING SEEDS. data/banc/banc_influence_calculator.rds is built from banc_888_edgelist_simple_v3 at count >= 5. A
# labelled neuron can be absent for two reasons, told apart here:
#   no_edge_v888      its v888 id has no edge at all in the edgelist (any count) -- in v888 it is a fragment;
#   below_count_5     it has edges, but none of >= 5 synapses, so the calculator's threshold drops it.
# An id mismatch would show as a v888 id missing from the v888 tables too; it is checked (metrics, axonal DCV table).
# AORTA DCV. Axonal whole-cell detections per um^3 of axon (data/banc/banc_888_axonal_dcv_density.csv, the measure of
# the afferent cut, data/thresholds/cell_dcv_threshold_banc.rds) and the soma density score (banc_888_soma_dcv_density_scores_v2,
# the measure of the BANC reference cut, data/thresholds/peptidergic_threshold.rds$banc_threshold).
#   Rscript R/process/sensory_seed_audit.R
#   -> data/derived/influence/sensory_seed_coverage_audit.csv (one row per labelled sensory neuron not in the graph, with the reason)
#      data/derived/influence/aorta_seed_audit.csv            (the five CB0991 neurons: graph status, edges, DCV measures, percentiles)
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr); library(arrow) })

main <- function() {
  ann <- arrow::read_feather("data/banc/banc_888_annotations_cache.feather") %>% dplyr::mutate(root_id = as.character(.data$root_id),
                                                                                           root_id_live = as.character(.data$root_id_live))
  ids <- as.character(readRDS(pinned_input("data/banc/banc_influence_calculator.rds"))$index_to_id)
  el <- arrow::read_feather(pinned_input("data/banc/banc_888_edgelist_simple_v3.feather"), col_select = c("pre", "post", "count")) %>%
    dplyr::mutate(pre = as.character(.data$pre), post = as.character(.data$post))
  mx <- dplyr::bind_rows(el %>% dplyr::select(id = "pre", count = "count"), el %>% dplyr::select(id = "post", count = "count")) %>%
    dplyr::group_by(.data$id) %>% dplyr::summarise(max_edge = max(.data$count), n_edges = dplyr::n(), .groups = "drop")
  met <- arrow::read_feather("data/banc/banc_888_metrics.feather", col_select = c("banc_888_id", "l2_cable_length_um",
                                                                                 "input_connections", "output_connections")) %>%
    dplyr::transmute(root_id = as.character(.data$banc_888_id), v888_cable_um = .data$l2_cable_length_um,
                     v888_in = .data$input_connections, v888_out = .data$output_connections)
  reg <- utils::read.csv("data/reference/sensory_body_region.csv", stringsAsFactors = FALSE) %>% dplyr::rename(body_region = "region")
  lab <- ann %>% dplyr::filter(grepl("sensory", .data$super_class), !is.na(.data$cell_function), .data$cell_function != "",
                               .data$cell_function != "unknown_sensory") %>%
    dplyr::inner_join(reg, by = "body_part_sensory") %>% dplyr::distinct(.data$root_id, .keep_all = TRUE) %>%
    dplyr::left_join(mx, by = c(root_id = "id")) %>% dplyr::left_join(met, by = "root_id") %>%
    dplyr::mutate(in_graph = .data$root_id %in% ids,
                  in_v888_metrics = !is.na(.data$v888_cable_um),
                  reason = dplyr::case_when(.data$in_graph ~ "in_graph",
                                            !.data$in_v888_metrics ~ "id_not_in_v888_tables",
                                            is.na(.data$max_edge) ~ "no_edge_v888",
                                            TRUE ~ "below_count_5"),
                  channel = paste0(.data$cell_function, " | ", .data$body_region, " | ", ifelse(.data$internal, "internal", "external")))
  miss <- lab %>% dplyr::filter(!.data$in_graph)
  utils::write.csv(miss %>% dplyr::select("root_id", "root_id_live", "cell_type", "channel", "reason", "n_edges", "max_edge",
                                          "v888_cable_um", "v888_in", "v888_out", "proofread", "status"),
                   "data/derived/influence/sensory_seed_coverage_audit.csv", row.names = FALSE)
  message("missing labelled sensory neurons by reason: ", paste(names(table(miss$reason)), table(miss$reason), sep = " ", collapse = "; "))

  # ---- aorta ----
  ax <- utils::read.csv("data/banc/banc_888_axonal_dcv_density.csv", colClasses = c(id = "character")) %>%
    dplyr::filter(.data$super_class == "sensory")
  thr_ax <- readRDS("data/thresholds/cell_dcv_threshold_banc.rds"); st <- thr_ax$sensory_types
  # 64-bit ids cast to text INSIDE arrow (read as double they collide)
  so <- arrow::read_parquet("data/banc/banc_888_soma_dcv_density_scores_v2.parquet", as_data_frame = FALSE) %>%
    dplyr::mutate(root_id = cast(.data$banc_888_id, arrow::utf8())) %>% dplyr::collect()
  so_all <- so %>% dplyr::filter(!is.na(.data$dcv_density_score))
  # The BANC cut is on soma NP-DCV density; this audit row is all-DCV, so it is compared with the kept all-DCV cut.
  thr_soma <- readRDS("data/thresholds/peptidergic_threshold.rds")$all_dcv_threshold_banc
  if (is.null(thr_soma)) stop("sensory_seed_audit: no all_dcv_threshold_banc in the threshold RDS.")
  ao <- lab %>% dplyr::filter(.data$cell_type == "CB0991") %>%
    dplyr::select("root_id", "cell_type", "side", "nerve", "in_graph", "reason", "n_edges", "max_edge", "v888_cable_um", "v888_in", "v888_out") %>%
    dplyr::left_join(ax %>% dplyr::select(root_id = "id", "n_dcv_total", "n_dcv_axon", "n_dcv_soma", "axon_um3", "dcv_per_um3_axon"), by = "root_id") %>%
    dplyr::left_join(so %>% dplyr::select("root_id", soma_dcv_density_score = "dcv_density_score", soma_dcv_2d_per_um3 = "dcv_2d_per_um3",
                                          "soma_vol_um3"), by = "root_id") %>%
    dplyr::mutate(axonal_cut = thr_ax$threshold, axonal_rich = .data$dcv_per_um3_axon > thr_ax$threshold,
                  axonal_pct_of_sensory_neurons = 100 * vapply(.data$dcv_per_um3_axon, function(v) mean(ax$dcv_per_um3_axon <= v, na.rm = TRUE), 0),
                  n_dcv_total_pct_of_sensory_neurons = 100 * vapply(.data$n_dcv_total, function(v) mean(ax$n_dcv_total <= v, na.rm = TRUE), 0),
                  soma_cut = thr_soma, soma_rich = .data$soma_dcv_density_score > thr_soma,
                  soma_pct_of_all_scored = 100 * vapply(.data$soma_dcv_density_score, function(v) if (is.na(v)) NA_real_ else
                    mean(so_all$dcv_density_score <= v), 0))
  ty <- st[st$cell_type == "CB0991", ]
  ao$type_median_axonal <- ty$f; ao$type_rank_of_sensory_types <- sum(st$f >= ty$f); ao$n_sensory_types <- nrow(st)
  utils::write.csv(ao, "data/derived/influence/aorta_seed_audit.csv", row.names = FALSE)
  message(sprintf("CB0991: type median %.2f per um3 axon (cut %.2f), rank %d of %d sensory types", ty$f, thr_ax$threshold,
                  ao$type_rank_of_sensory_types[1], nrow(st)))
}

if (!interactive()) main()
