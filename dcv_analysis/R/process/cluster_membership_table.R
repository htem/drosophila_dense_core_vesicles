########################################################################
#### Supplemental Data 4: the DCV-rich connectivity-cluster roster   ####
########################################################################
#
# Lookup table for figure 5's connectivity clusters (C7, C19, ...). One row per (dataset, cell_type):
# cluster and its approved name, neuron count, median soma DCV density (all DCVs) and median soma NP-DCV density (the
# density the DCV-rich call uses), predicted transmitter, flow,
# known peptides, and whether the type's FAFB and BANC copies share a cluster (the cross-connectome
# agreement the main text quotes). Input: data/banc/banc_dcv_connectivity_umap_joint.rds.
# Output: data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv
#
#   Rscript R/process/cluster_membership_table.R
suppressMessages({ library(dplyr) })

OUT <- "data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv"
UMAP <- "data/banc/banc_dcv_connectivity_umap_joint.rds"

main <- function() {
  if (!file.exists(UMAP)) stop("missing ", UMAP)
  source("R/startup/load_light.R", local = FALSE)
  u <- readRDS(UMAP)

  pep <- dplyr::bind_rows(
    fafb.meta %>% dplyr::transmute(dataset = "FAFB", cell_type, kp = known_peptides),
    # BANC types carry their FAFB name where they have one, as in the embedding (rule 19), so labels join on that name
    banc.dcv  %>% dplyr::transmute(dataset = "BANC", cell_type = dplyr::coalesce(as.character(fafb_cell_type), as.character(cell_type)),
                                   kp = known_peptides)) %>%
    dplyr::filter(!is.na(kp), kp != "") %>%
    dplyr::group_by(dataset, cell_type) %>%
    dplyr::summarise(known_peptides = paste(sort(unique(kp)), collapse = "; "), .groups = "drop")

  # Median soma NP-DCV density per (dataset, cell type): the density the DCV-rich call uses (data/thresholds/peptidergic_threshold.rds
  # density_col_*), beside the umap's all-DCV median. Same statistic as the census (R/process/discovery_table.R).
  th <- readRDS("data/thresholds/peptidergic_threshold.rds")
  npd <- dplyr::bind_rows(
    fafb.meta %>% dplyr::transmute(dataset = "FAFB", cell_type, d = .data[[th$density_col_fafb]]),
    # BANC types carry their FAFB name where they have one, as in the embedding (panels_dcv_connectivity_umap.R, rule 19)
    banc.dcv  %>% dplyr::transmute(dataset = "BANC", cell_type = dplyr::coalesce(as.character(fafb_cell_type), as.character(cell_type)),
                                   d = .data[[th$density_col_banc]])) %>%
    dplyr::filter(!is.na(d), d > 0) %>%
    dplyr::group_by(dataset, cell_type) %>%
    dplyr::summarise(median_soma_np_dcv_density = stats::median(d), .groups = "drop")

  # Add the approved cluster name beside the C-number (ASB 2026-08-25); `cluster` stays the key.
  ros <- u$df %>%
    dplyr::transmute(dataset, cell_type, cluster, n_neurons = n,
                     median_soma_dcv_density = dcv, top_nt = nt, flow = flw,
                     cross_connectome_matched = matched) %>%
    dplyr::left_join(npd, by = c("dataset", "cell_type")) %>%
    dplyr::relocate(median_soma_np_dcv_density, .after = median_soma_dcv_density) %>%
    dplyr::left_join(pep, by = c("dataset", "cell_type")) %>%
    dplyr::mutate(cluster_name = ifelse(is.na(cluster) | cluster == "other", NA_character_,
                                        cluster_label(as.character(cluster), with_tag = FALSE)),
                  .after = cluster) %>%
    dplyr::arrange(cluster, dataset, dplyr::desc(median_soma_dcv_density))

  dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(ros, OUT)
  tb <- ros %>% dplyr::count(cluster)
  n_miss <- sum(is.na(ros$median_soma_np_dcv_density))
  if (n_miss > 0) warning(sprintf("Supplemental Data 4: no soma NP-DCV median for %d of %d rows (type name not in the loader, or no scored neuron); left NA", n_miss, nrow(ros)))
  message(sprintf("Supplemental Data 4: %d (dataset x cell type) rows across %d clusters; largest %s (%d types)",
                  nrow(ros), dplyr::n_distinct(ros$cluster),
                  tb$cluster[which.max(tb$n)], max(tb$n)))
  message("wrote ", OUT)
  invisible(ros)
}

if (sys.nframe() == 0) main()
