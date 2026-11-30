########################################################################
#### FAFB-side characterisation of the joint connectivity clusters     ####
########################################################################
#
# Cross-dataset check behind the C7/C20 claim (figure 5). For each joint-embedding cluster, the FAFB
# members' known-peptide fraction (any known_peptides annotation, as in the BANC panel) and the
# fraction of their outgoing edges (>= 5 synapses) that stay in the cluster, from FAFB's own edgelist.
# Input: data/banc/banc_dcv_connectivity_umap_joint.rds. Output: data/derived/clusters/fafb_joint_cluster_characterisation.csv
#
#   Rscript R/process/fafb_joint_cluster_characterisation.R
suppressMessages({ library(dplyr) })

OUT <- "data/derived/clusters/fafb_joint_cluster_characterisation.csv"

main <- function() {
  source("R/startup/load_light.R", local = FALSE)
  u <- readRDS("data/banc/banc_dcv_connectivity_umap_joint.rds")
  clf <- u$df %>% dplyr::filter(dataset == "FAFB", cluster != "other") %>%
    dplyr::transmute(ct = cell_type, cluster = as.character(cluster))
  mem <- fafb.meta %>% dplyr::mutate(id = as.character(root_783)) %>%
    dplyr::filter(!is.na(cell_type), cell_type != "") %>%
    dplyr::inner_join(clf, by = c("cell_type" = "ct")) %>%
    dplyr::distinct(id, .keep_all = TRUE)
  message(nrow(mem), " FAFB neurons across ", dplyr::n_distinct(mem$cluster), " clusters")

  # Edges from cluster members; ct2 is the post-synaptic neuron's cluster (NA if outside all).
  key <- mem %>% dplyr::select(id, cluster)
  el <- fafb.edgelist %>% dplyr::filter(count >= 5) %>%
    dplyr::transmute(pre = as.character(pre), post = as.character(post)) %>%
    dplyr::inner_join(key, by = c("pre" = "id")) %>% dplyr::rename(cp = cluster) %>%
    dplyr::left_join(key, by = c("post" = "id")) %>% dplyr::rename(ct2 = cluster)
  inter <- el %>% dplyr::group_by(cluster = cp) %>%
    dplyr::summarise(interconn = 100 * mean(!is.na(ct2) & ct2 == cp), .groups = "drop")
  pep <- mem %>% dplyr::group_by(cluster) %>%
    dplyr::summarise(n = dplyr::n(),
                     pep = 100 * mean(!is.na(known_peptides) & known_peptides != ""),
                     .groups = "drop")
  f <- dplyr::inner_join(pep, inter, by = "cluster")
  readr::write_csv(f, OUT)
  message("wrote ", OUT)
}

if (sys.nframe() == 0) main()
