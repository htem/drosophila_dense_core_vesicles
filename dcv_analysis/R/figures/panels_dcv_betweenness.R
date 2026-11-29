########################################################################
#### Betweenness centrality of DCV-rich neurons                       ####
########################################################################
# Betweenness centrality of every neuron in the directed count>=5 graph (BANC-Project
# convention), with a path-length cutoff (exact Brandes on ~150k nodes is intractable;
# bounded-distance betweenness approximates it). Writes the per-node table, which
# panels_cluster_characterisation.R and python/vignettes/cluster_context_table.py (removed in aeac5733bf) read.
# The four betweenness panels this file drew (rich vs poor, by GT peptide, by influence
# cluster, vs density) were on no page and were retired on 2026-10-24.
# Method follows BANC-Project panels_betweenness_layers.R (Brandes, directed, count>=5).
#
#   source("R/startup/load_light.R"); source("R/figures/panels_dcv_betweenness.R")
#   compute_betweenness("banc")   # or "fafb"

suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(scales); library(arrow) })

BETW_MIN_COUNT <- 5     # strong-edge filter (BANC-Project convention)
BETW_CUTOFF    <- 4     # max path length for bounded-distance betweenness

# per-dataset settings: inputs, id columns, colour and label
.betw_cfg <- function(dataset) {
  if (dataset == "banc") list(
    el = "data/banc/banc_888_edgelist_simple_v3.feather",
    cache = "data/banc/banc_888_betweenness_cutoff4.csv",
    meta = quote(banc.dcv), id_col = "banc_root_id", dens = "banc_soma_dcv_density",
    thr_field = "banc_threshold", label = "BANC", col = "banc")
  else list(
    el = "data/fafb/fafb_783_simple_edgelist.feather",
    cache = "data/fafb/fafb_783_betweenness_cutoff4.csv",
    meta = quote(fafb.meta), id_col = "root_783", dens = "soma_dcv_density",
    thr_field = "threshold", label = "FAFB", col = "fafb")
}

# Compute (and cache) bounded-distance Brandes betweenness for one dataset's count>=5 graph.
compute_betweenness <- function(dataset, force = FALSE) {
  cfg <- .betw_cfg(dataset)
  if (!force && file.exists(cfg$cache)) {
    message("Using cached ", cfg$cache)
    return(readr::read_csv(cfg$cache, col_types = readr::cols(id = "c", .default = readr::col_guess())))
  }
  message("Reading edgelist ", cfg$el, " (count>=", BETW_MIN_COUNT, ") ...")
  el <- arrow::open_dataset(cfg$el, format = "feather") %>%
    dplyr::filter(count >= BETW_MIN_COUNT) %>% dplyr::select(pre, post) %>% dplyr::collect() %>%
    dplyr::mutate(pre = as.character(pre), post = as.character(post))
  g <- igraph::graph_from_data_frame(el, directed = TRUE)
  message(sprintf("graph: %d nodes, %d edges. Betweenness (directed, cutoff=%d) ...",
                  igraph::vcount(g), igraph::ecount(g), BETW_CUTOFF))
  bt <- igraph::betweenness(g, directed = TRUE, cutoff = BETW_CUTOFF)
  out <- data.frame(id = igraph::V(g)$name, betweenness = as.numeric(bt))
  dir.create(dirname(cfg$cache), showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(out, cfg$cache)
  message("wrote ", cfg$cache, " (", nrow(out), " nodes)")
  out
}

