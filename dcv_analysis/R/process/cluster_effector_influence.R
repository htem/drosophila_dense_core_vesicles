########################################################################
#### Influence FROM the DCV-rich clusters ONTO effectors               ####
########################################################################
# Influence of each BANC connectivity cluster (seeds) onto effector neurons (targets), for the
# cluster-to-effector influence panel. Effectors are BANC's own annotation: flow == efferent, or
# super_class motor / visceral_circulatory (the rule peptidergic_classes.R uses).
# SEEDS ARE THE NON-EFFERENT MEMBERS: an efferent neuron's axon leaves the dataset, so
# its own presynapses are incomplete and influence seeded from it is not measured. Efferents stay as TARGETS (effectors).
# Inputs : data/banc/banc_888_edgelist_simple_v3.feather, data/banc/banc_dcv_connectivity_umap_joint.rds,
#          banc.dcv; the cached calculator data/banc/banc_influence_calculator.rds (built if absent).
# Output : data/banc/banc_cluster_to_effector_influence.rds (cached; delete to rebuild)
#
#   Rscript R/process/cluster_effector_influence.R
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr); library(arrow) })

EL    <- "data/banc/banc_888_edgelist_simple_v3.feather"
UMAP  <- "data/banc/banc_dcv_connectivity_umap_joint.rds"
OUT   <- "data/banc/banc_cluster_to_effector_influence.rds"
CALC  <- "data/banc/banc_influence_calculator.rds"
MIN_COUNT <- 5     # strong-edge filter, the BANC-Project convention used elsewhere here
MIN_SEEDS <- 5     # a cluster needs this many neurons in the graph to be a usable seed set

# Build (or load) the cluster -> effector influence table and cache it to OUT.
main <- function() {
  if (file.exists(OUT)) { message("Using cached ", OUT); return(invisible(readRDS(OUT))) }
  for (p in c(EL, UMAP)) if (!file.exists(p)) stop("missing ", p)
  source("R/startup/load_light.R", local = FALSE)

  u <- readRDS(UMAP)
  cl <- u$df %>% dplyr::filter(dataset == "BANC", cluster != "other") %>%
    dplyr::transmute(ct = cell_type, cluster = as.character(cluster))

  b <- banc.dcv %>%
    dplyr::mutate(id = as.character(banc_root_id),
                  ct = dplyr::coalesce(as.character(fafb_cell_type), as.character(cell_type))) %>%
    dplyr::filter(!is.na(id), id != "")
  if (!"flow" %in% names(b)) stop("cluster effector influence: banc.dcv has no `flow` -- cannot drop efferent seeds.")
  all_members <- b %>% dplyr::inner_join(cl, by = "ct") %>% dplyr::distinct(id, .keep_all = TRUE)
  seeds <- all_members %>% dplyr::filter(!flow %in% "efferent")
  n_eff <- all_members %>% dplyr::filter(flow %in% "efferent") %>% dplyr::count(cluster, name = "n_efferent_dropped")
  message(sprintf("efferent members left out of the seeds (their own presynapses are incomplete): %s of %s, in %d clusters (%s)",
                  format(sum(n_eff$n_efferent_dropped), big.mark = ","), format(nrow(all_members), big.mark = ","),
                  nrow(n_eff), paste(sprintf("%s %d", n_eff$cluster, n_eff$n_efferent_dropped), collapse = ", ")))
  eff <- b %>% dplyr::filter(flow %in% "efferent" |
                             super_class %in% c("motor", "visceral_circulatory",
                                                "ascending_visceral_circulatory"))
  message(sprintf("%s cluster neurons across %d clusters; %s effector targets",
                  format(nrow(seeds), big.mark = ","), dplyr::n_distinct(seeds$cluster),
                  format(nrow(eff), big.mark = ",")))

  el <- arrow::open_dataset(pinned_input(EL), format = "feather") %>%
    dplyr::filter(count >= MIN_COUNT) %>% dplyr::select(pre, post, count) %>%
    dplyr::collect() %>%
    dplyr::mutate(pre = as.character(pre), post = as.character(post))
  # `norm` = input-normalised weight (edge count / postsynaptic neuron's total input), so a large
  # neuron does not dominate by size alone.
  el <- el %>% dplyr::group_by(post) %>%
    dplyr::mutate(norm = count / sum(count)) %>% dplyr::ungroup()
  message(sprintf("graph: %s edges at count >= %d", format(nrow(el), big.mark = ","), MIN_COUNT))

  # Reuse the cached calculator if present (building it is the slow step).
  if (file.exists(CALC)) {
    message("Loading the cached influence calculator from ", CALC)
    calc <- readRDS(pinned_input(CALC))
  } else {
  message("Building the influence calculator -- this is the ~55 min eigendecomposition ...")
  # Edgelist is already filtered at MIN_COUNT, so count_thresh matches. `meta` is required when
  # sqlite = FALSE and must carry `root_id`; neurotransmitter matters only for signed = TRUE.
  meta <- b %>% dplyr::transmute(root_id = id, id = id,
                                 cell_type = ct,
                                 neurotransmitter = as.character(top_nt)) %>%
    dplyr::filter(id %in% unique(c(el$pre, el$post))) %>%
    dplyr::distinct(id, .keep_all = TRUE)
  message(sprintf("meta for %s of %s graph nodes", format(nrow(meta), big.mark = ","),
                  format(length(unique(c(el$pre, el$post))), big.mark = ",")))
  calc <- influencer::influence_calculator_r(edgelist_simple = el, meta = meta,
                                             count_thresh = MIN_COUNT)
  saveRDS(calc, CALC); message("cached the calculator at ", CALC)
  }

  keep <- seeds %>% dplyr::count(cluster) %>% dplyr::filter(n >= MIN_SEEDS)
  ks <- sort(keep$cluster)

  # Do not call calc$calculate_influence or pre-factorise W: on this graph (~152k nodes) the LU
  # factorisation does not finish (killed after ~1 h 47 m, memory climbing). Instead solve the same
  # system by Neumann series (sparse mat-vecs, all seed sets at once), which influence_multi_rhs.R
  # validates against `influencer` on a small graph (validate_influence_neumann()).
  source("R/process/influence_multi_rhs.R", local = FALSE)

  seed_sets <- lapply(ks, function(k) unname(calc$id_to_index[as.character(seeds$id[seeds$cluster == k])]))
  names(seed_sets) <- ks
  message(sprintf("solving %d seed sets at once by Neumann series (no LU) ...", length(ks)))
  sol <- influence_neumann(calc$W, seed_sets, const = calc$const,
                           max_eigenvalue = calc$max_eigenvalue)

  # Keep only the effector rows (the rest is never plotted).
  all_ids <- as.character(calc$index_to_id[seq_len(nrow(sol$influence))])
  take <- which(all_ids %in% eff$id)
  if (!length(take)) stop("no effector matched a graph node -- check the id key; nothing cached.")
  res <- do.call(rbind, lapply(seq_along(ks), function(i) {
    data.frame(id = all_ids[take],
               `Influence_score_(unsigned)` = sol$influence[take, i],
               adjusted_influence = sol$adjusted[take, i],
               cluster = ks[i], stringsAsFactors = FALSE, check.names = FALSE)
  }))
  message(sprintf("%s effector rows across %d clusters", format(nrow(res), big.mark = ","), length(ks)))

  # Record seed counts: a cluster with few neurons gives near-zero influence everywhere, which
  # reflects its size, not its reach, so the panel can filter on it.
  nseed <- seeds %>% dplyr::filter(cluster %in% ks) %>% dplyr::count(cluster, name = "n_seeds")
  ntype <- cl %>% dplyr::filter(cluster %in% ks) %>%
    dplyr::distinct(cluster, ct) %>% dplyr::count(cluster, name = "n_types")
  cluster_size <- dplyr::full_join(nseed, ntype, by = "cluster") %>% dplyr::left_join(n_eff, by = "cluster") %>%
    dplyr::mutate(n_efferent_dropped = dplyr::coalesce(n_efferent_dropped, 0L))
  lost <- setdiff(unique(cl$cluster), ks)
  if (length(lost)) warning("cluster effector influence: clusters with < ", MIN_SEEDS, " non-efferent seeds get NO effector row: ",
                            paste(lost, collapse = ", "), call. = FALSE)

  out <- list(influence = res, effectors = eff %>% dplyr::select(id, cell_type, super_class, flow),
              cluster_size = cluster_size,
              n_clusters = dplyr::n_distinct(res$cluster), min_count = MIN_COUNT,
              seed_rule = "non-efferent cluster members (flow != efferent)")
  saveRDS(out, OUT); message("wrote ", OUT)
  invisible(out)
}

if (sys.nframe() == 0) main()
