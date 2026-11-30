###########################################################################
####  Influence from each sensory MODALITY onto every non-afferent BANC  ####
####  neuron -- the axis along which DCV density is read (Figure 4 supp) ####
###########################################################################
# ASB 2026-10-23: "If we take the 'cell_function' labels from BANC afferent neurons, and use adjusted
# influence to rank-order all downstream non-afferent cells in the BANC, how does this correlate with
# DCV-density / what is the shape of DCV-density along these axes? I expect vision for example to be
# DCV-poor early, and get denser, whereas gustation will be dense early."
#
# SEEDS. One channel per afferent `cell_function` (the coarse modality) with >= MIN_SEED_N neurons, the
# "unknown_*" labels excluded. Seeding the modality as one set (not per cell type, as
# sensory_function_influence.R does) is right here: the question is a ranking of TARGETS within a
# channel, and the per-neuron division only rescales a whole column.
# SILENCING (paper-wide): for each channel every other sensory neuron in the graph --
# labelled or not -- has its outgoing edges zeroed (influence_neumann's per-set mask).
# ADJUSTED INFLUENCE = log(raw / n_seed) + 24 (influencer's const; connectome-agents signal-influence-
# score). Monotone in raw, so every within-channel rank is the same on either scale; both are written.
# Solver: R/process/influence_multi_rhs.R (Neumann series, no LU; stops if unconverged).
#
#   Rscript R/process/sensory_modality_rank_influence.R
#   -> data/banc/sensory_modality_influence_all_targets_silenced.parquet
#      (root_id, modality, n_seed, influence_raw, influence_per_seed, adjusted_influence)
suppressMessages({ library(dplyr); library(arrow) })

CALC <- "data/banc/banc_influence_calculator.rds"
ANN  <- "data/banc/banc_888_annotations_cache.feather"
# GROUPING (ASB 2026-10-24: "where are the internal sensors, like ISN and the aorta sensory neurons? May be useful to
# separate by body_part"). "function" = one channel per cell_function (>= 10 neurons).
# "function_region" = cell_function x body region (data/reference/sensory_body_region.csv: external regions head, eye, legs,
# wing & haltere, neck & thorax, abdomen; INTERNAL organs pharynx, gut, reproductive tract, uterus, aorta, haemolymph),
# >= 1 neuron in the graph; "unknown_sensory" dropped (modality unknown),
# "unknown_mechanosensory" kept (gut).
GROUPING <- Sys.getenv("DCV_MODALITY_GROUPING", "function")
stopifnot(GROUPING %in% c("function", "function_region"))
OUT  <- if (GROUPING == "function") "data/banc/sensory_modality_influence_all_targets_silenced.parquet" else
  "data/banc/sensory_modality_region_influence_all_targets_silenced.parquet"
# 2026-10-24 (ASB: "We need to add in the aorta, and other small groups"): function_region solves EVERY labelled
# channel with >= 1 seed in the graph (one seed defines a channel); channels with < 4 seeds are flagged downstream
# (panels_sensory_rank_dcv.R: open point + "n = k" label, sidecar), not dropped. 4 -> 1 added six channels.
# Why some labelled seeds are not in the graph (CB0991: 3 of 5) -- data/derived/influence/aorta_seed_audit.csv: not an id mismatch
# (the v888 id is consistent across the edgelist-free v888 tables), but v888 fragments with no edge in
# banc_888_edgelist_simple_v3, or neurons whose every edge is < 5 synapses (the calculator's count threshold).
MIN_SEED_N <- if (GROUPING == "function") 10L else 1L
CONST <- 24

main <- function() {
  for (p in c(CALC, ANN)) if (!file.exists(p)) stop("missing ", p)
  calc <- readRDS(CALC); ids <- calc$index_to_id
  ann <- arrow::read_feather(ANN) %>% dplyr::mutate(root_id = as.character(.data$root_id))
  sens <- ann %>% dplyr::filter(grepl("sensory", .data$super_class), .data$root_id %in% ids)
  universe <- unique(sens$root_id)
  lab <- sens %>% dplyr::filter(!is.na(.data$cell_function), .data$cell_function != "")
  if (GROUPING == "function") {
    lab <- lab %>% dplyr::filter(!grepl("^unknown", .data$cell_function))
  } else {
    # renamed: the annotation table already carries a `region` column (brain / nerve cord)
    reg <- utils::read.csv("data/reference/sensory_body_region.csv", stringsAsFactors = FALSE) %>% dplyr::rename(body_region = "region")
    lab <- lab %>% dplyr::inner_join(reg, by = "body_part_sensory") %>% dplyr::filter(.data$cell_function != "unknown_sensory") %>%
      dplyr::mutate(cell_function = paste0(.data$cell_function, " | ", .data$body_region, " | ", ifelse(.data$internal, "internal", "external")))
  }
  mods <- lab %>% dplyr::count(.data$cell_function, name = "n_seed") %>%
    dplyr::filter(.data$n_seed >= MIN_SEED_N) %>% dplyr::arrange(dplyr::desc(.data$n_seed))
  message(sprintf("%d modalities (>= %d neurons): %s", nrow(mods), MIN_SEED_N,
                  paste(sprintf("%s %d", mods$cell_function, mods$n_seed), collapse = ", ")))
  sets <- lapply(mods$cell_function, function(m) unique(lab$root_id[lab$cell_function == m]))
  seed_sets <- lapply(sets, function(v) unname(calc$id_to_index[v]))
  sil_sets  <- lapply(sets, function(v) unname(calc$id_to_index[setdiff(universe, v)]))
  stopifnot(all(lengths(seed_sets) == mods$n_seed), !anyNA(unlist(seed_sets)))

  source("R/process/influence_multi_rhs.R", local = FALSE)
  t0 <- Sys.time()
  sol <- influence_neumann(calc$W, seed_sets, const = CONST, max_eigenvalue = calc$max_eigenvalue,
                           silenced_sets = sil_sets)
  message(sprintf("solved %d channels: %d iterations, residual %.2e, %.1f min", length(sets), sol$iters,
                  sol$residual, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  # TARGETS: every neuron in the graph that is NOT a sensory neuron
  tix <- which(!(ids %in% universe))
  raw <- sol$influence[tix, , drop = FALSE]
  res <- data.frame(root_id = rep(ids[tix], times = ncol(raw)),
                    modality = rep(mods$cell_function, each = length(tix)),
                    n_seed = rep(mods$n_seed, each = length(tix)),
                    influence_raw = as.vector(raw), stringsAsFactors = FALSE)
  res$influence_per_seed <- res$influence_raw / res$n_seed
  res$adjusted_influence <- ifelse(res$influence_per_seed > 0, log(res$influence_per_seed) + CONST, 0)
  if (any(!is.finite(res$influence_raw))) stop("non-finite influence -- refusing to write ", OUT)
  arrow::write_parquet(res, OUT)
  message(sprintf("wrote %s: %s rows (%d targets x %d modalities)", OUT,
                  format(nrow(res), big.mark = ","), length(tix), nrow(mods)))
}

if (!interactive()) main()
