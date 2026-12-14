###########################################################################
####  BANC sensory-FUNCTION influence onto efferents (or DCV-rich       ####
####  clusters), following the connectome_influence_maps recipe         ####
###########################################################################
# Recipe (connectome_influence_maps/python/01_function_bodypart_influence.py):
#   1. seed one (cell_type x body_part_sensory) combo at a time (>= MIN_SEED_N neurons);
#   2. influence_per_neuron = unsigned influence / number of seed neurons;
#   3. function_label = cell_function_detailed, else cell_function;
#   4. source_group = "function_label [body_part]";
#   5. median per (source_group, target), then log -- done in the panel (or here, for clusters).
# Seeding per cell type (not per function group) makes step 5 a median over types, robust to one
# large type. Every other sensory neuron is silenced for each combo (paper-wide rule).
# Solved for all seed sets at once by Neumann series (influence_multi_rhs.R); the calculator's
# own calculate_influence() runs an LU that does not finish on this graph.
# Env: DCV_INFLUENCE_CALC (calculator RDS), DCV_INFLUENCE_TARGETS (efferent | dcv_rich_clusters),
#   DCV_INFLUENCE_SUFFIX (output name suffix), DCV_INFLUENCE_PART "k/n" / DCV_INFLUENCE_MERGE "n"
#   (split across a SLURM array, then merge). Long job: run detached:
#   ( nohup Rscript R/process/sensory_function_influence.R > /tmp/sfi.log 2>&1 < /dev/null & )
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr); library(arrow) })

CALC <- Sys.getenv("DCV_INFLUENCE_CALC", "data/banc/banc_influence_calculator.rds")
ANN  <- "data/banc/banc_888_annotations_cache.feather"
TGT  <- "data/derived/influence/efferent_sensory_influence_cell_sub_class_calculator_silenced.csv"
# `_silenced` is always in the name: these tables are solved under the silencing rule and must
# never be compared with unsilenced ones. DCV_INFLUENCE_SUFFIX lets another calculator write beside.
OUT  <- paste0("data/derived/influence/sensory_function_influence_to_efferent_silenced",
               Sys.getenv("DCV_INFLUENCE_SUFFIX", ""), ".parquet")
# Target set:
#   efferent           (default) the efferents in TGT; writes per-neuron rows (parquet).
#   dcv_rich_clusters  every neuron of a DCV-rich connectivity cluster, as grouped by the figure-4
#       influence heatmap (.ifh_target_cluster_map()). Too many rows to keep per neuron, so it
#       writes the aggregate per (source_group, cluster): median influence_per_neuron (step 5,
#       before the log) and total influence (CSV).
TARGETS <- Sys.getenv("DCV_INFLUENCE_TARGETS", "efferent")
if (!TARGETS %in% c("efferent", "dcv_rich_clusters"))
  stop("DCV_INFLUENCE_TARGETS must be 'efferent' or 'dcv_rich_clusters', not '", TARGETS, "'")
if (identical(TARGETS, "dcv_rich_clusters"))
  OUT <- paste0("data/derived/influence/sensory_function_influence_to_dcv_rich_clusters_silenced",
                Sys.getenv("DCV_INFLUENCE_SUFFIX", ""), ".csv")
MIN_SEED_N <- 2L
CHUNK      <- 120L   # seed sets per solve; bounds the n x K dense intermediates to ~150 MB each
SEP        <- " || "  # combo key separator; must not occur in a cell_type or a body part

# Run the whole analysis and write OUT (called when run with Rscript).
main <- function() {
  for (p in c(CALC, ANN)) if (!file.exists(p)) stop("missing ", p)
  calc <- readRDS(pinned_input(CALC))
  ids  <- calc$index_to_id
  tgt_cluster <- NULL
  if (identical(TARGETS, "dcv_rich_clusters")) {
    # Cluster members are keyed on banc_888_id, the calculator's id space (checked below).
    source("R/startup/load_light.R")
    source("R/figures/panels_influence_function_heatmap.R")
    tgt_cluster <- .ifh_target_cluster_map("cluster") %>%
      dplyr::transmute(root_id = as.character(.data$id), cluster = .data$cluster)
    tmp_tgt <- tempfile(fileext = ".csv")
    readr::write_csv(tgt_cluster %>% dplyr::select("root_id"), tmp_tgt)
    TGT <- tmp_tgt
  }
  if (!file.exists(TGT)) stop("missing ", TGT)

  # Targets. Read root_id as CHARACTER: 18-digit ids read as doubles lose precision and every
  # join silently misses.
  tgt <- readr::read_csv(TGT, col_types = readr::cols(root_id = "c", .default = readr::col_guess()),
                         progress = FALSE) %>% dplyr::select(-dplyr::starts_with("inf_"))
  cov <- sum(tgt$root_id %in% ids)
  message(sprintf("targets (%s): %d rows, %d in the graph (%.1f%%)", TARGETS, nrow(tgt), cov,
                  100 * cov / nrow(tgt)))
  if (cov < 0.9 * nrow(tgt)) stop("under 90% of targets are in the graph -- check the id key.")
  tgt <- tgt %>% dplyr::filter(.data$root_id %in% ids)
  tix <- unname(calc$id_to_index[tgt$root_id])

  # SEEDS: one set per (cell_type x body_part_sensory), exactly the reference's combo.
  ann <- arrow::read_feather(ANN) %>% dplyr::mutate(root_id = as.character(root_id))
  sens <- ann %>%
    dplyr::filter(grepl("sensory", .data$super_class), .data$root_id %in% ids,
                  !is.na(.data$cell_type), .data$cell_type != "",
                  !is.na(.data$body_part_sensory), .data$body_part_sensory != "") %>%
    dplyr::mutate(fn = dplyr::coalesce(
      dplyr::na_if(as.character(.data$cell_function_detailed), ""),
      dplyr::na_if(as.character(.data$cell_function), ""))) %>%
    dplyr::filter(!is.na(.data$fn))
  sens$k <- paste0(sens$cell_type, SEP, sens$body_part_sensory)
  combos <- sens %>% dplyr::count(.data$cell_type, .data$body_part_sensory, name = "n_source") %>%
    dplyr::filter(.data$n_source >= MIN_SEED_N)
  combos$k <- paste0(combos$cell_type, SEP, combos$body_part_sensory)
  stopifnot(!anyDuplicated(combos$k))

  # the function label and the modality are properties of the COMBO; take the modal value of each
  lab <- sens %>% dplyr::filter(.data$k %in% combos$k) %>% dplyr::group_by(.data$k) %>%
    dplyr::summarise(
      function_label = names(sort(table(.data$fn), decreasing = TRUE))[1],
      modality = {
        m <- .data$cell_function[!is.na(.data$cell_function) & .data$cell_function != ""]
        if (!length(m)) NA_character_ else names(sort(table(m), decreasing = TRUE))[1]
      }, .groups = "drop")
  combos <- combos %>% dplyr::left_join(lab, by = "k")
  message(sprintf("seed sets: %d combos (>= %d neurons) over %d function labels, %d modalities",
                  nrow(combos), MIN_SEED_N, dplyr::n_distinct(combos$function_label),
                  dplyr::n_distinct(combos$modality)))

  sub  <- sens[sens$k %in% combos$k, ]
  sets <- split(sub$root_id, sub$k)[combos$k]
  seed_sets <- lapply(sets, function(v) unname(calc$id_to_index[v]))
  stopifnot(all(lengths(seed_sets) == combos$n_source))

  # Silence every other sensory channel: for each combo, every sensory neuron
  # in the graph outside it -- labelled or not -- has its outgoing edges zeroed.
  universe <- unique(ann$root_id[grepl("sensory", ann$super_class) & ann$root_id %in% ids])
  sil_sets <- lapply(sets, function(v) unname(calc$id_to_index[setdiff(universe, v)]))
  message(sprintf("silencing universe: %d sensory neurons; each combo is solved with the other %s",
                  length(universe), "sensory neurons' outgoing edges zeroed"))

  source("R/process/influence_multi_rhs.R", local = FALSE)
  grp <- split(seq_len(nrow(combos)), ceiling(seq_len(nrow(combos)) / CHUNK))
  # DCV_INFLUENCE_PART = "k/n": solve only chunks k, k+n, ... into OUT ".part<k>of<n>" (one SLURM
  # array task each); DCV_INFLUENCE_MERGE = "n" binds the n parts into OUT. Parquet (efferent) only.
  part <- Sys.getenv("DCV_INFLUENCE_PART", "")
  merge_n <- as.integer(Sys.getenv("DCV_INFLUENCE_MERGE", "0"))
  part_path <- function(k, n) sub("\\.parquet$", sprintf(".part%dof%d.parquet", k, n), OUT)
  if (merge_n > 0) {
    fs <- vapply(seq_len(merge_n), part_path, "", n = merge_n)
    miss <- fs[!file.exists(fs)]
    if (length(miss)) stop("DCV_INFLUENCE_MERGE: missing part(s): ", paste(miss, collapse = ", "))
    res <- dplyr::bind_rows(lapply(fs, arrow::read_parquet))
    want <- nrow(combos) * nrow(tgt)
    if (nrow(res) != want) stop(sprintf("merged %d rows, expected %d combos x %d targets = %d",
                                        nrow(res), nrow(combos), nrow(tgt), want))
    arrow::write_parquet(res, OUT); file.remove(fs)
    message(sprintf("merged %d parts -> %s (%s rows)", merge_n, OUT, format(nrow(res), big.mark = ",")))
    return(invisible(res))
  }
  if (nzchar(part)) {
    kn <- as.integer(strsplit(part, "/", fixed = TRUE)[[1]])
    grp <- grp[seq_along(grp) %% kn[2] == kn[1] %% kn[2]]
    OUT <- part_path(kn[1], kn[2])
    message(sprintf("part %d of %d: %d chunk(s) -> %s", kn[1], kn[2], length(grp), OUT))
  }
  message(sprintf("solving in %d chunk(s) of up to %d, Neumann series (no LU)", length(grp), CHUNK))
  t0 <- Sys.time(); out <- vector("list", length(grp))
  for (g in seq_along(grp)) {
    ix  <- grp[[g]]
    # the eigenvalue belongs to W: computed on the first chunk, then reused
    sol <- influence_neumann(calc$W, seed_sets[ix], const = calc$const,
                             max_eigenvalue = calc$max_eigenvalue,
                             silenced_sets = sil_sets[ix])
    if (is.null(calc$max_eigenvalue)) calc$max_eigenvalue <- sol$max_eigenvalue
    # Step 2: per seed neuron, raw scale (the log comes after the median).
    raw <- sol$influence[tix, , drop = FALSE]
    per <- sweep(raw, 2, combos$n_source[ix], "/")
    out[[g]] <- data.frame(
      root_id = rep(tgt$root_id, times = length(ix)),
      k       = rep(combos$k[ix], each = length(tix)),
      influence_per_neuron = as.vector(per), stringsAsFactors = FALSE)
    el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    message(sprintf("  [%d/%d] %d sets | iters %d residual %.2e | %.1f min elapsed, ~%.1f left",
                    g, length(grp), length(ix), sol$iters, sol$residual, el,
                    el / g * (length(grp) - g)))
    rm(sol, raw, per); gc(FALSE)
  }
  res <- dplyr::bind_rows(out) %>%
    dplyr::left_join(combos %>% dplyr::select(k, source_cell_type = "cell_type",
                                              source_body_part = "body_part_sensory",
                                              "n_source", "function_label", "modality"),
                     by = "k") %>%
    dplyr::select(-"k") %>%
    dplyr::mutate(source_group = paste0(.data$function_label, " [", .data$source_body_part, "]"))
  if (identical(TARGETS, "dcv_rich_clusters")) {
    # Aggregate on the raw scale; the panel takes the log after this median.
    agg <- res %>% dplyr::inner_join(tgt_cluster, by = "root_id") %>%
      dplyr::group_by(.data$source_group, .data$cluster) %>%
      dplyr::summarise(median_influence_per_neuron = stats::median(.data$influence_per_neuron),
                       # Total raw influence, not seed-normalised (normalising
                       # over-represents small channels).
                       total_influence = sum(.data$influence_per_neuron * .data$n_source),
                       n_source_types = dplyr::n_distinct(.data$source_cell_type),
                       n_target_neurons = dplyr::n_distinct(.data$root_id),
                       source_body_part = dplyr::first(.data$source_body_part),
                       modality = dplyr::first(.data$modality), .groups = "drop")
    if (any(!is.finite(agg$median_influence_per_neuron)))
      stop("non-finite medians in the aggregate -- refusing to write ", OUT)
    readr::write_csv(agg, OUT)
    message(sprintf("wrote %s -- %d source groups x %d clusters (%s per-neuron rows aggregated)",
                    OUT, dplyr::n_distinct(agg$source_group), dplyr::n_distinct(agg$cluster),
                    format(nrow(res), big.mark = ",")))
    return(invisible(agg))
  }
  arrow::write_parquet(res, OUT)
  message(sprintf("wrote %s -- %s rows, %d combos x %d targets",
                  OUT, format(nrow(res), big.mark = ","), nrow(combos), nrow(tgt)))
  invisible(res)
}

if (!interactive()) main()
