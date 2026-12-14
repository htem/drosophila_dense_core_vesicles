# =============================================================================
# Non-synaptic DCV clusters (extrasynaptic / volume release) -- figure 3 panels
# -----------------------------------------------------------------------------
# Axonal DCVs sit near presynapses; many DCVs sit far (> EXTRA_NM, 1 um) from any of the neuron's
# own presynapses. Do those extrasynaptic DCVs form clusters (candidate volume-release hotspots)?
# Per neuron of the DCV-rich FAFB types (NP-DCV type call; efferents excluded) (cell-level DCVs + own presynapses, Euclidean):
#   - each DCV's distance to its nearest own presynapse;
#   - clustering index of a DCV subset vs a random same-size subset of the neuron's (or
#     compartment's) own DCVs; per compartment from split SWCs.
# Panel: cell_dcv_extrasynaptic_ecdf_fafb, ECDF of DCV->presynapse distance, and its stats sidecar.
# Also writes data/derived/presynapse/cell_dcv_extrasynaptic_per_neuron.csv, which carries the per-neuron
# clustering indices numbers.R reads, and data/derived/presynapse/cell_dcv_extrasynaptic_pooled.csv, the pooled
# per-compartment DCV counts behind the axon/dendrite extrasynaptic fractions numbers.R computes.
# build_extrasynaptic_pool() rewrites only that pooled table (no clustering null, so far quicker).
# Runs ~78 min on the full cohort: run detached.
#   source("R/startup/load_light.R"); source("R/figures/panels_dcv_extrasynaptic_clusters.R"); build_extrasynaptic_clusters()
# =============================================================================
source("R/startup/load_light.R")
suppressMessages({ library(ggplot2); library(dplyr); library(tidyr); library(arrow); library(nabor); library(patchwork) })

source("R/startup/swc_prune.R")
# The FAFB split skeletons: F3R_FAFB_SWC when the run sets it (O2 script npdcv/run_all.sh), else the repo's cache
EXTRASYN_SWC_DIR <- if (nzchar(Sys.getenv("F3R_FAFB_SWC"))) Sys.getenv("F3R_FAFB_SWC") else "data/fafb/swc_cache"

# Smallest DCV subset that may carry a clustering index. Below this the nearest-neighbour
# ratio is dominated by which few points happened to fall in the compartment.
MIN_SUBSET <- 10

# n_neurons = NULL (default) uses every eligible DCV-rich neuron.
# Whole-cell measures need no skeleton; the compartment columns need a cached split SWC
# (data/fafb/swc_cache/), so they cover a subset. Both counts are reported.
.extrasyn_inputs <- function(n_neurons = NULL, min_dcv = 30, seed = 1) {
  # cell-DCV detections resolved via R/startup/cell_dcv_source.R
  SYN <- "data/fafb/fafb_783_synapses.parquet"
  stopifnot(file.exists(cell_dcv_path()), file.exists(SYN))

  # NP-DCV rule: DCV-rich is a cell-type call, type median soma NP-DCV density above the NP cut, via the
  # shared dcv_rich_call_types(); the cohort is every neuron of those types, not neurons individually above the cut.
  rich_types <- dcv_rich_call_types(fafb.meta, "fafb", pool_connectivity = FALSE)
  if (!length(rich_types)) stop("panels_dcv_extrasynaptic_clusters: no DCV-rich FAFB type -- check the NP-DCV threshold and loader.")
  rich <- fafb.meta %>% dplyr::filter(!is.na(root_783), as.character(cell_type) %in% rich_types) %>%
    dplyr::transmute(id = as.character(root_783), cell_type = as.character(cell_type)) %>% dplyr::distinct(id, .keep_all = TRUE)
  n_rich_neurons <- nrow(rich)
  # distances to the neuron's own presynapses, so efferent neurons (axons leave the volume) are dropped
  source("R/startup/presyn_flow_rule.R")
  rich <- presyn_drop_efferent(rich, dataset = "fafb", what = "extrasynaptic DCVs")
  efferent_line <- presyn_rule_line(rich)
  message(sprintf("Phase 7.4: %d DCV-rich FAFB types (NP-DCV, type median); %d member neurons; %d after the efferent rule.",
                  length(rich_types), n_rich_neurons, nrow(rich)))
  all_ids <- unique(rich$id)
  ids <- if (is.null(n_neurons)) all_ids else {
    set.seed(seed); sample(all_ids, min(n_neurons, length(all_ids)))
  }
  message(sprintf("Phase 7.4: %d eligible DCV-rich FAFB neurons; using %d%s.",
                  length(all_ids), length(ids),
                  if (is.null(n_neurons)) " (ALL)" else " (random sample)"))

  # Seed the clustering index's random subsets unconditionally (the seed above runs only when
  # subsampling), so the per-neuron table is reproducible.
  set.seed(seed)

  dcv <- cell_dcv_open() %>%
    dplyr::filter(root_783 %in% ids) %>% dplyr::select(x, y, z, root_783) %>% dplyr::collect() %>%
    dplyr::mutate(root_783 = as.character(root_783), dplyr::across(c(x, y, z), as.numeric))
  pre <- arrow::open_dataset(pinned_input(SYN)) %>% dplyr::filter(pre %in% ids) %>%
    dplyr::select(pre, x, y, z) %>% dplyr::collect() %>%
    dplyr::mutate(pre = as.character(pre), dplyr::across(c(x, y, z), as.numeric))
  dcv <- dcv %>% dplyr::group_by(root_783) %>% dplyr::filter(dplyr::n() >= min_dcv) %>% dplyr::ungroup()
  keep <- intersect(unique(dcv$root_783), unique(pre$pre))
  message(sprintf("Phase 7.4: %d neurons with >=%d DCVs and presynapses.", length(keep), min_dcv))
  list(keep = keep, n_types = length(rich_types), efferent_line = efferent_line,
       dsplit = split(as.data.frame(dcv[, c("x", "y", "z")]), dcv$root_783),   # split once
       ssplit = split(as.data.frame(pre[, c("x", "y", "z")]), pre$pre))
}

# Each DCV's distance to its neuron's nearest own presynapse, and its compartment from the cached
# split SWC (nearest labelled node; NA without one). NULL when the neuron has < 3 presynapses.
# Four compartments, incl. linker and primary neurite (the soma-to-arbour trunk).
.extrasyn_d2p_comp <- function(id, D, S) {
  if (is.null(S) || nrow(S) < 3) return(NULL)
  d2p <- nabor::knn(S, D, k = 1)$nn.dists[, 1]
  swc <- file.path(EXTRASYN_SWC_DIR, paste0(id, ".swc"))
  comp <- if (file.exists(swc)) {
    n4 <- tryCatch(nat::read.neuron(swc), error = function(e) { warning("panels_dcv_extrasynaptic_clusters.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
    if (is.null(n4)) rep(NA_character_, nrow(D)) else {
      nd <- swc_prune_table(n4$d, cols = c("PointNo", "X", "Y", "Z", "Parent"))   # DCV_TWIG_PRUNE_UM, as every other SWC read
      lab <- c(`2` = "axon", `3` = "dendrite",
               `4` = "linker", `7` = "primary neurite")[as.character(nd$Label)]
      lab[nabor::knn(as.matrix(nd[, c("X", "Y", "Z")]), D, k = 1)$nn.idx[, 1]]
    }
  } else rep(NA_character_, nrow(D))
  list(d2p = d2p, comp = comp)
}

# The pooled table numbers.R reads: DCVs and extrasynaptic DCVs per compartment ("whole cell" pools
# every DCV, "unassigned" those of neurons without a split SWC). Per-DCV counts, not neuron means.
.write_extrasyn_pool <- function(d2p, comp, EXTRA_NM, n_neurons,
                                 path = "data/derived/presynapse/cell_dcv_extrasynaptic_pooled.csv") {
  comp[is.na(comp)] <- "unassigned"
  ex <- d2p > EXTRA_NM
  by <- c("axon", "dendrite", "linker", "primary neurite", "unassigned")
  out <- data.frame(compartment = c("whole cell", by),
                    n_dcv   = c(length(d2p), vapply(by, function(k) sum(comp == k), 1)),
                    n_extra = c(sum(ex), vapply(by, function(k) sum(ex & comp == k), 1)),
                    cutoff_nm = EXTRA_NM, n_neurons = n_neurons)
  readr::write_csv(out, path)
  message("wrote ", path)
  invisible(out)
}

#' Rewrite data/derived/presynapse/cell_dcv_extrasynaptic_pooled.csv alone: the same cohort, distances and
#' compartments as build_extrasynaptic_clusters(), without its clustering null or panel.
build_extrasynaptic_pool <- function(n_neurons = NULL, EXTRA_NM = 1000, min_dcv = 30, seed = 1) {
  inp <- .extrasyn_inputs(n_neurons, min_dcv, seed)
  L <- lapply(inp$keep, function(id)
    .extrasyn_d2p_comp(id, as.matrix(inp$dsplit[[id]]), as.matrix(inp$ssplit[[id]])))
  L <- L[!vapply(L, is.null, TRUE)]
  .write_extrasyn_pool(unlist(lapply(L, `[[`, "d2p")), unlist(lapply(L, `[[`, "comp")),
                       EXTRA_NM, length(L))
}

build_extrasynaptic_clusters <- function(n_neurons = NULL, EXTRA_NM = 1000, min_dcv = 30, seed = 1) {
  outdir <- "figures/figure_3/links"; dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  inp <- .extrasyn_inputs(n_neurons, min_dcv, seed)
  keep <- inp$keep; dsplit <- inp$dsplit; ssplit <- inp$ssplit

  mean_nn <- function(P) if (nrow(P) < 3) NA_real_ else mean(nabor::knn(P, P, k = 2)$nn.dists[, 2])
  # Clustering index = observed mean nearest-neighbour distance of a labelled subset / that of a
  # random same-size subset (permutation null, nperm draws). < 1 = clustered.
  #' @param pool indices the null is drawn from (default: the whole neuron). Pass the compartment
  #'   when `sel` is within a compartment: a compartment is spatially compact by construction, so a
  #'   whole-neuron null would make every compartment look clustered.
  clus_idx <- function(D, sel, nperm = 20, pool = NULL) {
    sel <- sel & !is.na(sel)
    idx <- if (is.null(pool)) seq_len(nrow(D)) else which(pool & !is.na(pool))
    ns <- sum(sel); if (ns < 5 || ns >= length(idx)) return(NA_real_)
    obs <- mean_nn(D[sel, , drop = FALSE])
    null <- mean(vapply(seq_len(nperm),
                        function(i) mean_nn(D[sample(idx, ns), , drop = FALSE]), numeric(1)))
    obs / null
  }
  poolL <- vector("list", length(keep))
  compL <- vector("list", length(keep))
  rows <- lapply(seq_along(keep), function(k) {
    id <- keep[k]; D <- as.matrix(dsplit[[id]])
    dc <- .extrasyn_d2p_comp(id, D, as.matrix(ssplit[[id]]))
    if (is.null(dc)) return(NULL)
    d2p <- dc$d2p; comp <- dc$comp            # neurons without a split SWC: whole-cell line only
    poolL[[k]] <<- d2p
    compL[[k]] <<- comp
    extra <- d2p > EXTRA_NM
    # Clustering index per (synaptic state x compartment), six violins. Each compartment
    # subset is scored against a null drawn from its own compartment; NA if too few DCVs.
    .ci <- function(mask, comp_name) {
      pool <- comp == comp_name
      if (sum(mask, na.rm = TRUE) >= MIN_SUBSET) clus_idx(D, mask, pool = pool) else NA_real_
    }
    data.frame(root_783 = id, n_dcv = nrow(D), frac_extra = mean(extra),
               clus_extra = clus_idx(D, extra), clus_syn = clus_idx(D, !extra),
               syn_axon    = .ci(!extra & comp == "axon",            "axon"),
               syn_dend    = .ci(!extra & comp == "dendrite",        "dendrite"),
               ext_axon    = .ci( extra & comp == "axon",            "axon"),
               ext_dend    = .ci( extra & comp == "dendrite",        "dendrite"),
               ext_link    = .ci( extra & comp == "linker",          "linker"),
               ext_pn      = .ci( extra & comp == "primary neurite", "primary neurite"),
               med_d2p = median(d2p))
  })
  per <- dplyr::bind_rows(rows)
  # Neurons with < 3 own presynapses return NULL above; warn, and quote nrow(per), not length(keep).
  n_used <- nrow(per)
  if (n_used < length(keep))
    warning(sprintf(paste("panels_dcv_extrasynaptic_clusters: %d of %d candidate neurons",
                          "DROPPED (fewer than 3 own presynapses, too few for the",
                          "nearest-neighbor null); every quoted n is the %d that contributed."),
                    length(keep) - n_used, length(keep), n_used), call. = FALSE)
  pool <- data.frame(d2p = unlist(poolL, use.names = FALSE),
                     comp = unlist(compL, use.names = FALSE))
  n_comp <- sum(!is.na(pool$comp))
  message(sprintf("  compartment labels for %d of %d pooled DCVs (%d neurons with split SWC)",
                  n_comp, nrow(pool), sum(vapply(compL, function(z) any(!is.na(z)), TRUE))))
  frac_extra_overall <- mean(pool$d2p > EXTRA_NM)
  readr::write_csv(per, "data/derived/presynapse/cell_dcv_extrasynaptic_per_neuron.csv")
  .write_extrasyn_pool(pool$d2p, pool$comp, EXTRA_NM, n_used)

  dcvcol <- unname(paper.cols[["dcv"]])

  # --- (a) ECDF of DCV -> nearest own presynapse; whole cell + per compartment ---
  axcol <- unname(paper.cols[["axon"]]); ddcol <- unname(paper.cols[["dendrite"]])
  cpool <- pool %>% dplyr::filter(comp %in% c("axon", "dendrite"))
  # Suppress compartment curves if fewer than 25 neurons carry a split SWC.
  n_swc <- sum(vapply(compL, function(z) any(!is.na(z)), TRUE))
  if (n_swc < 25) {
    warning("extrasynaptic panel: only ", n_swc, " neurons carry split SWCs -- ",
            "axon/dendrite curves SUPPRESSED below the 25-neuron floor.")
    cpool <- cpool[0, ]
  }
  pA <- ggplot(pool, aes(d2p / 1000)) +
    stat_ecdf(geom = "step", colour = dcvcol, linewidth = 0.9) +
    { if (nrow(cpool)) list(
        stat_ecdf(data = cpool %>% dplyr::filter(comp == "axon"), geom = "step",
                  colour = axcol, linewidth = 0.65),
        stat_ecdf(data = cpool %>% dplyr::filter(comp == "dendrite"), geom = "step",
                  colour = ddcol, linewidth = 0.65),
        # Labels bottom-right, below the curves (the only reliably empty region); x = Inf with
        # hjust > 1 anchors them to the panel edge.
        annotate("text", x = Inf, y = c(0.26, 0.18, 0.10), hjust = 1.06, size = 2.9,
                 colour = c(dcvcol, axcol, ddcol),
                 # size 2.9 = 5.1 pt drawn, above the 5 pt floor
                 label = c(sprintf("whole cell (%d neurons)", n_used),
                           sprintf("axon (%d neurons)", n_swc),
                           sprintf("dendrite (%d neurons)", n_swc)))) } +
    geom_vline(xintercept = EXTRA_NM / 1000, linetype = "dotted", colour = "grey40") +
    # plain decimals (0.01 / 1 / 100), not 1e-02 / 1e+00 / 1e+02
    scale_x_log10(labels = function(x) format(x, scientific = FALSE, drop0trailing = TRUE, trim = TRUE)) +
    # log tick marks on the log axis (house rule)
    annotation_logticks(sides = "b", outside = FALSE, colour = "grey55", linewidth = 0.3,
                        short = unit(1, "pt"), mid = unit(1.8, "pt"), long = unit(2.6, "pt")) +
    # Headline numbers are in the legend and sidecar, not on the panel.
    # No title/subtitle here: save_panel() strips only the top-level annotation (set below).
    labs(x = "distance to nearest own presynapse (um, log)",
         y = "cumulative fraction") + theme_paper()

  # All descriptive text goes in plot_annotation(), the only text save_panel() strips into the
  # .labs.tsv legend. Two panels; each subtitle states the other's result,
  # since the extrasynaptic fraction matters only once the clustering index shows it is dispersed.
  .mar <- theme_paper() + theme(plot.margin = margin(14, 8, 6, 14))
  figA <- pA + patchwork::plot_annotation(
    # Title says "whole cell": the axon curve on this panel differs.
    title = sprintf("Across the whole cell, most DCVs (%.0f%%) sit far from the neuron's own presynapses",
                    100 * frac_extra_overall),
    subtitle = paste(
      sprintf("ECDF of each DCV's distance to the nearest presynapse of its OWN neuron, %d neurons of DCV-rich FAFB types; the dotted",
              n_used),
      sprintf("line is the %.1f um extrasynaptic cutoff. The axon and dendrite curves split the same distances by the DCV's", EXTRA_NM / 1000),
      "compartment (nearest split-SWC node).", PRESYN_FLOW_LEGEND,
      # Compartments differ: the whole-cell curve pools linker, primary neurite and un-split
      # DCVs, so it tracks the dendrite rather than the axon; say so in the legend.
      if (nrow(cpool)) sprintf(paste(
        "They separate: %.0f%% of AXONAL DCVs are extrasynaptic against %.0f%% of dendritic ones, so the axon holds its",
        "DCVs near release sites and the dendrite does not -- and the dendrite is not empty: it carries %s of the",
        "%s compartment-assigned DCVs (%.0f%%) against the axon's %s. The whole-cell curve, and the headline percentage,",
        "pool every DCV including those on the linker and primary neurite and those of neurons without a split skeleton,",
        "which is why that curve tracks the dendrite rather than the axon."),
        100 * mean(cpool$d2p[cpool$comp == "axon"] > EXTRA_NM),
        100 * mean(cpool$d2p[cpool$comp == "dendrite"] > EXTRA_NM),
        format(sum(cpool$comp == "dendrite"), big.mark = ","), format(nrow(cpool), big.mark = ","),
        100 * mean(cpool$comp == "dendrite"), format(sum(cpool$comp == "axon"), big.mark = ",")) else "",
      "Whether that pool is release hotspots or dispersed is answered by the",
      "clustering index in the next panel -- it is dispersed.",
      sep = " "),
    theme = .mar)
  # save_panel (not ggsave) writes the _main asset and .labs.tsv. Half-page slot
  # (3.425 in) / PANEL_SCALE 0.625 = 5.48 in; height trimmed to the page budget.
  save_panel(figA, "cell_dcv_extrasynaptic_ecdf_fafb", w = 5.48, h = 3.4, fig = "figure_3",
             h_main = 2.3)
  # Delete any combined asset so no assembler can pick it up.
  for (.e in c("png", "pdf", "labs.tsv", "_main.png", "_main.pdf"))
    unlink(file.path("figures/figure_3/links",
                     paste0("cell_dcv_extrasynaptic_clusters_fafb",
                            if (startsWith(.e, "_")) .e else paste0(".", .e))))
  # Axon/dendrite sidecar for numbers.R. These are per-DCV fractions from `cpool`; per-neuron
  # means from ext_axon/syn_axon give a different quantity.
  if (nrow(cpool)) {
    write_stat_sidecar("figures/figure_3/links/cell_dcv_extrasynaptic_ecdf_fafb",
      "Extrasynaptic DCVs, whole cell and by compartment (FAFB)",
      c(sprintf("Extrasynaptic cutoff: %.1f um from the neuron's OWN nearest presynapse.",
                EXTRA_NM / 1000),
        sprintf("Whole cell: %.1f%% of DCVs are extrasynaptic, over %d neurons of %d DCV-rich types (type median cell body NP-DCV density above the NP cut).",
                100 * frac_extra_overall, n_used, inp$n_types),
        inp$efferent_line,
        sprintf("AXON: %.1f%% extrasynaptic (n = %s DCVs).",
                100 * mean(cpool$d2p[cpool$comp == "axon"] > EXTRA_NM),
                format(sum(cpool$comp == "axon"), big.mark = ",")),
        sprintf("DENDRITE: %.1f%% extrasynaptic (n = %s DCVs).",
                100 * mean(cpool$d2p[cpool$comp == "dendrite"] > EXTRA_NM),
                format(sum(cpool$comp == "dendrite"), big.mark = ",")),
        "Per-DCV fractions over the pooled compartment-assigned DCVs, NOT per-neuron means.",
        "The dendrite carries few DCVs in absolute terms; the contrast is in their placement."))
  } else {
    warning("panels_dcv_extrasynaptic_clusters: no compartment-assigned DCVs -- the axon/",
            "dendrite sidecar is SKIPPED, so numbers.R will drop those rows rather than ",
            "carry a stale value.", call. = FALSE)
  }
  message(sprintf("wrote cell_dcv_extrasynaptic_ecdf_fafb | extrasynaptic %.0f%%; clustering index median syn=%.2f extra=%.2f",
                  100 * frac_extra_overall, median(per$clus_syn, na.rm = TRUE), median(per$clus_extra, na.rm = TRUE)))
  invisible(per)
}

if (identical(environment(), globalenv()) && !interactive()) build_extrasynaptic_clusters()
