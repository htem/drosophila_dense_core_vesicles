########################################################################
#### Figure 2 -- the two influence matrices, connectome_influence_maps style ####
########################################################################
# Rows = cell_function_detailed [body part], falling back to cell_function where missing,
# clustered, NOT a grid layout. The design follows the connectome_influence_maps repo's
# `sensory_function_bodypart_to_target_*_concise_grouped.png`
# (R/02_create_heatmaps.R (not in this repo):create_bodypart_heatmap_concise, a pheatmap call):
#   * ROWS are sources, COLUMNS are targets, always;
#   * the sensory row unit is `function [body part]`, function = cell_function_detailed with
#     cell_function as the fallback, body part kept because one function spans several parts
#     and the two differ (tactile [antenna] is not tactile [hind leg]);
#   * median RAW influence per source group x target, then log(median) + 24 -- the repo's
#     adjusted influence, median before the log;
#   * the "concise" filter: sources whose MAXIMUM never reaches the 75th percentile of the
#     matrix are dropped, so a row that drives nothing strongly does not spend page height;
#   * hierarchical clustering (euclidean, ward.D2) on BOTH axes, drawn as dendrograms;
#   * magma, light = high, as in the inspiration (the paper's BRIGHT = HIGH magma rule is the
#     DCV-DENSITY convention and does not apply to influence);
#   * a colour strip over the columns naming the target's group, and one beside the rows
#     naming the source's body part.
# Two matrices, one per asset, each full page width:
#   soma_dcv_influence_merged_banc   ONE matrix: clusters down the rows, sensory sources and
#                                    effector groups as two column blocks.
#
# THE DATA. The sensory block is data/banc/sensory_function_influence_to_dcv_rich_clusters_silenced.csv
# (R/process/sensory_function_influence.R with DCV_INFLUENCE_TARGETS=dcv_rich_clusters): one SILENCED
# seed set per sensory (cell type x body part) combo, aggregated to (function [body part], cluster).
# The effector block is `banc_cluster_to_effector_influence.rds`, every cluster ->
# effector neuron score; clusters are the seeds there, so the sensory silencing rule does not apply.

# It is ggplot + ggdendro + patchwork rather than pheatmap because save_panel() (draft and
# _main assets, .labs.tsv, title wrapping) is built around ggplot objects, and the strip
# helpers already exist in panels_sensory_cluster_influence.R.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_influence_function_heatmap.R")
#   build_influence_function_heatmaps()

suppressMessages({ library(dplyr); library(ggplot2); library(tidyr); library(patchwork) })

# Shares the caches, the per-column min-max, the body-part key, the CSV colour lookups and the
# strip drawers with the sensory/effector panels, so the two families cannot drift apart.
if (!exists("cluster_effector_matrix")) source("R/figures/panels_sensory_cluster_influence.R")

IFH_WIDTH      <- 10.96   # PAGE_W / PANEL_SCALE: full-width slot
# 0.80, NOT the repo's 0.75 "concise" filter: at 0.75 the
# sensory-function heatmap draws 122 rows = 9.68 in at house scale, over the 9 in page cap
# even ALONE on a page. 0.80 (114 rows) is the loosest filter whose page fits under 9 in
# without shrinking the type (measured: 0.85 / 102 rows assembled at 7.96 in, so ~0.071 in
# per row). The dropped rows are named in the panel's _stats.txt, so nothing is hidden.
IFH_PERCENTILE <- 0.80
IFH_ROW_IN     <- 0.125   # authored inches per row: 9 pt pitch, 5.6 pt PRINTED -- the pitch the 5 pt dense
                          # row names need (house style 2026-10-21; 0.105 printed 4.7 pt and carried the
                          # names at 3.75 pt). Paid for by the column labels, which became group labels.
                          # History: was 0.105 for 6 pt AUTHORED row labels (ROW_PT).
                          # row labels (ROW_PT). REDUCED from 0.118 on 2026-09-15 (ASB: "reduce
                          # cell height in f") when figure 6 absorbed figure 8 and the page had to
                          # carry two vignette rows as well. The cells are strongly elongated --
                          # 159 columns over ~8.4 in is 0.053 in wide against a 0.150 in effective
                          # pitch, so ~2.9x taller than wide -- and SQUARE IS NOT REACHABLE: 30
                          # square cells would be a 1.6 in matrix, which cannot carry 30 named
                          # cluster labels at any legible size. The binding constraint is the row
                          # NAME, not the cell.
IFH_DENDRO_IN  <- 0.55    # dendrogram depth, both axes
IFH_STRIP_IN   <- 0.11    # annotation strip thickness, both axes
# ADJUSTED INFLUENCE, AND ONLY ONCE. All influence analyses use the adjusted influence, as the
# BANC-project repo defines it: `log(influence_original) + 24`, in that repo's
# R/figures/panels_an_dn_influence.R (not in this repo).
#
# NO DOUBLE LOG: `adjusted_influence` is ALREADY log(raw) + 24, so applying log(.) + 24 again
# would give values ~26 and compress the colour ramp into its top two log units. The rule, for
# both blocks:
#   SENSORY  median of RAW per-seed-neuron influence (raw / n source neurons) over every
#            (source combo in the group) x (target neuron in the cluster), THEN log + 24 --
#            the connectome_influence_maps order, computed by the producer
#            (R/process/sensory_function_influence.R, DCV_INFLUENCE_TARGETS=dcv_rich_clusters);
#   EFFECTOR median of (adjusted_influence - log n seed neurons) over the effector group's
#            neurons, NO further transform.
# Both are log(influence / n seeds) + 24; a median commutes with the monotone log, so the two
# orders agree up to the calculator's clip of adjusted values at 0.
IFH_RAW        <- "adjusted_influence"
# THE SENSORY BLOCK IS THE SILENCED PRODUCER'S AGGREGATE (every other sensory channel
# silenced when one is seeded).
IFH_SENSORY    <- "data/banc/sensory_function_influence_to_dcv_rich_clusters_silenced.csv"
# The cluster -> effector cache and its tiny-cluster guard live here, with their only consumer.
CEI_CACHE     <- "data/banc/banc_cluster_to_effector_influence.rds"   # R/process/cluster_effector_influence.R
CEI_MIN_TYPES <- 8   # a cluster needs this many cell types to give a usable row (see the matrix fn)

########################################################################
#### Matrices                                                         ####
########################################################################

#' Target neuron -> connectivity cluster (banc.dcv cell type joined to the joint UMAP cluster).
# THE TARGET UNIT IS A PARAMETER. Figure 4(e) groups influence targets by DCV-rich CLUSTER;
# figure 5 draws the same matrix with VC cell types as the rows (targets) and no effector block.
# That is the same computation with a different grouping, so it is one parameterised function
# rather than a second copy-pasted implementation. `unit = "cluster"` is the default.
.ifh_target_cluster_map <- function(unit = c("cluster", "vc_cell_type"), min_neurons = 2L) {
  unit <- match.arg(unit)
  if (identical(unit, "vc_cell_type")) {
    if (!exists("banc.dcv.all")) stop("needs banc.dcv.all")
    return(banc.dcv.all |>
      dplyr::filter(.data$super_class %in% c("visceral_circulatory",
                                             "ascending_visceral_circulatory"),
                    !is.na(.data$cell_type), .data$cell_type != "",
                    !is.na(.data$banc_root_id)) |>
      dplyr::transmute(id = as.character(.data$banc_root_id),
                       cluster = as.character(.data$cell_type)) |>
      dplyr::distinct(.data$id, .keep_all = TRUE) |>
      dplyr::group_by(.data$cluster) |>
      dplyr::filter(dplyr::n() >= min_neurons) |>
      dplyr::ungroup())
  }
  .ifh_target_cluster_map_legacy()
}

.ifh_target_cluster_map_legacy <- function() {
  if (!exists("banc.dcv")) stop("needs banc.dcv")
  u <- readRDS(SCI_UMAP)
  key <- banc.dcv %>%
    dplyr::mutate(id = as.character(banc_root_id),
                  ct = dplyr::coalesce(as.character(fafb_cell_type), as.character(cell_type))) %>%
    dplyr::filter(!is.na(id), id != "", !is.na(ct), ct != "") %>%
    dplyr::select(id, ct)
  cl <- u$df %>% dplyr::filter(dataset == "BANC", cluster != "other") %>%
    dplyr::transmute(ct = cell_type, cluster = as.character(cluster))
  dplyr::inner_join(key, cl, by = "ct") %>% dplyr::distinct(id, .keep_all = TRUE)
}

#' Median of `value` per (row, col), as a matrix. NO TRANSFORM: the value must already be adjusted
#' influence (see IFH_RAW's note -- this helper used to log an already-logged column).
.ifh_median_matrix <- function(d, row, col, value = IFH_RAW) {
  agg <- d %>%
    dplyr::group_by(.r = .data[[row]], .c = .data[[col]]) %>%
    dplyr::summarise(v = stats::median(.data[[value]], na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(v = ifelse(is.finite(v), v, 0))
  m <- agg %>% dplyr::select(.r, .c, v) %>%
    tidyr::pivot_wider(names_from = .c, values_from = v, values_fill = 0)
  M <- as.matrix(m[, -1]); rownames(M) <- m$.r
  M
}

#' Normalise and filter, in the repo's order.
#'
#' "minmax": per-COLUMN min-max, drop rows whose max < the 75th percentile of the normalised
#' matrix, then min-max AGAIN so the drawn matrix spans the 0-1 its legend promises (the
#' re-normalisation is the fix recorded at .minmax_filter_normalize). "log": the filter on the
#' log matrix, then 1st-99th percentile saturation so one extreme cell does not own the ramp.
.ifh_normalise <- function(M, mode = c("minmax", "log"), percentile = IFH_PERCENTILE, what = "rows") {
  mode <- match.arg(mode)
  X <- if (mode == "minmax") .minmax_normalize_columns(M) else M
  pos <- as.vector(X); pos <- pos[is.finite(pos) & pos > 0]
  thr <- stats::quantile(pos, percentile, na.rm = TRUE)
  keep <- apply(X, 1, max, na.rm = TRUE) >= thr
  message(sprintf("  weak-row filter (%s, %s): threshold %.3f at the %dth percentile, removed %d, kept %d",
                  what, mode, thr, round(percentile * 100), sum(!keep), sum(keep)))
  if (sum(keep) < 3) stop("fewer than 3 ", what, " survive the weak filter -- nothing to draw")
  if (mode == "minmax") {
    out <- .minmax_normalize_columns(M[keep, , drop = FALSE]); lim <- c(0, 1)
  } else {
    out <- M[keep, , drop = FALSE]
    lim <- stats::quantile(as.vector(out), c(0.01, 0.99), na.rm = TRUE)
    out[out < lim[1]] <- lim[1]; out[out > lim[2]] <- lim[2]
  }
  list(m = out, limits = unname(lim), threshold = unname(thr), n_removed = sum(!keep),
       removed = rownames(M)[!keep])
}

#' Sensory `function [body part]` -> cluster, from the silenced producer's aggregate.
influence_sensory_function_matrix <- function(mode = "log", percentile = IFH_PERCENTILE,
                                              unit = c("cluster", "vc_cell_type")) {
  unit <- match.arg(unit)
  if (!identical(unit, "cluster"))
    stop("influence_sensory_function_matrix: the silenced producer aggregates onto DCV-rich ",
         "CLUSTERS only; unit = '", unit, "' has no table. Figure 4's VC-type matrix is ",
         "panels_vc_sensory_heatmap.R, on the efferent arm of the same producer.")
  if (!file.exists(IFH_SENSORY)) {
    warning("panels_influence_function_heatmap: ", IFH_SENSORY, " ABSENT -- sensory matrix ",
            "SKIPPED. Build it with ( DCV_INFLUENCE_TARGETS=dcv_rich_clusters nohup Rscript ",
            "R/process/sensory_function_influence.R > /tmp/sfi.log 2>&1 < /dev/null & ), ~1 h.",
            call. = FALSE); return(NULL)
  }
  x <- readr::read_csv(IFH_SENSORY, show_col_types = FALSE, progress = FALSE)
  # The producer has already divided by the seed count (influence_per_neuron = raw / n_source,
  # BANC-project's seed normalisation) and taken the median on the raw scale; log + 24 ONCE here.
  inf <- x %>%
    dplyr::filter(!is.na(.data$source_body_part), .data$source_body_part != "unknown",
                  .data$n_target_neurons >= SCI_MIN_TARGETS) %>%
    dplyr::mutate(adjusted_influence = log(.data$median_influence_per_neuron) + 24)
  if (!nrow(inf)) { warning("no sensory rows survived -- check ", IFH_SENSORY); return(NULL) }
  M <- .ifh_median_matrix(inf, "source_group", "cluster")
  nm <- .ifh_normalise(M, mode, percentile, "sensory function x body-part groups")
  bp <- sub("^.*\\[(.*)\\]$", "\\1", rownames(nm$m))
  ng <- inf %>% dplyr::distinct(.data$source_group, .data$n_source_types)
  nt <- inf %>% dplyr::distinct(.data$cluster, .data$n_target_neurons)
  list(m = nm$m, m_log = M, limits = nm$limits, body_part = bp,
       threshold = nm$threshold, n_removed = nm$n_removed, removed = nm$removed,
       n_groups = nrow(M), n_types = sum(ng$n_source_types),
       n_targets = sum(nt$n_target_neurons), n_clusters = ncol(M), n_unlabelled_types = 0L,
       mode = mode, percentile = percentile)
}

#' Effector group label for one effector neuron: cell_sub_class, retreating to cell_class,
#' then to "<super_class> (ungrouped)". 254 of the 469 BANC effectors have no cell_sub_class
#' but DO have a cell_class (abdomen_motor_neuron, proboscis_motor_neuron, ...), so the old
#' "motor (ungrouped)" bucket is mostly recoverable.
.ifh_effector_group <- function(sub_class, cell_class, super_class, abbreviate = TRUE) {
  g <- dplyr::coalesce(dplyr::na_if(as.character(sub_class), ""),
                       dplyr::na_if(as.character(cell_class), ""),
                       paste0(dplyr::coalesce(as.character(super_class), "unknown"), " (ungrouped)"))
  if (!abbreviate) return(g)
  g <- gsub("_", " ", g)
  g <- sub(" neurosecretory cell$", " NS", g)
  g <- sub(" motor neuron$", " MN", g)
  g <- sub(" intrinsic neuron$", " intrinsic", g)
  g <- sub("^visceral circulatory", "visceral / circulatory", g)   # not "visc. circ." (ASB 2026-10-30)
  g <- sub("^retrocerebral complex", "retrocerebral cx", g)
  g <- sub("^subesophageal zone", "SEZ", g)
  g <- sub("^ventral nerve cord", "VNC", g)
  g
}

#' Cluster -> effector group. All clusters that can be scored are rows: the only exclusion is
#' the tiny-cluster guard (fewer than CEI_MIN_TYPES cell types), because such a seed set is the
#' minimum for every target and reports its own size. No weak-row filter -- a cluster that
#' reaches no effector is a dark row, which is the finding, and 27 rows are legible.
#' `total = TRUE` (figure 4c, ASB 2026-10-16): NOT seed-normalised -- per (cluster, effector group)
#' log(SUM of raw influence over the group's neurons) + 24, the cluster's total drive on the group.
influence_cluster_effector_matrix <- function(mode = "log", total = FALSE) {
  if (!file.exists(CEI_CACHE)) {
    warning("panels_influence_function_heatmap: ", CEI_CACHE, " ABSENT -- effector matrix ",
            "SKIPPED. Build it with Rscript R/process/cluster_effector_influence.R", call. = FALSE)
    return(NULL)
  }
  if (!exists("banc.dcv")) stop("needs banc.dcv")
  x <- readRDS(CEI_CACHE)
  grp <- banc.dcv %>%
    dplyr::mutate(id = as.character(banc_root_id)) %>%
    dplyr::select(id, cell_sub_class, cell_class) %>% dplyr::distinct(id, .keep_all = TRUE)
  inf <- x$influence %>% dplyr::inner_join(x$effectors, by = "id") %>%
    dplyr::left_join(grp, by = "id") %>%
    dplyr::filter(!is.na(adjusted_influence))
  # SEED-NORMALISE THIS BLOCK TOO, or the merged panel puts two different quantities under one
  # colour bar. Here the SOURCE is the cluster, so the seed count is the cluster's neuron count and
  # the subtraction is per cluster rather than per column. The cache's own producer already
  # diagnosed this defect -- "C8 (5 cell types) had mean raw influence 1.8e-4 against C15's 0.70,
  # ~4000x lower ... a statement about cluster size, not about what the cluster reaches" -- and
  # answered it with a size FILTER. A filter hides the smallest offenders; it does not put the
  # survivors on a common scale. This does (R/startup/influence_norm.R).
  if (is.null(x$cluster_size) || !"n_seeds" %in% names(x$cluster_size))
    stop("panels_influence_function_heatmap: ", CEI_CACHE, " carries no cluster_size$n_seeds, so ",
         "the effector block cannot be seed-normalized and would share a color bar with a ",
         "sensory block that is. REFUSING -- rebuild the cache with cluster_effector_influence.R.")
  inf <- inf %>%
    dplyr::left_join(x$cluster_size %>% dplyr::select(cluster, n_seeds), by = "cluster") %>%
    dplyr::filter(!is.na(.data$n_seeds), .data$n_seeds > 0) %>%
    dplyr::mutate(adjusted_influence = if (isTRUE(total)) .data$adjusted_influence
                                       else .data$adjusted_influence - log(.data$n_seeds))
  # A SENSORY neuron is not an effector. One slipped into the cache's effector set through
  # flow == "efferent" (SNpp54, an annotation slip) and drew as a full column, "sensory
  # (ungrouped)" (batch 6 review round). Dropped here, by name in the message; the cache
  # owner (R/process/cluster_effector_influence.R) is the right place to fix the set.
  n_sens <- dplyr::n_distinct(inf$id[inf$super_class %in% "sensory"])
  if (n_sens) {
    message("cluster->effector: dropping ", n_sens, " sensory-super_class neuron(s) from the ",
            "effector columns (", paste(unique(inf$cell_type[inf$super_class %in% "sensory"]), collapse = ", "), ")")
    inf <- inf %>% dplyr::filter(!(super_class %in% "sensory"))
  }
  inf <- inf %>%
    dplyr::mutate(tgt_full = .ifh_effector_group(cell_sub_class, cell_class, super_class, abbreviate = FALSE),
                  tgt = .ifh_effector_group(cell_sub_class, cell_class, super_class))
  # Effector CLASS for the column strip is read off the FULL label: the abbreviations
  # ("visc. circ.") defeat .effector_class()'s "visceral|circulatory" match, which is how the
  # old panel's strip never showed a visceral-circulatory column.
  col_class <- inf %>% dplyr::distinct(tgt, tgt_full) %>%
    dplyr::mutate(k = .effector_class(tgt_full)) %>%
    { stats::setNames(.$k, .$tgt) }
  if (!nrow(inf)) { warning("no effector rows joined -- effector matrix SKIPPED."); return(NULL) }
  n_ungrouped <- dplyr::n_distinct(inf$id[grepl("\\(ungrouped\\)$", inf$tgt)])
  if (n_ungrouped) warning("panels_influence_function_heatmap: ", n_ungrouped, " effector ",
                           "neuron(s) have neither cell_sub_class nor cell_class and are drawn ",
                           "as '<super_class> (ungrouped)'.", call. = FALSE)
  dropped <- character(0)
  if (!is.null(x$cluster_size)) {
    dropped <- sort(x$cluster_size$cluster[x$cluster_size$n_types < CEI_MIN_TYPES])
    if (length(dropped)) {
      message("cluster->effector: dropping ", length(dropped), " cluster(s) with < ",
              CEI_MIN_TYPES, " cell types (", paste(dropped, collapse = ", "), ")")
      inf <- inf %>% dplyr::filter(!cluster %in% dropped)
    }
  } else {
    warning("cluster_size ABSENT from ", CEI_CACHE, " -- the tiny-cluster guard cannot run; ",
            "ALL clusters drawn. Rebuild with Rscript R/process/cluster_effector_influence.R",
            call. = FALSE)
  }
  M <- if (isTRUE(total)) {
    tt <- inf %>% dplyr::group_by(.data$cluster, .data$tgt) %>%
      dplyr::summarise(v = log(sum(.data[["Influence_score_(unsigned)"]])) + 24, .groups = "drop") %>%
      tidyr::pivot_wider(names_from = "tgt", values_from = "v")
    m <- as.matrix(tt[, -1]); rownames(m) <- tt$cluster; m
  } else .ifh_median_matrix(inf, "cluster", "tgt")
  if (mode == "minmax") {
    m <- .minmax_normalize_columns(M); lim <- c(0, 1)
  } else {
    m <- M; lim <- unname(stats::quantile(as.vector(M), c(0.01, 0.99)))
    m[m < lim[1]] <- lim[1]; m[m > lim[2]] <- lim[2]
  }
  # n NEURONS PER COLUMN, for the column labels: many effector groups are one or two neurons,
  # and "median influence per group" over one neuron is that neuron (batch 6 review round).
  col_n <- inf %>% dplyr::distinct(tgt, id) %>% dplyr::count(tgt) %>% { stats::setNames(.$n, .$tgt) }
  list(m = m, m_log = M, limits = lim, dropped = dropped,
       col_class = unname(col_class[colnames(m)]),
       col_n = unname(col_n[colnames(m)]), n_sensory_dropped = n_sens,
       n_eff = dplyr::n_distinct(inf$id), n_types = dplyr::n_distinct(inf$cell_type),
       n_groups = ncol(M), n_clusters = nrow(M), n_all_clusters = x$n_clusters,
       n_ungrouped = n_ungrouped, mode = mode)
}

########################################################################
#### Drawing                                                          ####
########################################################################

#' Dendrogram segments for one axis, leaves at 1..n in `hc$order`.
.ifh_dendro <- function(hc, horizontal = FALSE) {
  seg <- ggdendro::dendro_data(stats::as.dendrogram(hc), type = "rectangle")$segments
  n <- length(hc$order)
  p <- if (horizontal) {
    # rows: leaf index up the y axis, height running LEFT from the matrix edge
    ggplot(seg) + geom_segment(aes(x = y, xend = yend, y = x, yend = xend),
                               linewidth = 0.3, colour = "grey20", lineend = "square") +
      scale_x_reverse(expand = c(0, 0)) +
      scale_y_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0))
  } else {
    ggplot(seg) + geom_segment(aes(x = x, xend = xend, y = y, yend = yend),
                               linewidth = 0.3, colour = "grey20", lineend = "square") +
      scale_x_continuous(limits = c(0.5, n + 0.5), expand = c(0, 0)) +
      scale_y_continuous(expand = c(0, 0))
  }
  p + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
}

#' One clustered heatmap: dendrogram + strip on each axis, row labels on the right, column
#' labels below, magma fill, legends collected on the right.
#'
#' @param M the matrix to DRAW (already normalised); clustering runs on it, euclidean + ward.D2.
#' @param row_keys,col_keys annotation key per row / column of M (same order as dimnames).
#' @param row_cols,col_cols named colour vectors for those keys (from the CSV).
#' @param col_text_in inches reserved under the matrix for the rotated column labels.
#' @param row_order optional character vector of rownames giving a FIXED row order. When given,
#'   the rows are NOT clustered here and no row dendrogram is drawn -- the order is inherited
#'   from elsewhere. This is what lets figure 6's two influence heatmaps share one DCV-rich
#'   cluster order, driven by their clustering in the sensory influence heatmap.
#'   Clustering each panel independently gives two orders that look comparable and are
#'   not; a reader tracking a cluster across the row would be reading two different sequences.
.ifh_heatmap <- function(M, fill_name, limits, row_keys, row_cols, row_name,
                         col_keys, col_cols, col_name, row_labels = rownames(M),
                         col_labels = colnames(M), row_order = NULL, fill_values = NULL,
                         col_order = NULL,
                         col_keys2 = NULL, col_cols2 = NULL, col_name2 = NULL,
                         col_text_size = 8, row_text_size = 8,
                         col_block = NULL, block2_name = NULL, block2_limits = NULL,
                         col_legend = TRUE, col_groups = NULL) {
  inherit_rows <- !is.null(row_order)
  if (inherit_rows) {
    miss <- setdiff(rownames(M), row_order)
    if (length(miss))
      warning(".ifh_heatmap: ", length(miss), " row(s) absent from the inherited order (",
              paste(utils::head(miss, 5), collapse = ", "), ") -- appended at the end rather ",
              "than dropped, so nothing disappears silently.", call. = FALSE)
    rl <- c(intersect(row_order, rownames(M)), miss)
    hr <- NULL
  } else {
    hr <- stats::hclust(stats::dist(M), method = "ward.D2")
    rl <- rownames(M)[hr$order]
  }
  # A FIXED column order, for the same reason row_order exists: the merged panel keeps its two
  # blocks contiguous, so its columns are ordered within each block and NOT clustered across
  # them. No column dendrogram is drawn in that case -- one would claim a clustering the panel
  # did not compute.
  if (!is.null(col_order)) {
    cmiss <- setdiff(colnames(M), col_order)
    if (length(cmiss))
      warning(".ifh_heatmap: ", length(cmiss), " column(s) absent from the given order (",
              paste(utils::head(cmiss, 5), collapse = ", "), ") -- appended rather than dropped.",
              call. = FALSE)
    cl <- c(intersect(col_order, colnames(M)), cmiss)
    hc <- NULL
  } else {
    hc <- stats::hclust(stats::dist(t(M)), method = "ward.D2")
    cl <- colnames(M)[hc$order]
  }
  long <- as.data.frame(as.table(M)); names(long) <- c("r", "c", "v")
  # NOT MEASURED IS A TINT, NOT A GREY (2026-10-16): on the white-to-black house ramp the old grey NA
  # (#d9d9d9) read as a low value. `heatmap_not_measured` is pale blue, a hue the ramp never makes.
  message(sprintf("  heatmap: %d of %d cells not measured (drawn heatmap_not_measured)",
                  sum(is.na(long$v)), nrow(long)))
  long$r <- factor(as.character(long$r), levels = rl)
  long$c <- factor(as.character(long$c), levels = cl)
  lab_map <- stats::setNames(row_labels, rownames(M))
  cmap <- stats::setNames(col_labels, colnames(M))

  # TWO COLOUR SCALES WHEN THE PANEL HAS TWO BLOCKS (ASB, 2026-09-30: "Figure 4e needs a
  # different color scale for the from-sensory and the to-effector blocks"). The blocks measure
  # different things -- what the senses drive INTO a cluster, and what that cluster drives OUT to
  # effectors -- so one shared bar invited the reader to compare a number on the left with a
  # number on the right, which is not a comparison that means anything. `ggnewscale` lets the two
  # rasters live in ONE plot, so the row order, both strips, the row labels and the column labels
  # are untouched; only the fill is split. Both layers are drawn from the SAME `long` with the
  # same factor levels, so the axes stay complete and neither block shifts.
  two_block <- !is.null(col_block) && dplyr::n_distinct(col_block[colnames(M)]) == 2
  if (two_block) {
    bl <- col_block[as.character(long$c)]
    b1 <- sort(unique(bl))[1]
    L1 <- long[bl == b1, , drop = FALSE]; L2 <- long[bl != b1, , drop = FALSE]
    lim2 <- if (is.null(block2_limits)) range(L2$v, na.rm = TRUE) else block2_limits
    # EACH BLOCK GETS ITS OWN RANGE. Passing the merged range to block 1 would put it back on the
    # scale the split exists to get rid of -- the effector block sits higher, so a shared floor
    # and ceiling flattens the sensory block exactly as the pre-split panel did.
    limits <- range(L1$v, na.rm = TRUE)
    hm <- ggplot(mapping = aes(c, r, fill = v)) +
      geom_tile(data = L1) +
    # MAGMA = INFLUENCE ONTO EFFECTORS, VIRIDIS = SENSORY INFLUENCE, with a key. This panel is the
    # declared exception to "magma is the DCV percentile". `b1` (sorts first) is the effector block.
    # Each block keeps its OWN range. The bars are HORIZONTAL because the key sits at the bottom,
    # under the full-width matrix. Three breaks, not ggplot's default every integer: at 13-18 six
    # labels run together as "131415161718" under the short horizontal bar.
    scale_fill_gradientn(colours = unname(paper.cols[paste0("effector_ramp_", 1:6)]),
                         limits = limits, name = fill_name, oob = scales::squish,
                         values = fill_values, breaks = scales::breaks_pretty(n = 3),
                         na.value = paper_col("heatmap_not_measured"),
                         guide = guide_house_bar(order = 1)) +
      ggnewscale::new_scale_fill() +
      geom_tile(data = L2, aes(c, r, fill = v)) +
      scale_fill_gradientn(colours = unname(paper.cols[paste0("sensory_ramp_", 1:6)]),
                           limits = lim2, name = block2_name %||% "effector\ninfluence",
                           oob = scales::squish, breaks = scales::breaks_pretty(n = 3),
                           na.value = paper_col("heatmap_not_measured"),
                           guide = guide_house_bar(order = 2)) +
      # LIMITS PINNED EXPLICITLY, and this is not belt-and-braces -- it is a BUG FIX. With the
      # data supplied per LAYER rather than to `ggplot()`, the discrete scales are trained from
      # the layers and the imposed `cl` / `rl` order is LOST: measured 2026-09-30, the first
      # drawn column went from "tactile [eye]" to "corpus allatum NS", i.e. the effector block
      # jumped from the right-hand end to the left, and the row order changed with it. Nothing
      # errored and the panel looked plausible. Naming the limits restores the order the caller
      # asked for and makes it independent of how ggplot trains the scale.
      scale_x_discrete(limits = cl, expand = c(0, 0), labels = function(x) unname(cmap[x]))
  } else {
    hm <- ggplot(long, aes(c, r, fill = v)) +
      geom_tile() +
      scale_fill_gradientn(colours = unname(paper.cols[paste0("influence_ramp_", 1:6)]),
                           limits = limits, name = fill_name, oob = scales::squish,
                           values = fill_values,
                           na.value = unname(paper.cols[["influence_na"]]),
                           guide = guide_house_bar()) +
      scale_x_discrete(limits = cl, expand = c(0, 0), labels = function(x) unname(cmap[x]))
  }
  hm <- hm +
    scale_y_discrete(limits = rl, expand = c(0, 0), position = "right",
                     labels = function(x) unname(lab_map[x])) +
    labs(x = NULL, y = NULL) +
    # HOUSE STYLE: dense (5 pt) row names; with `col_groups` the ~130 column names give way
    # to one label per group in a strip below (individual names would print at 2.6 pt, under the floor).
    theme_house(dense = TRUE) +
    theme(axis.text.x = if (is.null(col_groups)) element_text(angle = 90, hjust = 1, vjust = 0.5) else element_blank(),
          axis.text.y = element_text(hjust = 0),
          axis.ticks = element_blank(), axis.ticks.length = unit(0, "pt"),
          axis.line = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_blank(), legend.position = "bottom",
          plot.margin = margin(0, 0, 0, 0))

  rstrip <- .row_strip(rl, row_keys[match(rl, rownames(M))], row_cols, row_name, show_labels = FALSE)
  cstrip <- .col_strip(cl, col_keys[match(cl, colnames(M))], col_cols, col_name,
                       show_legend = col_legend)
  # An optional SECOND column strip, drawn above the first: an additional column-side colour for
  # the first grouping category -- the block a column belongs to -- so it sits above the existing
  # per-column key rather than replacing it.
  cstrip2 <- if (!is.null(col_keys2))
    .col_strip(cl, col_keys2[match(cl, colnames(M))], col_cols2, col_name2, legend_nrow = 1) else NULL
  # No row dendrogram when the order is inherited: drawing one would imply this panel computed
  # the clustering, which it did not. A blank spacer keeps the grid geometry identical so the two
  # heatmaps still line up side by side.
  rden <- if (inherit_rows) patchwork::plot_spacer() else .ifh_dendro(hr, horizontal = TRUE)
  cden <- if (is.null(hc)) patchwork::plot_spacer() else .ifh_dendro(hc, horizontal = FALSE)

  # col dendro | [col strip 2] | col strip | [row dendro, row strip, matrix]. Absolute
  # widths/heights for the annotation tracks so they do not scale with the matrix; `null` for
  # the matrix itself.
  nrow_top <- 2 + !is.null(cstrip2)
  glab <- if (is.null(col_groups)) NULL else .hx_col_group_labels(cl, col_groups)
  plots <- c(list(cden), if (!is.null(cstrip2)) list(cstrip2), list(cstrip),
             list(rden), list(rstrip), list(hm), if (!is.null(glab)) list(glab))
  lay <- c(patchwork::area(1, 3),
           if (!is.null(cstrip2)) patchwork::area(2, 3),
           patchwork::area(nrow_top, 3),
           patchwork::area(nrow_top + 1, 1), patchwork::area(nrow_top + 1, 2),
           patchwork::area(nrow_top + 1, 3),
           if (!is.null(glab)) patchwork::area(nrow_top + 2, 3))
  # no column dendrogram (a given column order) -> no dendrogram band either (it printed as 0.34 in of white)
  hts <- unit(c(if (is.null(hc)) 0 else IFH_DENDRO_IN, rep(IFH_STRIP_IN, nrow_top - 1), 1, if (!is.null(glab)) attr(glab, "band_in")),
              c("in", rep("in", nrow_top - 1), "null", if (!is.null(glab)) "in"))
  # When the row order is inherited there is no dendrogram, so its column is given ZERO width
  # rather than an inch of blank page. That inch goes to the matrix, which is what makes a
  # wide column axis labellable (ASB, 2026-08-25: "the heatmap wider, and so the column
  # labels wider"). `.ifh_matrix_width_in()` below assumes this, so the two must move together.
  patchwork::wrap_plots(plots, design = lay,
                        widths  = unit(c(if (inherit_rows) 0 else IFH_DENDRO_IN, IFH_STRIP_IN, 1),
                                       c("in", "in", "null")),
                        heights = hts,
                        guides = "collect") &
    # one-line keys at 6 pt (house_legend geometry), side by side under the matrix
    house_legend("bottom") &
    theme(legend.text = element_text(size = pt_theme(HOUSE_PT$text)),
          legend.title = element_text(size = pt_theme(HOUSE_PT$text)),
          legend.box.spacing = unit(.pu(4), "pt"))
}

#' GROUP LABELS FOR A HEATMAP'S COLUMNS (house migration 2026-10-21; LOCAL helper, library request
#' `house_heatmap(col_groups =)`). `cl` is the drawn column order and `grp` a named vector column -> group;
#' consecutive runs of one group get a bracket and ONE rotated dense label. Labels are spread along x only
#' as far as needed to keep a 1.2 x type-size pitch, with a thin elbow leader to their bracket, so a
#' one-column group is still named and no two names touch. The strip's height (authored in) rides
#' along as attr "band_in" for the caller's layout.
.hx_col_group_labels <- function(cl, grp, pt = HOUSE_PT$dense) {
  g <- unname(grp[cl]); g[is.na(g)] <- "other"
  r <- rle(g); end <- cumsum(r$lengths); start <- end - r$lengths + 1
  lab <- gsub("_", " ", r$values)
  d <- data.frame(lab = lab, x0 = start - 0.45, x1 = end + 0.45, xm = (start + end) / 2)
  # pitch in COLUMN units: the printed matrix width is unknown here, so it is taken from the slot
  # (full width less the row-name and strip allowance the caller already measured, ~0.8 of the slot)
  cols_per_pt <- length(cl) / (PAGE_W * 0.80 * 72)
  dmin <- 1.2 * pt * cols_per_pt
  pos <- d$xm
  for (i in seq_along(pos)[-1]) pos[i] <- max(pos[i], pos[i - 1] + dmin)
  over <- pos[length(pos)] - (length(cl) + 0.5 - dmin / 2)
  if (over > 0) { pos[length(pos)] <- pos[length(pos)] - over
    for (i in rev(seq_along(pos))[-1]) pos[i] <- min(pos[i], pos[i + 1] - dmin) }
  d$xl <- pos
  w_in <- .ifh_text_width_in(lab, pt / 0.625)
  band <- 0.06 + 0.10 + 0.04 + w_in + 0.04               # bracket, leader, gap, longest name, margin
  y_br <- 1; y_el <- 1 - 0.10 / band; y_tx <- y_el - 0.04 / band
  p <- ggplot2::ggplot(d) +
    ggplot2::geom_segment(ggplot2::aes(x = x0, xend = x1, y = y_br, yend = y_br), linewidth = 0.3, colour = house_col("ink")) +
    ggplot2::geom_segment(ggplot2::aes(x = xm, xend = xl, y = y_br, yend = y_el), linewidth = 0.2, colour = "grey45") +
    ggplot2::annotate("text", x = d$xl, y = y_tx, label = d$lab, angle = 90, hjust = 1, vjust = 0.5,
                      size = pt_size(pt), family = "Helvetica", colour = "black") +
    ggplot2::scale_x_continuous(limits = c(0.5, length(cl) + 0.5), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::coord_cartesian(clip = "off") + ggplot2::theme_void()
  attr(p, "band_in") <- band
  p
}

#' CSV key for a sensory body-part label that may be compound ("coxa,front_leg",
#' "front_leg,trochanter"): whichever component the palette carries, through .body_part_key().
.ifh_body_part_key <- function(x) {
  vapply(strsplit(as.character(x), ","), function(parts) {
    k <- .body_part_key(parts)
    hit <- k[k %in% names(paper.cols)]
    if (length(hit)) hit[1] else k[length(k)]
  }, character(1))
}

.ifh_norm_text <- function(mode) {
  if (mode == "minmax")
    "each COLUMN (target) min-max rescaled to 0-1 on its own, so a column reads as which sources matter most to that target and columns are not comparable in magnitude"
  else
    "log(median raw influence) + 24, one scale for the whole matrix, saturated at the 1st and 99th percentiles"
}

########################################################################
#### Build                                                            ####
########################################################################

#' Height of an asset: the two annotation tracks, the rows at their pitch, and the rotated
#' column-label band (8 pt type, ~0.06 in per character plus a margin).
.ifh_height <- function(n_rows, col_labels, col_pt = 8) {
  # The label band scales with the label SIZE: 0.06 in per character is the 8 pt figure, and the
  # merged panel draws its column names at ~4 pt, so charging 8 pt would reserve ~1.5 in of blank
  # band under the matrix.
  IFH_DENDRO_IN + IFH_STRIP_IN + n_rows * IFH_ROW_IN + 0.06 * col_pt / 8 * max(nchar(col_labels)) + 0.25
}


########################################################################
#### The MERGED influence heatmap (ASB, 2026-08-25)                 ####
########################################################################
# ASB: "f and g can be merged into the same heatmap plot, with an additional columnside colour,
# which is the first grouping category, which is 'sensory influence to DCV-rich targets' and
# 'DCV-rich influence from to effectors'."
#
# One matrix, clusters down the rows, and the columns are the sensory sources followed by the
# effector groups, with a colour strip over the columns saying which block each belongs to.
#
# THE NORMALISATION HAD TO CHANGE, and the change is the reason this is not a simple cbind.
# Both source panels min-max each COLUMN on its own. In (f) a column is a CLUSTER, in (g) a column
# is an EFFECTOR GROUP -- so once (f) is transposed to put clusters on the rows, its normalisation
# runs along the merged matrix's ROWS while (g)'s runs along its COLUMNS. Pasting them under one
# colour bar would have meant one scale over two different quantities. Here BOTH blocks are
# re-min-maxed down the merged COLUMNS, so every column reads the same way: which clusters this
# sensory source, or this effector group, engages most. That is a different question from the one
# (f) used to answer, and the legend says so.
#' Order the columns of `B` by GROUP first, then by clustering inside each group.
#'
#' Used on both axes of the merged heatmap: on the columns so a body part is one contiguous band
#' (ASB, 2026-08-25), and on the rows so the region strip is (ASB, same day: "the first level of
#' clustering for the rows should also be by rowsidelabel colour"). The GROUPS themselves are
#' ordered by their mean profile, so neighbouring groups are the ones that behave alike; ties and
#' singletons fall back to name order rather than erroring. NA keys collapse to "other" rather
#' than dropping the column, so nothing disappears silently.
.ifh_group_then_cluster <- function(B, keys) {
  B <- B[, colSums(!is.na(B)) > 0, drop = FALSE]
  if (!ncol(B)) return(character(0))
  kk <- keys[colnames(B)]
  kk[is.na(kk)] <- "other"
  gm <- do.call(cbind, lapply(split(colnames(B), kk), function(cc)
    rowMeans(ifelse(is.na(B[, cc, drop = FALSE]), 0, B[, cc, drop = FALSE]))))
  g_ord <- if (ncol(gm) > 2)
    colnames(gm)[stats::hclust(stats::dist(t(gm)), "ward.D2")$order] else sort(colnames(gm))
  unlist(lapply(g_ord, function(g) {
    cc <- colnames(B)[kk == g]
    if (length(cc) < 3) return(sort(cc))
    sub <- ifelse(is.na(B[, cc, drop = FALSE]), 0, B[, cc, drop = FALSE])
    cc[stats::hclust(stats::dist(t(sub)), "ward.D2")$order]
  }), use.names = FALSE)
}

#' Width in inches of the widest of `x` when drawn at `pt`, MEASURED rather than assumed.
#' A guessed row-label width is what made the column-label size a guess too.
.ifh_text_width_in <- function(x, pt) {
  if (!length(x)) return(0)
  w <- grid::convertWidth(grid::stringWidth(as.character(x)), "in", valueOnly = TRUE)
  max(w, na.rm = TRUE) * (pt / 12)             # stringWidth measures at the default 12 pt
}

#' Inches left for the matrix itself on a `w_in`-wide asset, after the annotation tracks and the
#' row names. This is what the column-label size is computed from: a rotated label needs its own
#' FONT HEIGHT of column pitch or it collides with its neighbour, so the pitch has to be known,
#' not estimated. `row_dendro` is FALSE when the row order is inherited (no dendrogram drawn and
#' its column given zero width in .ifh_heatmap -- the two must agree).
.ifh_matrix_width_in <- function(w_in, row_labels, row_pt, row_dendro = FALSE, pad_in = 0.20) {
  w_in - (if (row_dendro) IFH_DENDRO_IN else 0) - IFH_STRIP_IN -
    .ifh_text_width_in(row_labels, row_pt) - pad_in
}

panel_influence_merged <- function(s = influence_sensory_function_matrix(),
                                   e = influence_cluster_effector_matrix()) {
  # e = NULL DRAWS THE SENSORY BLOCK ALONE. ASB asked for figure 5's version "but no 'to effector'
  # influence, ofc" -- the effector half is figure 4's question (what the DCV-rich clusters DRIVE),
  # and on figure 5 the targets ARE the effectors, so a to-effector block would be circular.
  if (is.null(e)) {
    if (is.null(s)) { warning("influence heatmap SKIPPED: the sensory matrix is absent.",
                              call. = FALSE); return(NULL) }
    # A ZERO-COLUMN EFFECTOR BLOCK, not a second drawing path. Everything below -- the padding,
    # the per-column rescale, the two strips, the within-group clustering, the dendrograms -- is
    # the drawing this panel already does, and duplicating it for a sensory-only variant would be a
    # parallel implementation. The block simply has no columns.
    e <- list(m = matrix(numeric(0), nrow = 0, ncol = 0,
                         dimnames = list(character(0), character(0))),
              col_class = character(0))
  }
  # ONE heatmap for both halves, with an additional column-side colour for the first grouping
  # category ('sensory influence to DCV-rich targets' and 'DCV-rich influence to effectors').
  # Both halves have the DCV-rich clusters on their rows, so the merge is a cbind, and a cluster
  # is read along one axis rather than tracked between two panels.
  if (is.null(s) || is.null(e)) {
    warning("merged influence heatmap SKIPPED: ",
            if (is.null(s)) "the sensory matrix " else "", if (is.null(e)) "the effector matrix " else "",
            "is absent.", call. = FALSE)
    return(NULL)
  }
  Ms <- t(s$m)                                   # clusters x sensory sources
  Me <- e$m                                      # clusters x effector groups
  cl <- union(rownames(Ms), rownames(Me))
  pad <- function(M) {
    out <- matrix(NA_real_, length(cl), ncol(M), dimnames = list(cl, colnames(M)))
    out[rownames(M), ] <- M
    out
  }
  Ms <- pad(Ms); Me <- pad(Me)
  # a cluster measured by only one side stays NA there and must READ as not measured
  n_only_s <- sum(rowSums(!is.na(Ms)) > 0 & rowSums(!is.na(Me)) == 0)
  n_only_e <- sum(rowSums(!is.na(Me)) > 0 & rowSums(!is.na(Ms)) == 0)
  if (n_only_s + n_only_e > 0)
    message(sprintf("  merged influence: %d cluster(s) measured only on the sensory side and %d only on the effector side; drawn as not-measured",
                    n_only_s, n_only_e))

  # ONE NORMALISATION FOR BOTH BLOCKS. The two source panels rescale along DIFFERENT axes --
  # the sensory matrix is min-maxed per cluster (its columns before transposing), the effector
  # matrix per effector group -- so cbinding them unchanged would put two meanings of "1.0" in
  # one colour bar. Both blocks are re-rescaled down the MERGED columns, i.e. every column says
  # which clusters that source or effector engages most, and the subtitle states it.
  # NO LONGER RESCALES, AND THE REASON IT USED TO IS GONE. This existed because the two blocks were
  # min-maxed along DIFFERENT axes, so cbinding them put two meanings of "1.0" in one colour bar.
  # On adjusted influence nothing is min-maxed and both blocks are already on ONE common scale --
  # log(influence) -- so the cbind is legitimate untouched, and rescaling would reintroduce exactly
  # the incomparability it was written to remove (ASB, 2026-09-29: "we should anyway not be
  # normalising but just using adjusted influence score").
  rescale_cols <- function(M) {
    return(M)
  }
  M <- cbind(rescale_cols(Ms), rescale_cols(Me))
  keep <- rowSums(!is.na(M)) > 0
  M <- M[keep, , drop = FALSE]

  # (the column order is built below, once the group keys exist -- ASB, 2026-08-25: "Group the
  # columns by the source / effector labels, and allow for clustering within those labels")

  # column keys. STRIP 1 (nearest the matrix) keeps each block's own key -- body part for a
  # sensory source, effector class for an effector group -- and STRIP 2 above it carries the
  # block itself, which is the grouping ASB asked for.
  # NAMES ARE THE SOURCE GROUPS, i.e. the ROWS of the sensory matrix -- `s$body_part` is one
  # entry per drawn source. Keying it on colnames(s$m_log) named it by CLUSTER, so every
  # lookup missed and the whole sensory half of the strip drew grey "NA".
  bpk <- stats::setNames(.ifh_body_part_key(s$body_part), rownames(s$m))
  eck <- stats::setNames(e$col_class, colnames(e$m))
  k1 <- c(bpk[colnames(Ms)], eck[colnames(Me)])
  cols1 <- c(.label_colours(unname(bpk), "sensory body parts"),
             .label_colours(unname(eck), "effector classes"))
  cols1 <- cols1[!duplicated(names(cols1))]
  # SHORT block names so the page's keys fit ONE line (house style 2026-10-21). They also decide which
  # block takes which ramp in .ifh_heatmap (the first in sort order takes the effector ramp), and
  # "cluster to effector" still sorts before "sensory to cluster", as the old names did.
  BLOCKS <- c("sensory to cluster", "cluster to effector")
  k2 <- stats::setNames(rep(BLOCKS, c(ncol(Ms), ncol(Me))), c(colnames(Ms), colnames(Me)))
  cols2 <- stats::setNames(unname(paper.cols[c("sensory", "efferent")]), BLOCKS)
  if (!ncol(Me)) { BLOCKS <- BLOCKS[1]; cols2 <- cols2[1] }

  # COLUMN ORDER: block, then GROUP, then clustering WITHIN the group (ASB, 2026-08-25). The
  # previous order clustered each block as a whole, which scattered a body part across the axis --
  # readable as a colour strip, unreadable once the columns carry names. Now every `antenna`
  # column is adjacent, and the columns inside `antenna` are ordered by their own similarity, so
  # the strip is a set of contiguous bands and a reader can find a body part by eye.
  col_order <- c(.ifh_group_then_cluster(Ms, bpk), .ifh_group_then_cluster(Me, eck))

  # THE STRIPS ARE IN COLOUR AGAIN (ASB, 2026-10-16: "if the heatmap is grey the side bars need to
  # be in color"). The fills went to the house grey ramp, so the strips -- block (sensory /
  # efferent), body part or effector class, and the row region -- are where the panel's
  # categories are read, in their palette hues. The morning's all-grey strips were reverted.

  cn <- .cluster_modal_region(rownames(M))       # row strip, as in both source panels

  # ROW ORDER: region first, then clustering within the region (ASB, 2026-08-25: "the first level
  # of clustering for the rows should also be by rowsidelabel colour"). The row strip IS the
  # region, so this makes it read as contiguous bands exactly as the column strips now do. The
  # cost is the row dendrogram: an imposed order is not the tree hclust would draw, so drawing one
  # would claim a clustering the panel did not compute (.ifh_heatmap replaces it with a spacer of
  # ZERO width, which is also where some of the extra width for the column names comes from).
  row_order <- .ifh_group_then_cluster(t(M), cn)

  # ROW NAMES SMALLER, MATRIX WIDER, COLUMN NAMES BIGGER (ASB, 2026-08-25). The three are one
  # change: the row names are the only elastic part of the width budget, so shrinking them is what
  # buys column pitch. 6 pt authored is 3.75 pt drawn -- below the 5 pt print floor, but these are
  # 28 short cluster names read at zoom, and the alternative is spending the width on them instead
  # of on 149 column names. The column size is then MEASURED off what is actually left, not
  # estimated: 0.85 of the pitch, so a rotated label cannot touch its neighbour.
  ROW_PT <- HOUSE_PT$dense / 0.625          # authored pt of the dense row names (5 pt printed)
  mw <- .ifh_matrix_width_in((PAGE_W - 8 / 72) / 0.625, cluster_label(rownames(M)), ROW_PT, row_dendro = FALSE)
  col_pt <- max(3.0, min(8, (mw / ncol(M)) * 72 * 0.85))
  message(sprintf(paste("  merged heatmap: %.2f in of matrix for %d columns = %.1f pt column",
                        "labels (%.1f pt DRAWN at PANEL_SCALE; the print floor is 5)."),
                  mw, ncol(M), col_pt, col_pt * 0.625))
  # LIMITS COME FROM THE DATA, NOT FROM c(0, 1). The 0-1 domain was correct only while every
  # column was min-max rescaled; on adjusted influence the values are log(influence) + 24, i.e.
  # ~25-27, and `oob = scales::squish` clamped EVERY cell to the top colour -- the panel rendered
  # as one flat block of red with no structure at all, and nothing errored (ASB, 2026-09-29).
  fill_lim <- range(M, na.rm = TRUE)
  message(sprintf("  merged heatmap fill limits (adjusted influence): %.2f to %.2f",
                  fill_lim[1], fill_lim[2]))
  p <- .ifh_heatmap(M,
                    # TWO SCALES: `k2` already labels every column with its block, so the split
                    # reuses the key the strip is drawn from rather than inventing a second one.
                    col_block = k2,
                    # NAMES FOLLOW THE BLOCKS (fixed 2026-10-19): `fill_name` titles the block that
                    # sorts FIRST, which is the effector block, so it was titled "from sensory" and
                    # the viridis bar "to effectors" -- invisible while the key was cropped out.
                    # ONE-LINE titles, beside their bars (house_legend)
                    block2_name = "from sensory (log)",
                    fill_name = "to effectors (log)",
                    limits = fill_lim,
                    row_keys = cn, row_cols = .region_strip_cols(cn), row_name = NULL,   # keys name the regions; no title, so the keys fit one line
                    # THE CLUSTERS ARE NAMED (ASB approved the names 2026-08-25). `C7` is still
                    # the key everywhere; only the drawn label carries the name.
                    row_labels = cluster_label(rownames(M)),
                    col_keys = k1, col_cols = cols1, col_name = "source / effector",
                    # NO KEY FOR THE BODY-PART / EFFECTOR-CLASS STRIP (2026-10-19): 28 entries would
                    # need ~1 in of page, and every column label already carries its body part
                    # ("[middle_leg]") or class ("... MN", "... NS"). Block, region and both bars keep keys.
                    col_legend = FALSE,
                    col_keys2 = k2, col_cols2 = cols2, col_name2 = NULL,
                    # COLUMN NAMES ARE DRAWN (ASB, 2026-08-25). They were suppressed when this
                    # panel shared a row with a legend column; with the legend cropped out (see
                    # below) the matrix takes the full page width, and the columns are grouped so
                    # a name sits inside a contiguous band of its own kind.
                    col_labels = colnames(M),
                    row_order = row_order,
                    row_text_size = ROW_PT,
                    # SIZED TO THE PITCH, from the MEASURED matrix width above rather than
                    # from an assumed one. A rotated label needs its font height of column pitch
                    # or it overlaps its neighbour; the message printed above states what the size
                    # came out as and what it is when drawn, because the honest lever for print
                    # legibility is FEWER COLUMNS, not a smaller font.
                    col_text_size = col_pt,
                    col_order = col_order,
                    # GROUP LABELS, not 130 column names (aesthetic review 2026-10-21, must-fix: they
                    # printed at 2.6 pt). Each body-part / effector-class run of the lower strip is
                    # named once; the full column list is the stats sidecar's table.
                    col_groups = k1)
  # THE KEY IS BACK (ASB, 2026-10-19: the panel "needs a key"), at the BOTTOM rather than in the
  # right-hand column the 2026-08-25 crop removed -- a bottom key costs height, not the matrix
  # width the column labels need.
  p <- p & theme(legend.position = "bottom", legend.box = "horizontal")
  attr(p, "n_sensory_cols") <- ncol(Ms); attr(p, "n_effector_cols") <- ncol(Me)
  # The builder REPORTS these; it does not recompute them. It used to, from its own copy of the
  # width constant, and the copy went stale the moment the row labels shrank -- the log said 3.5
  # pt while the panel drew 3.8.
  attr(p, "col_text_size") <- col_pt; attr(p, "matrix_width_in") <- mw
  p + patchwork::plot_annotation(
    title = "One influence map: what reaches the DCV-rich clusters, and what they reach",
    subtitle = paste(
      sprintf("Rows are the %d DCV-rich connectivity clusters, named. Columns are %d sensory source groups and %d effector groups, marked by the upper strip; the lower strip is the source's body part or the effector's class.",
              nrow(M), ncol(Ms), ncol(Me)),
      "Values are SEED-NORMALISED adjusted influence, log(influence / n source neurons) + 24; nothing is rescaled per row or column. THE TWO BLOCKS CARRY SEPARATE COLOUR SCALES -- magma for cluster-to-effector, viridis for sensory-to-cluster, each on its own range -- because they measure different quantities and a shared bar invited a comparison across the join that means nothing. The upper strip marks the block (sensory / efferent), the lower strip the body part or effector class, the row strip the region. Pale blue is not measured.",
      "In the cluster-to-effector block, efferent neurons are excluded: their axons leave the dataset, so their own presynapses are incomplete (seeds are each cluster's non-efferent members; efferents stay as effector targets).",
      "Rows are grouped by region -- the strip beside them -- and clustered (euclidean, ward.D2) within each region, on the merged matrix rather than on either half; columns are grouped by the lower strip and clustered within that group, and neither axis is clustered across its blocks.",
      "NB a DESCRIPTION, not a comparison: the model was run on DCV-rich targets only, so there is no non-DCV-rich row.",
      sep = " "))
}


build_influence_function_heatmaps <- function(mode = "log", percentile = IFH_PERCENTILE) {
  s <- influence_sensory_function_matrix(mode, percentile)
  e <- influence_cluster_effector_matrix(mode)
  if (is.null(s) || is.null(e)) {
    warning("panels_influence_function_heatmap: a matrix is ABSENT -- the merged asset is ",
            "SKIPPED, not drawn from the other half.", call. = FALSE)
    return(invisible(NULL))
  }

  # ONE PANEL, FULL WIDTH: sensory and effector blocks merged.
  p <- panel_influence_merged(s, e)
  IFH_FULL_W <- (PAGE_W - 8 / 72) / 0.625     # full-width slot less the 8 pt tag gutter
  # Height: dendrogram + strips + rows + the group-label band (column names are group labels, not
  # rotated). Rows keep their pitch, or the named row labels start to collide.
  .k <- c(.ifh_body_part_key(s$body_part), e$col_class)
  h <- 2 * IFH_STRIP_IN + ncol(s$m) * IFH_ROW_IN +
    attr(.hx_col_group_labels(unique(.k), stats::setNames(unique(.k), unique(.k))), "band_in") + 0.25
  message(sprintf("  merged heatmap saved height: %.2f in", h))
  # + IFH_KEY_IN for the key row restored on 2026-10-19, so the matrix keeps the height its row
  # labels need (a first build without it overprinted all 28 cluster names).
  IFH_KEY_IN <- 0.6
  h <- h + IFH_KEY_IN
  save_panel(p, "soma_dcv_influence_merged_banc", w = IFH_FULL_W,
             h = h + label_block_height(plot_label_text(p), IFH_FULL_W),
             fig = "figure_6", h_main = h)
  write_stat_sidecar(
    "figures/figure_6/links/soma_dcv_influence_merged_banc",
    "Sensory -> DCV-rich cluster -> effector influence, one matrix (BANC)",
    c("Rows: the DCV-rich connectivity clusters, named from data/derived/clusters/cluster_names.csv.",
      sprintf("Sensory block: %d of %d source groups (cell_function_detailed [body part], fallback cell_function; %d seeded cell-type x body-part combos of >= 2 neurons; sensory neurons with neither label are not seeded but ARE silenced), over %s DCV-rich target neurons in clusters with >= %d measured targets.",
              nrow(s$m), s$n_groups, s$n_types, format(s$n_targets, big.mark = ","), SCI_MIN_TARGETS),
      sprintf("Sensory influence: SILENCED (every other sensory neuron's output zeroed while one combo is seeded), full-graph Neumann solve, from %s.", IFH_SENSORY),
      sprintf("Weak-source filter: max < %.3f (%dth percentile of the %s matrix) removed %d of %d groups: %s.",
              s$threshold, round(s$percentile * 100), s$mode, s$n_removed, s$n_groups,
              paste(s$removed, collapse = "; ")),
      "Effector seeds: each cluster's NON-EFFERENT members (R/process/cluster_effector_influence.R); efferent members dropped per cluster are in the cache's cluster_size$n_efferent_dropped.",
      sprintf("Effector block: %d groups (cell_sub_class, fallback cell_class; %d neurons, %d cell types; %d ungrouped; %d sensory-super_class neurons dropped). Clusters with < %d cell types excluded: %s.",
              e$n_groups, e$n_eff, e$n_types, e$n_ungrouped, e$n_sensory_dropped, CEI_MIN_TYPES,
              if (length(e$dropped)) paste(e$dropped, collapse = ", ") else "none"),
      sprintf("Neurons per effector column: %s.", paste(sprintf("%s %d", colnames(e$m), e$col_n), collapse = "; ")),
      "Values: seed-normalised ADJUSTED influence, log(influence / n source neurons) + 24, used once. Sensory: median of raw per-seed-neuron influence over (combos in the group) x (neurons in the cluster), then log + 24. Effector: median of (adjusted influence - log n cluster neurons) over the group's neurons. NOTHING is min-max rescaled; the two blocks carry separate colour scales (1st-99th percentile saturation within each block's own matrix).",
      "Clustering: both axes are grouped by their annotation strip FIRST -- rows by region, columns by body part or effector class -- and clustered by hclust(dist(.), 'ward.D2') WITHIN each group, the groups themselves ordered by their mean profile. So neither axis is clustered across its groups, and no row dendrogram is drawn because the order is not the tree hclust would give."),
    table = dplyr::bind_rows(
      as.data.frame(as.table(t(s$m))) %>% stats::setNames(c("cluster", "column", "value")) %>%
        dplyr::mutate(block = "sensory source"),
      as.data.frame(as.table(e$m)) %>% stats::setNames(c("cluster", "column", "value")) %>%
        dplyr::mutate(block = "effector group")) %>%
      dplyr::mutate(value = round(value, 4)),
    # This panel's ROWS are approved cluster names, as its first stats line says, so it stamps
    # the name state it was built against -- see write_stat_sidecar()'s note and
    # R/process/check_cluster_name_stamp.R (removed in aeac5733bf).
    cluster_names = TRUE)

  .ncol <- nrow(s$m) + ncol(e$m)
  .pt <- attr(p, "col_text_size"); .mw <- attr(p, "matrix_width_in")
  .fit <- floor(.mw * 72 * 0.85 / (5 / 0.625))   # columns that would print at the 5 pt floor
  message(sprintf("merged influence heatmap: %d clusters x (%d sensory + %d effector) columns, h_main %.2f in",
                  ncol(s$m), nrow(s$m), ncol(e$m), h))
  message(sprintf("  column labels drawn at %.1f pt authored (= %.1f pt DRAWN at PANEL_SCALE).%s",
                  .pt, .pt * 0.625,
                  if (.pt * 0.625 < 5)
                    sprintf(paste(" BELOW the 5 pt print floor: %d columns is %d more than the %d that fit",
                                  "across the %.2f in of matrix. Raise IFH_PERCENTILE to drop weak sensory",
                                  "sources if print legibility is wanted."),
                            .ncol, .ncol - .fit, .fit, .mw) else ""))
  invisible(list(sensory = s, effector = e))
}
