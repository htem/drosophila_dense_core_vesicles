########################################################################
#### Figure 5 -- sensory influence onto the DCV-rich connectivity clusters ####
########################################################################
#
# ASB, 2026-08-07: "Let's then see a heatmap of sensory influence onto these clusters, and one of
# these clusters influence on effectors. Use the connectome_influence_maps repository to
# inspire the influence analysis, and see filtering logic for the heatmap analyses requested."
#
# THE FILTERING IS COPIED DELIBERATELY, from R/02_create_heatmaps.R (not in this repo) in that repo, so the two
# papers' heatmaps mean the same thing:
#   * influence is computed at cell_type x body_part_sensory, because one sensory cell type can
#     span several body parts and collapsing it to a type would average across them;
#   * min-max normalisation is applied BEFORE filtering, so the normalisation is relative to the
#     full matrix rather than to whatever survives;
#   * rows are dropped when their MAXIMUM falls below the 50th percentile of the whole matrix --
#     a source that never reaches any cluster strongly is not evidence of anything;
#   * columns are ordered by ward.D2, rows grouped by body part.
#
# HISTORY: this cache was unsilenced and has no producer; its reader was removed 2026-11-19 (see the note at
# cluster_effector_matrix()). The paragraph is kept because it says why the redesign moved off it.
# WHAT THE CACHE COULD AND COULD NOT SUPPORT. `banc_sensory_to_dcv_influence.rds` held influence from
# sensory seeds onto 14,056 DCV-rich targets. Every target is DCV-rich -- the model was only ever
# run on them -- so this heatmap describes how sensory drive is DISTRIBUTED ACROSS the clusters.
# It cannot say DCV-rich neurons receive more sensory drive than other neurons; there is no
# non-DCV-rich column, and the panel says so.
#
# The second heatmap ASB asked for, clusters -> effectors, needs an influence run in the OTHER
# direction and no such cache exists. It is not faked from this one.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_sensory_cluster_influence.R")
#   build_effector_tiling_panel()   # the retired heatmap/Sankey builders left 2026-08-21

suppressMessages({ library(dplyr); library(ggplot2); library(tidyr) })

SCI_UMAP  <- "data/banc/banc_dcv_connectivity_umap_joint.rds"
SCI_MIN_TARGETS <- 5   # a cluster needs this many measured targets to give a stable column

########################################################################
#### Aggregation, matching connectome_influence_maps                  ####
########################################################################
#
# ASB: "The influence heatmaps should aggregate more like the ones in the connectome influence
# maps repo." Three things there differ from what these panels did, and all three are adopted:
#
# 1. THE ROW UNIT IS A FUNCTIONAL GROUP, NOT A CELL TYPE. That repo builds
#    `source_group = paste0(function_label, " [", body_part, "]")` with
#    `function_label = coalesce(source_function_detailed, source_function)`
#    (01_sensory_influence_analysis.R). Ours was `cell_type [body_part]` -- 464 rows, which is why
#    the panel needed an arbitrary 30-row cap and still dropped 434 sources. BANC carries the same
#    information as `cell_function_detailed` / `cell_function`, covering 322 of 336 source cell
#    types (95.8%), and collapses them to 61 functional labels.
#
# 2. AGGREGATE THE RAW SCORE, THEN LOG IT. The repo takes
#    `median_influence = median(influence)` and only then `adjusted = log(median) + 24`. These
#    panels took the MEAN of values that were already logged, which is a different quantity: the
#    mean of logs is the log of the GEOMETRIC mean, and it lets one weakly-influenced member drag
#    a whole group down multiplicatively. Median-then-log is also robust to the long tail these
#    distributions have.
#
# 3. SOURCES ARE ROWS, TARGETS ARE COLUMNS, AND THE RESCALE IS PER COLUMN -- always. That is both
#    the repo's convention and ASB's "we always ask from the perspective of targets". The
#    cluster->effector panel below previously had it transposed, which forced a caveat explaining
#    that the rescale ran down columns in one panel and across rows in the other. It now matches.

#' Min-max rescale each column (i.e. each TARGET) to 0-1.
.minmax_normalize_columns <- function(m) {
  out <- apply(m, 2, function(z) {
    lo <- min(z, na.rm = TRUE); hi <- max(z, na.rm = TRUE)
    if (hi - lo < 1e-10) return(rep(0, length(z)))
    (z - lo) / (hi - lo)
  })
  dimnames(out) <- dimnames(m)
  out
}

#' Normalise, drop weak rows, then normalise AGAIN -- in that order, and the order is the
#' whole point.
#'
#' THE BUG THIS FIXES (ASB, 2026-08-20: "your heatmaps are very evidently incorrect").
#' Both influence heatmaps normalised per column and THEN dropped weak rows. Dropping rows
#' removes whichever row carried each column's minimum, so the surviving matrix no longer
#' spans 0-1: measured on the cluster-to-effector panel, every column still topped out at
#' exactly 1.000 but the column MINIMA ran from 0.041 to 0.271. The legend said
#' "per-target min-max" and showed a 0.00-1.00 bar, while the darkest blue meant 0.04 in one
#' column and 0.27 in another -- so colours were NOT comparable across columns, which is the
#' one thing a per-column min-max scale exists to promise.
#'
#' Filtering on the NORMALISED matrix is right -- "weak" should mean "never reaches any
#' target strongly relative to other sources", not "small in raw units", which would just
#' rank rows by the scale of the columns they happen to sit in. So the fix is not to reorder
#' the two steps but to re-normalise after the drop.
.minmax_filter_normalize <- function(m, percentile = 0.50, what = "sources") {
  mn <- .minmax_normalize_columns(m)
  keep <- .filter_weak_rows_keep(mn, percentile, what)
  .minmax_normalize_columns(m[keep, , drop = FALSE])
}

#' Which rows survive the weak filter (the predicate, so the caller can re-normalise).
.filter_weak_rows_keep <- function(m, percentile = 0.50, what = "sources") {
  thr <- stats::quantile(as.vector(m), percentile, na.rm = TRUE)
  keep <- apply(m, 1, max, na.rm = TRUE) >= thr
  message(sprintf("  weak-row filter (%s): threshold %.3f, removed %d, kept %d",
                  what, thr, sum(!keep), sum(keep)))
  keep
}

#' Drop sources that never reach any target strongly (repo's filter_weak_rows).
.filter_weak_rows <- function(m, percentile = 0.50, what = "sources") {
  thr <- stats::quantile(as.vector(m), percentile, na.rm = TRUE)
  keep <- apply(m, 1, max, na.rm = TRUE) >= thr
  message(sprintf("  weak-row filter (%s): threshold %.3f, removed %d, kept %d",
                  what, thr, sum(!keep), sum(keep)))
  m[keep, , drop = FALSE]
}

#' `function_label [body_part]`-style grouping for BANC cell types.
.banc_function_label <- function() {
  if (!exists("banc.meta.all")) stop("needs banc.meta.all")
  banc.meta.all %>%
    dplyr::filter(!is.na(cell_type), cell_type != "") %>%
    dplyr::transmute(ct = as.character(cell_type),
                     fl = dplyr::coalesce(as.character(cell_function_detailed),
                                          as.character(cell_function))) %>%
    dplyr::filter(!is.na(fl), fl != "") %>%
    dplyr::distinct(ct, .keep_all = TRUE)
}


#' Canonical `settings/paper_colours.csv` key for a raw body-part label.
#'
#' ASB: group with colour labels as connectome_influence_maps does -- that repo draws a
#' ComplexHeatmap `rowAnnotation` strip keyed on body part, coloured from its own colour CSV
#' (07_publication_heatmaps.R, build_row_annotation). We do the same, and the colours come from
#' OUR CSV, which already carries a `body_part` type. Only normalisation was needed: BANC writes
#' compound and sub-part labels ("coxa,front_leg", "wing_margin", "retina") that the CSV holds
#' under their parent ("front_leg", "wing", "eye"). Nothing is hardcoded and nothing new was added.
.body_part_key <- function(x) {
  x <- as.character(x)
  x <- sub("^.*,", "", x)                                  # "coxa,front_leg" -> "front_leg"
  x <- sub("^(wing)_(base|margin|tegula)$", "\\1", x)      # the tegula sits at the wing base
  x <- sub("^(retina|lamina)$", "eye", x)
  x <- sub("^(hemolymph_sensory|aorta)$", "aorta_hemolymph", x)
  x <- sub("^anterior_digestive_tract$", "digestive_tract", x)
  x <- sub("^abdominal_wall$", "abdomen", x)
  x <- sub("^metathoracic_chordotonal_organ$", "thorax", x)  # a thoracic CO, not a leg
  x <- sub("^wheelers_organ$", "prosternal_organ", x)        # Wheeler's = the prosternal organ
  x
}

#' Colours for a set of labels, from the CSV, warning loudly about anything it does not carry.
.label_colours <- function(keys, what = "labels") {
  u <- unique(keys[!is.na(keys)])
  miss <- setdiff(u, names(paper.cols))
  if (length(miss)) {
    warning("panels_sensory_cluster_influence: no colour in settings/paper_colours.csv for ",
            what, ": ", paste(miss, collapse = ", "), ". Drawn gray. ADD THEM TO THE CSV rather ",
            "than hardcoding a hex at the call site.", call. = FALSE)
  }
  setNames(ifelse(u %in% names(paper.cols), unname(paper.cols[u]), unname(paper.cols[["line_grey"]])), u)
}

#' A one-column colour strip that patchwork can align beside a heatmap.
#'
#' PRIMER STYLE (the design of
#' 2026_connectome_primer images/figure_3.pdf, generator scripts/fig3a_influence_heatmap.py):
#' the strip sits FLUSH against the matrix -- label | colour strip | matrix, no gap --
#' so with `show_labels = TRUE` the heatmap's OWN row labels move onto the strip and the
#' heatmap blanks its y text. Leaving them on the heatmap would force a white channel
#' between strip and matrix.
.row_strip <- function(row_levels, keys, cols, name, show_labels = FALSE, show_legend = TRUE) {
  d <- data.frame(y = factor(row_levels, levels = row_levels), k = keys, stringsAsFactors = FALSE)
  ggplot(d, aes(x = 1, y = y, fill = k)) +
    geom_tile() +
    scale_fill_manual(values = cols, name = name, na.value = unname(paper.cols[["line_grey"]]),
                      labels = function(x) gsub("_", " ", x),
                      guide = if (show_legend) "legend" else "none") +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_discrete(expand = c(0, 0)) +
    labs(x = NULL, y = NULL) +
    theme_house(dense = TRUE) +   # house ladder (2026-10-21)
    # BLANK THE LEAF ELEMENTS. theme_paper() sets axis.text.x and axis.text.y explicitly, so
    # blanking their parent `axis.text` silently does nothing, and the strip would draw a full set
    # of overlapping row labels beside the real ones.
    # size 8 authored = 5 pt drawn at PANEL_SCALE, the print floor.
    theme(axis.text.x = element_blank(),
          axis.text.y = if (show_labels) element_text(size = pt_theme(HOUSE_PT$dense)) else element_blank(),
          axis.ticks = element_blank(), axis.ticks.length = unit(0, "pt"),
          axis.line = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_blank(), legend.position = "bottom",
          plot.margin = margin(0, 0, 0, 0))
}


#' Effector class for a BANC `cell_sub_class` group, for the column colour strip.
#'
#' The counterpart of the sensory panel's body-part strip: the repo colours its rows by a
#' grouping variable, and here the informative grouping of the TARGETS is what kind of effector
#' they are. `neurosecretory` was not in settings/paper_colours.csv and has been ADDED there
#' rather than hardcoded here.
.effector_class <- function(x) {
  x <- as.character(x)
  # MATCH BOTH THE FULL AND THE ABBREVIATED LABELS. The column labels are shortened for legibility
  # ("digestive_tract_neurosecretory_cell" -> "digestive tract NS") BEFORE this is called, so
  # matching only the long form silently classed almost every target as "other" and the colour
  # strip went uniformly grey -- a grouping strip that groups nothing.
  ifelse(grepl("neurosecretory|\\bNS$", x), "neurosecretory",
  ifelse(grepl("motor|\\bMN$|steering", x), "motor",   # "haltere steering neuron" = 2 motor neurons
  ifelse(grepl("visceral|circulatory", x), "visceral_circulatory", "other")))
}

#' A one-row colour strip that patchwork can align above a heatmap.
#'
#' `strip_name` is the primer idiom (fig3a_influence_heatmap.py's axF.set_ylabel("flow")):
#' the strip's own name drawn as small horizontal text at its left end, naming the bar
#' without spending a legend title on it.
.col_strip <- function(col_levels, keys, cols, name, strip_name = NULL, show_legend = TRUE,
                       legend_nrow = NULL) {
  d <- data.frame(x = factor(col_levels, levels = col_levels), k = keys, stringsAsFactors = FALSE)
  ggplot(d, aes(x = x, y = 1, fill = k)) +
    geom_tile() +
    scale_fill_manual(values = cols, name = name, na.value = unname(paper.cols[["line_grey"]]),
                      labels = function(x) gsub("_", " ", x),
                      guide = if (show_legend) guide_house_keys(nrow = legend_nrow %||% 1) else "none") +
    scale_x_discrete(expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(x = NULL, y = strip_name) +
    theme_house(dense = TRUE) +   # house ladder (2026-10-21)
    theme(axis.text.x = element_blank(), axis.text.y = element_blank(),
          axis.title.y = element_text(angle = 0, size = pt_theme(HOUSE_PT$dense), hjust = 1, vjust = 0.5),
          axis.ticks = element_blank(), axis.ticks.length = unit(0, "pt"),
          axis.line = element_blank(),
          panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          panel.border = element_blank(), legend.position = "bottom",
          plot.margin = margin(0, 0, 0, 0))
}


#' Dominant CNS network per connectivity cluster, from the CSV the composition panel
#' persists (BANC-Project cerise_limon colours via the `net_*` keys). Absent -> NA + warn.
.cluster_dominant_network <- function(clusters) {
  f <- "data/banc/cluster_dominant_network.csv"
  if (!file.exists(f)) {
    warning("cluster network strip: ", f, " ABSENT (run the composition panel first) -- ",
            "strip drawn gray.")
    return(stats::setNames(rep(NA_character_, length(clusters)), clusters))
  }
  d <- readr::read_csv(f, show_col_types = FALSE)
  stats::setNames(d$territory[match(clusters, d$cluster)], clusters)
}

#' Modal ANATOMICAL REGION per DCV-rich cluster, for a row side colour bar that reports each
#' cluster's modal `region` label.
#'
#' Distinct from `.cluster_dominant_network()`, which reports a finer CNS-network territory
#' (olfactory, superior brain, leg VNC, ...). `region` is BANC's coarse three-way split --
#' central_brain / optic_lobe / ventral_nerve_cord -- so this strip answers "where in the CNS does
#' this cluster live", which is the question a reader has when comparing sensory input against
#' effector output for the same cluster.
.cluster_modal_region <- function(clusters) {
  f <- "data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv"
  na_out <- stats::setNames(rep(NA_character_, length(clusters)), clusters)
  if (!file.exists(f) || !exists("banc.dcv")) {
    warning("cluster region strip: ", f, " or banc.dcv unavailable -- strip drawn gray rather ",
            "than omitted, so the row still aligns.", call. = FALSE)
    return(na_out)
  }
  mem <- readr::read_csv(f, show_col_types = FALSE)
  mem <- mem[mem$dataset == "BANC", , drop = FALSE]
  reg <- banc.dcv[, c("cell_type", "region")]
  reg$cell_type <- as.character(reg$cell_type)
  m <- merge(mem[, c("cell_type", "cluster")], reg, by = "cell_type")
  m <- m[!is.na(m$region) & nzchar(m$region), , drop = FALSE]
  if (!nrow(m)) { warning("cluster region strip: no cluster joined a region -- gray.", call. = FALSE)
                  return(na_out) }
  tb <- table(m$cluster, m$region)
  modal <- colnames(tb)[max.col(tb, ties.method = "first")]
  names(modal) <- rownames(tb)
  stats::setNames(unname(modal[match(clusters, names(modal))]), clusters)
}

.region_strip_cols <- function(keys) {
  k <- sort(unique(keys[!is.na(keys)]))
  cols <- stats::setNames(unname(paper.cols[k]), k)
  if (any(is.na(cols))) {
    warning("cluster region strip: no CSV color for ", paste(k[is.na(cols)], collapse = ", "),
            " -- grey. Add the key to settings/paper_colours.csv rather than a call-site hex.",
            call. = FALSE)
    cols[is.na(cols)] <- unname(paper.cols[["mid_grey"]])
  }
  cols
}

.network_strip_cols <- function(keys) {
  k <- sort(unique(keys[!is.na(keys)]))
  cols <- stats::setNames(unname(paper.cols[paste0("net_", k)]), k)
  if (any(is.na(cols)))
    warning("cluster network strip: no net_ colour for ",
            paste(k[is.na(cols)], collapse = ", "), " -- grey.")
  cols
}

# The sensory-function x cluster heatmap is drawn by panels_influence_function_heatmap.R
# (figure 6d, Figure S15) from the silenced table
# data/banc/sensory_function_influence_to_dcv_rich_clusters_silenced.csv.

cluster_effector_matrix <- function() {
  if (!file.exists(CEI_CACHE)) {
    warning("panels_sensory_cluster_influence: ", CEI_CACHE, " ABSENT -- cluster->effector panel ",
            "SKIPPED rather than drawn from the sensory run, which is the other direction. ",
            "Build it with Rscript R/process/cluster_effector_influence.R")
    return(NULL)
  }
  if (!exists("banc.dcv")) stop("needs banc.dcv")
  x <- readRDS(CEI_CACHE)
  raw <- "Influence_score_(unsigned)"

  # Effector GROUPS, the counterpart of the sensory function labels. BANC's `cell_sub_class` is
  # already functional -- middle_leg_motor_neuron, wing_neurosecretory_cell,
  # retrocerebral_complex_neurosecretory_cell -- so it is the right unit, and it collapses 162
  # effector cell types to a few dozen readable groups.
  grp <- banc.dcv %>%
    dplyr::mutate(id = as.character(banc_root_id)) %>%
    dplyr::select(id, cell_sub_class) %>% dplyr::distinct(id, .keep_all = TRUE)
  inf <- x$influence %>% dplyr::inner_join(x$effectors, by = "id") %>%
    dplyr::left_join(grp, by = "id") %>%
    dplyr::filter(!is.na(adjusted_influence))
  n_nogrp <- sum(is.na(inf$cell_sub_class) | inf$cell_sub_class == "")
  if (n_nogrp) {
    warning("panels_sensory_cluster_influence: ", n_nogrp, " effector row(s) have no ",
            "cell_sub_class and fall back to super_class rather than being dropped.",
            call. = FALSE)
  }
  inf <- inf %>% dplyr::mutate(
    tgt = ifelse(is.na(cell_sub_class) | cell_sub_class == "",
                 paste0(dplyr::coalesce(super_class, "unknown"), " (ungrouped)"), cell_sub_class))
  if (!nrow(inf)) { warning("no effector rows joined a group -- panel SKIPPED."); return(NULL) }

  # Same tiny-cluster guard as before: a cluster seeded by a handful of neurons is the minimum
  # for every target and would draw as a zero stripe reporting its own size.
  n_dropped <- 0L; dropped <- character(0)
  if (!is.null(x$cluster_size)) {
    small <- x$cluster_size$cluster[x$cluster_size$n_types < CEI_MIN_TYPES]
    if (length(small)) {
      dropped <- sort(small); n_dropped <- length(small)
      message("cluster->effector: dropping ", n_dropped, " cluster(s) with < ", CEI_MIN_TYPES,
              " cell types (", paste(dropped, collapse = ", "), ")")
      inf <- inf %>% dplyr::filter(!cluster %in% small)
    }
  } else {
    warning("cluster_size ABSENT from the cache -- cannot drop tiny clusters. Rebuild with ",
            "Rscript R/process/cluster_effector_influence.R; drawing ALL clusters meanwhile.")
  }

  # SOURCES AS ROWS, TARGETS AS COLUMNS, median of the raw score then log -- matching the repo
  # and the sensory panel above. Sources here are the clusters; targets are the effector groups.
  agg <- inf %>%
    dplyr::group_by(src = cluster, tgt, cluster) %>%
    dplyr::summarise(med = stats::median(.data[[raw]], na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(v = log(med) + 24, v = ifelse(is.infinite(v) | is.nan(v), 0, v))
  message(sprintf("effector targets aggregated to %d groups (from %d cell types)",
                  dplyr::n_distinct(agg$tgt), dplyr::n_distinct(inf$cell_type)))

  # SHORTEN THE TARGET LABELS. "digestive_tract_neurosecretory_cell" and its siblings are ~34
  # characters rotated vertically; at panel scale they measured ~1.6 pt and ate 0.9 in of page
  # height. The information is in the body part plus the class, so the class is abbreviated.
  agg <- agg %>% dplyr::mutate(
    tgt = gsub("_", " ", tgt),
    tgt = sub(" neurosecretory cell$", " NS", tgt),
    tgt = sub(" motor neuron$", " MN", tgt),
    tgt = sub(" intrinsic neuron$", " intrinsic", tgt),
    # the longest label sets the panel's label band; at the 8 pt floor the full phrase
    # costs ~2 in of height, so the two longest stems are abbreviated too
    tgt = sub("^visceral circulatory", "visceral / circulatory", tgt),   # not "visc. circ." (ASB 2026-10-30)
    tgt = sub("^retrocerebral complex", "retrocerebral cx", tgt))
  m <- agg %>% dplyr::select(src, tgt, v) %>%
    tidyr::pivot_wider(names_from = tgt, values_from = v, values_fill = 0)
  rn <- m$src; M <- as.matrix(m[, -1]); rownames(M) <- rn

  n_groups <- ncol(M)
  # per TARGET, i.e. per effector group -- normalise, drop weak rows, re-normalise, so the
  # drawn matrix actually spans the 0-1 its legend advertises (see .minmax_filter_normalize).
  Mn <- .minmax_normalize_columns(M)
  # TWO filters cut rows here and only the FIRST was counted. `n_dropped` holds the
  # tiny-cluster guard's exclusions (1 cluster, C8); the weak-source filter below removes
  # several more, and nothing recorded how many -- so the panel could not truthfully say how
  # many of the companion panel's 28 clusters it shows. Counted before and after.
  n_before_weak <- nrow(Mn)
  .keep <- .filter_weak_rows_keep(Mn, 0.50, "clusters")
  Mn <- .minmax_normalize_columns(Mn[.keep, , drop = FALSE])
  n_weak <- n_before_weak - nrow(Mn)
  if (nrow(Mn) < 3) { warning("fewer than 3 clusters survived filtering -- panel SKIPPED."); return(NULL) }

  co <- stats::hclust(stats::dist(t(Mn)), method = "ward.D2")$order
  Mn <- Mn[, co, drop = FALSE]
  ro <- stats::hclust(stats::dist(Mn), method = "ward.D2")$order
  Mn <- Mn[ro, , drop = FALSE]
  list(m = Mn, n_groups = n_groups,
       m_log = M,   # unnormalised log(median)+24, for the Sankey (see sensory counterpart)
       n_total = dplyr::n_distinct(inf$cell_type), n_eff = dplyr::n_distinct(inf$id),
       n_clusters = nrow(Mn), n_dropped = n_dropped, dropped = dropped,
       n_weak = n_weak, n_all_clusters = n_before_weak + n_dropped)
}

# The two matrices above are read by figure 6d / Figure S15 and the tiling panel below.

# ---------------------------------------------------------------------------
# Tiling or convergence? (ASB, 2026-08-10: "ok, try") Do the DCV-rich clusters divide the
# effector field between them, or pile onto the same outputs? Pairwise cosine similarity
# between clusters' LINEAR effector-influence profiles: near 1 everywhere = convergence,
# near 0 off-diagonal = tiling.
# ---------------------------------------------------------------------------
build_effector_tiling_panel <- function() {
  e <- cluster_effector_matrix()
  if (is.null(e)) { warning("tiling panel: effector matrix NULL -- SKIPPED"); return(invisible()) }
  E <- exp(e$m_log - 24)
  En <- sweep(E, 1, rowSums(E), "/")
  cs <- En %*% t(En) / (sqrt(rowSums(En^2)) %o% sqrt(rowSums(En^2)))
  od <- cs[upper.tri(cs)]
  co <- stats::hclust(stats::dist(cs), method = "ward.D2")$order
  csx <- cs[co, co]
  long <- as.data.frame(as.table(csx)) |> stats::setNames(c("a", "b", "sim"))
  long$a <- factor(long$a, rownames(csx)); long$b <- factor(long$b, colnames(csx))

  # HOUSE STYLE (2026-10-21): house_heatmap() tiles, dense (5 pt) cluster tags, the one-line key.
  # The DIAGONAL (self-similarity, 1 by definition) carries no information and on a black = 1 ramp it
  # read as a feature, so it is drawn white with a thin outline and the key says so.
  long$sim[as.character(long$a) == as.character(long$b)] <- NA
  p <- house_heatmap(long, b, a, sim, scale = "none", cells = FALSE, dense = TRUE, tile_border = NA) +
    geom_tile(data = long[is.na(long$sim), ], fill = "white", colour = house_col("mark"), linewidth = 0.15) +
    # Three breaks; title beside the bar on one line. The ONE non-DCV sequential ramp: magma is the
    # DCV-percentile ramp paper-wide, so a cosine similarity drawn in it would read as DCV.
    scale_fill_paper_seq(name = "cosine similarity (diagonal blank)",
                                limits = c(0, 1), breaks = c(0, 0.5, 1), labels = house_minus, na.value = "white",
                                guide = guide_house_bar()) +
    # TAGS, NOT NAMES, ON BOTH AXES -- and the reason is measured rather than aesthetic. This
    # panel is `coord_fixed`, so the matrix is square and its side is set by the width left after
    # the y labels: at a 5/12 slot the approved names take ~1.9 of the 4.57 in, leaving 27 rows in
    # 2.6 in, i.e. 0.09 in per row against 0.11 in of 8 pt type. The names cannot be drawn here at
    # any legible size. They are on the S10 characterisation strip, on the figure-6 heatmap and in
    # the Methods; a similarity matrix is read by its blocks, and the tag is enough to index them.
    scale_y_discrete(labels = function(x) x) +
    coord_fixed() +
    labs(title = "The DCV-rich groups converge on the effector field; they do not tile it",
         subtitle = sprintf(paste0("Pairwise cosine similarity of the clusters' linear effector-influence ",
                                   "profiles (%d clusters x %d effector groups).\nMedian off-diagonal ",
                                   "similarity = %.2f (IQR %.2f-%.2f): most cluster pairs reach a broadly ",
                                   "shared effector\nprofile rather than private territories, consistent ",
                                   "with the neuroendocrine outputs dominating every cluster's reach."),
                            nrow(En), ncol(En), stats::median(od),
                            stats::quantile(od, 0.25), stats::quantile(od, 0.75)),
         x = NULL, y = NULL) +
    theme(legend.justification = "left")
  house_check_pitch(nrow(csx), 2.4, pt = HOUSE_PT$dense, what = "cluster")
  # 5/12 of the page (S10 row 3 is 3/4/5): 5/12 * 6.85 / 0.625 = 4.567 in, and the named
  # cluster labels need every bit of it. The WIDTH is the type-size contract and does not move.
  #
  # HEIGHT 4.40: this panel alone decides its row's height (`row_h()` returns
  # `max(frac / aspect)`), and below it the 28 tag rows overprint (5 pt type on a ~5 pt pitch).
  # The afferent scatter that shares the row is saved at the same h_main (APD_H).
  save_panel(p, "soma_dcv_effector_tiling_banc", w = (5 / 12 * PAGE_W - 8 / 72) / 0.625, h = 5.0, fig = "figure_6", h_main = 4.40)
  write_stat_sidecar("figures/figure_6/links/soma_dcv_effector_tiling_banc",
    "Effector-profile similarity between DCV-rich clusters (BANC)",
    lines = c(sprintf("Clusters: %d; effector groups: %d.", nrow(En), ncol(En)),
              sprintf("Off-diagonal cosine similarity: median %.3f, IQR [%.3f, %.3f], min %.3f, max %.3f.",
                      stats::median(od), stats::quantile(od, 0.25), stats::quantile(od, 0.75),
                      min(od), max(od)),
              "Profiles are LINEAR median influence shares per cluster (rows sum to 1), so similarity is about WHERE influence lands, not how much."))
  invisible(cs)
}
