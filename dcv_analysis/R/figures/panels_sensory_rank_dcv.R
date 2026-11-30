# DCV density along each sensory modality's influence axis (BANC) -- in support of Figure 4.
#
# ASB 2026-10-23: "Are particular sensory systems more or less DCV-dense? ... use adjusted influence to
# rank-order all downstream non-afferent cells in the BANC, how does this correlate with DCV-density /
# what is the shape of DCV-density along these axes? I expect vision for example to be DCV-poor early,
# and get denser, whereas gustation will be dense early."
#
# INPUT  data/banc/sensory_modality_influence_all_targets_silenced.parquet
#        (R/process/sensory_modality_rank_influence.R: one silenced channel per afferent cell_function)
#        banc.dcv (R/startup/load_light.R): per-neuron soma DCV density, NP classes (banc_soma_dcv_density)
#        data/thresholds/peptidergic_threshold.rds: the BANC DCV-rich cut (plateau start, 2026-10-23)
# AXIS   For modality m, every non-afferent neuron with a DCV score is ranked by adjusted influence from m,
#        most influenced first, and binned into RANK_BINS equal-count bins. Neurons m cannot reach at all
#        (influence 0) are reported, not binned.
# READOUT per bin: the share of neurons belonging to DCV-rich cell types (type median > cut), and the median
#        soma density. Per modality: Spearman of adjusted influence with density over neurons, and over cell
#        types (type medians of both).
# BASELINES (so a modality's shape is not just "near sensory input"):
#   all-modality  the same profile with neurons ranked by their mean adjusted influence over all modalities
#                 (grey line in every facet);
#   specificity   neurons ranked by adjusted influence from m MINUS their mean over the other modalities,
#                 so the axis is "nearer to m than to the rest" (review table + supplement panel).
#
#   source("R/startup/load_light.R"); source("R/figures/panels_sensory_rank_dcv.R"); build_sensory_rank_dcv()
# Writes data/derived/influence/sensory_rank_dcv_{profile,summary}.csv and panels sensory_rank_dcv_{profile,rho,spec}_banc.
#
# INPUT SWITCH (2026-10-24; ASB: "where are the internal sensors, like ISN and the aorta sensory neurons? May be useful
# to separate by body_part"). build_sensory_rank_dcv("region") reads the cell_function x body-region run
# (DCV_MODALITY_GROUPING=function_region: 29 channels "function | region | internal/external", >= 4 seeds in the graph)
# and writes everything with the suffix _region: data/derived/sensory_rank_dcv_region_{profile,summary}.csv, panels
# sensory_rank_dcv_{rho,profile,spec}_banc_region (+ _all: every channel, review only) in figures/figure_6/links.
# Differences from the 11-channel run that matter for reading it:
#   * the baseline ("mean of all channels") and the specificity "others" now average 29 channels, so a modality split
#     over many regions (tactile: 7) weighs more in the mean, and a region channel's specificity is measured against
#     the same modality's other regions too;
#   * the summary carries the seed coverage: labelled neurons per channel, how many are in the influence graph, and
#     the labelled groups that never became a channel (fewer than 4 seeds in the graph; CB0991 aorta is one).
# 2026-10-24 (ASB: "We need to add in the aorta, and other small groups"): every labelled channel with >= 1 seed in the
# graph is solved (35 channels; was 29 at >= 4 seeds). The six new ones are CB0991 aorta (2 seeds), AC thermosensory
# hemolymph (3) and four external 2-seed channels; one of those, proprioception | abdomen (SNpp54), reaches no target
# (no outgoing edge of >= 5 synapses; in the graph only as a postsynaptic partner), so 34 are ranked, 5 of them flagged in the rho panel (open point,
# "n = k") and the sidecar. gustatory | hemolymph (1 labelled neuron, every edge < 5 synapses) is not in the graph.
# Supplement layout (29 facets do not read at page width): every internal-organ channel, plus each external modality's
# largest body region (by seeds), in two blocks of five columns; the other external channels are in the table and in
# the review-only _all panel.

SRD_INPUTS <- list(
  modality = list(path = "data/banc/sensory_modality_influence_all_targets_silenced.parquet", suffix = "", fig = "figure_6"),
  region   = list(path = "data/banc/sensory_modality_region_influence_all_targets_silenced.parquet", suffix = "_region",
                  fig = "figure_5"))
SRD_IN <- SRD_INPUTS$modality$path   # the 2026-10-23 name, kept for callers
SRD_BINS <- 20L
SRD_MIN_SEED <- 1L                   # sensory_modality_rank_influence.R, function_region grouping (4 -> 1, 2026-10-24)
SRD_FLAG_SEED <- 4L                  # channels with fewer seeds are solved but flagged: open point (rho), dagger (profiles); counts in the sidecar
# Shared rho axis for the twin lollipops of the afferent page, (d) here and (f) efferent_rank_dcv_rho_banc
# (panels_efferent_rank_dcv.R): both read this so the two x ranges match. Set by srd_rho_limits().
srd_rho_limits <- function(...) {
  v <- unlist(list(...)); v <- v[is.finite(v)]
  # 0.17 / 0.12 of padding held the value-on-mark labels; those were dropped (aesthetic review 2026-11-04), so only
  # the point needs room
  c(min(-0.05, min(v)) - 0.04, max(0.05, max(v)) + 0.04)
}
SRD_PAGE_W <- if (exists("PAGE_W")) PAGE_W else 6.85
# (d)'s slot on the afferent page, printed inches: 3.5/12, since (b) takes 5/12 for larger meshes and EM, beside (d) and (e)
SRD_RHO_SLOT_IN <- SRD_PAGE_W * 3.5 / 12
# h_main, saved inches. Tall enough that the 35 / 30 row names print at 6 pt, not the 5 pt dense size, and
# 8.6 so (d) and (e) span the height of (b) (5.4 in printed)
SRD_RHO_H <- 8.6
SRD_SUP_NCOL <- 6L                   # S17 (a) and (b): one tile width on the page (style review 2026-11-09)
SRD_SUP_ROW_H <- 1.25                # saved inches per facet row in S17 (a) and (b); 1.05 / 0.95 gave ~0.2 in plots
SRD_SUP_FIXED_H <- 0.75              # block headings, x title and key
SRD_STRIP_WRAP <- 18L                # strwrap width: strip lines of <= 17 characters (19 -> 18, 2026-11-11: "neurohemal complex" clipped at 18)
SRD_DENSE_ROWS <- 40L                # more rows than this: dense size (the review-only _all panels)
# > SRD_DENSE_ROWS rows: row names and values at the dense size (dense labels for long name lists)
.srd_dense_rows <- function(g) {
  for (i in seq_along(g$layers)) if (inherits(g$layers[[i]]$geom, "GeomText")) g$layers[[i]]$aes_params$size <- pt_size(HOUSE_PT$dense)
  g + ggplot2::theme(axis.text.y = ggplot2::element_text(size = pt_theme(HOUSE_PT$dense)))
}

.srd_data <- function(input = "modality") {
  path <- SRD_INPUTS[[input]]$path
  stopifnot(!is.null(path), file.exists(path))
  inf <- arrow::read_parquet(path) %>% dplyr::mutate(root_id = as.character(.data$root_id))
  # A channel can be solved yet reach no target (2026-10-24: proprioception | abdomen, SNpp54, 2 seeds that are in the
  # graph only as postsynaptic partners -- no outgoing edge of >= 5 synapses): no rank, no rho. Removed here, before the all-channel baseline
  # and specificity means, and reported with the dropped groups.
  unreached <- inf %>% dplyr::group_by(.data$modality) %>% dplyr::summarise(r = any(.data$influence_raw > 0), .groups = "drop") %>%
    dplyr::filter(!.data$r) %>% dplyr::pull(.data$modality)
  inf <- inf %>% dplyr::filter(!(.data$modality %in% unreached))
  .rc <- dcv_rich_cut("banc"); thr <- .rc$cut   # the type call reads soma NP-DCV density
  d <- banc.dcv %>% dplyr::transmute(root_id = as.character(.data$root_id), cell_type = .data$cell_type,
                                     super_class = .data$super_class, density = .data$banc_soma_dcv_density,
                                     np_density = .data[[.rc$col]]) %>%
    dplyr::filter(!is.na(.data$density), !grepl("sensory", .data$super_class)) %>%
    dplyr::distinct(.data$root_id, .keep_all = TRUE)
  ty <- d %>% dplyr::filter(!is.na(.data$cell_type), .data$cell_type != "") %>% dplyr::group_by(.data$cell_type) %>%
    dplyr::summarise(type_med = stats::median(.data$density), type_med_np = stats::median(.data$np_density, na.rm = TRUE),
                     .groups = "drop") %>% dplyr::mutate(rich = !is.na(.data$type_med_np) & .data$type_med_np > thr)
  d <- d %>% dplyr::left_join(ty, by = "cell_type")
  x <- inf %>% dplyr::inner_join(d, by = "root_id")
  stopifnot(nrow(x) > 0.8 * nrow(d) * dplyr::n_distinct(inf$modality))
  # all-modality baseline and specificity, per neuron
  w <- x %>% dplyr::group_by(.data$root_id) %>%
    dplyr::mutate(all_mean = mean(.data$adjusted_influence),
                  others_mean = (sum(.data$adjusted_influence) - .data$adjusted_influence) / (dplyr::n() - 1),
                  specificity = .data$adjusted_influence - .data$others_mean) %>% dplyr::ungroup()
  list(x = w, thr = thr, n_neurons = dplyr::n_distinct(w$root_id), unreached = unreached)
}

.srd_profile <- function(x, score, label) {
  x %>% dplyr::filter(.data[[score]] > 0 | score == "specificity") %>% dplyr::group_by(.data$modality) %>%
    dplyr::mutate(rank_pct = 100 * (rank(-.data[[score]], ties.method = "average") - 0.5) / dplyr::n(),
                  bin = pmin(SRD_BINS, floor(.data$rank_pct / (100 / SRD_BINS)) + 1)) %>%
    dplyr::group_by(.data$modality, .data$bin) %>%
    dplyr::summarise(rank_mid = (dplyr::first(.data$bin) - 0.5) * 100 / SRD_BINS, n = dplyr::n(),
                     rich_pct = 100 * mean(.data$rich %in% TRUE), med_density = stats::median(.data$density),
                     .groups = "drop") %>% dplyr::mutate(axis = label)
}

# Seed coverage for the region grouping, rebuilt exactly as sensory_modality_rank_influence.R groups (labelled sensory
# neurons x data/reference/sensory_body_region.csv, "unknown_sensory" dropped), counted with and without the graph filter.
.srd_seed_coverage <- function() {
  ann <- arrow::read_feather("data/banc/banc_888_annotations_cache.feather") %>% dplyr::mutate(root_id = as.character(.data$root_id))
  ids <- as.character(readRDS("data/banc/banc_influence_calculator.rds")$index_to_id)
  reg <- utils::read.csv("data/reference/sensory_body_region.csv", stringsAsFactors = FALSE) %>% dplyr::rename(body_region = "region")
  ann %>% dplyr::filter(grepl("sensory", .data$super_class), !is.na(.data$cell_function), .data$cell_function != "",
                        .data$cell_function != "unknown_sensory") %>%
    dplyr::inner_join(reg, by = "body_part_sensory") %>% dplyr::distinct(.data$root_id, .keep_all = TRUE) %>%
    dplyr::mutate(modality = paste0(.data$cell_function, " | ", .data$body_region, " | ", ifelse(.data$internal, "internal", "external"))) %>%
    dplyr::group_by(.data$modality) %>%
    dplyr::summarise(n_annotated = dplyr::n(), n_in_graph = sum(.data$root_id %in% ids),
                     cell_types = paste(names(sort(table(.data$cell_type), decreasing = TRUE)), collapse = ";"), .groups = "drop")
}

# Does the internal / external split separate on rho? Permute the site LABELS over channels (not channel pairs);
# statistic = median rho of internal channels minus median of external. Two-sided.
.srd_site_perm <- function(sm, col = "rho_type", n_perm = 10000L, seed = 1L) {
  v <- sm[[col]]; s <- sm$site == "internal"
  obs <- stats::median(v[s]) - stats::median(v[!s])
  set.seed(seed)
  null <- replicate(n_perm, { k <- sample(s); stats::median(v[k]) - stats::median(v[!k]) })
  list(col = col, n_int = sum(s), n_ext = sum(!s), med_int = stats::median(v[s]), med_ext = stats::median(v[!s]), obs = obs,
       p = (1 + sum(abs(null) >= abs(obs) - 1e-12)) / (n_perm + 1), n_perm = n_perm,
       wilcox_p = suppressWarnings(stats::wilcox.test(v[s], v[!s])$p.value))
}

sensory_rank_dcv_tables <- function(input = "modality") {
  # (2026-10-24) the < 4-seed channels are flagged downstream; nothing here filters on seed number
  D <- .srd_data(input); x <- D$x; sfx <- SRD_INPUTS[[input]]$suffix
  base <- x %>% dplyr::distinct(.data$root_id, .keep_all = TRUE) %>% dplyr::select(-"modality") %>%
    tidyr::crossing(modality = unique(x$modality)) %>% dplyr::mutate(adjusted_influence = .data$all_mean)
  prof <- dplyr::bind_rows(.srd_profile(x, "adjusted_influence", "modality"),
                           .srd_profile(base, "adjusted_influence", "all-modality baseline"),
                           .srd_profile(x, "specificity", "specificity"))
  tl <- x %>% dplyr::filter(!is.na(.data$cell_type), .data$cell_type != "") %>%
    dplyr::group_by(.data$modality, .data$cell_type) %>%
    dplyr::summarise(inf = stats::median(.data$adjusted_influence), spec = stats::median(.data$specificity),
                     den = dplyr::first(.data$type_med), .groups = "drop")
  sm <- x %>% dplyr::group_by(.data$modality) %>%
    dplyr::summarise(n_seed = dplyr::first(.data$n_seed), n_targets = dplyr::n(), n_reached = sum(.data$adjusted_influence > 0),
                     rho_neuron = stats::cor(.data$adjusted_influence, .data$density, method = "spearman"),
                     rho_neuron_spec = stats::cor(.data$specificity, .data$density, method = "spearman"), .groups = "drop") %>%
    dplyr::left_join(tl %>% dplyr::group_by(.data$modality) %>%
                       dplyr::summarise(n_types = dplyr::n(), rho_type = stats::cor(.data$inf, .data$den, method = "spearman"),
                                        rho_type_spec = stats::cor(.data$spec, .data$den, method = "spearman"), .groups = "drop"),
                     by = "modality")
  top <- prof %>% dplyr::filter(.data$axis == "modality") %>% dplyr::group_by(.data$modality) %>%
    dplyr::summarise(rich_pct_top5 = mean(.data$rich_pct[.data$bin == 1]), rich_pct_top25 = mean(.data$rich_pct[.data$bin <= 5]),
                     rich_pct_bottom25 = mean(.data$rich_pct[.data$bin > SRD_BINS - 5]), .groups = "drop")
  sm <- sm %>% dplyr::left_join(top, by = "modality") %>% dplyr::arrange(dplyr::desc(.data$rich_pct_top5))
  sm$overall_rich_pct <- 100 * mean(x$rich[!duplicated(x$root_id)] %in% TRUE)
  unreached <- data.frame(modality = D$unreached)   # solved, reaching no target (see .srd_data)
  perm <- NULL; dropped <- NULL
  if (input == "region") {
    parts <- strsplit(sm$modality, " | ", fixed = TRUE)
    sm$cell_function <- vapply(parts, `[`, "", 1); sm$body_region <- vapply(parts, `[`, "", 2); sm$site <- vapply(parts, `[`, "", 3)
    cov <- .srd_seed_coverage()
    sm <- sm %>% dplyr::left_join(cov, by = "modality") %>% dplyr::mutate(n_seed_absent = .data$n_annotated - .data$n_in_graph)
    stopifnot(all(sm$n_in_graph == sm$n_seed))   # the run's seeds are the in-graph labelled neurons
    # labelled groups that never became a channel (too few seeds in the graph)
    dropped <- cov %>% dplyr::filter(!(.data$modality %in% sm$modality)) %>%
      dplyr::mutate(reason = ifelse(.data$modality %in% unreached$modality,
                                    sprintf("solved (%d of %d labeled neurons in the graph) but reaches no target: no outgoing edge of >= 5 synapses",
                                            .data$n_in_graph, .data$n_annotated),
                                    sprintf("%d of %d labeled neurons in the influence graph (< %d seed)", .data$n_in_graph, .data$n_annotated, SRD_MIN_SEED)))
    perm <- list(type = .srd_site_perm(sm, "rho_type"), type_spec = .srd_site_perm(sm, "rho_type_spec"))
  }
  sm$label <- .srd_label(sm$modality)
  sm$solved <- TRUE
  out_sm <- if (is.null(dropped) || !nrow(dropped)) sm else
    dplyr::bind_rows(sm, dropped %>% dplyr::mutate(n_seed = .data$n_in_graph, label = .srd_label(.data$modality), solved = FALSE,
                                                   cell_function = sub(" \\|.*", "", .data$modality),
                                                   site = sub(".*\\| ", "", .data$modality)))
  utils::write.csv(prof, sprintf("data/derived/influence/sensory_rank_dcv%s_profile.csv", sfx), row.names = FALSE)
  utils::write.csv(out_sm, sprintf("data/derived/influence/sensory_rank_dcv%s_summary.csv", sfx), row.names = FALSE)
  invisible(list(prof = prof, sm = sm, n_neurons = D$n_neurons, thr = D$thr, input = input, perm = perm, dropped = dropped))
}

# Display labels. 11-channel: the modality. Region channels: "modality, region", with the named internal sensors
# by cell type (ISN, SPSN, CB0991) and "visceral" dropped inside internal organs (the organ already says it).
.srd_label <- function(m) {
  fun_lab <- function(f) {
    f <- gsub("_", " ", f)
    f[f == "visceral mechanosensation"] <- "visceral mechano."; f[f == "visual chromatic"] <- "visual"
    f[f == "unknown mechanosensory"] <- "mechano."; f[f == "visceral chemosensation"] <- "visceral chemo."; f
  }
  if (!any(grepl(" | ", m, fixed = TRUE))) return(fun_lab(m))
  named <- c(`interoceptive | hemolymph` = "ISN (hemolymph)", `aorta | aorta` = "aorta (CB0991)",
             `visceral_chemosensation | uterus` = "SPSN (uterus)", `thermosensory | hemolymph` = "AC neurons (hemolymph)")
  vapply(strsplit(m, " | ", fixed = TRUE), function(p) {
    # the region VALUE in data/reference/sensory_body_region.csv is UK "haemolymph"; the display is US (Cell). Normalise
    # before the lookup, or the US keys above miss and ISN drops out (2026-11-01: .srd_numbers_proposed died on it).
    p[2] <- sub("haemolymph", "hemolymph", p[2], fixed = TRUE)
    key <- paste(p[1], p[2], sep = " | ")
    if (key %in% names(named)) return(unname(named[key]))
    f <- fun_lab(p[1]); if (identical(p[3], "internal")) f <- sub("^visceral ", "", f)
    paste0(f, ", ", sub("reproductive tract", "repro. tract", p[2], fixed = TRUE))
  }, "")
}

# Facet strips (supplement): "AC neurons" -> "AC", and a dagger marks channels with < SRD_FLAG_SEED seeds (the legend
# says so). Names longer than SRD_STRIP_WRAP characters take two strip lines at 6 columns.
.srd_facet_label <- function(m, sm) {
  lab <- sub("^AC neurons \\(hemolymph\\)$", "AC (hemolymph)", .srd_label(m))
  few <- sm$n_seed[match(m, sm$modality)] < SRD_FLAG_SEED
  ifelse(few %in% TRUE, paste0(lab, " \u2020"), lab)
}

SRD_SITE_LEVELS <- c(internal = "internal organ", external = "external surface")
# Internal organ in the palette's VISCERAL key, not house accent (aesthetic review 2026-11-04): accent is the DCV
# gold-brown, which marks DCV identity and the threshold, and on the afferent page it coloured both "internal organ" here
# and "neurosecretory" in (f). Beige is what (a) and (d) give visceral afferents, and (f) gives neurosecretory cells
# (super class visceral / circulatory): one hue, one meaning on the page -- the visceral side.
# REJECTED (review 2026-11-04, second pass): a separate key for "internal organ". The beige IS the palette's
# visceral_circulatory key, and the internal-organ channels are the visceral afferents (a, b, d) colour with it; the
# (e) legend entry says so. The external-surface dark grey (house mark_dark, paper_colours dark_grey) is a neutral contrast class, not
# proprioception's black.
.srd_site_cols <- function() c(`internal organ` = paper_col("visceral_circulatory"), `external surface` = house_col("mark_dark"))

# One block of profile facets. `p` has columns modality (factor, display labels), rank_mid, rich_pct, line (factor).
.srd_profile_facets <- function(p, overall, values, xlab, ncol, title = NULL, ylab = "DCV-rich neurons (%)", strip_wrap = NULL) {
  g <- ggplot2::ggplot(p, ggplot2::aes(.data$rank_mid, .data$rich_pct, colour = .data$line)) +
    ggplot2::geom_hline(yintercept = overall, linetype = "dotted", colour = house_col("context"), linewidth = 0.3) +
    # show.legend = TRUE: every key is drawn even in a block without that level, so the blocks' keys are identical
    # and are collected into one
    ggplot2::geom_line(linewidth = 0.45, show.legend = TRUE) +
    # strip_wrap: two-line strips for names longer than one 6-column tile (S19 a and b, 2026-11-09)
    { if (is.null(strip_wrap)) ggplot2::facet_wrap(~ modality, ncol = ncol) else
        ggplot2::facet_wrap(~ modality, ncol = ncol, labeller = ggplot2::label_wrap_gen(width = strip_wrap)) } +
    ggplot2::scale_colour_manual(values = values, limits = names(values), name = NULL, guide = guide_house_keys(), drop = FALSE) +
    # the end labels are centred on 0 and 100; 10 rank units of padding keep "least" inside its own facet
    # (it was clipped on the right-hand facet and touched the next facet's "most")
    ggplot2::scale_x_continuous(breaks = c(0, 50, 100), labels = c("most", "50", "least"), expand = ggplot2::expansion(add = 10)) +
    # breaks every 20 (0, 20, 40): breaks_pretty(n = 3) still returned five (0-40 by 10), which overprinted on the
    # ~0.2 in facets of S19 (style review 2026-11-09)
    ggplot2::scale_y_continuous(limits = c(0, NA), breaks = scales::breaks_width(20), expand = ggplot2::expansion(mult = c(0.02, 0.05))) +
    # y: whose share it is ("downstream" in S19a, "upstream" in S19b; style review 2026-11-09, criterion 16)
    ggplot2::labs(x = xlab, y = ylab, title = title) +
    theme_house()
  if (!is.null(title)) attr(g, "dcv_keep_labels") <- TRUE   # the block heading is data, keep it in _main
  g
}

panel_sensory_rank_profile <- function(t, axis = "modality", layout = "supplement") {
  ord <- t$sm$modality
  xlab <- if (axis == "modality") "influence rank (percentile)" else "specificity rank (percentile)"
  overall <- t$sm$overall_rich_pct[1]
  if (!identical(t$input, "region")) {
    p <- t$prof %>% dplyr::filter(.data$axis %in% c(!!axis, "all-modality baseline")) %>%
      dplyr::mutate(modality = factor(.data$modality, ord, .srd_label(ord)),
                    line = factor(ifelse(.data$axis == "all-modality baseline", "all modalities", "this modality"),
                                  c("this modality", "all modalities")))
    vals <- c(`this modality` = unname(paper.cols[["dcv_detection"]]), `all modalities` = house_col("context"))
    return(.srd_profile_facets(p, overall, vals, xlab, ncol = ceiling(length(ord) / 2)))
  }
  # REGION: the channel's line takes its site colour (as in the rho panel); grey = mean of all channels.
  site <- stats::setNames(SRD_SITE_LEVELS[t$sm$site], t$sm$modality)
  vals <- c(.srd_site_cols(), `mean of all channels` = house_col("context"))
  mk <- function(mods) t$prof %>% dplyr::filter(.data$modality %in% mods, .data$axis %in% c(!!axis, "all-modality baseline")) %>%
    dplyr::mutate(line = factor(ifelse(.data$axis == "all-modality baseline", "mean of all channels", site[.data$modality]), names(vals)),
                  modality = factor(.data$modality, mods, .srd_facet_label(mods, t$sm)))
  if (identical(layout, "all")) {   # review: every channel, internal first, strips wrapped
    mods <- c(ord[site[ord] == SRD_SITE_LEVELS[["internal"]]], ord[site[ord] != SRD_SITE_LEVELS[["internal"]]])
    return(.srd_profile_facets(mk(mods), overall, vals, xlab, ncol = 6) +
             ggplot2::facet_wrap(~ modality, ncol = 6, labeller = ggplot2::label_wrap_gen(width = 16)))
  }
  # 6 columns, as S19b (style review 2026-11-09: one tile width on the page; the external block fills two rows of 6
  # instead of leaving "visual, eye" alone on a third), names longer than a tile on two strip lines. The block heading
  # is the block's name only; the selection rule (each modality's largest body region) is in the legend and sidecar.
  sel <- srd_supplement_channels(t$sm); nc <- SRD_SUP_NCOL
  yl <- "DCV-rich downstream neurons (%)"
  a <- .srd_profile_facets(mk(sel$internal), overall, vals, xlab, ncol = nc, title = "internal organs", ylab = yl,
                           strip_wrap = SRD_STRIP_WRAP) + ggplot2::labs(x = NULL)
  b <- .srd_profile_facets(mk(sel$external), overall, vals, xlab, ncol = nc, title = "external surface", ylab = yl,
                           strip_wrap = SRD_STRIP_WRAP)
  n_rows <- c(ceiling(length(sel$internal) / nc), ceiling(length(sel$external) / nc))
  out <- patchwork::wrap_plots(a, b, ncol = 1, heights = n_rows) + patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom", legend.justification = "left")
  attr(out, "srd_channels") <- sel
  out
}

# Supplement selection: every internal-organ channel, and for each external modality the body region with the most
# seeds. Within a block, the order of the summary (top-5% DCV-rich share, descending).
srd_supplement_channels <- function(sm) {
  ext <- sm %>% dplyr::filter(.data$site == "external") %>% dplyr::group_by(.data$cell_function) %>%
    dplyr::slice_max(.data$n_seed, n = 1, with_ties = FALSE) %>% dplyr::ungroup()
  list(internal = sm$modality[sm$site == "internal"], external = sm$modality[sm$modality %in% ext$modality],
       omitted = sm$modality[sm$site == "external" & !(sm$modality %in% ext$modality)])
}

# value-on-mark: two significant figures, true minus sign; flag "#" keeps a trailing zero ("0.20", not "0.2" beside
# "0.22"; aesthetic review 2026-10-27)
# (trimws: formatC and format() pad a vector to a common width, which pushed hjust-anchored labels off their dots)
.srd_value_fmt <- function(v) trimws(house_minus(trimws(formatC(v, format = "fg", digits = 2, flag = "#"))))

panel_sensory_rank_rho <- function(t, lim = NULL) {
  # channels with < SRD_FLAG_SEED seeds: open point (drawn over the filled one); their seed counts are in the stats
  # sidecar, not the row name (ASB panel rule, no n on panels; style review 2026-11-09)
  t$sm$row_lab <- .srd_label(t$sm$modality)
  s <- t$sm %>% dplyr::arrange(.data$rho_type) %>% dplyr::mutate(modality = factor(.data$modality, .data$modality, .data$row_lab))
  # house_lollipop draws its own zero line and flips: x = category, y = value (shown horizontal). Ordered by rho;
  # the value axis is padded so a negative value's label clears the row names.
  if (is.null(lim)) lim <- srd_rho_limits(s$rho_type)
  y_scale <- ggplot2::scale_y_continuous(labels = house_minus, limits = lim, breaks = seq(-0.8, 0.8, 0.2),
                                         expand = ggplot2::expansion(mult = 0))
  if (!identical(t$input, "region"))
    return(house_lollipop(s, modality, rho_type, value_fmt = .srd_value_fmt) +
             ggplot2::labs(x = NULL, y = "Spearman \u03c1 (influence vs DCV density)") + y_scale)
  # REGION: internal-organ channels in the visceral colour. NO value-on-mark labels (aesthetic review 2026-11-04): the
  # axis reads them, the colored text repeated the point color, and the values are in the stats sidecar.
  s$site_lab <- factor(SRD_SITE_LEVELS[s$site], SRD_SITE_LEVELS)
  # Channels the Results text names (Theresa, Doc comment 2026-11-03: highlight what the text mentions): pharynx, gut,
  # reproductive tract, uterus, aorta and hemolymph against vision, proprioception and hearing. Their row names are
  # BOLD (style review 2026-11-09: the pale bands behind the rows were the paper's only background shading, and the
  # style standard has none; bold is the house mark for focus types). The 2026-11-04 objection, that bold marks a
  # DCV-rich type in (a), is accepted as the cost: the legend says what bold means here.
  named <- "pharynx|gut|repro\\.|uterus|aorta|hemolymph|^visual|proprioception|auditory"
  g <- house_lollipop(s, modality, rho_type, colour = site_lab, values = FALSE, legend = "bottom")
  g <- g + ggplot2::scale_x_discrete(limits = levels(s$modality)) +
    ggplot2::theme(axis.text.y = ggplot2::element_text(face = ifelse(grepl(named, levels(s$modality)), "bold", "plain")))
  # the value labels inherit the colour mapping; keep their "a" glyph out of the key
  for (i in seq_along(g$layers)) if (inherits(g$layers[[i]]$geom, c("GeomText", "GeomTextRepel"))) g$layers[[i]]$show.legend <- FALSE
  sf <- s[s$n_seed < SRD_FLAG_SEED, , drop = FALSE]
  if (nrow(sf)) g <- g + ggplot2::geom_point(data = sf, ggplot2::aes(.data$modality, .data$rho_type, colour = .data$site_lab),
                                             shape = 21, fill = "white", size = 1.4, stroke = 0.45, show.legend = FALSE)
  if (nrow(s) > SRD_DENSE_ROWS) g <- .srd_dense_rows(g)
  # key aligned to the whole plot (row names included), so one line fits the 4/12 slot
  g <- g + ggplot2::theme(legend.location = "plot", legend.justification = "left")
  g +
    ggplot2::scale_colour_manual(values = .srd_site_cols(), name = NULL, guide = guide_house_keys()) +
    # the two quantities rho relates, as the 11-channel branch says (aesthetic review 2026-11-04). Second pass: "Spearman
    # rho (influence vs DCV density)", not the formula-like "rho, influence vs DCV density"; where it does not fit one line
    # wrap_axis_titles breaks at the bracket, so each line reads on its own.
    ggplot2::labs(x = NULL, y = "Spearman \u03c1 (influence vs DCV density)") + y_scale +   # key: one line below the axis
    # right-aligned to the axis end, so its wider second line runs left under the row names instead of off the canvas
    ggplot2::theme(axis.title.x = ggplot2::element_text(hjust = 1))

}

build_sensory_rank_dcv <- function(input = "modality") {
  if (identical(input, "region")) return(.srd_build_region())
  t <- sensory_rank_dcv_tables()
  save_panel(panel_sensory_rank_profile(t), "sensory_rank_dcv_profile_banc", house_w(SRD_PAGE_W), 3.0, fig = "figure_6", h_main = 3.0)
  save_panel(panel_sensory_rank_profile(t, "specificity"), "sensory_rank_dcv_spec_banc", house_w(SRD_PAGE_W), 3.0, fig = "figure_6", h_main = 3.0)
  save_panel(panel_sensory_rank_rho(t), "sensory_rank_dcv_rho_banc", house_w(SRD_PAGE_W * 5 / 12), 2.4, fig = "figure_6", h_main = 2.4)
  write_stat_sidecar(file.path("figures", "figure_6", "links", "sensory_rank_dcv_profile_banc"),
    "DCV-rich share along each sensory modality's influence rank (BANC, silenced, adjusted influence)", c(
      sprintf("Neurons: %s non-afferent BANC neurons with a soma DCV score; %d equal-count rank bins per modality", format(t$n_neurons, big.mark = ","), SRD_BINS),
      sprintf("DCV-rich: cell type median soma NP-DCV density > %.4g (BANC NP-DCV threshold); overall %.1f%% of these neurons", t$thr, t$sm$overall_rich_pct[1]),
      sprintf("%s: seeds %d; top 5%% %.1f%% rich, top 25%% %.1f%%, bottom 25%% %.1f%%; rho (types) %.2f, specificity %.2f",
              t$sm$modality, t$sm$n_seed, t$sm$rich_pct_top5, t$sm$rich_pct_top25, t$sm$rich_pct_bottom25, t$sm$rho_type, t$sm$rho_type_spec),
      "producer: R/process/sensory_modality_rank_influence.R (influence); R/figures/panels_sensory_rank_dcv.R (tables, panels)"))
  invisible(t)
}

# REGION BUILD (29 channels). Main: the rho lollipop at half page width (~3.4 in printed). Supplement: the influence
# and specificity profiles in the internal / largest-external layout. Review only: the same profiles for all channels.
.srd_build_region <- function(t = NULL, lim = NULL) {
  if (is.null(t)) t <- sensory_rank_dcv_tables("region"); fig <- SRD_INPUTS$region$fig; dir <- file.path("figures", fig, "links")
  sel <- srd_supplement_channels(t$sm); n_sup <- length(sel$internal) + length(sel$external)
  # S19(a) and (b) share this height rule so their tiles match (style review 2026-11-09)
  h_sup <- SRD_SUP_ROW_H * (ceiling(length(sel$internal) / SRD_SUP_NCOL) + ceiling(length(sel$external) / SRD_SUP_NCOL)) + SRD_SUP_FIXED_H
  # (2026-10-24) the twin of (f): shared rho axis when the efferent summary exists, saved at (d)'s page slot
  # build_rank_dcv_twins() (panels_efferent_rank_dcv.R) passes the shared limits; alone, (d) takes its own range
  save_panel(panel_sensory_rank_rho(t, lim = lim), "sensory_rank_dcv_rho_banc_region", house_w(SRD_RHO_SLOT_IN), SRD_RHO_H,
             fig = fig, h_main = SRD_RHO_H)
  save_panel(panel_sensory_rank_profile(t), "sensory_rank_dcv_profile_banc_region", house_w(SRD_PAGE_W), h_sup, fig = fig, h_main = h_sup)
  save_panel(panel_sensory_rank_profile(t, "specificity"), "sensory_rank_dcv_spec_banc_region", house_w(SRD_PAGE_W), h_sup, fig = fig, h_main = h_sup)
  h_all <- 1.25 * ceiling(nrow(t$sm) / 6) + 0.6
  save_panel(panel_sensory_rank_profile(t, "specificity", layout = "all"), "sensory_rank_dcv_spec_banc_region_all",
             house_w(SRD_PAGE_W), h_all, fig = fig, h_main = h_all)
  s <- t$sm %>% dplyr::arrange(dplyr::desc(.data$rho_type)); pt <- t$perm$type; ps <- t$perm$type_spec
  common <- c(
    sprintf("Channels: %d silenced cell_function x body-region channels (%d internal organ, %d external surface), >= %d seed in the influence graph",
            nrow(t$sm), pt$n_int, pt$n_ext, SRD_MIN_SEED),
    sprintf("FLAGGED (< %d seeds; open point in the rho panel, dagger in the profile strips): %s", SRD_FLAG_SEED,
            paste(sprintf("%s (%d seeds of %d labeled)", t$sm$label[t$sm$n_seed < SRD_FLAG_SEED], t$sm$n_seed[t$sm$n_seed < SRD_FLAG_SEED],
                          t$sm$n_annotated[t$sm$n_seed < SRD_FLAG_SEED]), collapse = "; ")),
    sprintf("Neurons: %s non-afferent BANC neurons with a soma DCV score; %d equal-count rank bins per channel", format(t$n_neurons, big.mark = ","), SRD_BINS),
    sprintf("DCV-rich: cell type median soma NP-DCV density > %.4g (BANC NP-DCV threshold); overall %.1f%% of these neurons", t$thr, t$sm$overall_rich_pct[1]),
    if (!is.null(t$dropped) && nrow(t$dropped)) sprintf("Not a channel: %s (%s; %s)", .srd_label(t$dropped$modality), t$dropped$reason, t$dropped$cell_types))
  write_stat_sidecar(file.path(dir, "sensory_rank_dcv_rho_banc_region"),
    "Spearman rho, adjusted influence vs DCV density over cell types, per sensory channel (BANC, silenced)", c(common,
      "rho: over cell types, type median adjusted influence vs type median soma DCV density (NP classes)",
      sprintf("Internal vs external, rho (types): median %.3f vs %.3f, difference %.3f; site-label permutation p = %.3g (%d perms), Wilcoxon p = %.3g",
              pt$med_int, pt$med_ext, pt$obs, pt$p, pt$n_perm, pt$wilcox_p),
      sprintf("Internal vs external, rho on specificity (types): median %.3f vs %.3f, difference %.3f; permutation p = %.3g, Wilcoxon p = %.3g",
              ps$med_int, ps$med_ext, ps$obs, ps$p, ps$wilcox_p),
      sprintf("Caveat: channels share targets and some share modality, so the %d rho values are not independent observations", nrow(t$sm)),
      sprintf("%s [%s]: seeds %d (of %d labeled); types %d; rho (types) %s; rho specificity %s; rho (neurons) %s",
              s$label, s$site, s$n_seed, s$n_annotated, s$n_types, .srd_value_fmt(s$rho_type), .srd_value_fmt(s$rho_type_spec),
              .srd_value_fmt(s$rho_neuron)),
      "producer: R/process/sensory_modality_rank_influence.R (DCV_MODALITY_GROUPING=function_region); R/figures/panels_sensory_rank_dcv.R"))
  for (ax in c("profile", "spec")) write_stat_sidecar(file.path(dir, sprintf("sensory_rank_dcv_%s_banc_region", ax)),
    sprintf("DCV-rich share along each sensory channel's %s rank (BANC, silenced, adjusted influence)", if (ax == "profile") "influence" else "specificity"), c(common,
      sprintf("Shown (%d of %d): every internal-organ channel (%d) and each external modality's largest body region (%d)",
              n_sup, nrow(t$sm), length(sel$internal), length(sel$external)),
      sprintf("Omitted from this panel (in data/derived/influence/sensory_rank_dcv_region_summary.csv and the _all panel): %s", paste(.srd_label(sel$omitted), collapse = "; ")),
      sprintf("Gray line: neurons ranked by mean adjusted influence over all %d channels; specificity = influence from the channel minus the mean over the other %d",
              nrow(t$sm), nrow(t$sm) - 1L),
      sprintf("%s: seeds %d; top 5%% %.1f%% rich, top 25%% %.1f%%, bottom 25%% %.1f%%", t$sm$label, t$sm$n_seed, t$sm$rich_pct_top5,
              t$sm$rich_pct_top25, t$sm$rich_pct_bottom25),
      "producer: R/process/sensory_modality_rank_influence.R; R/figures/panels_sensory_rank_dcv.R"))
  .srd_numbers_proposed(t)
  invisible(t)
}

# PROPOSED numbers.csv rows (numbers.csv and R/text/numbers*.R are owned elsewhere; this file is for that owner).
.srd_numbers_proposed <- function(t) {
  sm <- t$sm; pt <- t$perm$type; ps <- t$perm$type_spec; f2 <- function(v) sprintf("%.2f", v)   # ASCII, as numbers.csv stores them
  fp <- function(p) formatC(p, format = "g", digits = 2); r <- function(lab) sm$rho_type[sm$label == lab]
  ao <- sm[sm$modality == "aorta | aorta | internal", ]
  top <- sm[which.max(sm$rho_type), ]; bot <- sm[which.min(sm$rho_type), ]
  rows <- data.frame(variable_name = c(
      "srd_region_channels", "srd_region_channels_internal", "srd_region_channels_external", "srd_region_neurons",
      "srd_region_rho_internal_median", "srd_region_rho_external_median", "srd_region_rho_site_wilcox_p", "srd_region_rho_site_perm_p",
      "srd_region_rho_spec_internal_median", "srd_region_rho_spec_external_median", "srd_region_rho_spec_site_wilcox_p", "srd_region_rho_spec_site_perm_p",
      "srd_region_rho_isn", "srd_region_rho_spsn", "srd_region_rho_top_channel", "srd_region_rho_top", "srd_region_rho_bottom_channel",
      "srd_region_rho_bottom", "srd_region_aorta_in_graph", "srd_region_aorta_labelled"),
    value = c(nrow(sm), pt$n_int, pt$n_ext, format(t$n_neurons, big.mark = ","), f2(pt$med_int), f2(pt$med_ext), fp(pt$wilcox_p), fp(pt$p),
              f2(ps$med_int), f2(ps$med_ext), fp(ps$wilcox_p), fp(ps$p), f2(r("ISN (hemolymph)")), f2(r("SPSN (uterus)")),
              top$label, f2(top$rho_type), bot$label, f2(bot$rho_type),
              if (nrow(ao)) ao$n_in_graph else NA, if (nrow(ao)) ao$n_annotated else NA),
    type = "auto",
    description = c(
      "BANC sensory channels (cell_function x body region, silenced, >= 1 seed in the graph; < 4 seeds flagged) in the modality-by-region influence ranking.",
      "Of those, channels whose sensors sit in an internal organ (pharynx, gut, reproductive tract, uterus, hemolymph).",
      "Of those, channels on the external body surface.",
      "Non-afferent BANC neurons with a soma DCV score ranked along each channel.",
      "Median over internal channels of type-level Spearman rho, adjusted influence vs DCV density.",
      "Median over external channels of the same rho.",
      "Wilcoxon rank-sum p, rho internal vs external channels (channels not independent).",
      "Site-label permutation p (10,000 perms; median difference), rho internal vs external.",
      "Median over internal channels of rho on specificity (influence minus mean of other channels) vs DCV density.",
      "Median over external channels of rho on specificity.",
      "Wilcoxon rank-sum p, specificity rho internal vs external.",
      "Site-label permutation p, specificity rho internal vs external.",
      "Type-level rho for the ISN channel (4 seeds).", "Type-level rho for the SPSN channel (uterus, 6 seeds).",
      "Channel with the highest type-level rho.", "Its rho.", "Channel with the lowest type-level rho.", "Its rho.",
      "CB0991 aorta sensory neurons in the BANC influence graph (the aorta channel's seeds; flagged, < 4).", "CB0991 aorta sensory neurons labeled in BANC."))
  utils::write.csv(rows, "data/derived/influence/sensory_rank_dcv_region_numbers_proposed.csv", row.names = FALSE)
  invisible(rows)
}
