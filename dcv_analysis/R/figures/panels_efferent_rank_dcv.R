# DCV density along each EFFERENT class's backward influence axis (BANC) -- panel (f) of the afferent figure, the
# mirror of (d) (panels_sensory_rank_dcv.R, region build).
#
# ASB 2026-10-24: "I think this figure starts with afferents, but by d has ended with networks and so is tying together
# some of the threads of figures 4 and 5. We could consider a figure 'f' that runs influence 'backwards' from efferent
# cell_sub_classes and so reveals the opposite perspective of figure d."
#
# INPUT  data/banc/efferent_subclass_backward_influence_silenced.parquet (R/process/efferent_class_backward_influence.R:
#        influence of every neuron ONTO each efferent class; every other efferent neuron silenced)
#        banc.dcv (R/startup/load_light.R): per-neuron soma DCV density, NP classes (banc_soma_dcv_density)
#        data/thresholds/peptidergic_threshold.rds: the BANC DCV-rich cut
# TARGETS intrinsic neurons only: not sensory (super_class), flow neither afferent nor efferent, with a soma DCV score.
# READOUT as (d): per class, Spearman over cell types of type-median adjusted influence vs type-median soma density;
#        the specificity variant ranks on influence onto E minus the mean onto the other classes; profiles of the
#        DCV-rich-type share along the rank (20 equal-count bins).
#   source("R/startup/load_light.R"); source("R/figures/panels_sensory_rank_dcv.R"); source("R/figures/panels_efferent_rank_dcv.R")
#   build_efferent_rank_dcv()
# Writes data/derived/efferent_rank_dcv_{summary,profile}.csv, panels efferent_rank_dcv_rho_banc (main, beside (d)) and
# efferent_rank_dcv_spec_banc (+ efferent_rank_dcv_profile_banc, review) in figures/figure_6/links.

ERD_IN  <- "data/banc/efferent_subclass_backward_influence_silenced.parquet"
ERD_FIG <- "figure_5"
ERD_KEY_NROW <- 1L                   # figure 5(e) key rows
ERD_FAMILY_LEVELS <- c("neurosecretory", "visceral motor", "skeletal motor", "other")
# Palette keys by effector class (aesthetic review 2026-11-04), not house accent: accent is the DCV gold-brown (DCV
# identity, the threshold), and it coloured both "neurosecretory" here and "internal organ" in (e). Neurosecretory cells
# take their super class's key (visceral / circulatory, beige -- the hue (a), (d) and (e) give the visceral side),
# visceral motor neurons the nerve-cord endocrine/visceral brown, skeletal motor neurons the motor super class green.
# REJECTED (review 2026-11-04, second pass): a separate key for NSCs. NSCs are BANC super class visceral / circulatory,
# so they take that super class's own palette key, the key (a), (b), (d) and (e) use for the visceral side; the (f)
# legend entry says so.
.erd_family_cols <- function() c(neurosecretory = paper_col("visceral / circulatory"), `visceral motor` = paper_col("vnc_endocrine"),
                                 `skeletal motor` = paper_col("vnc_motor_neuron"), other = house_col("mark"))

# Display names: underscores out, "neurosecretory cell" -> "NSC", "motor neuron" -> "motor" (the key says "motor
# neurons"; aesthetic review 2026-11-04: "MN", "cx." and "abd." were jargon on the main page).
.erd_label <- function(e) {
  x <- gsub("_", " ", e)
  x <- sub(" neurosecretory cell", " NSC", x); x <- sub(" motor neuron", " motor", x)
  x <- sub("^ventral nerve cord NSC", "VNC NSC", x)
  x <- sub("^subesophageal zone NSC", "SEZ NSC", x); x <- sub("^abd Dsx OA", "abdominal Dsx OA", x)
  x <- sub(" peripheral intrinsic neuron", " periph. intrinsic", x); x <- sub(" steering neuron", " steering motor", x)
  x <- sub(" power neuron", " power motor", x); x <- sub("^abdomen strand neuron", "abdominal strand", x)
  x
}

# Facet strips (supplement): the SAME names as the main lollipop (style review 2026-11-09: "retrocer. NSC (PI)" in S19b
# beside "retrocerebral complex NSC (PI)" in 5e was one class under two names); long names take two strip lines.
.erd_facet_label <- function(e) .erd_label(e)

.erd_data <- function() {
  stopifnot(file.exists(ERD_IN))
  inf <- arrow::read_parquet(ERD_IN) %>% dplyr::mutate(root_id = as.character(.data$root_id)) %>%
    dplyr::rename(modality = "efferent_class")
  .rc <- dcv_rich_cut("banc"); thr <- .rc$cut   # the type call reads soma NP-DCV density
  flow <- arrow::read_feather("data/banc/banc_888_annotations_cache.feather", col_select = c("root_id", "flow")) %>%
    dplyr::mutate(root_id = as.character(.data$root_id))
  d <- banc.dcv %>% dplyr::transmute(root_id = as.character(.data$root_id), cell_type = .data$cell_type,
                                     super_class = .data$super_class, density = .data$banc_soma_dcv_density,
                                     np_density = .data[[.rc$col]]) %>%
    dplyr::filter(!is.na(.data$density), !grepl("sensory", .data$super_class)) %>%
    dplyr::distinct(.data$root_id, .keep_all = TRUE) %>% dplyr::left_join(flow, by = "root_id") %>%
    dplyr::filter(!(.data$flow %in% c("afferent", "efferent")))
  # type medians over the same intrinsic set (the DCV-rich call is per cell type, as in (d))
  ty <- d %>% dplyr::filter(!is.na(.data$cell_type), .data$cell_type != "") %>% dplyr::group_by(.data$cell_type) %>%
    dplyr::summarise(type_med = stats::median(.data$density), type_med_np = stats::median(.data$np_density, na.rm = TRUE),
                     .groups = "drop") %>% dplyr::mutate(rich = !is.na(.data$type_med_np) & .data$type_med_np > thr)
  d <- d %>% dplyr::left_join(ty, by = "cell_type")
  x <- inf %>% dplyr::inner_join(d, by = "root_id")
  stopifnot(nrow(x) > 0.8 * nrow(d) * dplyr::n_distinct(inf$modality))
  w <- x %>% dplyr::group_by(.data$root_id) %>%
    dplyr::mutate(all_mean = mean(.data$adjusted_influence),
                  others_mean = (sum(.data$adjusted_influence) - .data$adjusted_influence) / (dplyr::n() - 1),
                  specificity = .data$adjusted_influence - .data$others_mean) %>% dplyr::ungroup()
  list(x = w, thr = thr, n_neurons = dplyr::n_distinct(w$root_id))
}

efferent_rank_dcv_tables <- function() {
  D <- .erd_data(); x <- D$x
  base <- x %>% dplyr::distinct(.data$root_id, .keep_all = TRUE) %>% dplyr::select(-"modality") %>%
    tidyr::crossing(modality = unique(x$modality)) %>% dplyr::mutate(adjusted_influence = .data$all_mean)
  prof <- dplyr::bind_rows(.srd_profile(x, "adjusted_influence", "modality"),
                           .srd_profile(base, "adjusted_influence", "all-modality baseline"),
                           .srd_profile(x, "specificity", "specificity")) %>% dplyr::rename(efferent_class = "modality")
  tl <- x %>% dplyr::filter(!is.na(.data$cell_type), .data$cell_type != "") %>% dplyr::group_by(.data$modality, .data$cell_type) %>%
    dplyr::summarise(inf = stats::median(.data$adjusted_influence), spec = stats::median(.data$specificity),
                     den = dplyr::first(.data$type_med), .groups = "drop")
  sm <- x %>% dplyr::group_by(.data$modality) %>%
    dplyr::summarise(family = dplyr::first(.data$family), n_seed = dplyr::first(.data$n_seed), n_targets = dplyr::n(),
                     n_reached = sum(.data$adjusted_influence > 0),
                     rho_neuron = stats::cor(.data$adjusted_influence, .data$density, method = "spearman"),
                     rho_neuron_spec = stats::cor(.data$specificity, .data$density, method = "spearman"), .groups = "drop") %>%
    dplyr::left_join(tl %>% dplyr::group_by(.data$modality) %>%
                       dplyr::summarise(n_types = dplyr::n(), rho_type = stats::cor(.data$inf, .data$den, method = "spearman"),
                                        rho_type_spec = stats::cor(.data$spec, .data$den, method = "spearman"), .groups = "drop"),
                     by = "modality")
  top <- prof %>% dplyr::filter(.data$axis == "modality") %>% dplyr::group_by(.data$efferent_class) %>%
    dplyr::summarise(rich_pct_top5 = mean(.data$rich_pct[.data$bin == 1]), rich_pct_top25 = mean(.data$rich_pct[.data$bin <= 5]),
                     rich_pct_bottom25 = mean(.data$rich_pct[.data$bin > SRD_BINS - 5]), .groups = "drop")
  sm <- sm %>% dplyr::rename(efferent_class = "modality") %>% dplyr::left_join(top, by = "efferent_class") %>%
    dplyr::arrange(dplyr::desc(.data$rho_type))
  sm$overall_rich_pct <- 100 * mean(x$rich[!duplicated(x$root_id)] %in% TRUE)
  sm$label <- .erd_label(sm$efferent_class)
  seeds <- utils::read.csv("data/derived/influence/efferent_subclass_backward_seeds.csv", stringsAsFactors = FALSE)
  sm <- sm %>% dplyr::left_join(seeds %>% dplyr::select("efferent_class", "n_labelled", "cell_class", "super_class"), by = "efferent_class")
  # family contrast: permute FAMILY labels over classes (neurosecretory vs motor of either kind)
  fam_perm <- function(col, n_perm = 10000L) {
    v <- sm[[col]]; s <- sm$family == "neurosecretory"; m <- sm$family %in% c("skeletal motor", "visceral motor")
    v2 <- v[s | m]; s2 <- s[s | m]; obs <- stats::median(v2[s2]) - stats::median(v2[!s2]); set.seed(1)
    null <- replicate(n_perm, { k <- sample(s2); stats::median(v2[k]) - stats::median(v2[!k]) })
    list(col = col, n_nsc = sum(s2), n_motor = sum(!s2), med_nsc = stats::median(v2[s2]), med_motor = stats::median(v2[!s2]),
         obs = obs, p = (1 + sum(abs(null) >= abs(obs) - 1e-12)) / (n_perm + 1), n_perm = n_perm,
         wilcox_p = suppressWarnings(stats::wilcox.test(v2[s2], v2[!s2])$p.value))
  }
  perm <- list(type = fam_perm("rho_type"), type_spec = fam_perm("rho_type_spec"))
  utils::write.csv(prof, "data/derived/influence/efferent_rank_dcv_profile.csv", row.names = FALSE)
  utils::write.csv(sm, "data/derived/influence/efferent_rank_dcv_summary.csv", row.names = FALSE)
  invisible(list(prof = prof, sm = sm, n_neurons = D$n_neurons, thr = D$thr, perm = perm))
}

# MAIN (f) shows the classes with >= SRD_FLAG_SEED seeds (30 of 44): the 14 smaller ones (1-3 neurons; flagged as in (d))
# do not fit a 4/12 slot at a legible row pitch, and are in the sidecar and data/derived/influence/efferent_rank_dcv_summary.csv.
# min_seed = 1 draws every class (review).
panel_efferent_rank_rho <- function(t, lim = NULL, min_seed = SRD_FLAG_SEED) {
  # < SRD_FLAG_SEED seeds (review panel only): open point; counts in the sidecar, not the row name (no n on panels)
  s <- t$sm %>% dplyr::mutate(row_lab = .data$label) %>% dplyr::filter(.data$n_seed >= min_seed) %>% dplyr::arrange(.data$rho_type) %>%
    dplyr::mutate(efferent_class = factor(.data$efferent_class, .data$efferent_class, .data$row_lab),
                  fam = factor(.data$family, ERD_FAMILY_LEVELS))
  if (is.null(lim)) lim <- srd_rho_limits(s$rho_type)
  # no value-on-mark labels (aesthetic review 2026-11-04): the axis reads them; the values are in the sidecar
  g <- house_lollipop(s, efferent_class, rho_type, colour = fam, values = FALSE, legend = "bottom")
  for (i in seq_along(g$layers)) if (inherits(g$layers[[i]]$geom, c("GeomText", "GeomTextRepel"))) g$layers[[i]]$show.legend <- FALSE
  sf <- s[s$n_seed < SRD_FLAG_SEED, , drop = FALSE]
  if (nrow(sf)) g <- g + ggplot2::geom_point(data = sf, ggplot2::aes(.data$efferent_class, .data$rho_type, colour = .data$fam),
                                             shape = 21, fill = "white", size = 1.4, stroke = 0.45, show.legend = FALSE)
  if (nrow(s) > SRD_DENSE_ROWS) g <- .srd_dense_rows(g)
  # key aligned to the whole plot (row names included), so one line fits the 4/12 slot
  g <- g + ggplot2::theme(legend.location = "plot", legend.justification = "left")
  cols <- .erd_family_cols(); cols <- cols[names(cols) %in% unique(as.character(s$fam))]
  # key in short words (style review 2026-11-09: three stacked rows hung below (d)'s one-line key); the row names
  # already say "motor", and the legend spells out NSC. ERD_KEY_NROW rows (1 when it fits the 3.5/12 slot).
  key_lab <- c(neurosecretory = "NSC", `visceral motor` = "visceral motor",
               `skeletal motor` = "skeletal motor", other = "other")
  g + ggplot2::scale_colour_manual(values = cols, limits = names(cols), labels = unname(key_lab[names(cols)]), name = NULL,
                                   guide = guide_house_keys(nrow = ERD_KEY_NROW)) +
    ggplot2::scale_y_continuous(labels = house_minus, limits = lim, breaks = seq(-0.8, 0.8, 0.2), expand = ggplot2::expansion(mult = 0)) +
    # as (e): "Spearman rho (influence vs DCV density)" (second pass 2026-11-04). NOT "... upstream DCV density" (aesthetic review 2026-11-04): 36 characters wrap to two lines
    # at 4/12 and would drop (f)'s axis below (e)'s; the legend says "upstream".
    ggplot2::labs(x = NULL, y = "Spearman \u03c1 (influence vs DCV density)") +
    ggplot2::theme(axis.title.x = ggplot2::element_text(hjust = 1))   # as (e): right-aligned, so line 2 is not clipped
}

# Supplement: every neurosecretory and visceral-motor class with >= 4 seeds, and the skeletal-motor classes with >= 20 (the
# leg, abdominal, proboscis and wing power / steering motor neurons; 10 -> 20 so the supplement page stays <= 9 in), by family
# block; the others are in data/derived/influence/efferent_rank_dcv_summary.csv and the review-only _all panel.
erd_supplement_classes <- function(sm, min_skeletal = 20L) {
  ord <- sm$efferent_class   # summary order (rho descending)
  list(nsc = ord[sm$family == "neurosecretory" & sm$n_seed >= SRD_FLAG_SEED],
       motor = ord[(sm$family == "visceral motor" & sm$n_seed >= SRD_FLAG_SEED) | (sm$family == "skeletal motor" & sm$n_seed >= min_skeletal)],
       omitted = ord[!(ord %in% c(ord[sm$family == "neurosecretory" & sm$n_seed >= SRD_FLAG_SEED],
                                  ord[(sm$family == "visceral motor" & sm$n_seed >= SRD_FLAG_SEED) | (sm$family == "skeletal motor" & sm$n_seed >= min_skeletal)]))])
}

panel_efferent_rank_profile <- function(t, axis = "modality", layout = "supplement", ncol = SRD_SUP_NCOL) {
  xlab <- if (axis == "modality") "backward influence rank (percentile)" else "specificity rank (percentile)"
  overall <- t$sm$overall_rich_pct[1]
  fam <- stats::setNames(t$sm$family, t$sm$efferent_class)
  vals <- c(.erd_family_cols()[c("neurosecretory", "visceral motor", "skeletal motor")], `mean of all classes` = house_col("context"))
  mk <- function(cl) t$prof %>% dplyr::filter(.data$efferent_class %in% cl, .data$axis %in% c(!!axis, "all-modality baseline")) %>%
    dplyr::mutate(line = factor(ifelse(.data$axis == "all-modality baseline", "mean of all classes", fam[.data$efferent_class]), names(vals)),
                  modality = factor(.data$efferent_class, cl, .erd_facet_label(cl)))
  if (identical(layout, "all")) {
    cl <- t$sm$efferent_class
    return(.srd_profile_facets(mk(cl), overall, vals, xlab, ncol = ncol) +
             ggplot2::facet_wrap(~ modality, ncol = ncol, labeller = ggplot2::label_wrap_gen(width = 18)))
  }
  sel <- erd_supplement_classes(t$sm)
  # block headings name the block only; the inclusion rule (skeletal motor classes with >= 20 neurons) is in the
  # legend and sidecar (ASB panel rule, no definitions on panels; style review 2026-11-09)
  yl <- "DCV-rich upstream neurons (%)"
  a <- .srd_profile_facets(mk(sel$nsc), overall, vals, xlab, ncol = ncol, title = "neurosecretory cells", ylab = yl,
                           strip_wrap = SRD_STRIP_WRAP) + ggplot2::labs(x = NULL)
  b <- .srd_profile_facets(mk(sel$motor), overall, vals, xlab, ncol = ncol, title = "motor neurons", ylab = yl,
                           strip_wrap = SRD_STRIP_WRAP)
  n_rows <- c(ceiling(length(sel$nsc) / ncol), ceiling(length(sel$motor) / ncol))
  out <- patchwork::wrap_plots(a, b, ncol = 1, heights = n_rows) + patchwork::plot_layout(guides = "collect") &
    ggplot2::theme(legend.position = "bottom", legend.justification = "left")
  attr(out, "erd_classes") <- sel
  out
}

build_efferent_rank_dcv <- function(t = NULL, lim = NULL, slot_in = SRD_RHO_SLOT_IN, h = SRD_RHO_H) {
  if (is.null(t)) t <- efferent_rank_dcv_tables(); dir <- file.path("figures", ERD_FIG, "links")
  sel <- erd_supplement_classes(t$sm); ncol <- SRD_SUP_NCOL
  # the same height rule as S19(a), so the two panels' tiles match (style review 2026-11-09)
  h_sup <- SRD_SUP_ROW_H * (ceiling(length(sel$nsc) / ncol) + ceiling(length(sel$motor) / ncol)) + SRD_SUP_FIXED_H
  save_panel(panel_efferent_rank_rho(t, lim = lim), "efferent_rank_dcv_rho_banc", house_w(slot_in), h, fig = ERD_FIG, h_main = h)
  h_rv <- 0.13 * nrow(t$sm) + 1.2    # review only: every class, flagged (0.13 saved in per row clears the 5 pt names)
  save_panel(panel_efferent_rank_rho(t, lim = lim, min_seed = 1), "efferent_rank_dcv_rho_banc_all", house_w(slot_in), h_rv, fig = ERD_FIG, h_main = h_rv)
  save_panel(panel_efferent_rank_profile(t, "specificity"), "efferent_rank_dcv_spec_banc", house_w(SRD_PAGE_W), h_sup, fig = ERD_FIG, h_main = h_sup)
  save_panel(panel_efferent_rank_profile(t), "efferent_rank_dcv_profile_banc", house_w(SRD_PAGE_W), h_sup, fig = ERD_FIG, h_main = h_sup)
  h_all <- 1.25 * ceiling(nrow(t$sm) / 6) + 0.6
  save_panel(panel_efferent_rank_profile(t, "specificity", layout = "all"), "efferent_rank_dcv_spec_banc_all",
             house_w(SRD_PAGE_W), h_all, fig = ERD_FIG, h_main = h_all)
  s <- t$sm; pt <- t$perm$type; ps <- t$perm$type_spec; run <- utils::read.csv(sub("\\.parquet$", "_run.csv", ERD_IN))
  common <- c(
    sprintf("Classes: %d BANC efferent classes (cell_sub_class; cell_class where sub_class is NA; unknown_* dropped), >= 1 neuron in the influence graph; %d neurosecretory, %d visceral motor, %d skeletal motor, %d other",
            nrow(s), sum(s$family == "neurosecretory"), sum(s$family == "visceral motor"), sum(s$family == "skeletal motor"), sum(s$family == "other")),
    sprintf("BACKWARD influence: (I - aW^T)^-1 on the class's indicator, W[post, pre], every other efferent neuron silenced; alpha %.4g (max real eigenvalue %.4g), %d iterations, residual %.2g; adjusted = log(raw / n_seed) + 24",
            run$alpha, run$max_eigenvalue, run$iters, run$residual),
    sprintf("Targets: %s intrinsic BANC neurons (not afferent, not efferent, not sensory) with a soma DCV score", format(t$n_neurons, big.mark = ",")),
    sprintf("DCV-rich: cell type median soma NP-DCV density > %.4g (BANC NP-DCV threshold); overall %.1f%% of these neurons", t$thr, s$overall_rich_pct[1]),
    sprintf("NOT IN THE MAIN PANEL (< %d seeds; solved, in this table and in the review panel efferent_rank_dcv_rho_banc_all, open points): %s",
            SRD_FLAG_SEED, paste(sprintf("%s (n = %d, rho %s)", s$label[s$n_seed < SRD_FLAG_SEED], s$n_seed[s$n_seed < SRD_FLAG_SEED],
                                         .srd_value_fmt(s$rho_type[s$n_seed < SRD_FLAG_SEED])), collapse = "; ")))
  write_stat_sidecar(file.path(dir, "efferent_rank_dcv_rho_banc"),
    "Spearman rho, backward adjusted influence onto each efferent class vs DCV density over cell types (BANC, silenced)", c(common,
      "rho: over cell types, type median adjusted influence onto the class vs type median soma DCV density (NP classes)",
      sprintf("Neurosecretory vs motor classes, rho (types): median %.3f (n = %d) vs %.3f (n = %d); family-label permutation p = %.3g (%d perms), Wilcoxon p = %.3g",
              pt$med_nsc, pt$n_nsc, pt$med_motor, pt$n_motor, pt$p, pt$n_perm, pt$wilcox_p),
      sprintf("Same on specificity: median %.3f vs %.3f; permutation p = %.3g, Wilcoxon p = %.3g", ps$med_nsc, ps$med_motor, ps$p, ps$wilcox_p),
      sprintf("Caveat: classes share upstream networks, so the %d rho values are not independent observations", nrow(s)),
      sprintf("%s [%s]: seeds %d (of %d labeled); types %d; rho (types) %s; rho specificity %s; rho (neurons) %s; top 5%% %.1f%% rich",
              s$label, s$family, s$n_seed, s$n_labelled, s$n_types, .srd_value_fmt(s$rho_type), .srd_value_fmt(s$rho_type_spec),
              .srd_value_fmt(s$rho_neuron), s$rich_pct_top5),
      "producer: R/process/efferent_class_backward_influence.R; R/figures/panels_efferent_rank_dcv.R"))
  for (ax in c("profile", "spec")) write_stat_sidecar(file.path(dir, sprintf("efferent_rank_dcv_%s_banc", ax)),
    sprintf("DCV-rich share along each efferent class's backward %s rank (BANC, silenced)", if (ax == "profile") "influence" else "specificity"), c(common,
      sprintf("Shown (%d of %d): neurosecretory and visceral-motor classes with >= %d seeds, skeletal-motor classes with >= 20", length(sel$nsc) + length(sel$motor),
              nrow(s), SRD_FLAG_SEED),
      sprintf("Omitted (in data/derived/influence/efferent_rank_dcv_summary.csv and the _all panel): %s", paste(.erd_label(sel$omitted), collapse = "; ")),
      sprintf("Gray line: neurons ranked by mean adjusted influence onto all %d classes; specificity = influence onto the class minus the mean onto the other %d",
              nrow(s), nrow(s) - 1L),
      sprintf("%s: seeds %d; top 5%% %.1f%% rich, top 25%% %.1f%%, bottom 25%% %.1f%%", s$label, s$n_seed, s$rich_pct_top5, s$rich_pct_top25, s$rich_pct_bottom25),
      "producer: R/process/efferent_class_backward_influence.R; R/figures/panels_efferent_rank_dcv.R"))
  invisible(t)
}

# The afferent page's twin lollipops: (d) sensory channels and (f) efferent classes on ONE rho axis.
#   source("R/startup/load_light.R"); source("R/figures/panels_sensory_rank_dcv.R"); source("R/figures/panels_efferent_rank_dcv.R")
#   build_rank_dcv_twins()
build_rank_dcv_twins <- function() {
  td <- sensory_rank_dcv_tables("region"); te <- efferent_rank_dcv_tables()
  lim <- srd_rho_limits(td$sm$rho_type, te$sm$rho_type)
  .srd_build_region(td, lim = lim); build_efferent_rank_dcv(te, lim = lim)
  # ONE AXIS LINE across figure 5 (d | e) (review 2026-11-09): (e)'s three-line key sat under a shorter plot area than (d)'s
  # one-line key, so at one saved height (e)'s x axis stood ~0.17 in above (d)'s. (d) is re-saved shorter by the
  # difference of the plot-area bottoms read from the two _main_geom.json sidecars, so both axes end level and the row's
  # height is still (e)'s.
  geo <- function(nm, fig) jsonlite::read_json(file.path("figures", fig, "links", paste0(nm, "_main_geom.json")))
  gd <- geo("sensory_rank_dcv_rho_banc_region", SRD_INPUTS$region$fig); ge <- geo("efferent_rank_dcv_rho_banc", ERD_FIG)
  delta <- gd$bottom - ge$bottom
  if (abs(delta) > 0.01) {
    h_d <- SRD_RHO_H - delta
    message("build_rank_dcv_twins: (d) re-saved at h_main ", round(h_d, 3), " (plot bottoms differed by ", round(delta, 3), " saved in)")
    save_panel(panel_sensory_rank_rho(td, lim = lim), "sensory_rank_dcv_rho_banc_region", house_w(SRD_RHO_SLOT_IN), h_d,
               fig = SRD_INPUTS$region$fig, h_main = h_d)
  }
  invisible(list(d = td, f = te, lim = lim))
}
