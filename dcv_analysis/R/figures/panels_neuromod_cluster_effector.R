# ---- Figure 7 / S22: which sensory->effector influences change, per DCV-rich connectivity cluster ----
# Two heatmaps (readout rows x cluster columns) from the BANC flow table written by
# python/influence/neuromod_cluster_flow_unsigned_sil.py (unsigned; other sensory channels silenced; pin 0.852;
# gain x1.3416 on the INPUTS of each cluster's direct postsynaptic partners, a row gain, ASB D1,
# 2026-10-15; spectral radius checked per cluster and channel before solving):
#   build_f7ce_effector() (was S22(e); cut 2026-10-20, no caller now): log2 change in summed sensory drive into each readout,
#     z-scored within readout, since the raw ratio is dominated by small groups (corpus allatum,
#     6 neurons); raw log2 in the sidecar.
#   build_f7ce_realloc() (figure 7(i)): drive reallocated, % of the readout's drive now arriving
#     from a different sensory body part; comparable across rows without a z.
# Rows and columns are Ward-ordered; a side bar marks each row's readout kind.
# Sidecars go to figures/figure_7/links/f7ce_{effector,realloc}; R/figures/build_neuromodulation_panels.R saves the panel.
F6CE_FLOW <- "data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv"

# Readout kinds. Effector pools are split motor / visceral (ASB 2026-10-13); "body_part_effector"
# appears only in tables built before that split.
.F6CE_SOURCES <- c("motor", "visceral_circulatory", "body_part_effector", "cell_class", "super_class", "neuromere")
# Per cluster x readout: summed flow, log2(perturbed / baseline) and its within-readout z.
.f7ce_read <- function() {
  f <- read.csv(F6CE_FLOW, stringsAsFactors = FALSE)
  f <- f[f$status == "ok" & !is.na(f$flow_log2_ratio), ]
  # Each readout is tagged (readout_kind) with the metadata column that defines it.
  if (!"readout_kind" %in% names(f)) f$readout_kind <- "body_part_effector"
  f$readout_kind[f$readout_kind == "effector body part"] <- "body_part_effector"
  a <- stats::aggregate(cbind(flow_baseline, flow_perturbed) ~ cluster + cluster_name + effector_body_part + readout_kind,
                        f, sum)
  a$log2 <- log2(a$flow_perturbed / a$flow_baseline)
  a <- a[is.finite(a$log2), ]
  a$z <- stats::ave(a$log2, a$effector_body_part, FUN = function(v) if (stats::sd(v) > 0) (v - mean(v)) / stats::sd(v) else 0)
  W <- stats::xtabs(z ~ effector_body_part + cluster, a)
  co <- stats::hclust(stats::dist(t(W)), "ward.D2")$order
  row_lv <- rownames(W)[stats::hclust(stats::dist(W), "ward.D2")$order]   # free Ward, as in (i)
  a$source <- factor(a$readout_kind, levels = .F6CE_SOURCES)
  a$effector_body_part <- factor(gsub("_", " ", a$effector_body_part), levels = rev(gsub("_", " ", row_lv)))
  a$cluster <- factor(a$cluster, levels = colnames(W)[co])
  a
}

# Row-bar colours: motor and visceral effector rows in the paper's efferent colours, other rows grey
# (ASB, 2026-10-16); pre-split `body_part_effector` draws as `unknown`.
f7ce_source_colours <- function() c(motor = paper_col("motor"), visceral_circulatory = paper_col("visceral_circulatory"),
                                    body_part_effector = paper_col("unknown"), cell_class = house_col("mark"),
                                    super_class = house_col("mark"), neuromere = house_col("mark_dark"))
.F6CE_SOURCE_KEY <- c(motor = "motor", visceral_circulatory = "visceral / circulatory", cell_class = "brain",
                      neuromere = "neuromere")
# Cluster column bar: super-class (region) hues from the palette.
# visceral / circulatory ADDED 2026-11-04 (aesthetic review): a cluster whose main super class is visceral_circulatory (C5
# in the refit of 2026-11-29) had no entry, so its column drew in na.value grey and the key listed three levels for a four-level bar.
.f7ce_sc_colours <- function() c(`central brain` = paper_col("central_brain_intrinsic"),
                                 `nerve cord` = paper_col("ventral_nerve_cord_intrinsic"),
                                 `optic lobe` = paper_col("optic_lobe_intrinsic"),
                                 `visceral / circulatory` = paper_col("visceral_circulatory"))

# Heatmap of within-readout z of the log2 flow change; returns the ggplot.

# Stats sidecar for build_f7ce_effector(): method, gain, largest rises and falls.


# ---- Drive reallocated (main-figure version, ASB 2026-10-13) -----------------------------------
# Per cluster x readout: 1/2 sum over sensory body parts of |share change| of the readout's summed
# sensory drive, in %, i.e. the share of drive now arriving from a different body part. Has units,
# so it is comparable across rows with no z (weak clusters stay pale). Spearman with
# |log2 total flow change| = 0.94.
.f7ce_realloc <- function() {
  f <- read.csv(F6CE_FLOW, stringsAsFactors = FALSE)
  f <- f[f$status == "ok" & is.finite(f$flow_baseline) & is.finite(f$flow_perturbed), ]
  if (!"readout_kind" %in% names(f)) f$readout_kind <- "body_part_effector"
  f$readout_kind[f$readout_kind == "effector body part"] <- "body_part_effector"
  # Drop VNC neuromere rows (ASB 2026-10-16) before clustering; .f7ce_read keeps them.
  f <- f[f$readout_kind != "neuromere", ]
  key <- paste(f$cluster, f$effector_body_part)
  tb <- stats::ave(f$flow_baseline, key, FUN = sum); tm <- stats::ave(f$flow_perturbed, key, FUN = sum)
  f$dsh <- abs(f$flow_perturbed / tm - f$flow_baseline / tb)
  a <- stats::aggregate(dsh ~ cluster + effector_body_part + readout_kind, f, sum)
  a$realloc <- 50 * a$dsh
  W <- stats::xtabs(realloc ~ effector_body_part + cluster, a)
  co <- stats::hclust(stats::dist(t(W)), "ward.D2")$order
  # Free Ward clustering of rows and columns (ASB 2026-10-13).
  row_lv <- rownames(W)[stats::hclust(stats::dist(W), "ward.D2")$order]
  a$source <- factor(a$readout_kind, levels = .F6CE_SOURCES)
  a$effector_body_part <- factor(gsub("_", " ", a$effector_body_part), levels = rev(gsub("_", " ", row_lv)))
  a$cluster <- factor(a$cluster, levels = colnames(W)[co])
  a
}

# short super-class labels for (i)'s column-bar legend, which otherwise clips at panel width
.f7ce_sc_short <- function(x) c(central_brain_intrinsic = "central brain", optic_lobe_intrinsic = "optic lobe",
                                ventral_nerve_cord_intrinsic = "nerve cord", visceral_circulatory = "visceral / circulatory")[x] |> (\(v) ifelse(is.na(v), gsub("_", " ", x), v))() |> unname()
# Heatmap of drive reallocated, rows faceted by readout kind, with a cluster super-class bar; returns the ggplot.
build_f7ce_realloc <- function(slot_in = 6.85 * 4 / 12) {
  a <- .f7ce_realloc()
  bar <- unique(a[, c("effector_body_part", "source")]); bar$cluster <- factor("src", c("src", levels(a$cluster)))
  a$cluster <- factor(as.character(a$cluster), c("src", levels(a$cluster)))
  # Column bar: each cluster's most common super_class (data/derived/influence/neuromod_cluster_superclass.csv,
  # python/influence/neuromod_cluster_superclass.py; ASB 2026-10-13).
  TOPROW <- "main super class"
  sc <- utils::read.csv("data/derived/influence/neuromod_cluster_superclass.csv", stringsAsFactors = FALSE)
  # FOUR EMPTY ROWS UNDER THE BRAIN GROUP hold the cluster numbers (an n.dodge = 3 stagger drifts the middle row
  # against the tile edges). Each number sits on one of three staggered rows with a grey leader up to its own column.
  # Rotated numbers in one row would overprint: the drawn pitch is 0.038 in (2.7 pt) against 5.5 pt needed for 5 pt type.
  PSEUDO <- paste0(".lab", 1:4)
  ylv <- c(PSEUDO, levels(a$effector_body_part), TOPROW)
  a$effector_body_part <- factor(as.character(a$effector_body_part), ylv)
  bar$effector_body_part <- factor(as.character(bar$effector_body_part), ylv)
  top <- data.frame(cluster = factor(sc$cluster, levels(a$cluster)), effector_body_part = factor(TOPROW, ylv),
                    super_class = .f7ce_sc_short(sc$super_class))
  top <- top[!is.na(top$cluster), ]
  sc_cols <- .f7ce_sc_colours()
  # Rows grouped by readout kind in facet strips, so the row bar needs no key;
  # the cluster bar sits in its own unlabelled strip.
  grp <- stats::setNames(unname(.F6CE_SOURCE_KEY[as.character(bar$source)]), as.character(bar$effector_body_part))
  grp[is.na(grp)] <- "brain"                        # optic-lobe and visual-projection pools are brain readouts
  glev <- c(" ", unique(unname(.F6CE_SOURCE_KEY)))
  a$grp <- factor(grp[as.character(a$effector_body_part)], glev); bar$grp <- factor(grp[as.character(bar$effector_body_part)], glev)
  top$grp <- factor(" ", glev)
  cl <- levels(a$cluster)[-1]   # drop "src"
  k <- (seq_along(cl) - 1) %% 3
  nums <- data.frame(cluster = factor(cl, levels(a$cluster)), lab = sub("^C", "", cl), y = 4.5 - 0.7 - 1.25 * k,
                     grp = factor("brain", glev))
  nums$yend <- 4.5; nums$ystart <- nums$y + 0.5
  blank <- data.frame(cluster = factor(cl[1], levels(a$cluster)), effector_body_part = factor(PSEUDO, ylv),
                      grp = factor("brain", glev))
  ggplot2::ggplot(a, ggplot2::aes(cluster, effector_body_part, fill = realloc)) +
    # FIRST LAYER: the discrete y range keeps the levels it is trained on first in front, so the empty number rows
    # must train first to sit at the BOTTOM of the brain group (trained after the tiles they went to its top)
    ggplot2::geom_blank(data = blank, ggplot2::aes(cluster, effector_body_part), inherit.aes = FALSE) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.12) +
    # House grey ramp (ASB 2026-10-13), square-root stretched: most cells are small.
    scale_fill_paper_seq(trans = "sqrt",
                                 limits = c(0, max(a$realloc)), breaks = c(1, 5, 20), labels = function(x) paste0(x, "%"),
                                 name = "drive reallocated", guide = guide_house_bar(order = 1)) +
    ggnewscale::new_scale_fill() +
    ggplot2::geom_tile(data = bar, ggplot2::aes(cluster, effector_body_part, fill = source), inherit.aes = FALSE,
                       colour = "white", linewidth = 0.12, width = 0.75) +
    ggplot2::scale_fill_manual(values = f7ce_source_colours(), guide = "none") +
    ggnewscale::new_scale_fill() +
    ggplot2::geom_tile(data = top, ggplot2::aes(cluster, effector_body_part, fill = super_class), inherit.aes = FALSE,
                       colour = "white", linewidth = 0.12, height = 0.85) +
    ggplot2::geom_segment(data = nums, ggplot2::aes(x = cluster, xend = cluster, y = ystart, yend = yend), inherit.aes = FALSE,
                          linewidth = 0.15, colour = paper_col("mid_grey")) +
    house_text(data = nums, ggplot2::aes(x = cluster, y = y, label = lab), inherit.aes = FALSE, pt = HOUSE_PT$dense,
               colour = paper_col("ink")) +
    # the key is titled as the bar it decodes, levels named as their palette keys (aesthetic review 2026-11-04)
    # KEY ABOVE THE PANEL, directly over the bar it decodes (2026-11-04): the fourth level (visceral / circulatory) no longer
    # fits one line under the plot, and moving it up drops the plot area toward row 4's shared x-axis line. Untitled there:
    # the bar's own row label, "main super class", sits beside it.
    ggplot2::scale_fill_manual(values = sc_cols, name = NULL,
                               # BOTTOM (keys in one place): 2 x 2 under the colour bar (beside it, it ran off the 4.5/12 edge)
                               guide = guide_house_keys(nrow = 2, order = 3, position = "bottom", override.aes = list(colour = NA))) +
    # 37 columns at ~0.07 in authored pitch: rotated "C18" labels (0.11 in tall) overprint into one
    # black band on the page. Bare numbers on three staggered rows, drawn in the empty rows above
    # (with leaders), give each label three times the pitch; the axis title carries the "C".
    ggplot2::scale_x_discrete(expand = c(0, 0), drop = FALSE) +
    ggplot2::scale_y_discrete(expand = c(0, 0), labels = function(x) ifelse(x %in% PSEUDO, "", sub(" \\((motor|visceral)\\)$", "", x))) +   # the strip names the group
    # Two lines: on one, the vertical strip cuts "visceral / circulatory" at both ends.
    ggplot2::facet_grid(grp ~ ., scales = "free_y", space = "free_y", switch = "y",
                        labeller = ggplot2::as_labeller(function(x) sub(" / ", " /\n", x, fixed = TRUE))) +
    ggplot2::labs(x = "DCV-rich cluster (C)", y = NULL) +
    ggplot2::coord_cartesian(clip = "off") +   # the last column's number overhangs the right edge
    theme_house(dense = TRUE) +
    # axis.ticks.x present but INVISIBLE (colour NA, 1 pt): it gives the plot a bottom axis box, so its _geom.json records
    # x_axis = true and the page aligns the bottom of the number rows with (h)'s and (j)'s x axes (aesthetic review 2026-11-04).
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_line(colour = NA), axis.ticks.length.x = grid::unit(1, "pt"),
                   legend.justification.bottom = "left",
                   axis.text.x = ggplot2::element_blank(),
                   strip.placement = "outside", strip.text.y.left = ggplot2::element_text(angle = 90, hjust = 0.5, face = "plain"),   # vertical: costs one line of width; plain (ASB 2026-11-12: no bold titles on plots)
                   panel.spacing.y = grid::unit(.pu(2), "pt"), legend.box = "vertical", legend.box.just = "left",
                   legend.location = "plot")
}

# Rule 17b line for a BANC cluster-flow table (shared by f7ce_realloc, f7st_margin and f7sens_effects sidecars).
f7_efferent_line <- function(path) {
  f <- utils::read.csv(path, stringsAsFactors = FALSE)
  if (!"n_src_efferent_excluded" %in% names(f)) stop("f7_efferent_line: ", path, " predates the efferent rule; re-run its producer")
  k <- f[!duplicated(f$cluster), ]
  sprintf("Efferent rule: %d efferent member neurons in %d of %d clusters are not sources (their own postsynaptic partners are incomplete); %d clusters lose every source.",
          sum(k$n_src_efferent_excluded, na.rm = TRUE), sum(k$n_src_efferent_excluded > 0, na.rm = TRUE), nrow(k), sum(k$status == "efferent excluded"))
}

# Stats sidecar for build_f7ce_realloc().
f7ce_realloc_sidecar <- function() {
  a <- .f7ce_realloc(); top <- a[order(-a$realloc), ][1:10, ]
  mx <- stats::aggregate(realloc ~ cluster, a, max); mx <- mx[order(mx$realloc), ]
  write_stat_sidecar(file.path("figures", "figure_7", "links", "f7ce_realloc"),
    "Drive reallocated, per DCV-rich cluster x readout", c(
    "1/2 sum over sensory body parts of |share change| of the readout's summed sensory drive, %, BANC, unsigned, other sensory body parts silenced, pin 0.852,",
    "gain x1.3416 on the inputs of each cluster's direct postsynaptic partners (row gain). Table: data/derived/influence/neuromod_cluster_sensory_effector_flow_unsigned_sil.csv.",
    f7_efferent_line(F6CE_FLOW),
    sprintf("cells: %d | median %.2f%% | max %.2f%%", nrow(a), stats::median(a$realloc), max(a$realloc)),
    "largest 10:", sprintf("  %-5s %-24s %6.2f%%", top$cluster, top$effector_body_part, top$realloc),
    "weakest clusters (their largest cell):", sprintf("  %-5s %5.2f%%", head(mx$cluster, 8), head(mx$realloc, 8))))
}
