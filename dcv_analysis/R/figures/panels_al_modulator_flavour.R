# ---- The flavour of each modulator's shift: is it the same odour space for each? ---------------
# Figure 7 / S22 heatmap (ASB, 2026-10-02): for each antennal-lobe DCV-rich modulator, its shift at
# the lateral horn per odour category (rows = (function, modality) pairs), z-scored WITHIN each
# modulator so the fill shows the shape of its bias with magnitude removed (raw shifts mostly track
# how many partners a modulator has). Per-modulator strength goes to the sidecar.
# Finding: profiles largely share one odour space but are not identical (pairwise rho with bootstrap
# CIs in data/derived/al_neuromod_profile_agreement.csv), and the shape is not a headroom artefact.
# Weak modulators (v2LN32, v2LN36) are drawn but should not be interpreted.
# Rows are (function, modality), not function alone: `cooling` is carried by both hygro- and
# thermosensory channels, which behave differently.
# Helpers f7al_rv(), f7al_label_colours(), f7al_class_* and F6AL_PAGE come from panels_al_neuromodulation.R.
F6AL_FLAV_RV <- "data/derived/al_neuromod_odour_profiles.csv"   # the signed table; see f7al_rv() for the switch

# Read one readout's odour-profile table and z-score each modulator's shifts; returns the long
# table with factor-ordered modulator columns (Ward clustering of shapes) and category rows.
# The table is chosen by f7al_rv() (panels_al_neuromodulation.R):
#   knob = "tau" (primary, ASB 2026-10-09): pp_shift = mean change in latency to half-maximum at
#     tau x3, in base time constants.
#   knob = "gain" (supplement panel f7al_flavour_gain): pp_shift = mean log-fold change of influence.
.f7al_flavour <- function(readout = "lateral horn", knob = "tau") {
  d <- read.csv(f7al_rv("odour_profiles", knob = knob), stringsAsFactors = FALSE)
  d <- d[d$readout == readout, ]
  # z-score within each modulator. Use ave(), which keys each value to its own row; a
  # split/unlist write-back misassigns rows when the table is not grouped by modulator.
  d$z <- stats::ave(d$pp_shift, d$modulator, FUN = function(v) {
    s <- stats::sd(v); if (!is.finite(s) || s == 0) rep(0, length(v)) else (v - mean(v)) / s })
  mu <- stats::aggregate(pp_shift ~ modulator, d, mean)
  # columns ordered by clustering the SHAPES, so shared flavour reads as adjacency
  Z <- stats::reshape(d[, c("cat", "modulator", "z")], idvar = "cat",
                      timevar = "modulator", direction = "wide")
  rownames(Z) <- Z$cat; Z$cat <- NULL
  colnames(Z) <- sub("^z\\.", "", colnames(Z))
  ord <- colnames(Z)[stats::hclust(stats::dist(t(as.matrix(Z))), method = "ward.D2")$order]
  # Column labels are the modulator name only; the per-modulator mean shift is in the sidecar.
  lab <- ord
  d$modulator <- factor(d$modulator, levels = ord, labels = lab)
  # rows ordered by the mean flavour across modulators, so the shared axis is the vertical one
  rm_ <- stats::aggregate(z ~ cat, d, mean)
  d$cat <- factor(d$cat, levels = rm_$cat[order(rm_$z)])
  d
}

# Heatmap of z-scored lateral-horn shifts (modulator x odour category) with a modulator-class side
# bar; returns the ggplot. bar_bottom = TRUE is the narrow S20(a) slot: the colour bar stays BELOW the plot (house) but
# shorter, and the class key is left to Figure 7e (review 2026-11-09: S25a's bar sat on top and its four-row key filled
# the lower half of the cell; S20b/c beside it already draw the class bars without a key).
build_f7al_flavour <- function(slot_in = F6AL_PAGE * 5 / 12, h_main = 2.0, knob = "tau", bar_bottom = FALSE) {
  d <- .f7al_flavour("lateral horn", knob = knob)
  lim <- max(abs(d$z))
  # The modulator-class legend is drawn only here on the page; other panels reuse its colours.
  # Class legend rides on an invisible point layer (alpha 0, size 0), key overridden to a swatch.
  leg <- data.frame(modulator = levels(d$modulator)[1], cat = levels(d$cat)[1],
                    cls = intersect(names(F6AL_CLASS_LABELS), f7al_modulator_class(levels(d$modulator))),   # only classes on this panel
                    stringsAsFactors = FALSE)
  # Class as a side bar (ASB 2026-10-12): an extra "class" row filled through a second fill scale.
  bar <- data.frame(modulator = factor(levels(d$modulator), levels(d$modulator)), cat = "class",
                    cls = f7al_modulator_class(levels(d$modulator)), stringsAsFactors = FALSE)
  d$cat <- factor(as.character(d$cat), c("class", levels(d$cat))); bar$cat <- factor("class", levels(d$cat))
  leg$cat <- factor(as.character(leg$cat), levels(d$cat))
  ggplot2::ggplot(d, ggplot2::aes(modulator, cat, fill = z)) +
    ggplot2::geom_raster() +
    scale_fill_paper_div(limits = c(-lim, lim),   # house diverging ramp, symmetric: 0 = the modulator's own average
                                  breaks = if (bar_bottom) c(-2, 0, 2) else ggplot2::waiver(), labels = house_minus,   # true minus
                                  # one-line horizontal legend title in both layouts
                                  name = "shift vs modulator's mean (SD)",   # units named (aesthetic review 2026-11-04; was "bias vs its own average")
                                  guide = ggplot2::guide_colourbar(position = "bottom", direction = "horizontal",
                                    title.position = "left", order = 1,
                                    theme = ggplot2::theme(legend.key.width = grid::unit(if (bar_bottom) 0.5 else 0.95, "in"), legend.key.height = grid::unit(0.06, "in")))) +
    ggnewscale::new_scale_fill() +
    ggplot2::geom_tile(data = bar, ggplot2::aes(modulator, cat, fill = cls), inherit.aes = FALSE,
                       colour = "white", linewidth = 0.2, height = 0.6) +
    ggplot2::scale_fill_manual(values = f7al_class_colours(), guide = "none") +
    ggplot2::scale_y_discrete(labels = function(x) ifelse(x == "class", "", x)) +
    ggplot2::scale_x_discrete(labels = function(x) sub("_src$", "", x)) +   # ORN_<glom>_src is the source-form key; display the type (ASB 2026-11-03)
    # Placed via the discrete levels, not x = 1, y = 1: a numeric constant on a discrete scale
    # collapses the heatmap to a sliver.
    ggplot2::geom_point(data = leg, ggplot2::aes(modulator, cat, colour = cls),
                        inherit.aes = FALSE, alpha = 0, size = 0) +
    # Legend positions set per guide; legend.box = "vertical" collapses this panel under ggplot2 4.0.3.
    f7al_class_scale(present = leg$cls, guide = if (bar_bottom) "none" else ggplot2::guide_legend(
      override.aes = list(alpha = 1, size = 2.2, shape = 15), position = "bottom", ncol = 2, byrow = TRUE)) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme(axis.text.x = suppressWarnings(ggplot2::element_text(
                     angle = 90, hjust = 1, vjust = 0.5, size = pt_theme(5), colour = paper_col("ink"))),
                   panel.grid = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(size = pt_theme(5)),
                   # Do not set legend.box = "vertical" (collapses the panel, ggplot2 4.0.3).
                   legend.position = "right",
                   legend.key.width = grid::unit(0.05, "in"),
                   legend.key.spacing.y = grid::unit(0.01, "in"),
                   legend.text = ggplot2::element_text(size = pt_theme(5)),
                   legend.margin = ggplot2::margin(0, 0, 0, 0),
                   legend.box.spacing = grid::unit(0.04, "in")) +
    # narrow slot: the bar and its left title are wider than the heatmap, so they start at the plot's left edge
    if (bar_bottom) ggplot2::theme(legend.location = "plot", legend.justification.bottom = "left")
}
