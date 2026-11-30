########################################################################
#### Figure 3 (d) -- somatic DCV density per BANC motor neuron class ####
########################################################################
#
# ASB, 2026-08-28: "we need a striplot which shows the DCV density scores per motor neuron cell
# sub class in BANC, coloured by cell types but (no color legend)", and "This will be for figure 3
# instead of the current d. Add also the percentile lines and the threshold line in red."
#
# It replaces `soma_dcv_neuropeptidergic_spectrum_combined`, the ranked-curve panel, which is
# deleted in the same commit (no-clutter rule).
#
# THE GROUPING RETREATS, and says so. `cell_sub_class` is NA for 289 of the 799 scored motor
# neurons -- including every abdominal, proboscis, pharynx and spiracle one -- so the group is
# cell_sub_class, falling back to cell_class, which is the same retreat the effector-influence
# panels make. Without it the panel would silently omit the largest motor class in the dataset.
#
# HORIZONTAL, because the names are the data. Twenty-five groups with names like
# "wing_steering_motor_neuron" cannot be read down a 3.4 in axis at any legible size; flipped,
# each one reads left to right at full size. Same reason the hemilineage panel is flipped.
#
# COLOUR IS CELL TYPE AND CARRIES NO KEY (ASB). With 204 cell types no legend could be drawn, and
# none is wanted: the colour is there to show that a group's spread is made of several types
# rather than one, which is a property the eye reads without naming them.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_motor_dcv_stripplot.R")
#   build_motor_dcv_stripplot()

suppressMessages({ library(dplyr); library(ggplot2); library(scales) })

MOTOR_PCTS <- c(1, 5, 25, 50, 75, 95, 99)

motor_dcv_data <- function() {
  if (!exists("banc.dcv")) stop("needs banc.dcv -- source R/startup/load_light.R first")
  d <- banc.dcv %>%
    # BOTH EFFERENT CLASSES, NOT JUST MOTOR: faceted by the two efferent types, motor and
    # visceral_circulatory. `ascending_visceral_circulatory` FOLDS INTO `visceral_circulatory` (the
    # paper's super-class convention) and the fold is applied BEFORE the facet, or it silently
    # becomes a third panel.
    filter(super_class %in% c("motor", "visceral_circulatory", "ascending_visceral_circulatory"),
           !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0) %>%
    mutate(efferent_class = ifelse(super_class == "motor", "motor", "visceral / circulatory")) %>%
    # NEUROSECRETORY CELLS ARE NOT MOTOR NEURONS (ASB, 2026-08-31; same exclusion as
    # panels_motor_dcv_anatomy.R): banc_888 carries at least one abdomen_neurosecretory_cell
    # with super_class == "motor", and it was drawing as a motor row here.
    # SCOPED TO THE MOTOR FACET. Applied to BOTH classes this exclusion empties the visceral /
    # circulatory facet: of the 219
    # visceral/circulatory neurons with a DCV score, the great majority ARE neurosecretory --
    # abdomen_neurosecretory_cell 89, retrocerebral_complex 52, digestive_tract 13, wing 12. A
    # neurosecretory cell carrying `super_class == "motor"` is still the upstream miscategorisation
    # ASB named on 2026-08-31; a neurosecretory cell in `visceral_circulatory` is what that facet
    # is FOR.
    filter(efferent_class != "motor" |
             (!grepl("neurosecretory", dplyr::coalesce(as.character(cell_class), ""), ignore.case = TRUE) &
              !grepl("neurosecretory", dplyr::coalesce(as.character(cell_sub_class), ""), ignore.case = TRUE))) %>%
    # PSI IS NOT A MOTOR NEURON (ASB, 2026-09-01: "Drop PSI from figure 3d"). It is the
    # peripherally synapsing INTERNEURON -- it synapses onto motor neurons in the periphery,
    # which is presumably how it acquired super_class == "motor" upstream. Same class of
    # miscategorisation as the neurosecretory cell above, and the same fix: exclude it here
    # rather than let a panel of motor classes carry a cell that is not one.
    # Matched on cell_type, exactly, because "PSI" as a substring would also catch anything
    # ending in psi- or -psi.
    # ALSO MOTOR-ONLY: PSI acquired `super_class == "motor"` upstream, so the exclusion belongs
    # to that facet and cannot affect the other.
    filter(efferent_class != "motor" | !dplyr::coalesce(as.character(cell_type), "") %in% "PSI") %>%
    mutate(grp = dplyr::coalesce(dplyr::na_if(as.character(cell_sub_class), ""),
                                 dplyr::na_if(as.character(cell_class), ""),
                                 "unassigned"),
           cell_type = as.character(cell_type))
  # THE RETREAT RATE IS REPORTED PER CLASS, because the two facets are only comparable if the
  # grouping means the same thing on both sides. The header records that `cell_sub_class` is NA
  # for a large share of motor neurons; a different rate on the visceral/circulatory side would
  # make one facet's rows sub-classes and the other's classes without saying so.
  for (.k in unique(d$efferent_class)) {
    .sub <- d[d$efferent_class == .k, , drop = FALSE]
    .nr <- sum(is.na(.sub$cell_sub_class) | .sub$cell_sub_class == "")
    message(sprintf("  %s: %d of %d neurons (%.0f%%) have no cell_sub_class and retreat to cell_class",
                    .k, .nr, nrow(.sub), 100 * .nr / max(nrow(.sub), 1)))
  }
  n_retreat <- sum(is.na(d$cell_sub_class) | d$cell_sub_class == "")
  if (n_retreat > 0)
    message(sprintf("  motor strip: %d of %d neurons have no cell_sub_class and are grouped by cell_class instead",
                    n_retreat, nrow(d)))
  d
}

panel_motor_dcv_stripplot <- function() {
  d <- motor_dcv_data()
  # The subtitle keeps "somatic DCV score (n = " verbatim: numbers.R greps it for efferent_scored_neurons.
  # THE AXIS IS SOMA NP-DCV DENSITY, the metric the drawn DCV-rich cut is fitted on, so line and axis are
  # one metric. `dens` holds it; a neuron with no NP-DCV in its soma cannot sit on the log axis and is counted in the sidecar.
  .dc <- dcv_rich_density_col("banc")
  d$dens <- suppressWarnings(as.numeric(d[[.dc]]))
  n_np0 <- sum(!(is.finite(d$dens) & d$dens > 0))
  if (n_np0) warning("motor strip: ", n_np0, " efferent neurons with soma DCV have no soma NP-DCV density > 0; not drawn.", call. = FALSE)
  d <- d[is.finite(d$dens) & d$dens > 0, , drop = FALSE]
  summ <- d %>% group_by(grp) %>%
    summarise(n = n(), md = median(dens),
              lo = quantile(dens, .25),
              hi = quantile(dens, .75),
              n_types = n_distinct(cell_type), .groups = "drop") %>%
    arrange(md)
  # GROUPED BY CLASS, THEN BY MEDIAN WITHIN IT. The two classes share no `grp` value -- motor
  # sub-classes against neurosecretory cell classes -- so ordering them contiguously partitions
  # the axis cleanly and a single rule marks the boundary.
  .cls <- d %>% distinct(grp, efferent_class)
  summ <- summ %>% left_join(.cls, by = "grp") %>%
    arrange(.data$efferent_class, .data$md)
  d$grp <- factor(d$grp, levels = summ$grp)
  summ$grp <- factor(summ$grp, levels = summ$grp)
  # NO COUNT IN THE LABEL since the 2026-11-09 style pass (ASB panel rule: no n on panels); per-class n in the sidecar
  lab <- setNames(gsub("_", " ", summ$grp), summ$grp)

  # references: the percentiles of the WHOLE BANC distribution, and the DCV-rich cut.
  # banc.dcv.all, not the annotated subset -- the percentile of a score is a statement about
  # every neuron measured.
  pop <- if (exists("banc.dcv.all")) banc.dcv.all[[.dc]] else banc.dcv[[.dc]]
  pop <- pop[!is.na(pop) & pop > 0]
  refs <- data.frame(q = as.numeric(quantile(pop, MOTOR_PCTS / 100)),
                     lab = .ord_suffix(MOTOR_PCTS))
  th <- tryCatch(dcv_rich_cut("banc")$cut,
                 error = function(e) { warning("panels_motor_dcv_stripplot.R: ", conditionMessage(e), " -- using NA_real_", call. = FALSE); NA_real_ })
  if (!is.finite(th))
    warning("motor strip: no BANC threshold in data/thresholds/peptidergic_threshold.rds -- the cut ",
            "line is OMITTED rather than drawn at a guessed value.", call. = FALSE)

  # The boundary sits between the last row of the first class and the first of the second.
  .n_first <- sum(summ$efferent_class == summ$efferent_class[1])
  .cls_lab <- data.frame(
    # WRAPPED, and the reason is geometric. The label is rotated 90 degrees and centred on its
    # class's rows, so its LENGTH is spent along the row axis: "visceral / circulatory" on one line
    # is taller than the 15 rows it names, and it ran up out of the panel into the percentile
    # labels. Two lines halves that and it sits inside its own block.
    efferent_class = gsub(" / ", " /\n", c(summ$efferent_class[1], summ$efferent_class[nrow(summ)])),
    .x = c(.n_first / 2, .n_first + (nrow(summ) - .n_first) / 2),
    # LEFT OF EVERYTHING DRAWN, percentile rules included. Placed at 0.72 x the data minimum the
    # label landed between the 1st and 5th percentile rules and collided with their top labels.
    # 2026-11-01 review (S18a): rotated and LEFT of the panel, the label overprinted the row names.
    # Now HORIZONTAL and just INSIDE the panel's low-density edge, which is empty in both blocks (the
    # lowest neurons sit near the 25th percentile), hjust = 0 so it grows into the panel, never left.
    .y = min(c(refs$q, d$dens), na.rm = TRUE) * 1.05)
  p <- ggplot(d, aes(grp, dens)) +
    geom_hline(data = refs, aes(yintercept = q), linetype = "dotted",
               colour = unname(paper.cols[["reference_grey"]]), linewidth = 0.3, inherit.aes = FALSE) +
    { if (is.finite(th)) threshold_hline(th) else NULL } +
    # GREY POINTS: colouring by cell type with no key would give dozens of default hues saying only
    # "several types", which the spread itself shows.
    geom_point(position = position_jitter(width = 0.22, height = 0, seed = 42),
               colour = house_col("mark"),
               size = 0.7, alpha = 0.75, shape = 16, show.legend = FALSE) +
    geom_pointrange(data = summ, aes(x = grp, y = md, ymin = lo, ymax = hi),
                    colour = "black", size = 0.22, linewidth = 0.4, fatten = 2.2,
                    inherit.aes = FALSE) +
    # room ABOVE the top class for the percentile labels: they are drawn in category
    # coordinates, so without the added expansion they are clipped mid-glyph ("25t").
    scale_x_discrete(labels = function(z) unname(lab[z]),
                     expand = expansion(add = c(0.6, 1.9))) +
    # DECADE breaks. The default log breaks put ticks at half-decades and label_log() then
    # printed "10^-2.52", which is not a number anyone reads.
    scale_y_log10(labels = log_labels_house,
                  breaks = scales::breaks_log(n = 4, base = 10),
                  expand = expansion(mult = c(0.03, 0.06))) +
    logticks_paper(sides = "b") +   # house black ticks (style spec 2026-11-09)
    # THE PERCENTILE LABELS GO IN ONE FACET ONLY, and at THAT facet's own top. With a free x per
    # facet, `length(levels(d$grp))` is the GLOBAL level count and lands outside the smaller
    # panel; and drawn in both facets the labels read as two separate reference sets rather than
    # one dataset-level scale. The gridlines still cross both, which is what makes them shared.
    # HORIZONTAL, at the top of each line and just right of it (style spec 2026-11-09; were rotated 90 degrees)
    house_text(data = refs, aes(x = nrow(summ) + 1.0, y = q * 1.03, label = lab),
               inherit.aes = FALSE, colour = "black", angle = 0, hjust = 0, vjust = 0.5) +

    # A DIVIDER AND TWO LABELS, NOT A ggplot FACET -- and the reason is a version incompatibility
    # worth recording rather than rediscovering. ASB asked for the two efferent types to be
    # faceted. Three routes were tried and measured:
    #   * `facet_grid(efferent_class ~ ., scales = "free_y")` -- WRONG AXIS. The panel is
    #     coord-flipped, so `grp` is the x aesthetic, and facet_grid can only free x by COLUMN.
    #     It drew every row of BOTH classes in BOTH facets, labels overprinting into a block.
    #   * `ggforce::facet_col(space = "free")` -- dies with `$ operator is invalid for atomic
    #     vectors` from `space$x`. ggforce 0.4.1 against ggplot2 4.0.3.9000; the facet internals
    #     changed under it. `space = "free_x"` is not an accepted value either
    #     (`match.arg(space, c("free", "fixed"))`), so there is no working combination here.
    #   * `space = "fixed"` -- works, and gives the 10-row class the same HEIGHT as the 25-row
    #     one, so a row means something different in each half. That is worse than no facet.
    # The rule keeps ONE row pitch across both classes, which is what makes the halves
    # comparable, and the labels say which is which. Figure 5(c)'s brain/cord rule and S13's
    # budget bars use the same device for the same reason.
    geom_vline(xintercept = .n_first + 0.5, colour = "grey30", linewidth = 0.5) +
    house_text(data = .cls_lab, aes(x = .x, y = .y, label = .data$efferent_class), pt = HOUSE_PT$title,
               # 7 pt BOLD, the house strip style (2026-11-09 style spec): the two words do a facet strip's job
               inherit.aes = FALSE, fontface = "bold", lineheight = 0.9,
               colour = "black", hjust = 0, vjust = 0.5, angle = 0) +
    coord_flip(clip = "off") +
    labs(title = "Somatic NP-DCV density across the efferent classes, motor against visceral / circulatory",
         subtitle = paste(
           sprintf("Every BANC efferent neuron with a somatic DCV score (n = %s) -- motor below the rule, visceral / circulatory above it -- by cell sub-class, retreating to cell class where the sub-class is absent, which is %d of them including every abdominal, proboscis, pharyngeal and spiracle motor neuron.",
                   format(nrow(d), big.mark = ","),
                   sum(is.na(d$cell_sub_class) | d$cell_sub_class == "")),
           sprintf("One point per neuron (%d cell types).", n_distinct(d$cell_type)),
           "Black is the class median and IQR; classes ordered by median WITHIN their efferent type. Dotted lines are the 1st, 5th, 25th, 50th, 75th, 95th and 99th percentiles of soma NP-DCV density over every DCV-scored BANC neuron; dashed is the NP-DCV threshold.",
           sep = " "),
         # THE DASHED LINE IS NAMED in the axis title (aesthetic review 2026-10-21: it was unlabelled; a rotated
         # label beside the percentile names ran off the top of the panel)
         # the dashed line is named in the legend, not in the axis title (2026-11-09 style pass)
         x = NULL, y = AXIS_SOMA_NP_DCV) +   # units in brackets (ASB 2026-11-01); the full-page run fits one line
    # 43 class names: the house dense size (5 pt printed) on the category axis, ticks 6 pt
    theme_house() +
    theme(axis.text.y = element_text(size = pt_theme(HOUSE_PT$dense)),
          panel.grid.major.y = element_blank(), plot.margin = margin(.pu(12), 4, 4, 4),   # the 6 pt percentile names clear the top edge
          plot.title.position = "plot")

  attr(p, "stats") <- list(
    title = "Somatic NP-DCV density per BANC efferent class, motor and visceral / circulatory",
    lines = c(sprintf("Efferent neurons with a somatic NP-DCV density > 0: %d (%d more with soma DCV but no NP-DCV, not drawn); classes: %d; cell types: %d.",
                      nrow(d), n_np0, nrow(summ), n_distinct(d$cell_type)),
              sprintf("Grouped by cell_sub_class, retreating to cell_class for %d neurons.",
                      sum(is.na(d$cell_sub_class) | d$cell_sub_class == "")),
              if (is.finite(th)) sprintf("NP-DCV threshold (BANC, soma NP-DCV density, data/thresholds/peptidergic_threshold.rds): %.4g; %d of %d neurons (%.1f%%) above it.",
                                         th, sum(d$dens >= th), nrow(d),
                                         100 * mean(d$dens >= th)) else
                "DCV-rich threshold UNAVAILABLE -- the cut line was omitted."),
    table = summ %>% mutate(across(c(md, lo, hi), ~ signif(.x, 4))) %>%
      rename(class = grp, median = md, q25 = lo, q75 = hi))
  p
}

build_motor_dcv_stripplot <- function() {
  p <- panel_motor_dcv_stripplot()
  # FULL WIDTH: (d) is a thirteen-tile grid that needs the whole width, so this panel takes its
  # own row; a wider save costs no height (drawn height is h_main x PANEL_SCALE either way) and
  # lets the 25 sub-class labels and the percentile rules breathe. (patchwork 1.3.2 mis-assigns
  # every plot in a design containing a `.` cell, so a half-width panel alone on a row is not an
  # option.)
  # SAVE WIDTH: (slot - 8 pt tag gutter) / 0.625, so the panel is not shrunk at placement
  W <- (PAGE_W - 8 / 72) / 0.625
  # h_main 5.8, NOT 4.2. The panel carries 43 rows (motor and visceral / circulatory), and at 4.2
  # (2.63 in drawn) the row labels are taller than their own row pitch, so the axis line runs
  # through every one of them.
  save_panel(p, "soma_dcv_motor_subclass_banc", w = W, h = 8.0, fig = "figure_1", h_main = 5.8)
}

if (sys.nframe() == 0 || identical(environment(), globalenv())) build_motor_dcv_stripplot()
