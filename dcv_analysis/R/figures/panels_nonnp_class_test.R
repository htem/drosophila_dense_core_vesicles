########################################################################
# #### Figure 5(f): how the error classes are identified -- the test  ####
########################################################################
# This file is the panel's only producer (it reads the verdict CSV, sorts it and draws). Same
# asset name, both families.
#
# This panel shows how error classes are identified: the test itself,
# one row per discovered class: its bottom-decile enrichment (share of the class's detections
# contributed by bottom-decile neurons over the share those neurons contribute overall), the
# neuron-level bootstrap CI, and the rule. Sorted by enrichment so the gap the cut falls on is
# visible as white space (the cut falls on a real gap, not on where p crosses alpha).
#
# Rule-aware: draws whichever rule the CSV says produced the verdicts, from its
# `rule` column. 'calibrated' draws the review-calibrated effect-size floor (`nonnp_floor`) as
# the dashed cut, keeps 1 as a dotted reference and draws review-vetoed classes as open points
# (the independent human-review axis cleared them, so no bottom-decile reading can convict
# them). 'ci' draws the CI > 1 line alone. Never recomputes a verdict: a verdict
# carries the test that produced it.
#
# Class numbers are display numbers: internal Leiden ids are the keys of every
# data file; the printed number comes from data/derived/dcv_appearance/class_display_order{suffix}.csv as
# written by O2 script figure5_class_display_map.py, the same map panel_utils.class_display
# reads, so every panel on the page speaks one vocabulary. Never renumbered here.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_nonnp_class_test.R")
#   build_figure5_nonnp_test()                  # production family
#   build_figure5_nonnp_test(suffix = "_fused") # encoder-mirror family
#
# Inputs : data/derived/dcv_appearance/class_nonnp_test{suffix}.csv      (O2 script figure5_class_metric_heatmap.py)
#          data/derived/dcv_appearance/class_display_order{suffix}.csv (O2 script figure5_class_display_map.py)
# Outputs: figures/figure_2/links/dcv_nonnp_test{suffix}.{png,pdf} + _main + .labs.tsv + _stats.txt
#          The _stats.txt keeps the `non_np classes: [...]` line (internal ids) byte-compatible
#          with the python sidecar, because figure5_enrichment_recipes.py and
#          figure5_peptide_metric_means.py parse it.

suppressMessages({ library(dplyr); library(ggplot2); library(readr) })
if (!exists("save_panel")) {
  source("R/startup/get_colours.R"); source("R/startup/theme.R"); source("R/startup/stats_sidecar.R")
}

# the (f) slot of figure5_assemble_v2.py (its SLOT_IN table: f 1.98)

# Defaults are figure S10(b)'s slot (3.15 in beside (a) at equal widths): the mirror chain calls
# this with no arguments, and at a 1.98 in slot the 25 class labels overprint.
build_figure5_nonnp_test <- function(suffix = "", slot_in = 2.75, h_main = 4.4) {   # figure S10(b)'s slot (figure5_supplement_assemble.py SLOT_IN["b"])
  test_csv <- sprintf("data/derived/dcv_appearance/class_nonnp_test%s.csv", suffix)
  disp_csv <- sprintf("data/derived/dcv_appearance/class_display_order%s.csv", suffix)
  if (!file.exists(test_csv))
    stop("build_figure5_nonnp_test: ", test_csv, " is ABSENT -- run ",
         "O2 script figure5_class_metric_heatmap.py", if (nzchar(suffix)) paste0(" --suffix ", suffix),
         " first ((f) reads the test as written, never recomputes it). No fallback.")
  if (!file.exists(disp_csv))
    stop("build_figure5_nonnp_test: ", disp_csv, " is ABSENT -- run ",
         "O2 script figure5_class_display_map.py first; there is no fallback numbering.")
  # h_main is capped at the panel's own width (square): on figure S10 the panel sits beside a taller (a) and fills
  # its row at h_main 4.4.
  stopifnot(h_main <= slot_in * 1.6 + 1e-9)

  tst <- readr::read_csv(test_csv, show_col_types = FALSE) %>%
    dplyr::mutate(discovered_class = as.integer(discovered_class), non_np = as.logical(non_np)) %>%
    dplyr::arrange(enrichment)
  n_class <- nrow(tst)
  stopifnot(n_class >= 2, all(c("enrichment", "boot_lo", "boot_hi", "non_np") %in% names(tst)))

  disp <- readr::read_csv(disp_csv, show_col_types = FALSE) %>%
    dplyr::mutate(class_id = as.integer(class_id), display_id = as.integer(display_id))
  if (nrow(disp) != n_class || !setequal(disp$class_id, tst$discovered_class))
    stop("build_figure5_nonnp_test: ", disp_csv, " maps ", nrow(disp), " classes but ", test_csv,
         " carries ", n_class, " -- different vintages. Re-run figure5_class_display_map.py.")
  tst$display_id <- disp$display_id[match(tst$discovered_class, disp$class_id)]

  # Which rule wrote these verdicts. A CSV without the `rule` column used the ci rule;
  # say so loudly rather than assume silently.
  if ("rule" %in% names(tst)) {
    rule <- as.character(tst$rule[[1]])
  } else {
    warning("build_figure5_nonnp_test: ", test_csv, " carries no `rule` column (older ",
            "vintage) -- falling back FROM reading the rule TO assuming 'ci'. Rebuild the heatmap ",
            "to stamp it.", call. = FALSE)
    rule <- "ci"
  }
  if (rule == "calibrated") {
    floor_v <- as.numeric(tst$nonnp_floor[[1]])
    tst$vetoed <- if ("review_cleared" %in% names(tst)) as.logical(tst$review_cleared) else FALSE
    tst$overridden <- if ("asb_override" %in% names(tst)) as.logical(tst$asb_override) %in% TRUE else FALSE
  } else {
    floor_v <- 1
    tst$vetoed <- FALSE
  }
  tst <- tst %>% dplyr::mutate(
    lab = ifelse(non_np, paste0(display_id, "*"), as.character(display_id)),
    lab = factor(lab, levels = lab),       # sorted by enrichment: lowest at the bottom
    grp = ifelse(non_np, "non-NP", "NP"))
  n_nonnp <- sum(tst$non_np)

  # the page's vocabulary for a non-NP class: starred, bold, highlight (panels e and g)
  # Points keep highlight (non-NP) vs reference_grey (NP). Labels are ink: star + bold already mark a non-NP class.
  lab_col  <- rep(house_col("ink"), nrow(tst))
  lab_face <- ifelse(tst$non_np, "bold", "plain")
  cols <- c("non-NP" = unname(paper.cols[["highlight"]]), "NP" = unname(paper.cols[["reference_grey"]]))
  tst$key <- ifelse(tst$vetoed, "cleared by review", ifelse(tst$non_np, "error class (non-NP)", "NP"))
  kcols <- c("error class (non-NP)" = unname(cols[["non-NP"]]), "NP" = unname(cols[["NP"]]), "cleared by review" = "white")
  kline <- c("error class (non-NP)" = unname(cols[["non-NP"]]), "NP" = unname(cols[["NP"]]), "cleared by review" = unname(cols[["NP"]]))

  rule_line <- if (rule == "calibrated")
    sprintf("A class is called non-NP (starred, bold) iff its CI sits wholly above the review-calibrated floor of %.2f (dashed; the largest enrichment among classes the independent human-review axis affirmatively clears) and it is not itself review-cleared (open points): %d of %d classes.%s",
            floor_v, n_nonnp, n_class,
            if (isTRUE(all.equal(floor_v, 1))) "" else " The dotted line marks 1.")
  else
    sprintf("A class is called non-NP (starred, bold) iff its CI sits wholly above 1 (dashed) and p_bonf < 0.01: %d of %d classes.",
            n_nonnp, n_class)

  x_brks <- 2^seq(floor(log2(min(tst$boot_lo))), ceiling(log2(max(tst$boot_hi))))
  p <- ggplot(tst, aes(y = lab, colour = grp)) +
    # the cut is the dashed line (the floor under the calibrated rule, 1 under ci); 1 stays as a
    # faint dotted reference only when the floor is elsewhere: with a floor of exactly 1 the two would overprint
    # into one dash-dot line that reads as a third line style
    { if (rule == "calibrated" && !isTRUE(all.equal(floor_v, 1)))
        geom_vline(xintercept = 1, colour = unname(paper.cols[["structural_grey"]]),
                   linetype = "dotted", linewidth = 0.35) } +
    geom_vline(xintercept = floor_v, colour = unname(paper.cols[["reference_grey"]]),
               linetype = "dashed", linewidth = 0.4) +
    geom_errorbar(aes(xmin = boot_lo, xmax = boot_hi), width = 0, linewidth = 0.55,
                  orientation = "y") +
    # a closed point is its own colour; an open one (white fill) is a review-vetoed class
    # one key for the marker fills, under the panel
    geom_point(aes(x = enrichment, fill = key), shape = 21, size = 2.1, stroke = 0.6) +
    # a diamond is a class the rule called non-NP and that was released on inspection of its crops
    # (asb_override): the rule's verdict and the adopted one differ there, and the page
    # must show it
    geom_point(data = dplyr::filter(tst, overridden), aes(x = enrichment),
               shape = 23, fill = "white", colour = unname(paper.cols[["highlight"]]), size = 2.6, stroke = 0.7) +
    scale_colour_manual(values = cols, guide = "none") +
    scale_fill_manual(values = kcols, breaks = names(kcols)[names(kcols) %in% tst$key], name = NULL,
                      guide = guide_house_keys(nrow = 1, override.aes = list(colour = kline[names(kcols)[names(kcols) %in% tst$key]]))) +
    # the dashed cut named at its top
    annotate("text", x = floor_v, y = Inf, label = if (rule == "calibrated") sprintf("floor %.2f", floor_v) else "1",
             hjust = -0.1, vjust = 1.2, size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = unname(paper.cols[["reference_grey"]])) +
    # Axis titles ride as scale names, not labs(): wrap_axis_titles() budgets 16 characters a line
    # for a 3.2 x 3.0 in asset, so "bottom-decile enrichment" (24) would wrap to two lines and the y title to
    # three. The x title fits the 3.17 in width unwrapped. The y title is the short form ("discovered class
    # (* non-NP)" clips at the top of the 3.0 in asset), so the star's meaning lives in the legend text (and on
    # panels e/g's x titles on the same page).
    scale_y_discrete(name = "discovered class") +
    scale_x_continuous(name = "bottom-decile enrichment", trans = "log2", breaks = x_brks,
                       labels = function(x) format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE),   # 0.5, 1, 2, not 2^n
                       expand = expansion(mult = c(0.08, 0.08))) +
    annotation_logticks(sides = "b", base = 2, outside = FALSE,
                        short = unit(0.5, "mm"), mid = unit(0.8, "mm"), long = unit(1.2, "mm"),
                        linewidth = 0.25, colour = "grey55") +
    coord_cartesian(clip = "off") +
    labs(title = "How the error classes are identified",
         subtitle = paste(
           "Each discovered class's enrichment for detections from bottom-decile (lowest cell body DCV",
           "density) neurons; whiskers are neuron-level bootstrap 95% CIs.", rule_line,
           "Sorted by enrichment; the stats sidecar reports where the largest gap in the sorted",
           "enrichments falls relative to the cut.")) +
    theme_house() +
    theme(axis.text.y = suppressWarnings(element_text(colour = lab_col, face = lab_face,
                                                      hjust = 1, margin = margin(r = 2))),
          panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
          plot.title.position = "plot", plot.margin = margin(2, 4, 2, 2))
  # 1.6x the slot (the 0.625 contract). The _main asset is capped at h_main;
  # the draft gets the height its subtitle needs on top of that.
  w <- slot_in * 1.6
  name <- paste0("dcv_nonnp_test", suffix)
  save_panel(p, name, w = w, h = h_main + label_block_height(plot_label_text(p), w),
             fig = "figure_2", h_main = h_main)

  srt  <- tst$enrichment
  gaps <- diff(srt)
  i_g  <- which.max(gaps)
  fmt_set <- function(v) paste0("[", paste(sort(as.integer(v)), collapse = ", "), "]")
  write_stat_sidecar(
    file.path("figures", "figure_2", "links", name),
    # The page letter changes when panels move, so the asset name is the identifier and the letter a convenience.
    if (suffix == "") "The bottom-decile test per discovered class"
    else sprintf("dcv_nonnp_test%s, the %s counterpart of figure S16(b): the bottom-decile test per discovered class",
                 suffix, sub("^_", "", suffix)),
    c(sprintf("test CSV: %s (as written by O2 script figure5_class_metric_heatmap.py; never recomputed here)", test_csv),
      sprintf("display map: %s (O2 script figure5_class_display_map.py; printed numbers are display ids)", disp_csv),
      sprintf("K: %d", n_class),
      # internal ids, in exactly this form: figure5_enrichment_recipes.py and
      # figure5_peptide_metric_means.py parse this line
      sprintf("non_np classes: %s", fmt_set(tst$discovered_class[tst$non_np])),
      sprintf("released by ASB's override (rule said non-NP; diamonds): internal %s, display %s%s",
              fmt_set(tst$discovered_class[tst$overridden]), fmt_set(tst$display_id[tst$overridden]),
              if (any(tst$overridden) && "asb_override_note" %in% names(tst)) paste0(" -- ", tst$asb_override_note[tst$overridden][1]) else ""),
      sprintf("display ids of the non-NP classes: %s", fmt_set(tst$display_id[tst$non_np])),
      if (rule == "calibrated")
        sprintf("rule: calibrated -- boot CI wholly > review-calibrated floor %.4f, review-vetoed classes excluded", floor_v)
      else
        "rule: ci -- boot CI wholly > 1 AND p_bonf < 0.01",
      sprintf("floor: %.4f", floor_v),
      sprintf("review_vetoed (internal ids): %s", fmt_set(tst$discovered_class[tst$vetoed])),
      sprintf("enrichment range: %.3f - %.3f", min(srt), max(srt)),
      sprintf("largest gap between adjacent sorted enrichments: %.3f (between %.3f and %.3f)",
              gaps[i_g], srt[i_g], srt[i_g + 1]),
      sprintf("cut relative to that gap: floor %.3f %s the largest gap", floor_v,
              if (floor_v > srt[i_g] && floor_v < srt[i_g + 1]) "falls INSIDE" else "falls OUTSIDE")),
    table = tst %>% dplyr::transmute(display_id, class_id = discovered_class, enrichment = round(enrichment, 3),
                                   boot_lo = round(boot_lo, 3), boot_hi = round(boot_hi, 3),
                                   non_np, review_cleared = vetoed))
  invisible(p)
}
