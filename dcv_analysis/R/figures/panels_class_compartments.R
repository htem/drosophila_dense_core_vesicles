## Are the FAFB whole-cell DCV classes enriched in particular compartments? (figure 2 / S8 panel)
## Heatmap of log2 observed/expected detections per DCV class x compartment feature (soma, primary
## neurite, linker, dendrite, axon, near own presynapse, far from own postsynapse), NP classes only, each
## scored against NP-DCVs in the same neurons. The producer also writes the non-NP classes and two pooled
## rows scored against every detection; this panel drops them (a pooled NP row against an NP-only
## baseline is 1x by construction). The expectation is class-blind and built within each neuron, so a
## class common in axon-heavy neurons is not called axonal for that. Dot = same sign in >= CC_REPRO of neurons.
## Draws only; compute is O2 script figure5cell_class_compartments.py --score-by-group, which writes
## data/derived/dcv_appearance/cell_class_compartments_bygroup.{csv,json}.
## Output: figures/<fig>/links/<stub>.* and stats sidecar.
##   source("R/startup/load_light.R"); source("R/figures/panels_class_compartments.R")
##   build_figure6_cell_compartments()

suppressMessages({ library(dplyr); library(ggplot2); library(readr) })

CC_JSON  <- "data/derived/dcv_appearance/cell_class_compartments.json"
CC_BYGROUP      <- "data/derived/dcv_appearance/cell_class_compartments_bygroup.csv"
CC_BYGROUP_JSON <- "data/derived/dcv_appearance/cell_class_compartments_bygroup.json"
CC_DISP  <- "data/derived/dcv_appearance/np_metric_classes_fafbcellcore3.csv"   # class_id, display_id, call_final: the 30-class fit
CC_FEATS <- c(soma = "cell\nbody", primary_neurite = "primary\nneurite", linker = "linker", dendrite = "dendrite",
              axon = "axon", near_presynapse = "near own\npresynapse", far_from_postsynapse = "far from own\npostsynapse")
CC_LIM   <- 1                 # log2 O/E squished at +-1 (2-fold); the sidecar carries the raw values
CC_REPRO <- 0.6               # a cell is "reproduced within neurons" if >= 60% of neurons agree in sign

# stub/fig let another figure carry its own copy without overwriting the S8 asset.
# placement = TRUE is the Figure S11 copy, the PLACEMENT-CLASS panel by decision (ASB, December 2026): there "NP-DCV" has
# one meaning, the triage network's per-DCV call, and this table is not made from it. A DCV's class here is its appearance
# class, so the title, subtitle and sidecar say "placement classes" and "DCVs", never NP-DCV, for class membership
# (python/checks/check_npdcv_sidecars.py enforces it).
build_figure6_cell_compartments <- function(slot_in = 3.3, h_main = 5.2,
                                            stub = "class_compartments_fafbcell", fig = "figure_2", placement = FALSE) {
  for (f in c(CC_BYGROUP, CC_BYGROUP_JSON, CC_DISP)) if (!file.exists(f))
    stop(f, " is ABSENT -- run O2 script figure5cell_class_compartments.py --score-by-group (or figure5_class_display_map.py) first.")
  t <- readr::read_csv(CC_BYGROUP, show_col_types = FALSE, col_types = readr::cols(discovered_class = "c"))
  j <- jsonlite::fromJSON(CC_BYGROUP_JSON)
  # Efferent rule: the producer drops flow == "efferent" neurons from the near-own-presynapse column only (their axons
  # leave the dataset); the JSON carries the count; a table without that record predates the rule.
  if (is.null(j$efferent_rule))
    stop(CC_BYGROUP_JSON, " has no efferent_rule record -- scored before the efferent rule; re-run --score-by-group on O2")
  source("R/startup/presyn_flow_rule.R")
  er <- j$efferent_rule
  cc_eff <- data.frame(dataset = "fafb", n_neurons = er$n_neurons, n_types = er$n_types,
                       types = paste(unlist(er$types), collapse = ", "))
  disp <- readr::read_csv(CC_DISP, show_col_types = FALSE, col_types = readr::cols(class_id = "c", display_id = "i")) %>%
    transmute(class_id, display_id, non_np = call_final == "non-NP")
  tc <- t %>% filter(level == "class")
  if (!setequal(unique(tc$discovered_class), disp$class_id))
    stop("class ids in ", CC_BYGROUP, " and ", CC_DISP, " differ -- different vintages")
  # the NP/non-NP split must match the page's own non-NP call
  chk <- tc %>% distinct(discovered_class, group) %>% inner_join(disp, by = c("discovered_class" = "class_id"))
  if (any(chk$non_np != (chk$group == "non_np"))) stop("non-NP verdicts in ", CC_BYGROUP, " disagree with ", CC_DISP)
  for (k in c("diverging_low", "diverging_high", "highlight"))
    if (!k %in% names(paper.cols)) stop("palette key '", k, "' missing from settings/paper_colours.csv")

  # NP classes only, each against NP-DCVs in the same neurons
  n_drop <- sum(t$level != "class" | t$group != "np")
  t <- t %>% filter(level == "class", group == "np")
  if (!nrow(t)) stop("no NP class rows in ", CC_BYGROUP)
  message(sprintf("build_figure6_cell_compartments: dropped %d non-NP and pooled rows of %s; drawing %d NP classes",
                  n_drop, CC_BYGROUP, length(unique(t$discovered_class))))
  t <- t %>% left_join(disp, by = c("discovered_class" = "class_id"))
  t <- t %>%
    mutate(lab = as.character(display_id),
           feature = factor(feature, levels = names(CC_FEATS), labels = unname(CC_FEATS)),
           repro = (log2_oe > 0 & share_neurons_above_base >= CC_REPRO) |
                   (log2_oe < 0 & share_neurons_above_base <= 1 - CC_REPRO),
           lr_agree = sign(log2_oe_left) == sign(log2_oe_right))
  lr_r <- with(t %>% filter(!is.na(log2_oe_left), !is.na(log2_oe_right)), cor(log2_oe_left, log2_oe_right))
  # classes by their soma effect
  ord <- t %>% filter(feature == CC_FEATS[["soma"]]) %>% arrange(desc(log2_oe)) %>% pull(lab)
  t$lab <- factor(t$lab, levels = rev(ord))

  p <- ggplot(t, aes(x = feature, y = lab, fill = log2_oe)) +
    geom_tile(colour = "white", linewidth = 0.3) +
    geom_point(data = t %>% filter(repro), shape = 16, size = 0.7, colour = "black", show.legend = FALSE) +
    scale_fill_gradient2(low = house_col("div_low"), mid = house_col("div_mid"),   # the house diverging ramp
                         high = house_col("div_high"), midpoint = 0,
                         limits = c(-CC_LIM, CC_LIM), oob = scales::squish,
                         breaks = c(-1, 0, 1), labels = c("\u2264 0.5\u00d7", "1\u00d7", "\u2265 2\u00d7"),
                         name = "observed / expected",
                         # true symbols, and the house colourbar (short, horizontal, title to its left) in place of a
                         # bar the width of the heatmap
                         guide = guide_colourbar(title.position = "left", title.vjust = 0.8, barwidth = grid::unit(0.75 / 0.625, "in"),
                                                 barheight = grid::unit(4 / 0.625, "pt"))) +
    scale_x_discrete(position = "top") +
    labs(x = NULL, y = "placement class",
         title = if (placement) "Where in the neuron each placement class of DCVs sits" else "Where in the neuron the placement classes of NP-DCVs sit",
         subtitle = sprintf(paste(
           if (placement) "FAFB whole-cell DCVs of the placement classes (%s in the %d classes, in %s neurons with a compartment-labeled skeleton"
           else "FAFB whole-cell NP-DCVs (%s in the %d NP classes, in %s neurons with a compartment-labeled skeleton",
           "and >= %d detections), each assigned to its neuron's cell body box or nearest skeleton node, and scored",
           "for distance along the arbor to the neuron's own synapses. Color: log2 observed / expected, squished",
           if (placement) "at 2-fold; each class against the class-blind share of these DCVs in the same neurons, so the"
           else "at 2-fold; each class against the class-blind share of NP-DCVs in the same neurons, so the",
           if (placement) "expectation is built WITHIN neurons and detections of the other classes do not enter it. Near presynapse: within"
           else "expectation is built WITHIN neurons and non-NP detections do not enter it. Near presynapse: within",
           "1 \u00b5m of an own presynapse, efferent neurons excluded (%s; their axons leave the volume); far from",
           "postsynapse: further than that neuron's median. Dot: the same",
           "sign in >= %.0f%% of neurons carrying the class. Left and right hemispheres agree, r = %.3f over every",
           "class x compartment."),
           format(j$n_detections_np, big.mark = ","), j$n_classes_np, format(j$n_neurons, big.mark = ","),
           j$min_detections_per_neuron, format(er$n_neurons, big.mark = ","), 100 * CC_REPRO, lr_r)) +
    theme_paper() +
    # text at the theme_paper() base, matching neighbouring panels;
    # strips plain like (a) and (e) on the same page
    theme(axis.text.x.top = element_text(angle = 90, hjust = 0, vjust = 0.5, lineheight = 0.85),
          axis.line = element_blank(), axis.ticks = element_blank(), panel.grid.major = element_blank(),
          legend.position = "bottom", legend.justification = "left")
  w <- slot_in * 1.6
  save_panel(p, stub, w = w, h = h_main + label_block_height(plot_label_text(p), w),
             fig = fig, h_main = h_main)

  s <- t %>% arrange(lab, feature)
  write_stat_sidecar(file.path("figures", fig, "links", stub),
    title = if (placement) "FAFB whole-cell DCVs of the placement classes, by compartment" else "FAFB whole-cell NP-DCV classes by compartment (NP classes only)",
    lines = c(if (placement) paste0(
                "Class membership: this is the placement-class panel by decision (ASB, December 2026). A DCV's class is its appearance class (",
                CC_DISP, "); the classes drawn are the placement classes, i.e. the appearance classes left when those enriched in ",
                "DCV-poor neurons are set aside. Class membership is NOT the per-DCV triage call that defines NP-DCV on the other panels ",
                "of the page (settings/np_dcv_source.csv), and O2 script npdcv/run_all.sh does not remake this table."),
              sprintf(if (placement) "neurons: %s; DCVs: %s in %d placement classes (the classes enriched in DCV-poor neurons and the pooled rows of the producer table not drawn); min detections per neuron: %d"
                      else "neurons: %s; NP-DCVs: %s in %d placement classes (the classes enriched in DCV-poor neurons and the pooled rows of the producer table not drawn); min detections per neuron: %d",
                      format(j$n_neurons, big.mark = ","), format(j$n_detections_np, big.mark = ","), j$n_classes_np,
                      j$min_detections_per_neuron),
              if (placement) "expectation: each placement class against the class-blind share of the placement-class DCVs in the same neurons"
              else "expectation: each NP class against the class-blind share of NP-DCVs in the same neurons",
              sprintf(if (placement) "left vs right log2 O/E, Pearson over every drawn class x feature: %.4f"
                      else "left vs right log2 O/E, Pearson over every drawn NP class x feature: %.4f", lr_r),
              paste("definitions and registration: see", CC_JSON, "(the all-vesicle scoring of the same parts)"),
              sprintf("cells reproduced within neurons (dot, >= %.0f%% same sign): %d of %d; L/R same sign: %d of %d",
                      100 * CC_REPRO, sum(t$repro), nrow(t), sum(t$lr_agree, na.rm = TRUE), nrow(t)),
              sprintf(paste("near own presynapse column only: %s of the %s neurons with an own presynapse are efferent and excluded",
                            "(%s detections); every other column keeps them"),
                      format(er$n_neurons, big.mark = ","), format(er$n_neurons_in_cohort, big.mark = ","),
                      format(er$n_detections_excluded, big.mark = ",")),
              presyn_rule_line(cc_eff),
              paste0("producer: O2 script figure5cell_class_compartments.py --score-by-group; classes as display ids, ",
                     if (placement) "class table " else "calls from ", CC_DISP)),
    table = s %>% transmute(class = as.character(lab), internal = discovered_class, feature = gsub("\n", " ", as.character(feature)),
                            observed, expected = round(expected, 1), log2_oe = round(log2_oe, 3),
                            log2_oe_left = round(log2_oe_left, 3), log2_oe_right = round(log2_oe_right, 3),
                            share_neurons_above_base = round(share_neurons_above_base, 3), n_neurons_ge20))
  invisible(p)
}
