# ==== Figure 7d: the MIP peptide example, gain lowered and raised, both readouts (sNPF dropped 2026-10-16) ====
# Replaces panels_f7al_rerank.R (2026-10-13), whose receptor-map builders no page draws any more.
# Producer: python/influence/al_neuromod_example_gain.py. Odour-category labels as in the rest of Figure 7.

.F6AL_RERANK_CATS <- data.frame(
  category = c("fruity_volatile", "decaying_fruit_volatile", "yeasty_volatile",
               "alcoholic_fermentation_volatile", "plant_matter_volatile", "aversive_volatile",
               "pheromone_volatile", "animal_matter_volatile", "carbon_dioxide_volatile",
               "hygro/thermo", "unlabelled"),
  # channel names as Figure 7e prints them (aesthetic review 2026-10-21: d said "CO2" and "fermentation"); the
  # hygro- and thermosensory channels stay pooled here, which the label says
  label    = c("fruity", "decaying fruit", "yeasty", "alcoholic fermentation", "plant matter", "aversive",
               "pheromone", "animal matter", "carbon dioxide", "hygro/thermo (pooled)", "unlabeled"),   # display label, US (the category key above stays as the data spells it)
  key      = c("fruity_volatile", "decaying_fruit_volatile", "yeasty_volatile",
               "alcoholic_fermentation_volatile", "plant_matter_volatile", "aversive_volatile",
               "pheromone_volatile", "animal_matter_volatile", "carbon_dioxide_volatile",
               "mid_grey", "pale_grey"),
  stringsAsFactors = FALSE)

# ---- (d): the two peptide examples treated like every other modulator ---------------------------
# ASB: "we might be being too detailed to include receptor expression in the model. If we just treat it
# like our other analyses, and apply both a positive and negative gain for each of our two examples, what
# do we see?" and "For d, we also want to separate the effect on LH and KCs. So that now 2 x 2 x 2."
# Gain /1.34 and x1.34 on every direct partner of the MIP exemplar (lLN2P_b) and of the 14 sNPF
# receptor-neuron types taken as one source; median rank change of each odour category's channels at the
# lateral horn and the Kenyon cells. Table: data/derived/al_neuromod_example_gain_unsigned_sil_category.csv
# (python/influence/al_neuromod_example_gain.py).
F6AL_EXAMPLE_RV <- "data/derived/al_neuromod_example_gain_unsigned_sil_category.csv"
.f7al_example <- function(arm = "lLN2P_b") {
  d <- utils::read.csv(F6AL_EXAMPLE_RV, stringsAsFactors = FALSE)
  cats <- .F6AL_RERANK_CATS
  d$cat <- cats$label[match(d$category, cats$category)]
  d <- d[!is.na(d$cat), ]
  # ONE EXAMPLE PER PANEL (ASB: "we can drop the sNPF example from d, which opens space to
  # widen e"). Main (d) draws MIP; the sNPF example is on S22, because the Results still argue from it.
  # Rows are ordered on MIP for both, so the two panels read row for row.
  ref <- d[d$arm == "lLN2P_b" & d$direction == "down" & d$readout == "lateral horn", ]
  d <- d[d$arm == arm, ]
  # peptide in FlyBase case via np_symbol(), as (h) writes "DNg30 (Mip)" (aesthetic review 2026-11-04: d said "MIP")
  ex_lv <- c(sprintf("%s (lLN2P_b)", np_symbol("MIP")), sprintf("%s (sNPF ORNs)", np_symbol("sNPF")))
  d$example <- factor(ifelse(d$arm == "lLN2P_b", ex_lv[1], ex_lv[2]), levels = ex_lv)
  d$col <- factor(paste0(ifelse(d$direction == "down", "\u00f71.34", "\u00d71.34"), "\n",
                         ifelse(d$readout == "lateral horn", "LH", "KC")),
                  levels = c("\u00f71.34\nLH", "\u00f71.34\nKC", "\u00d71.34\nLH", "\u00d71.34\nKC"))
  # rows ordered by MIP's sated direction at the lateral horn, so food categories gather at one end
  d$cat <- factor(d$cat, levels = ref$cat[order(ref$median_delta_rank)])
  d
}
build_f7al_example <- function(slot_in = F6AL_PAGE * 4 / 12, arm = "lLN2P_b") {
  # ONE COLOUR SCALE FOR BOTH EXAMPLES (main 6d, S22f), so a cell reads the same on either page
  d <- .f7al_example(arm)
  lim <- max(abs(c(.f7al_example("lLN2P_b")$median_delta_rank, .f7al_example("sNPF_orns")$median_delta_rank)), na.rm = TRUE)
  # HOUSE STYLE: tiles from house_heatmap() (6 pt names: 11 rows, not dense), house diverging ramp with
  # the house colourbar; values are not printed (the panel reads as a pattern, and the table is the sidecar's).
  # row names at the dense 5 pt, the size (e) beside it uses for the same odor categories
  house_heatmap(d, col, cat, median_delta_rank, scale = "none", cells = FALSE, dense = TRUE) +
    ggplot2::facet_grid(. ~ example) +
    # house colour bar: title LEFT of the bar on one line; "of 61 channels" is in the legend (review 2026-11-09)
    scale_fill_paper_div(limits = c(-lim, lim), name = "rank change", labels = house_minus,   # house diverging ramp
                         guide = guide_house_bar()) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 0, hjust = 0.5, vjust = 1, lineheight = 0.85),
                   strip.text = ggplot2::element_text(hjust = 0.5, face = "plain"),   # plain (ASB 2026-11-12: no bold titles on plots)
                   legend.title.position = "left", panel.spacing.x = grid::unit(0.06, "in"))
}
f7al_example_sidecar <- function() {
  d <- rbind(.f7al_example("lLN2P_b"), .f7al_example("sNPF_orns"))
  top <- do.call(rbind, lapply(split(d, list(d$example, d$col), drop = TRUE), function(g)
    data.frame(example = g$example[1], col = gsub("\n", " ", g$col[1]),
               up = paste(head(as.character(g$cat[order(-g$median_delta_rank)]), 2), collapse = ", "),
               down = paste(head(as.character(g$cat[order(g$median_delta_rank)]), 2), collapse = ", "))))
  write_stat_sidecar(file.path("figures", "figure_7", "links", "f7al_example"),
    "Figure 7d (MIP) and S20e (sNPF): the two examples, gain on all partners, both directions, both readouts", c(
    "Median rank change (of 61 channels; + = moves up) per odour category. Gain /1.34 and x1.34 on every direct",
    "partner of lLN2P_b (MIP; 2,144 neurons; Figure 7d) and of the 14 sNPF ORN types as one source (425; Figure S20e, asset f7al_example_snpf). Unsigned,",
    "silenced, pin 0.852; gated per channel operator. Table: data/derived/al_neuromod_example_gain_unsigned_sil_category.csv.",
    sprintf("  %-18s %-10s up: %-34s down: %s", top$example, top$col, top$up, top$down)))
}
