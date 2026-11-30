# ---- S3(f): how many cargo + machinery genes a single cell detects, per arm --------------------
#
#
# What it shows. The probability mass function of the pooled count (neuropeptide precursors plus
# processing machinery) detected in one cell, at a common sequencing depth of 2,817 UMI, for ten
# arms: five Drosophila (embryo, larva, pupal optic, adult central brain, adult nerve cord) and
# five other arthropods. Fly arms solid, other species dashed.
#
# The confound is declared on the panel, because it is the whole difficulty of the comparison: each
# arm's gene pool is whatever its annotation names, and the pools differ several-fold -- 57-58 genes
# for the fly arms, 17-23 for ant, bee and mosquito, 76 for spider. A cell cannot detect a gene its
# annotation does not carry, so an arm with a smaller pool is capped lower before any biology.
# data/derived/single_cell/peptide_diversity.csv carries the repertoire-matched version, which shows that
# most of the apparent species difference is pool size rather than biology.
#
# No legend block: ten entries naming arm, gene pool and n would take more height than the plot at
# panel width; the arms are named in a coloured column (below) and the pool sizes go in the sidecar.

PMF_RV <- "data/derived/single_cell/pooled_pmf.csv"

PMF_SHORT <- c(
  "fly embryo (Seroka)"          = "embryo",
  "fly larva (Cocanougher)"      = "larva",
  "fly optic, pupal (Kurm.)"     = "optic",
  "fly central brain (Allen 26)" = "central brain",
  "fly nerve cord (Cachero)"     = "nerve cord",
  "ant brain (Li)"               = "ant",
  "honeybee brain (Li)"          = "honeybee",   # named as in S4(g)
  "mosquito brain (t010)"        = "mosquito brain",
  "mosquito cord (t011)"         = "mosquito cord",
  "spider brain (Jin)"           = "spider")

build_pooled_pmf <- function(slot_in = 6.85, h_main = 2.1) {
  d <- read.csv(PMF_RV, stringsAsFactors = FALSE)
  stopifnot(nrow(d) == 210, all(c("arm", "group", "k", "pmf", "median") %in% names(d)))
  d$short <- unname(PMF_SHORT[d$arm])
  stopifnot(!any(is.na(d$short)))
  d$pct <- 100 * d$pmf
  d$kind <- factor(ifelse(d$group == "fly", "Drosophila", "other arthropod"),
                   levels = c("Drosophila", "other arthropod"))
  # order the arms by their own median so the legend-free labels read in a sensible sequence
  med <- unique(d[, c("short", "median")])
  d$short <- factor(d$short, levels = med$short[order(med$median)])
  # Clipped at k = 17 and declared, rather than left as a silent ggplot drop. The pooled count runs
  # to 20 in the table; drawing to 20 spends a fifth of the axis on near-empty tail. The mass beyond 17 is
  # 0.304% of cells for the spider (the only arm with a real tail there), 0.002% for the fly central brain
  # and exactly zero for the other eight. Filtering here keeps ggplot from reporting it as 30 removed rows.
  d <- d[d$k <= 17, ]
  lab <- do.call(rbind, lapply(split(d, d$short), function(x) x[which.max(x$pct), ]))
  # Palette keys where the arm has one: the four other arthropods take their species keys (the same keys
  # S5(j) uses) and their S4(g) colours. The five fly arms take greys, darkest for the adult central brain, so no
  # fly line shares a hue with a species line; fly greys no paler than grey55, and the mosquito cord a darker
  # green, not a white tint, so every name is legible as text on white. Linetype still splits fly from other
  # arthropod.
  cols <- c(`central brain` = paper_col("near_black"), `nerve cord` = paper_col("dark_grey"),
            optic = paper_col("fly_range_tick"), larva = paper_col("reference_grey"), embryo = paper_col("fly_arm_embryo"),
            ant = paper_col("ant"), honeybee = paper_col("honeybee"),
            # the two mosquito arms differ in lightness; the cord is a
            # 55% tint of the same named colour, not a new hex
            `mosquito brain` = paper_col("mosquito"),
            `mosquito cord` = paper_col("mosquito_cord"),
            spider = paper_col("spider"))
  stopifnot(setequal(names(cols), levels(d$short)))
    # size 2.85 mm reaches the 5 pt floor at PANEL_SCALE.
    # Named in a coloured column, not at the peaks: five arms peak at k = 0-3, so peak labels
    # collide however they are repelled. The upper right is
    # empty beyond k = 9, so the arms are listed there in their own colours, two columns headed Drosophila (solid) and
    # other arthropod (dashed), each ordered by median. This replaces both the labels and the linetype key.
  ytop <- max(d$pct) * 1.22
  arms <- unique(d[, c("short", "kind", "median")])
  arms <- arms[order(arms$kind, arms$median), ]
  arms$x <- ifelse(arms$kind == "Drosophila", 9.5, 14.1)   # names right of their line swatches
  arms$y <- ytop - (ave(seq_len(nrow(arms)), arms$kind, FUN = seq_along)) * ytop * 0.085
  hdr <- data.frame(x = c(8.5, 13.1), y = ytop, lab = c("Drosophila", "other arthropod"),
                    face = c("italic", "plain"))
  ggplot2::ggplot(d, ggplot2::aes(k, pct, colour = short, linetype = kind)) +
    ggplot2::geom_line(linewidth = 0.4) +
    # other arthropods carry an open marker as well as the dashed line, so bee and the fly central brain (both
    # red-family hues in the palette) also differ in mark
    ggplot2::geom_point(ggplot2::aes(shape = kind), size = 0.7, fill = "white", stroke = 0.3) +
    ggplot2::geom_text(data = hdr, ggplot2::aes(x, y, label = lab, fontface = face), inherit.aes = FALSE,
                       hjust = 0, size = 2.85, colour = house_col("ink")) +
    # a short line swatch before each name, solid (Drosophila) or dashed (other arthropod), so the key shows both
    # channels
    ggplot2::geom_segment(data = arms, ggplot2::aes(x = x - 1.0, xend = x - 0.2, y = y, yend = y, colour = short,
                                                    linetype = kind), inherit.aes = FALSE, linewidth = 0.4,
                          show.legend = FALSE) +
    ggplot2::geom_text(data = arms, ggplot2::aes(x, y, label = short, colour = short), inherit.aes = FALSE,
                       hjust = 0, size = 2.85, show.legend = FALSE) +
    ggplot2::scale_shape_manual(values = c(Drosophila = 16, `other arthropod` = 21), guide = "none") +
    ggplot2::scale_y_continuous(limits = c(0, ytop * 1.04), expand = ggplot2::expansion(mult = c(0.02, 0))) +
    ggplot2::scale_colour_manual(values = cols, guide = "none") +
    ggplot2::scale_linetype_manual(values = c(Drosophila = "solid", `other arthropod` = "22"), guide = "none") +
    ggplot2::scale_x_continuous(breaks = seq(0, 20, 4), limits = c(0, 17.5)) +
    ggplot2::labs(x = "cargo and machinery genes per cell", y = "cells (%)") +
    theme_house()
}

pooled_pmf_sidecar <- function() {
  d <- read.csv(PMF_RV, stringsAsFactors = FALSE)
  m <- unique(d[, c("arm", "group", "pool_genes", "n_cells", "median")])
  m <- m[order(m$median), ]
  write_stat_sidecar(
    file.path("figures", "figure_1", "links", "pooled_pmf_singlecell"),
    "Pooled cargo and machinery detections per cell, ten arms at one depth",
    c("Every cell thinned to 2,817 UMI, the common depth reachable by all ten arms. The count is",
      "DISTINCT genes detected from the pooled set of neuropeptide precursors plus processing",
      "machinery, so it is a count of detections and not an expression level.",
      "",
      "THE GENE POOLS DIFFER SEVERAL-FOLD AND THAT CAPS THE COUNT BEFORE ANY BIOLOGY: 57-58 genes",
      "for the five fly arms, 17 (ant), 18 (bee), 22-23 (mosquito) and 76 (spider). A cell cannot",
      "detect a gene its annotation does not name. The repertoire-matched comparison, which",
      "subsamples every arm to a common pool, is in data/derived/single_cell/peptide_diversity.csv and shows that",
      "most of the apparent species difference is pool size -- the spider's median of 5 falls to",
      "1.83 at a 17-gene pool against the fly nerve cord's 0.00.",
      "",
      "SO THIS PANEL IS A DESCRIPTION OF WHAT EACH DATASET CONTAINS, not a species comparison. It is",
      "the fly arms' relation to each other that is interpretable without a pool correction, all",
      "five sharing a 57-58 gene pool: the adult central brain sits highest (median 5) and the",
      "embryo lowest (median 1), with larva, pupal optic and adult nerve cord between at 2.",
      "",
      "Modality differs too: ant, bee and mosquito are single-NUCLEUS, the rest whole-cell.",
      "",
      "THE PANEL IS CLIPPED AT k = 17 of the table's 20. Mass beyond it: 0.304% of cells for the",
      "spider, 0.002% for the fly central brain, exactly zero for the other eight arms.",
      ""),
    table = m)
  invisible(TRUE)
}

# ---- the saving producer -----------------------------------------------------------------------
#
# `build_pooled_pmf()` returns a ggplot; this function saves it with save_panel(), so the
# panel can be re-saved at a new width when it moves.
if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # local house helpers (.hx_w: gutter-net saved width)
build_pooled_pmf_panel <- function(slot_in = PAGE_W / 2, h_main = 2.08) {   # h_main 2.08 fits S4 with the keys of (g) below the plot
  p <- build_pooled_pmf(slot_in = slot_in, h_main = h_main) +
    patchwork::plot_annotation(
      title = "How many cargo and machinery genes one cell detects, per atlas",
      subtitle = paste("Pooled count of neuropeptide precursors plus processing machinery detected",
                       "per cell at a common 2,817 UMI depth, ten arms; Drosophila solid, other",
                       "arthropods dashed; fly arms in grays. Each arm's gene pool caps its count (57-58 fly, 17-23",
                       "ant, honeybee and mosquito, 76 spider), so this describes what each dataset",
                       "contains, not a species comparison."))
  w <- .hx_w(slot_in)
  save_panel(p, "pooled_pmf_singlecell", w = w, h = h_main + label_block_height(plot_label_text(p), w),
             fig = "figure_1", h_main = h_main)
  pooled_pmf_sidecar()
  invisible(p)
}
