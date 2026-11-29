########################################################################
#### Supp-4: which muscles express which neuropeptide receptors       ####
########################################################################
# ASB (2026-08-11, single-cell package item d): "the fly cell atlas shows muscle through
# different body parts. This can be used alongside our figure 2 analysis on motor neurons
# that identifies proctolin as a main factor. Which muscles and where do we see
# neuropeptide receptor genes? Where is the proctolin receptor highly expressed?"
#
# Data: data/single_cell/fca_muscle_npr_expression.csv -- per muscle annotation (GSE218661
# body + head atlases, afca_annotation containing "muscle"), mean log-normalised expression
# and detection fraction for 39 neuropeptide receptor genes. "leg muscle motor neuron" is
# a NEURON caught by the substring and is excluded.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_fca_muscle_npr.R")
#   build_fca_muscle_npr_panel()

suppressMessages({ library(dplyr); library(ggplot2); library(tidyr) })

FCA_MUSC <- "data/single_cell/fca_muscle_npr_expression.csv"

build_fca_muscle_npr_panel <- function() {
  if (!file.exists(FCA_MUSC)) {
    warning("panels_fca_muscle_npr: ", FCA_MUSC, " ABSENT -- panel SKIPPED."); return(invisible(NULL))
  }
  # Enrichment against the whole atlas is the PRIMARY encoding and raw
  # prevalence is retained as the printed number, so absolute levels stay visible. See
  # fca_add_enrichment() for why prevalence alone is not the right measure.
  d <- readr::read_csv(FCA_MUSC, show_col_types = FALSE) %>%
    dplyr::filter(annotation != "leg muscle motor neuron") %>%
    fca_add_enrichment() %>%
    # trim = TRUE: format() pads a vector to one width, which printed "n=   34" on the page
    # (aesthetic review 2026-10-09).
    # n moved to a right-hand column (house style 2026-10-21; the aesthetic review measured these labels at 40%
    # of the page width); the label keeps population and atlas, which together are unique.
    dplyr::mutate(muscle = sprintf("%s (%s)", annotation, tissue))
  stopifnot(!any(duplicated(d[, c("muscle", "gene")])))

  # PROC-R LEADS BOTH AXES (ASB, 2026-08-28: "figure_S19a should start with Proc-R as the first
  # item on the X axis, and rows should be ordered by their expression of ProcR").
  #
  # This panel exists to answer ONE question -- where the proctolin receptor is -- and it was
  # ordered for a different one: receptors by their maximum prevalence anywhere, muscles by ward
  # clustering of the whole receptor profile. Both are defensible orderings of a receptor survey
  # and neither puts the reader's eye where the claim is. Proc-R now leads the x axis and the
  # rows descend by Proc-R prevalence, so the panel reads top-left first and the gradient down
  # the outlined column IS the result.
  #
  # The rest of the orderings are UNCHANGED beneath the lead: remaining receptors keep their
  # max-prevalence order, so the only thing that moved is Proc-R to the front. The ward
  # clustering is dropped for the rows, and that is a real loss -- it grouped muscles with
  # similar whole-profile receptor use -- so it is stated here rather than quietly removed.
  if (!"Proc-R" %in% d$gene)
    stop("panels_fca_muscle_npr: Proc-R is not in the data, so the axis cannot lead with it. ",
         "Genes present: ", paste(sort(unique(as.character(d$gene))), collapse = ", "))
  g_rest <- d %>% dplyr::filter(gene != "Proc-R") %>% dplyr::group_by(gene) %>%
    dplyr::summarise(m = max(frac_pos), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(m)) %>% dplyr::pull(gene)
  g_ord <- c("Proc-R", as.character(g_rest))
  m_ord <- d %>% dplyr::filter(gene == "Proc-R") %>%
    dplyr::arrange(frac_pos) %>% dplyr::pull(muscle)   # ascending: ggplot draws y bottom-up,
                                                       # so the most Proc-R-positive muscle ends
                                                       # up at the TOP of the panel
  d <- d %>% dplyr::mutate(gene = factor(gene, levels = g_ord),
                           muscle = factor(muscle, levels = m_ord))

  procr <- d %>% dplyr::filter(gene == "Proc-R") %>% dplyr::arrange(dplyr::desc(frac_pos))
  message("Proc-R by muscle (frac positive): ",
          paste(sprintf("%s %.0f%%", procr$annotation, 100 * procr$frac_pos), collapse = "; "))

  # HOUSE STYLE (2026-10-21): tiles from house_heatmap() (dense 5 pt names, values in cells at 5 pt); the builder
  # adds the Proc-R frame, the n column and the house diverging ramp.
  .hx_fold_lab <- function(b) ifelse(b == 0, "1\u00d7", ifelse(b < 0, paste0("1/", signif(2^-b, 2), "\u00d7"),
                                                                  paste0(signif(2^b, 2), "\u00d7")))
  bb <- .fca_bar_breaks(d$log2_enrichment)$brk
  ncell <- dplyr::distinct(d, muscle, n_cells)
  ng <- nlevels(d$gene); nm <- nlevels(d$muscle)
  p <- house_heatmap(d, gene, muscle, log2_enrichment, scale = "none", cells = FALSE, dense = TRUE,
                     tile_border = "white") +
    # Proc-R framed as ONE thin rectangle around its column, outside the tiles' white gaps, so the stroke never
    # touches the in-cell numbers (the 0.8 pt per-tile frame did)
    annotate("rect", xmin = 0.47, xmax = 1.53, ymin = 0.47, ymax = nm + 0.53, fill = NA,
             colour = house_col("ink"), linewidth = 0.4) +
    # grey20, not grey95: the fill is white at 1x, and pale text on it was invisible.
    house_text(aes(label = ifelse(frac_pos >= 0.10, sprintf("%.0f", 100 * frac_pos), "")),
               pt = HOUSE_PT$dense, colour = "black") +
    # NO "n cells" COLUMN (no n on panels); the cell counts are in the stats sidecar table (n_cells).
    # THE PRINTED PREVALENCE STAYS in the cells where it is >= 10%: 304 cells is too many to print all, and dropping them
    # loses the second measurement the subtitle argues the panel needs; the >= 10% rule is stated in the legend.
    # Diverging and centred on zero, because the quantity is a RATIO and 1x (log2 = 0) is its
    # meaningful midpoint. The house magma scale is for DCV density, which has no such centre.
    # NA (no gene in the atlas at all) draws grey, never as the bottom of the scale.
    # THE HOUSE DIVERGING RAMP, one blue-white-red paper-wide.
    scale_fill_paper_div(midpoint = 0, na.value = "grey85",
                         # THREE breaks on a sized bar. Five labels under the default-width bar printed as

                         # "0.25x1x4x16x" (aesthetic review, 2026-08-28, criterion 5).

                         # BREAKS INSIDE THE DATA RANGE. A break outside the fill's own limits is
                         # dropped in silence: `64x` was labelled but the data never reach 64x, so
                         # the bar rendered with two labels crowded at its left end and nothing at
                         # the right. Computed from the values actually drawn, symmetric about 1x
                         # so the two directions read on the same footing.
                         # fold ticks with a true x sign and a fraction below 1x (1/16x, not 0.062x)
                         # fmt_fold ticks (0.062x, 1x, 16x) and the house 0.6 in bar (style spec 2026-11-09)
                         # 0.9 in, not the house 0.6: at 0.6 the three fold ticks ran together (tried 2026-11-09)
                         breaks = bb, labels = fmt_fold(2^bb, digits = 1),
                         guide = guide_house_bar(width_in = 0.9),
                         name = "enrichment vs whole atlas") +
    # GRAY TILES GET A KEY ENTRY (aesthetic review 2026-11-04): na.value draws them, and a colorbar cannot show NA,
    # so an invisible point carries a one-entry legend whose swatch is that gray.
    geom_point(data = d[1, ], aes(x = gene, y = muscle, shape = "not defined"), inherit.aes = FALSE,
               alpha = 0, show.legend = TRUE) +
    scale_shape_manual(values = c(`not defined` = 22), name = NULL,
                       guide = guide_legend(order = 2, override.aes = list(alpha = 1, fill = "grey85",
                                                                           colour = NA, size = 3))) +
    labs(title = "Neuropeptide receptors across the fly's muscles, and where Proc-R is",
         subtitle = paste(
           "Fly Cell Atlas (GSE218661, body + head). Color is how much more often a muscle",
           "population detects a receptor than the whole atlas does; the PRINTED NUMBER is the",
           "raw percentage of that population's cells (shown where >= 10%). Both are given",
           "because neither is sufficient alone: prevalence on its own is dominated by how",
           "detectable a transcript is, which varies by orders of magnitude between genes, and",
           "enrichment on its own hides whether a 20-fold ratio sits at 40% or at 0.4%. The",
           "background is taken from the SAME atlas object as the population, since the body",
           "and head files differ in composition and depth. Muscles ordered by Proc-R prevalence;",
           "other receptors follow Proc-R by their maximum prevalence. Proc-R (outlined) is the",
           "receptor for proctolin, the peptide the connectome's motor-neuron analysis singles",
           "out; 'skeletal muscle of head' covers the antennal and other head muscles.",
           "Gray tiles: the gene has no whole-atlas background in that file, so no",
           "enrichment is defined."),
         x = NULL, y = NULL) +
    # GENE SYMBOLS ITALIC. Proc-R is marked by its FRAME alone (a bold label too would be a second channel for one
    # emphasis); the legend names the frame.
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
          plot.margin = margin(.pu(8), 4, 4, 4), legend.justification = "right")

  save_panel(p, "fca_muscle_npr_expression_singlecell", w = (PAGE_W - 8 / 72) / 0.625, h = 4.201,   # less the 8 pt tag gutter (lead 2026-10-21; was 10.96)
             # 2.55: the height a rotated gene-label block needs, with 8 rows at ~0.15 in saved
             # each (cells still hold their numbers); the rest of the page goes to (f), which has
             # 35x the data, and keeps the page within budget.
             fig = "figure_1", h_main = 2.55)
  write_stat_sidecar("figures/figure_1/links/fca_muscle_npr_expression_singlecell",
    "NP receptor detection fraction per FCA muscle population",
    c("GSE218661 body + head, afca_annotation ~ muscle; 39 receptors.",
      "Proc-R ranking (frac positive):",
      sprintf("  %-45s %5.1f%%  (mean expr %.2f, n=%s)", procr$annotation,
              100 * procr$frac_pos, procr$mean_expr, format(procr$n_cells, big.mark = ","))),
    table = d %>% dplyr::select(annotation, tissue, gene, mean_expr, frac_pos, n_cells) %>%
      dplyr::mutate(dplyr::across(c(mean_expr, frac_pos), ~signif(., 3))))
  invisible(d)
}
