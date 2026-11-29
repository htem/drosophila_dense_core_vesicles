########################################################################
#### Supp-4: sensory neurons by body part and their peptide potential ####
########################################################################
# ASB (2026-08-11, single-cell package item c): "use the fly cell atlas data to identify
# sensory neurons in different body parts, and their potential peptide expression ...
# pairs with panel g in figure 2" (the DCV-rich sensory types are gustatory/enteric).
#
# Data: data/single_cell/fca_sensory_np_expression.csv -- GSE218661 body + head,
# afca_annotation matching sensory patterns, per population: NP census genes, the
# machinery panel, and sensory identity markers (Orco/Ir/Gr/ppk/nan/nompC/...).
# Aminergic marker rows (SENS_AMIN) appended by python/single_cell/fca_sensory_aminergic.py.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_fca_sensory_np.R")
#   build_fca_sensory_np_panel()

suppressMessages({ library(dplyr); library(ggplot2); library(tidyr) })

FCA_SENS <- "data/single_cell/fca_sensory_np_expression.csv"
SENS_MACH <- c("amon", "svr", "Phm", "Pal2", "Cadps", "Fur1", "Fur2")
SENS_MARK <- c("ppk", "nan", "iav", "nompC", "Piezo", "Orco", "Ir25a", "Ir76b",
               "Gr64f", "Gr66a", "ninaE")
# Aminergic markers as their own faceted block -- synthesis enzymes
# (Trh 5-HT, Tbh/Tdc2 OA/TA, ple DA), the shared vesicular transporter (Vmat) and the
# reuptake transporters (SerT, DAT). Rows come from python/single_cell/fca_sensory_aminergic.py,
# which extends the cache measured on the SAME cell sets (n_cells verified exactly).
SENS_AMIN <- c("Vmat", "Trh", "Tbh", "Tdc2", "ple", "SerT", "DAT")
# Spab is Spatzle-family (a Toll-pathway ligand relative), not a
# neuropeptide by the project's census, so it must not sit among the peptide rows. The
# atlas symbol is lowercase "spab"; both spellings are excluded in case the cache is
# ever regenerated with FlyBase casing.
SENS_NOT_NP <- c("spab", "Spab")

build_fca_sensory_np_panel <- function(top_np = 18) {
  if (!file.exists(FCA_SENS)) {
    warning("panels_fca_sensory_np: ", FCA_SENS, " ABSENT -- panel SKIPPED."); return(invisible(NULL))
  }
  # Enrichment against the whole atlas is the PRIMARY encoding, raw
  # prevalence retained as the printed number. See fca_add_enrichment().
  d <- readr::read_csv(FCA_SENS, show_col_types = FALSE) %>%
    fca_add_enrichment() %>%
    # trim = TRUE: format() pads a vector to one width, which printed "n= 2,483" and "n=  701"
    # on the page (aesthetic review 2026-10-09; the muscle panel had the same defect).
    # n moved to a right-hand column (house style 2026-10-21, as S20c); population + atlas stay unique.
    dplyr::mutate(pop = sprintf("%s (%s)", annotation, tissue))
  stopifnot(!any(duplicated(d[, c("pop", "gene")])))

  np <- d %>% dplyr::filter(!gene %in% c(SENS_MACH, SENS_MARK, SENS_AMIN, SENS_NOT_NP))
  keep_np <- np %>% dplyr::group_by(gene) %>%
    dplyr::summarise(m = max(frac_pos), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(m)) %>% dplyr::slice_head(n = top_np) %>% dplyr::pull(gene)
  amin <- SENS_AMIN[SENS_AMIN %in% d$gene]
  if (length(amin) < length(SENS_AMIN))
    # Loud, per the fallback tenet: a missing marker must read as "not measured", never
    # vanish as if the panel had considered and rejected it.
    warning("panels_fca_sensory_np: aminergic marker(s) ABSENT from ", FCA_SENS, ": ",
            paste(setdiff(SENS_AMIN, amin), collapse = ", "),
            " -- falling back from the full 7-marker block to the ", length(amin),
            " present. Rerun python/single_cell/fca_sensory_aminergic.py on both atlases.")
  dd <- d %>% dplyr::filter(gene %in% c(SENS_MACH, keep_np, amin)) %>%
    dplyr::mutate(block = factor(dplyr::case_when(gene %in% SENS_MACH ~ "machinery",
                                                  gene %in% amin ~ "aminergic markers",
                                                  TRUE ~ "neuropeptides"),
                                 levels = c("machinery", "neuropeptides",
                                            "aminergic markers")))
  g_ord <- c(SENS_MACH[SENS_MACH %in% dd$gene],
             keep_np[order(-vapply(keep_np, function(g) max(dd$frac_pos[dd$gene == g]), 1))],
             amin)
  wide <- dd %>% dplyr::select(pop, gene, frac_pos) %>%
    tidyr::pivot_wider(names_from = gene, values_from = frac_pos)
  m_mat <- as.matrix(wide[, -1]); rownames(m_mat) <- wide$pop
  p_ord <- rownames(m_mat)[stats::hclust(stats::dist(m_mat), "ward.D2")$order]
  dd <- dd %>% dplyr::mutate(gene = factor(gene, levels = g_ord),
                             pop = factor(pop, levels = p_ord))

  # HOUSE STYLE (2026-10-21): tiles from house_heatmap() (dense 5 pt names and cell values), house diverging ramp,
  # population sizes in a right-hand column of the last block.
  .hx_fold_lab <- function(b) ifelse(b == 0, "1\u00d7", ifelse(b < 0, paste0("1/", signif(2^-b, 2), "\u00d7"),
                                                                  paste0(signif(2^b, 2), "\u00d7")))
  bb <- .fca_bar_breaks(d$log2_enrichment)$brk
  last <- levels(dd$block)[max(as.integer(dd$block))]
  nlast <- dplyr::n_distinct(dd$gene[dd$block == last])
  ncell <- dplyr::distinct(dd, pop, n_cells) %>% dplyr::mutate(block = factor(last, levels(dd$block)))
  p <- house_heatmap(dd, gene, pop, log2_enrichment, scale = "none", cells = FALSE, dense = TRUE,
                     tile_border = "white") +
    # grey20, not grey95: the fill is white at 1x and pale text on it was invisible.
    house_text(aes(label = ifelse(frac_pos >= 0.10, sprintf("%.0f", 100 * frac_pos), "")),
               pt = HOUSE_PT$dense, colour = "black") +
    # NO "n cells" COLUMN (no n on panels); counts in the sidecar table.
    # The printed prevalence (>= 10%) stays, as on the muscle heatmap beside it (see the note there).
    # Diverging and centred on zero: the quantity is a RATIO whose meaningful midpoint is 1x.
    # NA (gene absent from the atlas entirely) draws grey, never the bottom of the scale.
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
                         # fmt_fold ticks and the house 0.6 in bar (style spec 2026-11-09)
                         # 0.9 in, not the house 0.6: at 0.6 the three fold ticks ran together (tried 2026-11-09)
                         breaks = bb, labels = fmt_fold(2^bb, digits = 1),
                         guide = guide_house_bar(width_in = 0.9),
                         name = "enrichment vs whole atlas") +
    # GRAY TILES GET A KEY ENTRY (aesthetic review 2026-11-04): na.value draws them, and a colorbar cannot show NA,
    # so an invisible point carries a one-entry legend whose swatch is that gray.
    geom_point(data = dd[1, ], aes(x = gene, y = pop, shape = "not defined"), inherit.aes = FALSE,
               alpha = 0, show.legend = TRUE) +
    scale_shape_manual(values = c(`not defined` = 22), name = NULL,
                       guide = guide_legend(order = 2, override.aes = list(alpha = 1, fill = "grey85",
                                                                           colour = NA, size = 3))) +
    facet_grid(. ~ block, scales = "free_x", space = "free_x") +
    # Title names the two encodings separately (batch 6 review round): sNPF in ORNs is the
    # highest RAW prevalence (48%), while the ENRICHMENT peaks on Hug and Capa.
    labs(title = "Sensory neurons across body parts carry the peptide machinery; sNPF is the most prevalent peptide (ORNs) and Hug and Capa the most enriched",
         subtitle = paste(
           "Fly Cell Atlas (GSE218661, body + head): sensory populations (rows; identity",
           "confirmed against Orco/Ir/Gr/ppk/nan/nompC markers, full table in the stats",
           sprintf("sidecar) against the processing machinery, the %d most-detected", top_np),
           "neuropeptide genes (Spab excluded: Spatzle-family, not a neuropeptide) and,",
           "as a separate block, aminergic markers (Vmat; synthesis enzymes Trh/Tbh/Tdc2/ple;",
           "transporters SerT/DAT), asking whether any peptide-capable sensory population",
           "also looks aminergic. Color is how much more often the population detects the gene",
           "than the whole atlas does; the PRINTED NUMBER is the raw percentage of that",
           "population's cells (shown where >= 10%). Both are given because neither is enough",
           "alone: prevalence is dominated by how detectable a transcript is, and enrichment",
           "hides whether a 20-fold ratio sits at 40% or 0.4%. The background comes from the",
           "SAME atlas object as the population. Grey tiles: no",
           "enrichment is defined -- the gene has no whole-atlas background in that file,",
           "or the population detects it in zero cells (log2 of 0 has no finite value).",
           "NB 'Johnston organ neuron' and 'auditory sensory neuron' are overlapping",
           "populations carrying two FCA labels (JO neurons are the auditory afferents).",
           "Pairs with the connectome's sensory panel (Figure S4c): the transcriptome says",
           "which peripheral populations have peptide POTENTIAL, the connectome says which",
           "central axons carry DCVs."),
         x = NULL, y = NULL) +
    # GENE SYMBOLS ITALIC. Strips at the house strip size.
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
          plot.margin = margin(4, 4, 4, 4), legend.justification = "right",
          strip.text = element_text(face = "plain"))   # facet titles not bold (ASB 2026-11-03, S17d)

  # h is the DRAFT height only (h_main pins the published asset, see save_panel): at
  # 4.384 the title + 15-line subtitle ate the whole page and the tiles collapsed to a
  # sliver -- already true before the aminergic block, worse after. 7.0 gives the draft
  # a readable heatmap; the assembled figure still takes the 3.4 in _main.
  save_panel(p, "fca_sensory_np_expression_singlecell", w = (PAGE_W - 8 / 72) / 0.625, h = 7.0,   # less the 8 pt tag gutter (lead 2026-10-21; was 10.96)
             # h_main 2.85: (f) needs the height and the page has a fixed budget; 9 rows keep
             # ~0.16 in saved each, above the 8 pt label pitch.
             fig = "figure_1", h_main = 2.85)
  write_stat_sidecar("figures/figure_1/links/fca_sensory_np_expression_singlecell",
    "FCA sensory populations x NP genes (and identity markers)",
    c("GSE218661 body + head; afca_annotation sensory patterns.",
      "Spab excluded from the peptide rows (Spatzle-family, not a neuropeptide).",
      "Aminergic block from python/single_cell/fca_sensory_aminergic.py (same cells, verified n).",
      "Marker verification (frac positive), all populations x markers + aminergic:"),
    table = d %>% dplyr::filter(gene %in% c(SENS_MARK, SENS_AMIN, "sNPF")) %>%
      dplyr::select(annotation, tissue, gene, frac_pos, n_cells) %>%
      dplyr::mutate(frac_pos = signif(frac_pos, 3)))
  invisible(dd)
}
