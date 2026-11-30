########################################################################
#### Exosome-biogenesis genes against DCV density, per hemilineage ####
########################################################################
# ASB, 2026-11-13: could some DCV detections be exosomes (intraluminal vesicles of
# multivesicular bodies, MVBs), and is that widespread enough to matter? Expression cannot
# say which cells release exosomes, because the ESCRT genes that build them are expressed in
# most cells. It can say whether the exosome machinery tracks DCV density the way the
# neuropeptide-processing genes do. If it did, exosomes would be a candidate confound for
# the density signal; if not, they are not driving it.
#
# No new computation: the genes are read from the nerve-cord hemilineage scan
# (data/derived/single_cell/hemilineage_dcv_gene_scan.csv, python/single_cell/hemilineage_dcv_gene_scan.py;
# 32 hemilineages, Cachero et al. 2026 against BANC), the same table as the volcano.
# Gene sets:
#   processing -- the secretory-pathway genes the Results name (Pal2, amon, 7B2, CtsB1,
#                 Phm, Rab3, Vha68-1), plus the precursor Nplp1 (ASB 2026-11-13);
#   exosome    -- ESCRT-0 (Hrs, Stam), -I (TSG101, Vps28, Vps37B), -II (Vps25, Vps36),
#                 -III (shrb, Vps2, Vps24, Chmp1), Vps4, ALiX, nSMase (ceramide route),
#                 Rab27 / Rab35 / Rab11 (MVB docking and release), Ykt6 (exosomal Wingless
#                 secretion), wls (Evi; exported on exosomes at the larval NMJ), Tsp96F
#                 (tetraspanin) (Raposo and Stoorvogel 2013; van Niel et al. 2018;
#                 Budnik et al. 2016);
#   lysosome   -- Lamp1, cathD, Npc1a, Rab7 (degradative endosomes and lysosomes, the other
#                 fate of an MVB);
#   monoamine  -- the vesicular transporter Vmat and the synthesis enzymes ple (TH), Ddc and
#                 Tbh (ASB 2026-11-13: beside the Results' Vmat sentence). Trh and Tdc2 are not
#                 in the scan (it keeps genes detected in at least 5% of cells in at least half the
#                 hemilineages; python/single_cell/hemilineage_dcv_gene_scan.py MIN_DET_FRAC), so they
#                 cannot be shown;
#   glycogen   -- GlyS, GlyP, Glycogenin (Gyg in the scan) from data/reference/control_gene_sets.csv
#                 (ASB 2026-11-24): the Doc argues DCV detections are not glycogen granules (Saez et
#                 al. 2014; Sinadinos et al. 2014), so glycogen metabolism is a control beside the
#                 exosome genes;
#   mevalonate -- Hmgs (HMG-CoA synthase), from the same file and request; NOT a glycogen gene, so
#                 its own set.
# Syt4 is left out: it rides exosomes at the NMJ but is also a DCV synaptotagmin, so it
# cannot separate the two.
#   source("R/startup/load_light.R"); source("R/figures/panels_exosome_genes.R")
#   build_exosome_gene_panels()
suppressMessages({ library(dplyr); library(ggplot2) })

EXO_SCAN <- "data/derived/single_cell/hemilineage_dcv_gene_scan.csv"
EXO_FIG  <- "figure_1"
EXO_SETS <- list(
  `neuropeptide processing` = c("Pal2", "amon", "7B2", "CtsB1", "Phm", "Rab3", "Vha68-1", "Nplp1"),
  `monoamine`               = c("Vmat", "ple", "Ddc", "Tbh"),
  `exosome biogenesis`      = c("Hrs", "Stam", "TSG101", "Vps28", "Vps37B", "Vps25", "Vps36",
                                "shrb", "Vps2", "Vps24", "Chmp1", "Vps4", "ALiX", "nSMase",
                                "Rab27", "Rab35", "Rab11", "Ykt6", "wls", "Tsp96F"),
  lysosome                  = c("Lamp1", "cathD", "Npc1a", "Rab7"))
# The control sets (glycogen, mevalonate) come from data/reference/control_gene_sets.csv, one home for R and python.
.exo_cs <- control_gene_sets()
EXO_SETS <- c(EXO_SETS, split(.exo_cs$gene, factor(.exo_cs$set, levels = unique(.exo_cs$set))))

#' The scan rows for the gene sets, with the set as a factor.
exosome_gene_table <- function() {
  if (!file.exists(EXO_SCAN)) stop("exosome_gene_table: ", EXO_SCAN, " ABSENT")
  d <- readr::read_csv(EXO_SCAN, show_col_types = FALSE, progress = FALSE)
  sets <- tibble::tibble(set = rep(names(EXO_SETS), lengths(EXO_SETS)),
                         gene = unlist(EXO_SETS, use.names = FALSE))
  # The scan's spelling of each gene: the control sets carry older symbols as aliases (Glycogenin is Gyg in
  # Cachero et al. 2026); every other set is spelled as the scan spells it. The panel shows our spelling.
  # Only the control sets go through resolve_gene_symbols(), so no other set gains a case-insensitive rescue.
  is_cs <- sets$set %in% unique(.exo_cs$set)
  sym <- resolve_gene_symbols(sets$gene[is_cs], d$gene, aliases = control_gene_aliases(.exo_cs),
                              context = "exosome panel control sets, nerve-cord scan")
  sets$scan_gene <- ifelse(is_cs, unname(sym[sets$gene]), sets$gene)
  out <- dplyr::inner_join(dplyr::filter(sets, !is.na(.data$scan_gene)),
                           dplyr::rename(d, scan_gene = "gene"), by = "scan_gene")
  miss <- setdiff(sets$gene, out$gene)
  if (length(miss)) warning("exosome_gene_table: not in the scan, DROPPED: ",
                            paste(miss, collapse = ", "), call. = FALSE)
  out %>% dplyr::mutate(set = factor(.data$set, levels = names(EXO_SETS)))
}

#' Spearman rho of each gene's expression with median soma DCV density across hemilineages.
panel_exosome_genes <- function(d = exosome_gene_table()) {
  d <- d %>%
    dplyr::group_by(.data$set) %>%
    dplyr::arrange(.data$set, dplyr::desc(.data$rho_dcv_density)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(gene = factor(.data$gene, levels = unique(.data$gene))) %>%
    dplyr::mutate(sig = ifelse(.data$q_BH < 0.05, "q < 0.05", "q \u2265 0.05"))
  set_col <- c(`neuropeptide processing` = paper_col("dcv"),
               monoamine = paper_col("aminergic"),
               `exosome biogenesis` = house_col("mark_dark"),
               lysosome = house_col("mark"),
               # control sets: the Arc-capsid key (also a DCV-lookalike control; the two never share a panel) and
               # the added-genes key
               glycogen = paper_col("gene_arc_capsid"),
               mevalonate = paper_col("gene_added"))
  # Genes along x, one facet per set (full page width), so every gene name stays legible.
  ggplot(d, aes(.data$gene, .data$rho_dcv_density)) +
    geom_hline(yintercept = 0, colour = house_col("ref"), linewidth = 0.3) +
    geom_segment(aes(xend = .data$gene, y = 0, yend = .data$rho_dcv_density, colour = .data$set),
                 linewidth = 0.4) +
    geom_point(aes(colour = .data$set, shape = .data$sig), size = 1.8, stroke = 0.6, fill = "white") +
    scale_colour_manual(values = set_col, guide = "none") +
    # no shape key: the legend says "filled, q < 0.05" (compact row on S7, ASB 2026-11-14)
    scale_shape_manual(values = setNames(c(16, 21), c("q < 0.05", "q \u2265 0.05")), guide = "none") +
    scale_y_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1)) +
    facet_grid(. ~ set, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = "\u03c1 with DCV density") +
    theme_house(legend = "none") +
    theme(strip.text.x = element_text(face = "plain"),
          axis.text.x = element_text(face = "italic", angle = 90, hjust = 1, vjust = 0.5))
}

if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")
build_exosome_gene_panels <- function() {
  d <- exosome_gene_table()
  p <- panel_exosome_genes(d)
  # Compact (ASB 2026-11-14): a full-width row at the foot of S7, under the co-expression grid.
  save_panel(p, "exosome_gene_dcv_correlation_singlecell", .hx_w(PAGE_W), 3.1,
             fig = EXO_FIG, h_main = 1.8)
  rng <- function(s, col) range(d[[col]][d$set == s])
  write_stat_sidecar(
    file.path("figures", EXO_FIG, "links", "exosome_gene_dcv_correlation_singlecell"),
    "Exosome-biogenesis genes against per-hemilineage DCV density",
    c(sprintf("Source: %s (32 nerve-cord hemilineages; Cachero et al. 2026 against BANC)", EXO_SCAN),
      vapply(names(EXO_SETS), function(s) sprintf(
        "%s: n = %d genes; rho %.2f to %.2f; detected in %.0f%% to %.0f%% of cells; q < 0.05 for %d",
        s, sum(d$set == s), rng(s, "rho_dcv_density")[1], rng(s, "rho_dcv_density")[2],
        100 * rng(s, "mean_detection_frac")[1], 100 * rng(s, "mean_detection_frac")[2],
        sum(d$set == s & d$q_BH < 0.05)), "")))
  invisible(d)
}
