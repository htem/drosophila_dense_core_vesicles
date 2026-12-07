########################################################################
#### per-gene expression vs cell-type DCV density                     ####
########################################################################
# A heatmap of which genes track DCV density across cell types, at cell-type level, rows grouped
# by dataset:
#   * the colour bar normalises over all cells in the data (fold increase), not the plotted
#     subset -- each cell is the log2 fold change of the type's mean expression over
#     the whole-atlas mean (Seurat's avg_log2FC convention, every atlas on counts-per-10k;
#     python/single_cell/np_expression_vs_atlas.py), diverging and centred on 1x. Not a z within the
#     plotted types.
#   * DCV-rich cell types are called by our detection data: the type-median rule against the
#     fitted thresholds (soma for CX/PN, axonal per-um for ORNs).
#   * columns are grouped into blocks with a strip, as `np_gene_coexpression_combined`'s matrix: the curated
#     neuropeptides, the 10 known machinery genes, and the 15 held-out machinery-tracking genes
#     ('discovered') selected by R/process/np_gene_crosscorrelation.R (data/derived/dcv_appearance/np_gene_discovery_heldout.csv,
#     `selected_top`; the cross-correlation matrix they come from is Supplementary Data, not a
#     panel). They are included: all 15 are measured in all three atlases and all
#     have a whole-atlas background, so the block is as defensible here as the other two, and
#     the reader can see whether the genes that track the machinery also track the vesicles.
#
# The row label still carries the NULL. The subtitle names, per dataset, the largest |rho|
# any displayed gene reaches against the permutation family-wise chance level, computed with
# the process script's own .ngd_arm() so there is one implementation of that null.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_np_gene_dcv_correlation.R")
#   build_np_gene_dcv_correlation_panel()

suppressMessages({ library(dplyr); library(ggplot2) })
# .ngd_arm(): the per-gene Spearman + permutation family-wise threshold. One implementation.
source("R/process/np_gene_dcv_correlation.R")

NGD_FOLD  <- "data/single_cell/np_celltype_expr_fold.csv"
# The per-cell-type DCV measures (density, shown and correlated: transcriptomics comparisons use
# DCV density, because counts import soma size), from the process script, keyed on the same
# atlas labels.
NGD_TYPES <- "data/derived/dcv_appearance/np_gene_dcv_celltype_matrix.csv"
# dARC1/dARC2 get their own block. They are retrovirus-like Gag proteins that
# form capsids and travel in extracellular vesicles, so they are DCV lookalikes rather than
# neuropeptides -- a candidate false-positive source for the detector, which is exactly why a
# reader should see them beside the peptides and not inside them.
# Only the central-complex and NSC blocks measure the S4e volcano hits and Rab2, Sytbeta, unc-13, so those
# genes are not drawn here (most row blocks would be grey); the S4e hits are on S7(b),
# np_gene_coexpression_combined.
NGD_FAMILIES <- c("neuropeptide", "machinery", "discovered", "arc_capsid")
# A gene column is drawn only if it is measured in at least this share of the row blocks drawn.
# Measured = a finite fold change for at least one of the block's cell types.
NGD_MIN_ARM_SHARE <- 0.5
# Colour scale clip, in log2 units: +-4 = 1/16x .. 16x. Beyond it the colour saturates
# (oob squish); the extreme values are in the sidecar table.
NGD_CLIP <- 4

# One display label per arm, naming the single-cell DATASET the row block comes from. Keyed
# on `arm` so a new arm fails loudly rather than drawing blank.
.NGD_DATASET_LABEL <- c(
  ORN   = "ORN atlas, GSE162121 (axonal density)",
  CX    = "central-complex atlas, Allen type II (cell body density)",
  PN    = "PN atlas, GSE161228 (cell body density)",
  OPTIC = "optic-lobe atlas, GSE156455 Kurmangaliyev (cell body density)",
  MB    = "mushroom-body panel, Aso et al. 2019 bulk RNA-seq (cell body density)",
  # neurosecretory classes = clusters of the atlas's neuroendocrine object, as McKim et al. 2025
  # (R/process/allen_endo_nsc_clusters.R, python/single_cell/np_expression_vs_atlas.py arm_pi)
  PI    = "neurosecretory cells, Allen et al. 2026 central brain, neuroendocrine clusters c03, c08, c06, c19 (cell body density)")

#' DCV-rich call per (arm, cell type): the type-median measure against the fitted threshold,
#' read from the RDS and never typed. ORN rows are axonal (per-um threshold), CX/PN somatic.
#' Stops if a threshold is absent -- a row label that silently draws unmarked where it should
#' be marked would look intended while being wrong.
#' Soma arms are called on the type's soma NP-DCV density (`dcv_np_density`.
.ngd_dcv_rich <- function(arm, dcv_density, dcv_np_density) {
  th_soma <- dcv_rich_cut("fafb")$cut
  th_axon <- readRDS("data/thresholds/cell_dcv_threshold.rds")$threshold
  ifelse(arm == "ORN", dcv_density >= th_axon, dcv_np_density >= th_soma)
}

#' The measure a row is called, ordered and correlated on: soma arms use the type's soma NP-DCV density
#' , ORN rows axonal DCV density per um (the measure their own threshold is fitted on).
.ngd_row_density <- function(arm, dcv_density, dcv_np_density) {
  ifelse(arm == "ORN", dcv_density, dcv_np_density)
}

#' Percentile helpers for the row labels. ecdf of the type value within the reference distribution.
.ngd_ecdf_soma <- function(x) {
  # soma NP-DCV density: the soma rows are called, ordered and bracketed on it
  ref <- suppressWarnings(as.numeric(fafb.meta[[dcv_rich_density_col("fafb")]])); ref <- ref[is.finite(ref) & ref > 0]
  if (!length(ref)) stop("panels_np_gene_dcv_correlation: no FAFB soma densities for the row percentiles")
  stats::ecdf(ref)(x)
}
.ngd_ecdf_orn <- function(x) {
  ref <- cell_dcv_sensory_threshold("fafb")$sensory_types$f; ref <- ref[is.finite(ref) & ref > 0]
  if (!length(ref)) stop("panels_np_gene_dcv_correlation: no FAFB afferent type densities for the ORN row percentiles")
  stats::ecdf(ref)(x)
}
.ngd_ordinal <- function(p) {
  n <- pmin(99, pmax(1, round(p)))
  suf <- ifelse(n %% 100 %in% 11:13, "th", c("th","st","nd","rd","th","th","th","th","th","th")[n %% 10 + 1])
  paste0(n, suf)
}

#' The Allen identities excluded upstream, as one sentence for the subtitle -- or "" if the
#' file is absent, because a panel that cannot say what it dropped should say nothing rather
#' than imply nothing was dropped.
#'
#' They are dropped in python/single_cell/np_expression_vs_atlas.py: a trailing "*" is the atlas authors'
#' own uncertain-identity mark, and such a label cannot support this panel's unit of analysis,
#' which pairs a transcriptome cluster with the EM measurement of the named cell type (two of
#' the four carried the only central-complex SIFa signal at producer level).
NGD_EXCLUDED <- "data/derived/single_cell/np_celltype_excluded.csv"
.ngd_excluded_note <- function() {
  if (!file.exists(NGD_EXCLUDED)) return("")
  e <- readr::read_csv(NGD_EXCLUDED, show_col_types = FALSE)
  if (!nrow(e)) return("")
  sprintf(paste("NOT DRAWN: %d Allen central-complex label(s) the ATLAS ITSELF marks uncertain",
                "(a trailing asterisk) -- %s.\nThey cannot be paired with an EM measurement of",
                "the named type, and two of them carried the only SIFa signal in this block."),
          nrow(e), paste(e$cell_type, collapse = ", "))
}

#' Per-gene ambient burden: the share of that gene's atlas-wide positive calls that rest on a
#' single read (python/single_cell/ambient_transcript_audit.py, measured over 288,018 central-brain neurons).
#'
#' Why it is on the panel. Detection everywhere in the single-cell chain is `value > 0`, so one
#' read makes a cell positive, and for a peptide made by a handful of neurons almost every
#' "positive" is ambient: SIFa 80%, Pdf 88%, nine more above 83%. A reader
#' cannot tell a soup-prone column from a real one by looking at the fill, so the burden is drawn.
#' Returns NULL if the audit has not been run: the strip is then absent rather than blank,
#' because a blank strip reads as "no ambient problem".
#' Row-label colour: DCV density on log10, magma, bright = high -- the paper-wide DCV
#' density convention. Clamped to the 2nd-98th
#' percentile of the values actually drawn so one extreme type does not flatten the rest. Called
#' per arm: the ORN arm is axonal density and the others somatic, different measurements on
#' different scales, so one shared range would paint a whole arm one colour.
.ngd_density_colour <- function(dens) {
  v <- log10(pmax(dens, min(dens[dens > 0], na.rm = TRUE)))
  r <- stats::quantile(v, c(0.02, 0.98), na.rm = TRUE)
  f <- scales::rescale(pmin(pmax(v, r[1]), r[2]), to = c(0, 1), from = as.numeric(r))
  # The paper's ramp (theme.R dcv_ramp), trimmed to [0.18, 0.88] of it: these are text colours,
  # and both ends of the full ramp are unreadable on white (the bright end washes out and the
  # dark end is indistinguishable from body text). A legibility trim, not a second colour scale.
  # Bright = high.
  dcv_ramp(256)[1 + round((0.18 + f * 0.70) * 255)]
}

#' MB rows carry the connectome names, not the Aso split-GAL4 names.
#' `mb_aso2019_type_map.csv` is that mapping and
#' it covers all 20 Aso types; one Aso line can name several connectome types
#' (KC-a/b -> KCab, KCab-p), which is exactly what the EM measure pools, so the label lists them.
#' Long fan-outs are truncated with a count rather than silently cut (KC-g names five).
NGD_MB_MAP <- "data/derived/single_cell/mb_aso2019_type_map.csv"
.ngd_mb_label <- function(aso) {
  if (!file.exists(NGD_MB_MAP)) {
    warning("panels_np_gene_dcv_correlation: ", NGD_MB_MAP, " ABSENT -- MB rows keep their Aso ",
            "split-GAL4 names instead of connectome names.")
    return(aso)
  }
  m <- readr::read_csv(NGD_MB_MAP, show_col_types = FALSE)
  vapply(aso, function(a) {
    v <- m$connectome_cell_type[m$aso_type == a]
    if (!length(v)) return(a)
    if (length(v) <= 2) paste(v, collapse = ", ") else paste0(v[1], " +", length(v) - 1)
  }, character(1), USE.NAMES = FALSE)
}

NGD_AMBIENT <- "data/derived/single_cell/ambient_transcript_audit.csv"
.ngd_ambient <- function(genes) {
  if (!file.exists(NGD_AMBIENT)) {
    warning("panels_np_gene_dcv_correlation: ", NGD_AMBIENT, " ABSENT -- the ambient strip is ",
            "SKIPPED. Run python3 python/single_cell/ambient_transcript_audit.py.")
    return(NULL)
  }
  a <- readr::read_csv(NGD_AMBIENT, show_col_types = FALSE)
  # The audit has a `tissue` column (central brain and nerve cord). This join is on `gene` alone, so without the
  # filter every gene present in both atlases would match twice and silently duplicate the row it is joined onto.
  # This strip annotates the central-brain expression panel, so central brain is the correct arm; a cord version
  # would need its own filter.
  if ("tissue" %in% names(a)) {
    a <- a %>% dplyr::filter(.data$tissue == "central brain")
  } else {
    warning("panels_np_gene_dcv_correlation: ", NGD_AMBIENT, " has NO `tissue` column, so it is ",
            "the pre-2026-09-02 brain-only vintage. Using it as-is (correct for this panel), but ",
            "re-run python3 python/single_cell/ambient_transcript_audit.py to get the cord arm.")
  }
  tibble::tibble(gene = genes) %>%
    dplyr::left_join(a %>% dplyr::select(gene, pct_of_pos_single_read), by = "gene")
}


#' Load the per-(arm, cell_type, gene) expression table joined to its EM DCV measures
#'
#' Shared with the discovery panel (panels_np_gene_discovery.R), so both read the same table through the same
#' pseudobulk switch and the same guards and cannot drift apart.
#'
#' @return the joined tibble, with `dcv_rich` attached.
ngd_load <- function() {
  for (f in c(NGD_FOLD, NGD_TYPES)) if (!file.exists(f))
    stop("panels_np_gene_dcv_correlation: ", f, " ABSENT. ", NGD_FOLD, " comes from ",
         "python/single_cell/np_expression_vs_atlas.py; ", NGD_TYPES, " from build_np_gene_dcv_correlation().")
  fold <- readr::read_csv(NGD_FOLD, show_col_types = FALSE) %>%
    # Pseudobulk, everywhere in this panel: the type's transcripts are
    # pooled and normalised once, rather than averaging each cell's cp10k. This is the estimator
    # the scatter (panels_np_expression_combined.R) uses and the one the bulk mushroom-body
    # arm uses, so the five arms are on one measurement.
    #
    # Fold changes correlate 0.995 with the mean-of-cells version (median |difference| 0.006 log2), so the panel
    # gains consistency and loses no result. Renaming here rather than at each use site means
    # there is exactly one place that decides, and no site can silently use the other one.
    { if (!all(c("pseudobulk_type", "log2_fc_pb") %in% names(.)))
        stop("np_gene_dcv: ", NGD_FOLD, " has no pseudobulk columns -- rerun ",
             "python3 python/single_cell/np_expression_vs_atlas.py") ; . } %>%
    # A whole arm going blank is an error, not a display: an arm whose cells all turn grey (e.g. a background
    # with no library sizes) would still render, indistinguishable from "this atlas does not measure these genes".
    # The switch has to keep each arm at least as populated as the mean-of-cells estimator.
    { cov <- dplyr::summarise(dplyr::group_by(., arm),
                              a = mean(!is.na(log2_fc)), b = mean(!is.na(log2_fc_pb)))
      bad <- cov$arm[cov$b < cov$a - 0.01]
      if (length(bad))
        stop("np_gene_dcv: the pseudobulk fold is emptier than the mean fold in arm(s) ",
             paste(bad, collapse = ", "), " -- those rows would draw as gray 'gene absent' ",
             "cells. Rerun python3 python/single_cell/np_expression_vs_atlas.py.") ; . } %>%
    dplyr::mutate(mean_norm_type = pseudobulk_type, log2_fc = log2_fc_pb) %>%
    dplyr::filter(family %in% NGD_FAMILIES)
  if (!all(fold$arm %in% names(.NGD_DATASET_LABEL)))
    stop("panels_np_gene_dcv_correlation: unlabelled arm(s): ",
         paste(setdiff(fold$arm, names(.NGD_DATASET_LABEL)), collapse = ", "))
  dcv <- readr::read_csv(NGD_TYPES, show_col_types = FALSE) %>%
    { if (!"dcv_np_density" %in% names(.)) stop("panels_np_gene_dcv_correlation: ", NGD_TYPES, " has no dcv_np_density ",
                                                "(NP-DCV cell body density) -- rerun R/process/np_gene_dcv_correlation.R.") ; . } %>%
    dplyr::distinct(arm, cell_type, dcv_count, dcv_density, dcv_np_density)

  # Types with an EM measure only: the fold table carries every atlas type, the panel is about
  # the ones FAFB also has. Report what drops, per arm.
  tm <- fold %>% dplyr::inner_join(dcv, by = c("arm", "cell_type"))
  dropped <- fold %>% dplyr::distinct(arm, cell_type) %>%
    dplyr::anti_join(dcv, by = c("arm", "cell_type"))
  if (nrow(dropped))
    message("  no FAFB measure (not drawn): ",
            paste(sprintf("%s:%s", dropped$arm, dropped$cell_type), collapse = ", "))
  tm$dcv_rich <- .ngd_dcv_rich(tm$arm, tm$dcv_density, tm$dcv_np_density)
  # carried as an attribute rather than returned separately: the sidecar reports what the join
  # dropped, and a caller that ignores it still gets a valid table.
  attr(tm, "dropped") <- dropped
  tm
}

if (!exists(".hx_not_measured")) source("R/figures/house_soma_dcv_helpers.R")   # local house helpers (.hx_w, .hx_not_measured)
build_np_gene_dcv_correlation_panel <- function() {
  tm <- ngd_load(); dropped <- attr(tm, "dropped")
  # Column coverage rule: drop a gene measured in fewer than half of the drawn row blocks, before
  # the per-arm statistics, so the family-wise null stays "over the displayed genes". Named in the sidecar.
  .row_arms <- intersect(c("ORN", "CX", "PN", "OPTIC", "MB", "PI"), unique(tm$arm))
  .gcov <- tm %>% dplyr::filter(.data$arm %in% .row_arms) %>%
    dplyr::group_by(.data$gene, .data$arm) %>% dplyr::summarise(m = any(is.finite(.data$log2_fc)), .groups = "drop") %>%
    dplyr::group_by(.data$gene) %>% dplyr::summarise(n_arms = sum(.data$m), .groups = "drop")
  .min_arms <- ceiling(NGD_MIN_ARM_SHARE * length(.row_arms))
  cov_dropped <- sort(.gcov$gene[.gcov$n_arms < .min_arms])
  if (length(cov_dropped))
    message("  coverage rule: dropping ", length(cov_dropped), " gene(s) measured in < ", .min_arms, " of ",
            length(.row_arms), " blocks: ", paste(cov_dropped, collapse = ", "))
  tm <- tm %>% dplyr::filter(!(.data$gene %in% cov_dropped))

  # Every scored arm is drawn, including the optic and MB cell types, and the panel is given the vertical space.
  # The optic arm is the only arm whose genes clear the family-wise chance level, and it carries that result in the
  # rho strip below.
  ROW_ARMS <- c("ORN", "CX", "PN", "OPTIC", "MB", "PI")
  tm_rows  <- tm %>% dplyr::filter(arm %in% ROW_ARMS)

  # ---- per-arm Spearman of each displayed gene's type mean vs the row measure (.ngd_row_density), with the
  # permutation family-wise chance level (.ngd_arm, the process script's implementation) ----
  arm_lv     <- intersect(ROW_ARMS, unique(tm$arm))
  row_arm_lv <- intersect(ROW_ARMS, unique(tm_rows$arm))
  stat <- lapply(arm_lv, function(a) {
    w <- tm %>% dplyr::filter(arm == a) %>%
      dplyr::select(cell_type, gene, mean_norm_type) %>%
      tidyr::pivot_wider(names_from = gene, values_from = mean_norm_type)
    # soma arms on soma NP-DCV density, ORN on axonal DCV density (the rows' own measure, .ngd_row_density)
    y <- tm %>% dplyr::filter(arm == a) %>% dplyr::distinct(cell_type, arm, dcv_density, dcv_np_density) %>%
      dplyr::mutate(row_density = .ngd_row_density(arm, dcv_density, dcv_np_density))
    m <- as.matrix(w[, -1]); rownames(m) <- w$cell_type
    r <- .ngd_arm(m, y$row_density[match(rownames(m), y$cell_type)], B = 2000)
    tibble::tibble(arm = a, gene = names(r$rho), rho = unname(r$rho),
                   fwer_threshold = r$thresh, n_types = nrow(m))
  }) %>% dplyr::bind_rows()
  lab <- stat %>% dplyr::group_by(arm, n_types, fwer_threshold) %>%
    dplyr::summarise(top = max(abs(rho), na.rm = TRUE),
                     n_clear = sum(abs(rho) > fwer_threshold[1], na.rm = TRUE), .groups = "drop")

  # ---- row order: dataset block (matching (c) ORN, (d) CX, (e) PN), within a block by DCV
  # count descending, so the question is visible; label = type (count), red if DCV-rich ----
  # soma rows on soma NP-DCV density: the DCV-rich call and its dashed divide read that
  # column, so the rows are ordered, coloured and bracketed on it too, or the divide would not fall between rows.
  # ORN rows stay on axonal DCV density, the measure their own threshold is fitted on.
  rl <- tm_rows %>% dplyr::distinct(arm, cell_type, dcv_density, dcv_np_density, dcv_rich) %>%
    dplyr::mutate(arm = factor(arm, levels = row_arm_lv),
                  row_density = .ngd_row_density(arm, dcv_density, dcv_np_density)) %>%
    dplyr::arrange(arm, dplyr::desc(row_density)) %>%
    dplyr::group_by(arm) %>% dplyr::mutate(rcol = .ngd_density_colour(row_density)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(disp = ifelse(arm == "MB", .ngd_mb_label(cell_type), cell_type),
                  # Percentile, not density, in the bracket: where the type sits in its own
                  # distribution -- soma arms against every scored FAFB neuron (the paper-wide dcv_pct domain),
                  # ORN against the FAFB afferent type distribution (the measure its own threshold is fitted on).
                  pct   = ifelse(arm == "ORN", 100 * .ngd_ecdf_orn(dcv_density), 100 * .ngd_ecdf_soma(row_density)),
                  rlab = sprintf("%s  (%s)", disp, ifelse(is.finite(pct), .ngd_ordinal(pct), "n/a")),
                  # DCV-rich rows are not drawn in red: the heatmap uses red for positive correlation, and red
                  # means the FAFB DATASET everywhere else.
                  # An asterisk is the atlas authors' own "UNCERTAIN IDENTITY" mark. Four of the type-II
                  # object's 98 labels carry it -- EL*, PFGs*, PEN_a(PEN1)*, vDeltaM* -- and two
                  # of those four are the only central-complex rows carrying SIFa at producer
                  # level (PFGs* 97.8% of 278 cells positive, median 4.66 log1p-cp10k; EL* 54.0%,
                  # median 3.15). That is not ambient soup, which reads ~1.4 and is what EPG
                  # itself shows (3.5% positive, median 1.36, so EPG draws blue at log2FC -0.41 --
                  # the panel does not claim EPG expresses SIFa, and our data agrees with
                  # Turner-Evans et al. that it does not). SIFamide is made by a handful of pars
                  # intercerebralis neurons that are not central complex at all, so the most
                  # likely reading is that those two clusters are the SIFamide cells and the CX
                  # name is the uncertain call the atlas already flagged. The trailing '*' marks it
                  # on the page; the legend says what '*' means.
                  runc  = grepl("[*]$", cell_type),
                  # DCV-rich types are bold. Uncertain labels are not italic: on a transcriptome panel italic means a gene
                  # symbol, and the '*' already says it.
                  rface = ifelse(dcv_rich, "bold", "plain"))
  # Row labels must be unique -- they are the y factor levels. Two arms can carry the same type
  # name at the same DCV count (the atlases overlap in nomenclature), and a duplicated level is a
  # hard error in ggplot rather than a silently merged row, which is the better failure. Where it
  # happens the arm is appended, so the label stays readable and says which dataset it belongs to.
  dup <- rl$rlab %in% rl$rlab[duplicated(rl$rlab)]
  if (any(dup)) {
    message("  disambiguating ", sum(dup), " duplicate row label(s) with their arm: ",
            paste(unique(rl$rlab[dup]), collapse = ", "))
    rl$rlab[dup] <- sprintf("%s [%s]", rl$rlab[dup], as.character(rl$arm)[dup])
  }
  tm_rows <- tm_rows %>% dplyr::left_join(rl %>% dplyr::select(arm, cell_type, rlab),
                                          by = c("arm", "cell_type")) %>%
    dplyr::mutate(rlab = factor(rlab, levels = rev(rl$rlab)))

  # ---- column order: the four families of NGD_FAMILIES, in that order; within a block the
  # order is Ward's linkage, per the two notes below. ----
  # Ordered by expression level, not by rho: this panel's own subtitle reports
  # `0 gene(s) clear it` in every arm, and ordering by a statistic that clears nothing
  # presents noise as a ranking. Level is stable, interpretable, and makes no claim: abundant peptides first.
  #
  # Clustered within each family by Ward's linkage. The family boundaries are kept (a
  # gene does not move between blocks), so the panel still reads as neuropeptide | machinery |
  # discovered | arc, while genes that behave alike across cell types sit together inside a
  # block. Distance is on the drawn quantity (the per-type fold matrix), correlation-based, so
  # two genes cluster because their pattern across cell types agrees, not because both happen to
  # be abundant.
  #
  # It falls back to the expression ordering, loudly, when a block has fewer than three genes or
  # its matrix is degenerate: hclust on two columns is not a clustering and would silently
  # return an arbitrary order that looks like one.
  #
  # So a data change is a visible change: adding or renaming one gene re-cuts the tree for its whole block. Diff
  # the column order (pdftotext -bbox on the _main.pdf) and run the aesthetic review after any such rebuild.
  #
  # Not applied here: criterion 13 (`_` to a space), because DP1m_DC4, PEN_a(PEN1) and PEN_b(PEN2) are cell-type
  # names and a space would misname them; "panels butted", because this is the page's only panel; "natalisin" is
  # the atlas's own `atlas_symbol`, not a display name.
  ord <- tm %>% dplyr::group_by(gene) %>%
    dplyr::summarise(m = mean(mean_norm_type, na.rm = TRUE), .groups = "drop") %>%
    dplyr::left_join(tm %>% dplyr::distinct(gene, family), by = "gene") %>%
    dplyr::mutate(family = factor(family, levels = NGD_FAMILIES)) %>%
    dplyr::arrange(family, dplyr::desc(m))
  .ward_within <- function(genes) {
    if (length(genes) < 3) return(genes)
    # Aggregate over arms first. A (cell_type, gene) pair appears once per arm, so pivoting
    # straight to wide gives list columns and is.finite() fails on them. One value per cell type per gene, then the
    # matrix.
    w <- tm %>% dplyr::filter(gene %in% genes) %>%
      dplyr::group_by(cell_type, gene) %>%
      dplyr::summarise(v = mean(as.numeric(mean_norm_type), na.rm = TRUE), .groups = "drop") %>%
      tidyr::pivot_wider(names_from = gene, values_from = v) %>%
      dplyr::select(-cell_type) %>% as.matrix()
    keep <- apply(w, 2, function(z) sum(is.finite(z)) > 2 && stats::sd(z, na.rm = TRUE) > 0)
    if (sum(keep) < 3) {
      warning("np_gene_dcv_correlation: fewer than three usable genes in a family -- its columns ",
              "keep the expression ordering rather than being 'clustered' on nothing.",
              call. = FALSE)
      return(genes)
    }
    cc <- suppressWarnings(stats::cor(w[, keep, drop = FALSE], use = "pairwise.complete.obs"))
    cc[!is.finite(cc)] <- 0
    h <- stats::hclust(stats::as.dist(1 - cc), method = "ward.D2")
    c(colnames(cc)[h$order], setdiff(genes, colnames(cc)))
  }
  ord <- ord %>% dplyr::group_by(family) %>%
    dplyr::mutate(gene = .ward_within(gene)) %>% dplyr::ungroup()
  tm_rows <- tm_rows %>% dplyr::mutate(gene = factor(gene, levels = ord$gene))
  fam_n <- table(ord$family)[NGD_FAMILIES]
  vsep <- cumsum(fam_n)[-length(fam_n)] + 0.5
  strip <- tibble::tibble(x = seq_len(nrow(ord)), set = as.character(ord$family))
  # the ambient burden of each column, in the same order as the columns
  amb <- .ngd_ambient(as.character(ord$gene))
  # The strip is gone, so the burden is stated in words and written to the sidecar. Naming the
  # worst genes is more use to a reader than a grey ramp they cannot read a value off.
  ambient_sentence <- if (is.null(amb) || !nrow(amb)) {
    warning("np_gene_dcv_correlation: no ambient audit available -- the legend will NOT state the ",
            "single-read burden, rather than implying there is none.", call. = FALSE)
    "Ambient burden per gene was not available for this build (see sidecar)."
  } else {
    .w <- amb %>% dplyr::arrange(dplyr::desc(pct_of_pos_single_read)) %>% utils::head(3)
    sprintf(paste("Ambient burden -- the share of a gene's atlas-wide detections resting on a",
                  "SINGLE read -- is highest for %s; %d of %d genes sit above 50%%. Per-gene",
                  "values are in the sidecar."),
            paste(sprintf("%s (%.0f%%)", .w$gene, .w$pct_of_pos_single_read), collapse = ", "),
            sum(amb$pct_of_pos_single_read > 50, na.rm = TRUE), nrow(amb))
  }
  if (!is.null(amb)) amb$x <- seq_len(nrow(ord))
  blk <- cumsum(rev(table(rl$arm)[levels(rl$arm)])); blk <- blk[-length(blk)]
  # The DCV-rich divide, drawn horizontally across the heatmap so the reader sees where it falls. Rows are
  # ordered by DCV count within an arm, so the divide is a single horizontal line per arm: below the last type that
  # passes. Drawn only where an arm has both sides of it: a line at the top or bottom edge of a block would say
  # "everything passes" or "nothing does" while looking like a measurement.
  rl_ord <- rl %>% dplyr::mutate(ypos = rev(seq_len(dplyr::n())))   # y of each row as plotted
  rich_line <- rl_ord %>% dplyr::group_by(arm) %>%
    dplyr::summarise(k = sum(dcv_rich), n = dplyr::n(),
                     y = if (sum(dcv_rich) > 0 && sum(dcv_rich) < dplyr::n())
                           min(ypos[dcv_rich]) - 0.5 else NA_real_, .groups = "drop") %>%
    dplyr::filter(!is.na(y))
  # Block labels: the row blocks are named on the panel, at the right edge, rotated, so the reader does not
  # have to infer the atlas from the glomerulus names. y = the middle row of each block.
  .bn <- rev(table(rl$arm)[levels(rl$arm)])          # rows per arm, bottom block first
  blk_lab <- tibble::tibble(arm = names(.bn),
                            y = as.numeric(cumsum(.bn) - .bn / 2 + 0.5),   # numeric, not a table
                            # short: the PN block is 9 rows (~0.85 in saved) and a longer label
                            # overran its neighbours; which count each atlas is scored on is in
                            # the subtitle (.NGD_DATASET_LABEL)
                            lab = c(ORN = "ORN atlas", CX = "CX atlas", PN = "PN atlas",
                                    OPTIC = "optic atlas", MB = "MB panel", PI = "NSC")[names(.bn)])

  n_na <- sum(is.na(tm_rows$log2_fc))
  na_genes <- sort(unique(as.character(tm_rows$gene[is.na(tm_rows$log2_fc)])))
  n_rich <- rl %>% dplyr::group_by(arm) %>%
    dplyr::summarise(k = sum(dcv_rich), n = dplyr::n(), .groups = "drop")
  ex <- lab %>% dplyr::slice_max(top, n = 1, with_ties = FALSE)

  # rho strip data: one row per scored arm (including optic), one column per drawn gene. Only
  # cells clearing that arm's own family-wise threshold carry a value; the rest are NA and draw
  # as the panel's na.value, so the strip reads as "these and only these clear chance".
  gene_lv <- as.character(ord$gene)
  # Row pitch 1.6: at a tighter pitch the five arm labels' text height exceeds the strip pitch
  # and overprints. Tiles keep height 0.8, so the extra pitch is air between rows, not taller
  # tiles. `stat` and `lab` are what the sidecar and the legend report.

  # A gene absent from a DATASET IS a grey cell, not a hole. Missing
  # (row, gene) pairs simply did not exist in the long table, so geom_raster drew nothing and the
  # panel background showed through -- indistinguishable from a fold change of exactly 1x, which
  # is white. Completing the grid makes "not measured in this atlas" a visible category.
  tm_rows <- tm_rows %>%
    tidyr::complete(rlab, gene) %>%
    dplyr::filter(!is.na(rlab), !is.na(gene))
  n_absent <- sum(is.na(tm_rows$log2_fc))

  p <- ggplot(tm_rows, aes(gene, rlab, fill = log2_fc)) +
    geom_raster() +
    # Not measured: pale hatched and keyed; under the rules, so block dividers stay whole, not a mid-grey that reads as data
    .hx_not_measured(dplyr::filter(tm_rows, is.na(.data$log2_fc)), "gene", "rlab") +
    # Row separators. 38+ rows at a 5 pt pitch with nothing between them is
    # what let a neighbouring row's red cell be read as EPG's, twice, on a claim this panel
    # never made. A hairline per row costs nothing and makes the row-to-label mapping exact.
    geom_hline(yintercept = seq_len(nrow(rl)) + 0.5, colour = "white", linewidth = 0.18) +
    geom_hline(yintercept = as.numeric(blk) + 0.5, colour = "grey15", linewidth = 0.5) +
    # the dashed rule is keyed on the legend line;
    # key reads 'NP-DCV threshold' (soma blocks are called on soma NP-DCV density
    { if (nrow(rich_line)) list(geom_segment(data = rich_line, inherit.aes = FALSE,
        aes(x = 0.5, xend = nrow(ord) + 0.5, y = y, yend = y, linetype = "NP-DCV threshold"),
        colour = house_col("accent"), linewidth = 0.55),
        scale_linetype_manual(values = c(`NP-DCV threshold` = "22"), name = NULL,
                              guide = guide_house_keys(nrow = 1, order = 2))) } +
    # Segments, not vlines: geom_vline spans the whole y range, so the family dividers would run
    # past the matrix to the panel edge. They stop at the matrix's bottom row.
    annotate("segment", x = vsep, xend = vsep, y = 0.5, yend = nrow(rl) + 0.5,
             colour = "grey15", linewidth = 0.5) +
    # x is the last gene level (a discrete scale refuses a bare number) nudged right of the
    # matrix; clip = "off" below lets it sit in the right margin.
    house_text(data = blk_lab, inherit.aes = FALSE,
               aes(x = as.character(ord$gene[nrow(ord)]), y = y, label = lab),
               nudge_x = 1.3, angle = 270, hjust = 0.5, vjust = 0.5, pt = HOUSE_PT$title, colour = "black") +   # plain, like a facet strip title
    # Diverging, centred on 1x (log2 0): a fold change has a defined unit, and the house
    # bright = high magma is for densities, not for signed ratios.
    # the house diverging ramp, the one every page uses
    # Three breaks, not five, and a bar wide enough for them: five labels under the default-width bar run together.
    # The dropped 1/4x and 4x are interpolable by eye; the ends and the centre are what carry meaning.
    # the one diverging ramp, white at 1x, capped ends labelled with <= / >= and the true x sign; grey is keyed
    # in the bar's title
    scale_fill_paper_div(midpoint = 0, limits = c(-NGD_CLIP, NGD_CLIP),
                         breaks = c(-4, 0, 4),
                         # fmt_fold labels (folds with x, never fractions): 0.062x | 1x | 16x
                         labels = c(paste0("\u2264", fmt_fold(2^-4)), fmt_fold(1), paste0("\u2265", fmt_fold(2^4))),
                         na.value = NA,   # not-measured cells are drawn by .hx_not_measured() below
                         guide = guide_house_bar(width_in = 0.6, order = 1),
                         # a short key title; "grey = not measured" and "* = uncertain atlas
                         # label" are stated in the legend, not in the bar's title
                         name = "expression fold change over atlas mean") +
    # No bottom annotation: the panel is the cell types versus their genes. The per-arm rho strip,
    # the test block and the per-gene ambient-read burden are not discarded: they are in the
    # sidecar and in the legend, which is where descriptive text belongs, not on the plot.
    # Family strip above the columns, the same device as `np_gene_coexpression_combined`'s matrix.
    geom_segment(data = strip, inherit.aes = FALSE, linewidth = 2.4,
                 aes(x = x - 0.5, xend = x + 0.5, y = nrow(rl) + 1, yend = nrow(rl) + 1,
                     colour = set)) +
    # Gene-family keys on the side bar: a grey or diverging heatmap carries its meaning in
    # coloured side bars.
                        # "arc capsid", not "arc_capsid"
    scale_colour_manual(values = c(neuropeptide = unname(paper.cols[["gene_peptide"]]),
                                   machinery    = unname(paper.cols[["gene_machinery"]]),
                                   discovered   = unname(paper.cols[["gene_discovered"]]),
                                   arc_capsid   = unname(paper.cols[["gene_arc_capsid"]])),
                        breaks = NGD_FAMILIES, name = NULL, guide = "none") +
    # the gene-group bar is labelled directly above itself, in each group's colour
    # (the last, two-column group is right-aligned to its block end, so it clears its neighbour)
    house_text(data = strip %>% dplyr::group_by(set) %>%
                 dplyr::summarise(xs = min(x) - 0.5, xe = max(x) + 0.5, x = mean(x), .groups = "drop") %>%  # ends before x is overwritten
                 dplyr::mutate(lab = unname(c(neuropeptide = "neuropeptide", machinery = "machinery",
                                             discovered = "machinery-tracking", arc_capsid = "Arc capsid")[as.character(set)]),
                               # the last block is right-aligned to its end, "machinery-tracking" left-aligned to its
                               # start (centred it runs into its neighbour), and the two-column
                               # "Arc capsid" sits one line higher, clear of both
                               last = set == NGD_FAMILIES[length(NGD_FAMILIES)],
                               left = set == "discovered",
                               x = ifelse(last, xe, ifelse(left, xs, x)), hj = ifelse(last, 1, ifelse(left, 0, 0.5)),
                               y = nrow(rl) + ifelse(set == "arc_capsid", 3.6, 1.9)),
               aes(x = x, y = y, label = lab, colour = set, hjust = hj), inherit.aes = FALSE, vjust = 0) +
    coord_cartesian(clip = "off") +
    labs(title = "The vesicle-rich cell types are not the ones expressing more neuropeptide genes",
         subtitle = paste(
           # Counted, not typed, so the sentence matches the number of row blocks drawn.
           sprintf("ONE ROW PER CELL TYPE in %d blocks named at the right edge (top to bottom: %s), ordered within each by the type's own DCV density (cell body NP-DCV density in the cell body blocks)",
                   length(.bn), paste(.NGD_DATASET_LABEL[rev(names(.bn))], collapse = "; ")),
           "(its DCV percentile within its dataset is in brackets after its name; bold = DCV-rich; * = a label",
           "the atlas marks uncertain). The gold-brown DASHED LINE in a block is the DCV-rich",
           "divide: types above it pass the fitted threshold (cell body blocks: the NP-DCV threshold), types below do not, and a block",
           "with no line has all or none of its types passing",
           paste0("(", paste(sprintf("%s %d of %d", n_rich$arm, n_rich$k, n_rich$n), collapse = ", "), ")."),
           "Color is each gene's expression in the type as a FOLD CHANGE over the mean of",
           "ALL cells in that atlas\n(ORN 3,833 and PN 3,633 cells, all stages; CX and NSC 288,018",
           "adult central-brain neurons), every atlas on counts-per-10k, log2(mean+1) minus",
           "log2(atlas mean+1), clipped at 1/16x-16x; pale hatched = no whole-atlas background",
           sprintf("(%s).", if (length(na_genes)) paste(na_genes, collapse = ", ") else "none"),
           # Also counted. Columns are ordered within a block by Ward.D2 linkage (`.ward_within`, above), not by rho
           # and not by expression level.
           sprintf("Columns run in %d blocks (strip): %s, each block ordered by Ward.D2 linkage on gene-gene expression correlation --",
                   length(levels(droplevels(factor(tm_rows$family, levels = NGD_FAMILIES)))),
                   paste(c("the curated neuropeptides", "the known machinery",
                           "the genes found to track the machinery (held out, Supplementary Data)",
                           "the Arc capsids, which are DCV LOOKALIKES rather than peptides"
                           )[seq_len(length(levels(droplevels(factor(tm_rows$family,
                                                                     levels = NGD_FAMILIES)))))],
                         collapse = "; ")),
           "so genes that co-vary sit together; a block of fewer than three genes keeps the",
           "expression ordering instead. If expression",
           "tracked vesicle load the top rows of each block would run red and the bottom",
           "blue; they do not.",
           # What is not drawn, named. A shorter row list with no explanation is
           # indistinguishable from an atlas that never had those types.
           .ngd_excluded_note(),
           sprintf("Gray striped cells are genes absent from that atlas (%d of %d), not a fold change of 1x;",
                   n_absent, nrow(tm_rows)),
           sprintf("a gene measured in fewer than %d of the %d blocks is not drawn (%s).", .min_arms, length(.row_arms),
                   if (length(cov_dropped)) paste(cov_dropped, collapse = ", ") else "none"),
           ambient_sentence),
         x = NULL, y = NULL) +
          # gene names italic
          # One face per row label, in factor-level order (bottom to top = rev(rl)). ggplot2 warns
          # that vectorised element_text is "not officially supported"; it renders correctly in 4.0
          # and ggtext's element_markdown cannot be loaded in this R (xfun mismatch), so this is the
          # working route, not a fallback.
          # Row labels in ink: a colour would restate the density the label already prints in
          # parentheses, at a legibility cost on white. DCV-rich rows are marked by the dashed
          # threshold rule.
    # theme_house(dense = TRUE): row and gene names at the 5 pt dense step;
    # one legend line below (colourbar + dashed divide)
    theme_house(dense = TRUE, legend = "bottom") +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
          axis.text.y = suppressWarnings(element_text(colour = house_col("ink"), face = rev(rl$rface))),
          axis.line = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(), legend.box.spacing = unit(.pu(4), "pt"),
          plot.margin = margin(.pu(12), 4, 4, 4))

  # h_main 14.4 is the page ceiling (14.4 * 0.625 = 9.0 in drawn, and the page trims under
  # that): ~120 cell-type rows plus the family strip need every bit of it.
  # label pitch at the dense step, measured against the printed panel (14.4 x 0.625 = 9.0 in, ~8.2 in of it rows;
  # ~5.4 in of the 6.85 in width for the gene columns) -- warns rather than shrinking type
  house_check_pitch(nrow(rl), 8.2, HOUSE_PT$dense, what = "S7 cell-type row", rotated = FALSE)
  house_check_pitch(nrow(ord), 5.4, HOUSE_PT$dense, what = "S7 gene column", rotated = TRUE)
  save_panel(p, "np_gene_dcv_correlation_combined", w = .hx_w(PAGE_W), h = 17.85,
             fig = "figure_1", h_main = 14.4)
  write_stat_sidecar("figures/figure_1/links/np_gene_dcv_correlation_combined",
    "Per-gene expression (fold over whole atlas) vs cell-type DCV density, five atlases",
    c("Fill = log2((type mean cp10k + 1) / (whole-atlas mean cp10k + 1)), python/single_cell/np_expression_vs_atlas.py.",
      "Rows = cell types with an EM measure, labels in ink; the dashed gold-brown rule marks DCV-rich (type median >= threshold:",
      sprintf("  cell body NP-DCV density %.3g [data/thresholds/peptidergic_threshold.rds], axonal per-um %.3g [data/thresholds/cell_dcv_threshold.rds]).",
              readRDS("data/thresholds/peptidergic_threshold.rds")$threshold,
              readRDS("data/thresholds/cell_dcv_threshold.rds")$threshold),
      "Columns = curated neuropeptides | known machinery | 15 held-out machinery-tracking genes | Arc capsids.",
      sprintf("Coverage rule: a gene is drawn only if measured in >= %d of the %d row blocks; dropped: %s.",
              .min_arms, length(.row_arms), if (length(cov_dropped)) paste(cov_dropped, collapse = ", ") else "none"),
      sprintf("Absent from atlas (gray striped): %d of %d cells.", n_absent, nrow(tm_rows)),
      "Per arm: Spearman rho of each gene's type-mean expression (cp10k) vs DCV density (cell body arms: cell body NP-DCV density; ORN: axonal), and the",
      "permutation family-wise 95% chance |rho| over the displayed genes (2,000 shuffles):",
      sprintf("  %-4s n = %2d types; strongest |rho| %.2f; chance %.2f; %d gene(s) clear it",
              lab$arm, lab$n_types, lab$top, lab$fwer_threshold, lab$n_clear),
      if (nrow(dropped)) paste("Atlas types with no FAFB measure (not drawn):",
                               paste(sprintf("%s:%s", dropped$arm, dropped$cell_type), collapse = ", ")) else ""),
    table = stat %>% dplyr::left_join(ord %>% dplyr::select(gene, family), by = "gene") %>%
      dplyr::arrange(arm, family, dplyr::desc(abs(rho))) %>%
      dplyr::mutate(rho = signif(rho, 3), fwer_threshold = signif(fwer_threshold, 3)))
  invisible(p)
}
