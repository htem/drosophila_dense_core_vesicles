#!/usr/bin/env Rscript
########################################################################
# #### Figure S17(g): how the genes correlate with one another         ####
########################################################################
# A heatmap of how the genes correlate with one another, across individual neuropeptides, processing genes and
# discovery genes: 59 genes shared by the atlases (30 neuropeptide precursors, 10 processing/packaging genes,
# 15 discovery genes: receptors, monoamine, gap junctions, an ion channel).
#
# Ordering is by family then by clustering within it, so the block structure a reader is looking
# for is visible, and the atlases share one ordering, because a heatmap re-ordered per facet
# cannot be read across.
#
# The order comes from Cachero, the better dataset, and Cachero is drawn first; the order is then applied to the
# other atlases. The agreement statistic in the sidecar is symmetric and does not depend on it.
#
# Input : data/derived/dcv_appearance/np_gene_coexpression_wide.csv (R/analysis/np_gene_coexpression_wide.R)
#   source("R/startup/load_light.R"); source("R/figures/panels_np_gene_coexpression.R")
#   build_np_gene_coexpression()
suppressMessages({ library(dplyr); library(ggplot2) })

NGC_SRC <- "data/derived/dcv_appearance/np_gene_coexpression_wide.csv"

#' Axis labels as plotmath: gene symbols italic, "DCV density" (the connectome measure) upright.
.ngc_gene_labels <- function(x) {
  esc <- gsub('"', '\\\\"', x)
  parse(text = ifelse(grepl("DCV", x), sprintf('plain("%s")', esc), sprintf('italic("%s")', esc)))
}

if (!exists(".hx_not_measured")) source("R/figures/house_soma_dcv_helpers.R")   # local house helpers (.hx_w: gutter-net saved width)
build_np_gene_coexpression <- function(slot_in = PAGE_W) {
  if (!file.exists(NGC_SRC))
    stop("S6(g): ", NGC_SRC, " absent -- run Rscript R/analysis/np_gene_coexpression_wide.R")
  cc <- readr::read_csv(NGC_SRC, show_col_types = FALSE)
  # "central brain", not "brain": the Allen subset is the central brain. Display only.
  cc$atlas <- sub("\\(brain\\)", "(central brain)", cc$atlas)
  fam <- cc %>% dplyr::distinct(gene = gene1, family = family1)
  # Lead arm on the left: order the facet strip explicitly rather than relying on alphabetical
  # order, which would put "Allen et al. (brain)" first by the letter A.
  # Facet order matches panel (d): nerve cord, central brain, optic lobe. A reader moving down
  # the page meets the three regions in the same order twice.
  .lv <- unique(as.character(cc$atlas))
  # Fourth arm, Özel: the adult optic atlas sits after the pupal
  # one, ranked by name rather than left to sort order ("Ö" sorts differently by locale).
  .rank <- function(x) dplyr::case_when(grepl("^Cachero", x) ~ 1, grepl("^Allen", x) ~ 2,
                                        grepl("^Kurmangaliyev", x) ~ 3, grepl("^(Ö|O)zel", x) ~ 4,
                                        TRUE ~ 5)
  cc$atlas <- factor(cc$atlas, levels = .lv[order(.rank(.lv), .lv)])
  # One ordering for every facet, from the Cachero arm: family blocks, clustered within each.
  # The lead arm is named positively: a negative test (e.g. "not Allen") matches every other arm once there are
  # more than two, so pivot_wider would see several rho values per gene pair and the clustering would fail.
  .lead <- cc %>% dplyr::filter(grepl("^Cachero", atlas))
  if (!nrow(.lead)) {
    warning("build_np_gene_coexpression: no Cachero atlas in ", NGC_SRC, " -- the ordering ",
            "FALLS BACK to whichever arm sorts first, which is NOT what was asked for ",
            "(ASB 2026-09-08). Check the `atlas` values.", call. = FALSE)
    .lead <- cc %>% dplyr::filter(as.character(atlas) == levels(cc$atlas)[1])
  }
  m <- .lead %>% dplyr::select(gene1, gene2, rho) %>%
    tidyr::pivot_wider(names_from = gene2, values_from = rho) %>% as.data.frame()
  rownames(m) <- m$gene1; m$gene1 <- NULL
  m <- as.matrix(m[fam$gene, fam$gene, drop = FALSE])
  # DCV last, as its own block at the end of the ordering.
  # The S4e hits follow the discovery block as its own sub-block (part of "discovery"): same family colour, named
  # "S4e hits" on the strip, clustered within itself.
  ord <- unlist(lapply(c("machinery", "neuropeptide", "discovery", "S4e", "DCV"), function(f) {
    g <- fam$gene[fam$family == f]
    g <- g[g %in% rownames(m)]
    if (length(g) < 3) return(g)
    sub <- m[g, g, drop = FALSE]; sub[!is.finite(sub)] <- 0
    g[stats::hclust(stats::as.dist(1 - sub), method = "average")$order]
  }))
  cc$gene1 <- factor(cc$gene1, levels = ord)
  cc$gene2 <- factor(cc$gene2, levels = rev(ord))
  cc <- cc %>% dplyr::filter(!is.na(gene1), !is.na(gene2))
  # every gene pair in every atlas, so a gene an atlas does not carry draws as an NA (grey, keyed) cell rather than
  # as page-white background. Plot-only: the rho values are unchanged.
  cc_plot <- tidyr::complete(cc, atlas, gene1, gene2)
  lim <- as.numeric(stats::quantile(abs(cc$rho[cc$gene1 != cc$gene2]), 0.99, na.rm = TRUE))
  lim <- ceiling(lim * 10) / 10   # a round cap (a value like +/-0.59 reads as data-driven); cells beyond it squish
  # family boundaries, drawn so the three blocks are visible without a second colour scale
  fl <- fam$family[match(ord, fam$gene)]
  brk <- which(utils::head(fl, -1) != utils::tail(fl, -1)) + 0.5

  # Family colour bar: colour bars show the gene groups. The dark rules alone mark where a block ends but not
  # which block it is, and the gene labels are the smallest type on the page. A strip along the top, named in
  # place, is the same device figure_S6 uses for the same three families.
  # Not a second fill scale: `fill` is spent on rho, so the strip takes its colours from paper.cols by key,
  # never a literal hex.
  .n <- length(ord)
  # Gene-family keys, as on S6's side bar and figure 1(m); the
  # DCV row takes the gold-brown `dcv` key, the paper's colour for DCV identity.
  .key <- c(machinery = "gene_machinery", neuropeptide = "gene_peptide",
            discovery = "gene_discovered", S4e = "gene_discovered", DCV = "dcv")
  # Short labels. "processing machinery" is wider than the 10-gene machinery block and would be
  # clipped by the panel edge; the full names are in the subtitle.
  .lab <- c(machinery = "machinery", neuropeptide = "precursors", discovery = "discovery",
            S4e = "S5e hits", DCV = "DCV")
  # Build the strip as a data frame, not with annotate(): `match(ord, fam$gene)` leaves NA for any ordered gene
  # missing from `fam`, and each NA splits a block, so rle() sees more runs than blocks. A frame makes that visible
  # and lets the NAs be dropped explicitly rather than silently colouring a gap.
  .fam_df <- tibble::tibble(gene = ord, family = fl, pos = seq_along(ord)) %>%
    dplyr::filter(!is.na(.data$family))
  if (nrow(.fam_df) < length(ord))
    warning("build_np_gene_coexpression: ", length(ord) - nrow(.fam_df), " of ", length(ord),
            " ordered genes have NO family in the wide table -- they are left UNSTRIPED rather ",
            "than absorbed into a neighboring block. Check family1 in ", NGC_SRC, ".",
            call. = FALSE)
  .strip <- .fam_df %>%
    dplyr::group_by(.data$family) %>%
    dplyr::summarise(xmin = min(.data$pos) - 0.5, xmax = max(.data$pos) + 0.5,
                     .groups = "drop") %>%
    # a sliver of white between discovery and its S4e sub-block, which share a colour
    dplyr::mutate(xmin = ifelse(.data$family == "S4e", .data$xmin + 0.35, .data$xmin)) %>%
    dplyr::mutate(
      fill = vapply(as.character(.data$family), function(f)
        if (f %in% names(.key)) unname(paper.cols[[.key[[f]]]])
        else unname(paper.cols[["matched_null"]]), character(1)),
      lab = ifelse(as.character(.data$family) %in% names(.lab),
                   unname(.lab[as.character(.data$family)]), as.character(.data$family)),
      ymin = .n + 0.8, ymax = .n + 2.2, xmid = (.data$xmin + .data$xmax) / 2) %>%
    dplyr::arrange(.data$xmin) %>%
    dplyr::mutate(hj = dplyr::case_when(dplyr::row_number() == 1 ~ 0,
                                        dplyr::row_number() == dplyr::n() ~ 1,
                                        TRUE ~ 0.5),
                  # Half a column inside the block, not on its edge. Anchored exactly at xmin
                  # the first label's leading letter sits on the panel boundary and the device
                  # clips it. The same applies to the last block against the right edge.
                  xlab = dplyr::case_when(.data$hj == 0 ~ .data$xmin + 0.5,
                                          .data$hj == 1 ~ .data$xmax - 0.5,
                                          TRUE ~ .data$xmid),
                  # A block narrower than its own label gets no label. The DCV block is one
                  # column wide, so its text would overrun its neighbour and fuse two block names
                  # into one word. The colour bar still marks the block, and the axis tick beneath it already says
                  # "DCV count", so nothing is lost by leaving the strip text off. Threshold in
                  # gene-columns, judged against the drawn width at this slot.
                  lab = ifelse((.data$xmax - .data$xmin) < 3, "", .data$lab))
  # Replicate the strip per facet. Layer data carrying no facetting variable is drawn in every
  # panel, so the frame would multiply at render time while `fill = .strip$fill` kept its length (the
  # facet trap that annotate() also falls into); supplying `atlas` explicitly is the fix, and it
  # also guarantees the strip sits identically over every matrix, which is the point of sharing
  # one gene ordering.
  # It must be a factor with cc's levels: `crossing()` returns a sorted character column,
  # and facet_wrap unions the facetting variable across every layer, so a character `atlas` on
  # this layer would silently re-sort the facets alphabetically and undo the lead-arm order set above.
  .strip <- tidyr::crossing(.strip, atlas = levels(cc$atlas)) %>%
    dplyr::mutate(atlas = factor(.data$atlas, levels = levels(cc$atlas)))
  .unknown <- setdiff(unique(as.character(.strip$family)), names(.key))
  if (length(.unknown))
    warning("build_np_gene_coexpression: no colour key for family ",
            paste(.unknown, collapse = ", "), " -- that strip is Gray, not silently colored ",
            "as a neighbour. Add a key to `.key` and to settings/paper_colours.csv.",
            call. = FALSE)

  # Gene names at 5 pt need every other slot: at ~3.8 pt pitch, 5 pt names overprint, so a
  # name is kept only two or more slots after the last kept one, machinery genes and the DCV row first, then the rest.
  .pri <- ord[fl %in% c("machinery", "DCV") | ord %in% c("Nplp1")]
  .keep <- character(0); .last <- -Inf
  for (.i in seq_along(ord)) if (.i - .last >= 2 && (ord[.i] %in% .pri || !any(ord[.i + 1] %in% .pri))) {
    .keep <- c(.keep, ord[.i]); .last <- .i }
  .lab_sub <- function(x) { l <- .ngc_gene_labels(x); l[!(x %in% .keep)] <- expression(""); l }
  p <- ggplot(cc_plot, aes(gene1, gene2, fill = rho)) +
    geom_raster() +
    # Not measured: pale hatched tiles with their own key swatch (as in S6), not a mid-grey; under the block rules
    .hx_not_measured(dplyr::filter(cc_plot, is.na(.data$rho)), "gene1", "gene2", linewidth = 0.12, order = 2) +
    # Segments, not vline/hline. geom_vline spans the whole panel including the family strip and
    # its labels above the data, so a boundary rule would draw through a strip label.
    # The rules belong to the matrix, so they stop at its edge.
    annotate("segment", x = brk, xend = brk, y = 0.5, yend = length(ord) + 0.5,
             colour = "grey20", linewidth = 0.35) +
    annotate("segment", y = length(ord) - brk + 1, yend = length(ord) - brk + 1,
             x = 0.5, xend = length(ord) + 0.5, colour = "grey20", linewidth = 0.35) +
    geom_rect(data = .strip, inherit.aes = FALSE,
              aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax),
              fill = .strip$fill, colour = NA) +
    # Anchor the end blocks inward. A centred label on a one-column block at the right edge runs
    # off the panel. First block left-aligned at its start, last block right-aligned at its end, everything else
    # centred.
    # hjust as a parameter, in its own layer: inside aes() it is silently ignored. A separate layer with
    # hjust = 1 as a geom parameter is the form ggplot honours.
    # Same baseline as the centred labels, so the edge labels do not float above the others.
    # the same family blocks down the left edge, so rows read without gene names
    geom_rect(data = .strip, inherit.aes = FALSE,
              aes(ymin = .n - .data$xmax + 1, ymax = .n - .data$xmin + 1, xmin = -1.6, xmax = -0.2),
              fill = .strip$fill, colour = NA) +
    # Group labels on the strip at 6 pt: 238 gene ticks would print at 3.25 pt (~60 genes per facet
    # need ~4.5 in of axis at 5 pt and a facet has ~3 in). The gene order is written to the stats sidecar.
    house_text(data = dplyr::filter(.strip, .data$hj == 0.5), inherit.aes = FALSE,
               aes(x = .data$xmid, y = .data$ymax + 0.4, label = .data$lab), colour = "black", vjust = 0, hjust = 0.5) +
    house_text(data = dplyr::filter(.strip, .data$hj == 1), inherit.aes = FALSE,
               aes(x = .data$xmax, y = .data$ymax + 0.4, label = .data$lab), colour = "black", vjust = 0, hjust = 1) +
    house_text(data = dplyr::filter(.strip, .data$hj == 0), inherit.aes = FALSE,
               aes(x = .data$xmin, y = .data$ymax + 0.4, label = .data$lab), colour = "black", vjust = 0, hjust = 0) +
    # Two by two with four atlases. The panel needs a lot of space: side by side, each matrix gets
    # too little pitch for its ~59 genes, and stacked four high each gets ~1.4 in of drawn height
    # (1.7 pt of y pitch). A 2x2 grid makes each matrix close to square (a
    # correlation matrix is symmetric, so equal pitch on both axes is the natural shape), and
    # facet_wrap draws y labels on the left column and x labels on the bottom row only, so the
    # label furniture is paid once per axis, not per matrix. Reading order: nerve
    # cord, central brain, then the two optic atlases side by side, pupal then adult.
    facet_wrap(~ atlas, ncol = 2, axes = "margins") +   # levels set above so Cachero (the lead arm) is first
                         # One line, at the bottom: on the right a two-line title
                         # runs off the page edge.
                         # the one diverging ramp, capped ends labelled <= / >=, NA keyed in the title
    scale_fill_paper_div(midpoint = 0, limits = c(-lim, lim), breaks = c(-lim, 0, lim),
                         labels = cap_labels(-lim, lim), na.value = NA,   # not measured: .hx_not_measured() below
                         name = "Spearman \u03c1 between genes",   # no definition in the key
                         guide = guide_house_bar(width_in = 0.6, order = 1)) +
    labs(title = "How the genes co-express, across three families and four atlases",
         # four atlases, described as drawn
         subtitle = paste("Gene-by-gene Spearman correlation over populations in four atlases: Cachero's",
                          "nerve-cord hemilineages, Allen's central-brain populations, Kurmangaliyev's pupal",
                          "optic-lobe cell types and \u00d6zel's adult optic-lobe populations. One gene order,",
                          "set by the Cachero arm and clustered within each family, is applied to all four, so",
                          "the same cell compares the same gene pair. Blocks, named on the color bar along the",
                          "top: processing machinery, neuropeptide precursors and discovery genes (receptors,",
                          "monoamine, gap junctions), the discovery block followed by the genes Figure S5e names",
                          "as tracking vesicle load across nerve-cord hemilineages (S5e hits). The DCV row and",
                          "column is the connectome measure, median cell body DCV density per population, where the",
                          "atlas's populations have one. Gray striped cells, genes absent from that atlas. Genes are",
                          "named on the outer edges only, and only where the pitch allows; the full order is in",
                          "the stats sidecar."),
         x = NULL, y = NULL) +
    # Top expansion holds the strip and its label: 4.6 clears the ascenders of the strip labels
    # (all on the +0.4 baseline) and leaves the rest of the band to the matrices.
    # Gene names italic; the one non-gene level stays upright.
    # Room on the right for the last strip label: the DCV block is one column at the panel edge,
    # so a centred label overflows and `hjust` inside aes() is silently ignored. Widening the x expansion
    # is the fix that does not depend on an aesthetic being honoured.
    # Label size. `pt_size()` returns millimetres, which is what a geom `size=` wants;
    # `element_text(size=)` takes points, so axis text uses `pt_theme()`.
    scale_y_discrete(expand = expansion(add = c(0.6, 4.6)), labels = .lab_sub) +
    scale_x_discrete(expand = expansion(add = c(2.2, 3.0)), labels = .lab_sub) +
    theme_house(legend = "bottom") +
    # Gene names shown at 5 pt (readers can zoom), on the grid's outer edges (facet axes = "margins")
    theme(axis.text = element_text(size = pt_theme(HOUSE_PT$dense), colour = house_col("ink")),
          axis.text.x = element_text(size = pt_theme(HOUSE_PT$dense), angle = 90, hjust = 1, vjust = 0.5),
          axis.ticks = element_blank(), axis.line = element_blank(),
          panel.spacing.x = grid::unit(0.25, "in"),
          panel.grid = element_blank(),
          legend.box = "horizontal")   # strips: theme_house() 7 pt bold, left
  w <- .hx_w(slot_in)   # (slot - 8 pt tag gutter) / 0.625
  # Height. h_main 10.2: each matrix keeps the full page width and gets as much height as the
  # 9.0 in page leaves beside (b) and (c) at the fixed 0.625 scale. The y labels (59 genes per
  # matrix) are the over-subscribed axis and stay below any legibility floor; (c) shows a subset
  # (.keep), so its slightly tighter pitch still keeps them apart.
  save_panel(p, "np_gene_coexpression_combined", w = w, h = 10.9, fig = "figure_1", h_main = 10.2)
  st <- file.path("figures", "figure_1", "links", "np_gene_coexpression_combined_stats.txt")
  # Every pairwise agreement, and the atlas count read from the data: with several atlases there is one
  # number per pair and they are not interchangeable.
  # Per-pair complete cases: a global na.omit() over every atlas column would cut each pair down to the gene
  # pairs all atlases share, so an atlas that lacks a few genes (Ozel has no Cadps, Eh, Orcokinin or SP) would
  # move every other pair's number. The DCV row is excluded: it is not a gene, and it exists only in some arms.
  agree <- cc %>% dplyr::filter(gene1 != gene2, !grepl("^DCV", gene1), !grepl("^DCV", gene2)) %>%
    dplyr::select(gene1, gene2, atlas, rho) %>%
    tidyr::pivot_wider(names_from = atlas, values_from = rho)
  .acols <- intersect(levels(cc$atlas), names(agree))
  .pairs <- if (length(.acols) >= 2) utils::combn(.acols, 2, simplify = FALSE) else list()
  .lines <- vapply(.pairs, function(pr) {
    ok <- is.finite(agree[[pr[1]]]) & is.finite(agree[[pr[2]]])
    sprintf("  %-34s vs %-34s rho = %+.3f over %d gene pairs", pr[1], pr[2],
            suppressWarnings(stats::cor(agree[[pr[1]]][ok], agree[[pr[2]]][ok],
                                        method = "spearman")), sum(ok))
  }, character(1))
  writeLines(c(sprintf("Gene x gene co-expression, three families, %d atlases", length(.acols)),
               "----------------------------------------------------------",
               paste("Date:", format(Sys.time())),
               sprintf("%d genes: %s", length(ord),
                       paste(sprintf("%d %s", table(factor(fl, levels = c("machinery","neuropeptide","discovery","S4e"))),
                                     c("machinery","neuropeptide","discovery","S4e hits")), collapse = ", ")),
               sprintf("S4e hits (data/derived/single_cell/expression_added_genes.csv, source 'S4e ...'), measured per atlas: %s.",
                       paste(vapply(levels(cc$atlas), function(a) {
                         g <- unique(as.character(cc$gene1[cc$atlas == a & cc$family1 == "S4e" & is.finite(cc$rho)]))
                         sprintf("%s %d of %d", a, length(g), sum(fl == "S4e", na.rm = TRUE)) }, character(1)),
                         collapse = "; ")),
               "  Allen S4e pairs: S4e counts recovered from allen_percell_expr_brain_added.csv.gz and thinned to the",
               "  same target depth as the dsexpr_ columns (R/analysis/np_gene_coexpression_wide.R .s4e_allen); partners from the current",
               "  cache, whose own pairs differ from the committed np_gene_crosscorrelation.csv thinning (see its run log).",
               sprintf("Gene order on both axes (the panel names blocks, not genes): %s", paste(ord, collapse = ", ")),
               "Off-diagonal agreement (Spearman over gene pairs), every pair of atlases:",
               .lines,
               "THESE ARE WEAK. An agreement of ~0.2-0.3 on the pairwise structure supports",
               "'a weakly reproducible positive block', NOT 'one co-expressed programme' --",
               "the manuscript wording is stronger than this statistic (external review M6).",
               "A further caveat NOT yet corrected: mean_cp10k values are shares of a fixed",
               "total, so gene-gene correlations over pseudobulk carry a positive compositional",
               "bias, which is why the whole matrix renders red. A centerd log-ratio transform",
               "before correlating is the standard remedy and has not been applied.",
               "Correlated over populations in every arm (Allen subclusters; Cachero",
               "hemilineages; Kurmangaliyev cell types; Ozel adult populations -- see",
               "data/single_cell/ozel_adult_type_gene_pseudobulk.csv `unit` for whether those",
               "are named cell types or numeric clusters)."), st)
  message("wrote ", st, "  (", length(.pairs), " pairwise agreement(s))")
  invisible(p)
}
if (identical(environment(), globalenv())) invisible(build_np_gene_coexpression())
