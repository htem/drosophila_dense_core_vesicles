#!/usr/bin/env Rscript
########################################################################
#### Figure S17(g): how the genes correlate WITH ONE ANOTHER          ####
########################################################################
# ASB, 2026-09-01: "in figure_S19g, I want to see how the gene correlate with one another! A
# heatmap would be best, similar to what we had before!!" -- and, earlier the same day, "we do want
# individual neuropeptides, processign genes and discovering genes in figure_S17g."
#
# Both instructions together: the old heatmap's KIND, with the gene set widened from the ten
# machinery genes to all three families. 59 genes shared by both atlases -- 30 neuropeptide
# precursors, 10 processing/packaging genes, 15 discovery genes (receptors, monoamine, gap
# junctions, an ion channel).
#
# I BUILT THE WRONG PANEL FIRST and it is worth recording why, because the instruction did not
# change: "individual neuropeptides, processing genes and discovering genes in S5(g)" was read as
# "per-gene rho against DCV", which is the axis 3(c) uses. It meant the three FAMILIES belong in
# the co-expression heatmap. A panel that answers a different question with the same genes looks
# right at a glance, which is exactly why it survived a build.
#
# ORDERING IS BY FAMILY THEN BY CLUSTERING WITHIN IT, so the block structure a reader is looking
# for is visible, and the two atlases share ONE ordering -- because a heatmap re-ordered per facet
# cannot be read across.
#
# THE ORDER COMES FROM CACHERO, AND CACHERO IS DRAWN FIRST (ASB, 2026-09-08: "Swap the positions
# of the Allen and Cachero data in S5 f, and have Cachero lead the organisation then applied to
# Allen since it is the better dataset"). Allen has more populations behind it, but ASB's call is
# that population count is not the same thing as data quality here. The agreement statistic in the sidecar is symmetric and does not
# move -- only the axis order and which facet sits on the left.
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

if (!exists(".hx_not_measured")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
build_np_gene_coexpression <- function(slot_in = PAGE_W) {
  if (!file.exists(NGC_SRC))
    stop("S6(g): ", NGC_SRC, " absent -- run Rscript R/analysis/np_gene_coexpression_wide.R")
  cc <- readr::read_csv(NGC_SRC, show_col_types = FALSE)
  # "central brain", not "brain" (ASB 2026-11-03, todo S7b): the Allen subset is the central brain. Display only.
  cc$atlas <- sub("\\(brain\\)", "(central brain)", cc$atlas)
  fam <- cc %>% dplyr::distinct(gene = gene1, family = family1)
  # LEAD ARM ON THE LEFT: order the facet strip explicitly rather than relying on alphabetical
  # order, which put "Allen et al. (brain)" first purely by the letter A.
  # FACET ORDER MATCHES PANEL (d): nerve cord, central brain, optic lobe. A reader moving down
  # the page meets the three regions in the same order twice.
  .lv <- unique(as.character(cc$atlas))
  # Fourth arm (ASB, 2026-10-16: "Add Özel to S7(a)"): the ADULT optic atlas sits after the pupal
  # one, ranked by name rather than left to sort order -- "Ö" sorts differently by locale.
  .rank <- function(x) dplyr::case_when(grepl("^Cachero", x) ~ 1, grepl("^Allen", x) ~ 2,
                                        grepl("^Kurmangaliyev", x) ~ 3, grepl("^(Ö|O)zel", x) ~ 4,
                                        TRUE ~ 5)
  cc$atlas <- factor(cc$atlas, levels = .lv[order(.rank(.lv), .lv)])
  # ONE ordering for every facet, FROM THE CACHERO ARM: family blocks, clustered within each.
  # `!grepl("^Allen", ...)` was the old test and it broke the moment a THIRD atlas arrived
  # (ASB, 2026-09-09: "Add optic to c"): it matched cord AND optic, so pivot_wider saw two rho
  # values per gene pair, returned list-columns, and the clustering died in `is.finite(sub)`
  # with "default method not implemented for type 'list'" -- an error naming a type, not a
  # cause. Name the lead arm positively so adding a fourth cannot repeat it.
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
  # DCV LAST, as its own block on the end of the ordering (ASB: "a separate group").
  # THE S4e HITS (ASB 2026-11-10: "add the S4e hits to figure S7 ... as part of 'discovery'") follow the discovery
  # block as its own sub-block: same family colour, named "S4e hits" on the strip, clustered within itself.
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
  # as page-white background (review S7 b). Plot-only: the rho values are unchanged.
  cc_plot <- tidyr::complete(cc, atlas, gene1, gene2)
  lim <- as.numeric(stats::quantile(abs(cc$rho[cc$gene1 != cc$gene2]), 0.99, na.rm = TRUE))
  lim <- ceiling(lim * 10) / 10   # a round cap (review S7 b: +/-0.59 read as data-driven); cells beyond it squish
  # family boundaries, drawn so the three blocks are visible without a second colour scale
  fl <- fam$family[match(ord, fam$gene)]
  brk <- which(utils::head(fl, -1) != utils::tail(fl, -1)) + 0.5

  # FAMILY COLOUR BAR (ASB, 2026-09-08: "we should use color bars to show the gene groups in
  # figure_S17f"). The dark rules alone mark WHERE a block ends but not WHICH block it is, and the
  # gene labels are the smallest type on the page, so the reader had to count. A strip along the
  # top, named in place, is the same device figure_S6 already uses for the same three families.
  # NOT a second fill scale: `fill` is spent on rho, so the strip is drawn with annotate() and
  # takes its colours from paper.cols by key -- never a literal hex.
  .n <- length(ord)
  # GENE-FAMILY KEYS (colour restore, ASB 2026-10-16), as on S6's side bar and figure 1(m); the
  # DCV row takes the gold-brown `dcv` key, the paper's colour for DCV identity.
  .key <- c(machinery = "gene_machinery", neuropeptide = "gene_peptide",
            discovery = "gene_discovered", S4e = "gene_discovered", DCV = "dcv")
  # SHORT labels. "processing machinery" is wider than the 10-gene machinery block and was
  # clipped by the panel edge ("cessing machinery"); the full names are in the subtitle.
  .lab <- c(machinery = "machinery", neuropeptide = "precursors", discovery = "discovery",
            S4e = "S5e hits", DCV = "DCV")
  # BUILD THE STRIP AS A DATA FRAME, not with annotate(). The first attempt used rle(fl) and
  # died with "Aesthetics must be either length 1 or the same as the data (6)": `fl` has SIX
  # runs, not three, because `match(ord, fam$gene)` leaves NA for any ordered gene missing from
  # `fam`, and each NA splits a block. A frame makes that visible and lets the NAs be dropped
  # explicitly rather than silently colouring a gap.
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
                  # HALF A COLUMN INSIDE THE BLOCK, not on its edge. Anchored exactly at xmin
                  # the first label's leading letter sits on the panel boundary and the device
                  # clips it -- "machinery" printed as "achinery" in the cord facet. The same
                  # applies to the last block against the right edge.
                  xlab = dplyr::case_when(.data$hj == 0 ~ .data$xmin + 0.5,
                                          .data$hj == 1 ~ .data$xmax - 0.5,
                                          TRUE ~ .data$xmid),
                  # A BLOCK NARROWER THAN ITS OWN LABEL GETS NO LABEL. The DCV block is ONE
                  # column wide, so its text overran its neighbour and the strip read
                  # "discoveryDCV" -- two block names fused into a word that names neither. The
                  # colour bar still marks the block, and the axis tick beneath it already says
                  # "DCV count", so nothing is lost by leaving the strip text off. Threshold in
                  # gene-columns, judged against the drawn width at this slot.
                  lab = ifelse((.data$xmax - .data$xmin) < 3, "", .data$lab))
  # REPLICATE THE STRIP PER FACET. Layer data carrying no facetting variable is drawn in EVERY
  # panel, so a 3-row frame became 6 rows at render time while `fill = .strip$fill` stayed
  # length 3 -- "Aesthetics must be either length 1 or the same as the data (6)". This is the
  # facet trap that annotate() also falls into; supplying `atlas` explicitly is the fix, and it
  # also guarantees the strip sits identically over both matrices, which is the point of sharing
  # one gene ordering.
  # ...AND IT MUST BE A FACTOR WITH cc'S LEVELS. `crossing()` returns a sorted CHARACTER column,
  # and facet_wrap unions the facetting variable across every layer -- so a character `atlas` on
  # this layer silently re-sorted the strip alphabetically and put Allen back on the left, undoing
  # the lead-arm order set above. The panel still built and looked plausible; only opening it
  # showed the swap had come undone.
  .strip <- tidyr::crossing(.strip, atlas = levels(cc$atlas)) %>%
    dplyr::mutate(atlas = factor(.data$atlas, levels = levels(cc$atlas)))
  .unknown <- setdiff(unique(as.character(.strip$family)), names(.key))
  if (length(.unknown))
    warning("build_np_gene_coexpression: no colour key for family ",
            paste(.unknown, collapse = ", "), " -- that strip is Gray, not silently colored ",
            "as a neighbour. Add a key to `.key` and to settings/paper_colours.csv.",
            call. = FALSE)

  # GENE NAMES AT 5 pt NEED EVERY OTHER SLOT (style review 2026-11-09): at ~3.8 pt pitch, 5 pt names overprint, so a
  # name is kept only two or more slots after the last kept one, machinery genes and the DCV row first, then the rest.
  .pri <- ord[fl %in% c("machinery", "DCV") | ord %in% c("Nplp1")]
  .keep <- character(0); .last <- -Inf
  for (.i in seq_along(ord)) if (.i - .last >= 2 && (ord[.i] %in% .pri || !any(ord[.i + 1] %in% .pri))) {
    .keep <- c(.keep, ord[.i]); .last <- .i }
  .lab_sub <- function(x) { l <- .ngc_gene_labels(x); l[!(x %in% .keep)] <- expression(""); l }
  p <- ggplot(cc_plot, aes(gene1, gene2, fill = rho)) +
    geom_raster() +
    # NOT MEASURED: pale hatched tiles with their own key swatch (ASB 2026-11-10, with S6), not a mid-grey; under the block rules
    .hx_not_measured(dplyr::filter(cc_plot, is.na(.data$rho)), "gene1", "gene2", linewidth = 0.12, order = 2) +
    # SEGMENTS, NOT vline/hline. geom_vline spans the whole panel INCLUDING the family strip and
    # its labels above the data, and the discovery|DCV boundary was drawing straight through the
    # "V" of "DCV" -- which reads as a clipped label, and is why three attempts at hjust and scale
    # expansion changed nothing. The rules belong to the matrix, so they stop at its edge.
    annotate("segment", x = brk, xend = brk, y = 0.5, yend = length(ord) + 0.5,
             colour = "grey20", linewidth = 0.35) +
    annotate("segment", y = length(ord) - brk + 1, yend = length(ord) - brk + 1,
             x = 0.5, xend = length(ord) + 0.5, colour = "grey20", linewidth = 0.35) +
    geom_rect(data = .strip, inherit.aes = FALSE,
              aes(xmin = .data$xmin, xmax = .data$xmax, ymin = .data$ymin, ymax = .data$ymax),
              fill = .strip$fill, colour = NA) +
    # ANCHOR THE END BLOCKS INWARD. A centred label on a one-column block at the right edge runs
    # off the panel -- "DCV" rendered as "DC". First block left-aligned at its start, last block
    # right-aligned at its end, everything else centred.
    # hjust AS A PARAMETER, in its own layer. Inside aes() it was silently ignored and the
    # one-column DCV block at the right edge kept drawing as "DC" -- three attempts (scale
    # expansion, aes hjust) all failed because the aesthetic never took. A separate layer with
    # hjust = 1 as a geom parameter is the form ggplot honours.
    # SAME BASELINE AS THE CENTRED LABELS (S7 aesthetic review, 2026-10-16): the edge labels sat at
    # +1.1 against +0.4, so "machinery" floated visibly above "precursors" and "discovery".
    # the same family blocks down the LEFT edge, so rows read without gene names
    geom_rect(data = .strip, inherit.aes = FALSE,
              aes(ymin = .n - .data$xmax + 1, ymax = .n - .data$xmin + 1, xmin = -1.6, xmax = -0.2),
              fill = .strip$fill, colour = NA) +
    # GROUP LABELS, NOT GENE NAMES (review must-fix S7 b): 238 gene ticks printed at 3.25 pt; ~60 genes per facet
    # need ~4.5 in of axis at 5 pt and a facet has ~3 in. The block names stand on the strip at 6 pt; the gene order
    # is written to the stats sidecar.
    house_text(data = dplyr::filter(.strip, .data$hj == 0.5), inherit.aes = FALSE,
               aes(x = .data$xmid, y = .data$ymax + 0.4, label = .data$lab), colour = "black", vjust = 0, hjust = 0.5) +
    house_text(data = dplyr::filter(.strip, .data$hj == 1), inherit.aes = FALSE,
               aes(x = .data$xmax, y = .data$ymax + 0.4, label = .data$lab), colour = "black", vjust = 0, hjust = 1) +
    house_text(data = dplyr::filter(.strip, .data$hj == 0), inherit.aes = FALSE,
               aes(x = .data$xmin, y = .data$ymax + 0.4, label = .data$lab), colour = "black", vjust = 0, hjust = 0) +
    # TWO BY TWO WITH FOUR ATLASES. The panel needs a lot of space: side by side, each matrix gets
    # too little pitch for its ~59 genes, and stacked four high each gets ~1.4 in of drawn height
    # (1.7 pt of y pitch). A 2x2 grid makes each matrix close to SQUARE (a
    # correlation matrix is symmetric, so equal pitch on both axes is the natural shape), and
    # facet_wrap draws y labels on the left column and x labels on the bottom row only, so the
    # label furniture is paid once per axis, not per matrix. Reading order: nerve
    # cord, central brain, then the two optic atlases side by side, pupal then adult.
    facet_wrap(~ atlas, ncol = 2, axes = "margins") +   # levels set above so Cachero (the lead arm) is first
                         # ONE LINE, AT THE BOTTOM: on the right a two-line title
                         # runs off the page edge.
    # the one diverging ramp, capped ends labelled <= / >=, NA keyed in the title (review S7 b: white NA rows unkeyed)
    scale_fill_paper_div(midpoint = 0, limits = c(-lim, lim), breaks = c(-lim, 0, lim),
                         labels = cap_labels(-lim, lim), na.value = NA,   # not measured: .hx_not_measured() below
                         name = "Spearman \u03c1 between genes",   # no definition in the key (style spec 2026-11-09)
                         guide = guide_house_bar(width_in = 0.6, order = 1)) +
    labs(title = "How the genes co-express, across three families and four atlases",
         # FOUR ATLASES, described as drawn (style review 2026-11-09: the subtitle still described two)
         subtitle = paste("Gene-by-gene Spearman correlation over populations in four atlases: Cachero's",
                          "nerve-cord hemilineages, Allen's central-brain populations, Kurmangaliyev's pupal",
                          "optic-lobe cell types and \u00d6zel's adult optic-lobe populations. One gene order,",
                          "set by the Cachero arm and clustered within each family, is applied to all four, so",
                          "the same cell compares the same gene pair. Blocks, named on the color bar along the",
                          "top: processing machinery, neuropeptide precursors and discovery genes (receptors,",
                          "monoamine, gap junctions), the discovery block followed by the genes Figure S5e names",
                          "as tracking vesicle load across nerve-cord hemilineages (S5e hits). The DCV row and",
                          "column is the connectome measure, median soma DCV density per population, where the",
                          "atlas's populations have one. Gray striped cells, genes absent from that atlas. Genes are",
                          "named on the outer edges only, and only where the pitch allows; the full order is in",
                          "the stats sidecar."),
         x = NULL, y = NULL) +
    # TOP EXPANSION HOLDS THE STRIP *AND ITS LABEL*: 4.6 clears the ascenders of the strip labels
    # (all on the +0.4 baseline) and leaves the rest of the band to the matrices.
    # GENE NAMES ITALIC; the one non-gene level stays upright.
    # ROOM ON THE RIGHT for the last strip label. The DCV block is ONE column at the panel edge,
    # so a centred label overflows and `hjust` inside aes() is silently ignored -- "DCV" draws as
    # "DC". Widening the x expansion is the fix that does not depend on an aesthetic being honoured.
    # LABEL SIZE. `pt_size()` returns MILLIMETRES, which is what a geom `size=` wants;
    # `element_text(size=)` takes POINTS, so axis text uses `pt_theme()`.
    scale_y_discrete(expand = expansion(add = c(0.6, 4.6)), labels = .lab_sub) +
    scale_x_discrete(expand = expansion(add = c(2.2, 3.0)), labels = .lab_sub) +
    theme_house(legend = "bottom") +
    # GENE NAMES BACK (ASB 2026-11-03: "we do need to see them. Small text is fine ... people will zoom"): deliberately below the 5 pt floor.
    # 5 pt gene names (the floor; they were 2.8 pt), on the grid's OUTER edges (facet axes = "margins")
    theme(axis.text = element_text(size = pt_theme(HOUSE_PT$dense), colour = house_col("ink")),
          axis.text.x = element_text(size = pt_theme(HOUSE_PT$dense), angle = 90, hjust = 1, vjust = 0.5),
          axis.ticks = element_blank(), axis.line = element_blank(),
          panel.spacing.x = grid::unit(0.25, "in"),
          panel.grid = element_blank(),
          legend.box = "horizontal")   # strips: theme_house() 7 pt bold, left (style spec 2026-11-09)
  w <- .hx_w(slot_in)   # (slot - 8 pt tag gutter) / 0.625 (lead correction 2026-10-21)
  # HEIGHT. h_main 10.2: each matrix keeps the full page width and gets as much height as the
  # 9.0 in page leaves beside (b) and (c) at the fixed 0.625 scale. The y labels (59 genes per
  # matrix) are the over-subscribed axis and stay below any legibility floor; (c) shows a subset
  # (.keep), so its slightly tighter pitch still keeps them apart.
  save_panel(p, "np_gene_coexpression_combined", w = w, h = 10.9, fig = "figure_1", h_main = 10.2)
  st <- file.path("figures", "figure_1", "links", "np_gene_coexpression_combined_stats.txt")
  # EVERY PAIRWISE AGREEMENT, and the atlas count read from the data (external review M6,
  # 2026-09-09). This block said "two atlases" in three places and took columns 3 and 4 of the
  # pivot -- an ARBITRARY pair once a third arm arrived on 2026-09-09, reported as though it were
  # THE agreement. With three atlases there are three numbers and they are not interchangeable.
  # PER-PAIR COMPLETE CASES (2026-10-16, fourth arm). A global na.omit() over every atlas column
  # cut each pair down to the gene pairs ALL atlases share, so adding an atlas that lacks a few
  # genes (Ozel has no Cadps, Eh, Orcokinin or SP) silently moved every OTHER pair's number. The DCV
  # row is excluded: it is not a gene, and it exists only in some arms.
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
