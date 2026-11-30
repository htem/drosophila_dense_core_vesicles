########################################################################
# ### Figure 3a -- the peptidergic machinery across all brain neurons  ####
########################################################################
#
# Characterises all neurons: a density line for each gene, with the cells rank-ordered by their expression of
# the gene that best correlates with the DCV density score.
#
# Which gene orders it, and why Pal2. From data/single_cell/cachero_et_al_2026/cachero_metric_league.csv
# (per-hemilineage Spearman against BANC soma DCV density, n = 32):
#     Nplp1 prevalence 0.799 [0.589, 0.909]   -- higher, but a single peptide cargo, and it
#                                                has no depth-matched value
#     Pal2             0.714 [0.452, 0.867]   -- top machinery gene, and its correlation
#                                                rises under depth matching (0.752)
#     7B2              0.670 · amon 0.640 · Phm 0.408 · svr 0.215 · dimm -0.016 (q = 0.93)
# Pal2's and Nplp1's CIs overlap heavily, so neither is a statistically separable winner and
# the panel must not imply one. Pal2 is chosen because it is machinery (interpretable as
# processing capacity) and because its correlation strengthens when depth is controlled.
#
# The unit is a cell population, not a cell, and that is a result rather than a convenience:
# per cell, every line is flat.
# At ~2,600 UMI after depth matching a single gene's detection is near-binary and
# dropout-dominated: Pal2 is seen in only 23% of cells, so 77% are tied at zero and the
# ordering is mostly a shuffle of that tied block. Cross-gene Spearman per cell is 0.005 to
# 0.10 for every pair. The covariation is real but aggregate, which is why the
# nerve-cord result (rho 0.71) is per-hemilineage. Allen has no hemilineage column, so its
# Louvain clusters are the analogue, and the cluster-level correlations are stable across
# three clustering resolutions (svr 0.68-0.77, Phm 0.51-0.61, amon 0.55-0.57), which is what
# makes this an aggregation effect and not a clustering artefact.
# The per-cell numbers stay in np_machinery_landscape_allen_stats.txt (its per-cell column).
#
# Depth would otherwise fake the whole panel: ordering by any gene partly orders by library
# size, and a deeper cell expresses more of everything. Everything here uses the
# depth-matched (`dsexpr_`) columns, and the depth-control panel draws the flatness check.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_np_machinery_landscape.R")
#   build_np_machinery_panels()

suppressMessages({ library(ggplot2); library(dplyr); library(readr); library(tidyr) })

EXPR_PATH <- dcv_ext("allen_et_al_2026", "allen_percell_expr_brain.csv.gz")

# res.5 (181 clusters at n>=20) is the middle of the three resolutions checked. res.1 gives
# 81 clusters -- too few for a readable line -- and res.20 gives 415 with the same
# correlations, so nothing is bought by the finer cut.
CLUSTER_COL <- "RNA_snn_res.5"
MIN_CELLS   <- 20

# Grouped so the categories read at a glance. The fate genes are drawn in magenta/pink
# because their separation from the machinery is the panel's argument, not a stray choice.
MACHINERY <- c("Pal2", "svr", "Phm", "amon", "7B2", "Pal1")
RELEASE   <- c("Cadps", "IA-2")
FATE      <- c("dimm", "CrebA")
GENE_KIND <- c(setNames(rep("processing", length(MACHINERY)), MACHINERY),
               setNames(rep("release",    length(RELEASE)),   RELEASE),
               setNames(rep("fate",       length(FATE)),      FATE))
# General peptide-panel ordering: the mean of amon + svr + Cadps
# replaces the single-gene Pal2 ordering, here and in every supplement that used it.
ORDER_PANEL <- c("amon", "svr", "Cadps")
ORDER_LABEL <- "general peptide panel (amon+svr+Cadps)"
.order_score <- function(d) rowMeans(as.data.frame(d[paste0("dsexpr_", ORDER_PANEL)]))
ALL_GENES  <- c(MACHINERY, RELEASE, FATE)

#' Per-cell expression cache. Default: depth-matched cells only (the comparison panels).
#' all_cells = TRUE returns every cell: the absolute-prevalence panel must use raw
#' detection on the full population, because thinning deflates absolute rates (dimm: 0.1% thinned vs 0.38% raw).
.machinery_cells <- function(all_cells = FALSE) {
  if (!file.exists(EXPR_PATH)) {
    warning("panels_np_machinery_landscape: ", EXPR_PATH, " is ABSENT. This panel needs the ",
            "per-cell EXPRESSION cache (log1p CP10K); the detection cache is boolean and ",
            "CANNOT order by level. Regenerate with Rscript R/analysis/allen_brain_peptides.R ",
            "(loads the 10 GB Seurat object). SKIPPING rather than substituting detection.")
    return(NULL)
  }
  e <- readr::read_csv(EXPR_PATH, show_col_types = FALSE, progress = FALSE)
  miss <- ALL_GENES[!paste0("dsexpr_", ALL_GENES) %in% names(e)]
  if (length(miss)) stop("cache lacks depth-matched columns for: ", paste(miss, collapse = ", "))
  if (!CLUSTER_COL %in% names(e))
    stop("cache lacks `", CLUSTER_COL, "`. Delete the cache and rerun ",
         "R/analysis/allen_brain_peptides.R -- an older export omitted the cluster labels, ",
         "and without them there is no unit at which the machinery signal exists.")
  n_all <- nrow(e)
  if (all_cells) return(e)
  e <- e[e$depth_matched, , drop = FALSE]
  message(sprintf("  %s of %s cells depth-matched (%.1f%% too shallow, excluded)",
                  format(nrow(e), big.mark = ","), format(n_all, big.mark = ","),
                  100 * (1 - nrow(e) / n_all)))
  e
}

#' Collapse to clusters and order them by the ordering gene.
.machinery_profile <- function(e) {
  cl <- e %>%
    dplyr::group_by(cluster = .data[[CLUSTER_COL]]) %>%
    dplyr::summarise(dplyr::across(dplyr::all_of(paste0("dsexpr_", ALL_GENES)), mean),
                     nUMI = median(nUMI), n_cells = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n_cells >= MIN_CELLS)
  cl$pct <- 100 * rank(.order_score(cl)) / nrow(cl)

  prof <- cl %>%
    dplyr::select(cluster, pct, n_cells, dplyr::all_of(paste0("dsexpr_", ALL_GENES))) %>%
    tidyr::pivot_longer(dplyr::all_of(paste0("dsexpr_", ALL_GENES)),
                        names_to = "gene", values_to = "expr") %>%
    dplyr::mutate(gene = factor(sub("^dsexpr_", "", gene), levels = ALL_GENES))

  # Each gene's rank correlation with the ordering, which is what the lines encode.
  rho <- vapply(ALL_GENES, function(g)
    suppressWarnings(cor(.order_score(cl), cl[[paste0("dsexpr_", g)]],
                         method = "spearman")), numeric(1))

  list(cl = cl, prof = prof, rho = rho, n_clusters = nrow(cl), n_cells = sum(cl$n_cells))
}

#' Main panel: the machinery landscape across cell populations.

#' Cachero VNC counterpart of the landscape: figure 3a carries both the Allen brain and the Cachero VNC data.
#' Unit: pupal-VNC hemilineage.
panel_machinery_landscape_vnc <- function() {
  cp <- dcv_ext("cachero_et_al_2026", "cachero_machinery_vs_banc_dcv.csv")
  if (!file.exists(cp)) { warning("VNC landscape: ", cp, " ABSENT -- SKIPPED."); return(NULL) }
  m <- readr::read_csv(cp, show_col_types = FALSE)
  genes <- c("amon", "Phm", "svr", "7B2", "Pal1", "Pal2", "Cadps", "dimm", "IA-2")
  cols_have <- paste0("mean_", genes, "_ds")
  genes <- genes[cols_have %in% names(m)]
  score <- rowMeans(m[paste0("mean_", ORDER_PANEL, "_ds")])
  m$pct <- 100 * rank(score) / nrow(m)
  prof <- m %>%
    dplyr::select(hemilineage, pct, dplyr::all_of(paste0("mean_", genes, "_ds"))) %>%
    tidyr::pivot_longer(-c(hemilineage, pct), names_to = "gene", values_to = "expr") %>%
    dplyr::mutate(gene = factor(sub("^mean_(.*)_ds$", "\\1", gene), levels = genes))
  rho <- vapply(genes, function(g)
    suppressWarnings(cor(score, m[[paste0("mean_", g, "_ds")]], method = "spearman")),
    numeric(1))
  cols <- sapply(genes, function(g) if (!is.na(paper.cols[g])) unname(paper.cols[g]) else unname(paper.cols[["mid_grey"]]))
  lab <- prof %>% dplyr::group_by(gene) %>% dplyr::slice_max(pct, n = 1) %>% dplyr::ungroup() %>%
    dplyr::mutate(txt = ifelse(as.character(gene) %in% ORDER_PANEL,
                               sprintf("%s  (%+.2f, panel gene)", gene, rho[as.character(gene)]),
                               sprintf("%s  (%+.2f)", gene, rho[as.character(gene)])))
  ggplot(prof, aes(pct, expr, colour = gene)) +
    geom_smooth(aes(group = gene), method = "loess", formula = y ~ x, span = 0.75,
                se = FALSE, linewidth = 0.75) +
    # 2.8 mm is 5.0 pt on the page, the Neuron 5 pt floor (check_type_size).
    # These are gene labels repelled into the plot's right margin, so their size
    # cannot collide with the curves -- ggrepel re-solves the layout, and the seed
    # below keeps that layout reproducible.
    ggrepel::geom_text_repel(data = lab, aes(label = txt, colour = gene), size = 2.8,
                             direction = "y", hjust = 0, nudge_x = 3, segment.size = 0.2,
                             segment.colour = "black", min.segment.length = 0, seed = 1,
                             show.legend = FALSE) +
    scale_colour_manual(values = cols, guide = "none") +
    scale_x_continuous(limits = c(0, 148), breaks = seq(0, 100, 25),
                       labels = function(x) ifelse(x > 100, "", paste0(x, "%"))) +
    labs(title = "NERVE CORD (Cachero): the same machinery landscape holds",
         subtitle = sprintf(paste("Cachero et al. pupal-VNC single cells collapsed to %d",
                                  "hemilineages, ordered along x by the same %s",
                                  "(depth-matched means); same encoding as the brain panel."),
                            nrow(m), ORDER_LABEL),
         x = "hemilineages (percentile)",
         y = "mean depth-matched expression") +
    theme_paper()
}


#' "The clear-cut result": what each gene actually gates.
panel_machinery_prevalence <- function(e_all) {
  # Raw detection over all cells: absolute prevalence must not be computed on thinned
  # counts, so the panel's dimm agrees with dimm_adult_brain_frac (0.38%, not 0.1%).
  raw_cols <- paste0("expr_", ALL_GENES)
  if (!all(raw_cols %in% names(e_all)))
    stop("prevalence panel needs raw expr_ columns; cache lacks: ",
         paste(setdiff(raw_cols, names(e_all)), collapse = ", "))
  pv <- vapply(ALL_GENES, function(g) mean(e_all[[paste0("expr_", g)]] > 0), numeric(1))
  df <- data.frame(gene = factor(ALL_GENES, levels = rev(ALL_GENES)),
                   frac = as.numeric(pv), region = "brain",
                   kind = factor(GENE_KIND[ALL_GENES], levels = c("processing", "release", "fate")))
  # Cachero VNC series. Per-gene prevalence =
  # hemilineage detection fractions weighted by mature-cell count; genes the Cachero
  # export lacks (CrebA) simply have no VNC bar, visibly.
  cp <- dcv_ext("cachero_et_al_2026", "cachero_machinery_vs_banc_dcv.csv")
  if (file.exists(cp)) {
    m <- readr::read_csv(cp, show_col_types = FALSE)
    vnc <- vapply(ALL_GENES, function(g) {
      fc <- paste0("frac_", g)
      if (!fc %in% names(m)) return(NA_real_)
      stats::weighted.mean(m[[fc]], m$n_mature)
    }, numeric(1))
    df <- dplyr::bind_rows(df, data.frame(
      gene = factor(ALL_GENES, levels = rev(ALL_GENES)),
      frac = as.numeric(vnc), region = "nerve cord",
      kind = factor(GENE_KIND[ALL_GENES], levels = c("processing", "release", "fate")))) %>%
      dplyr::filter(!is.na(frac))
    .miss_vnc <- ALL_GENES[!paste0("frac_", ALL_GENES) %in% names(m)]
    if (length(.miss_vnc))
      message("  prevalence panel: Cachero export lacks ", paste(.miss_vnc, collapse = ", "),
              " -- no nerve-cord bar for those genes.")
  } else {
    warning("prevalence panel: ", cp, " ABSENT -- VNC series omitted, brain only.")
  }
  # Optic lobe: central brain, ventral nerve cord and optic lobe are all represented in the bar
  # charts. The optic-lobe transcriptome is Kurmangaliyev GSE156455, 193,727 cells over 187 named
  # types, cell-weighted here the same way the VNC series is hemilineage-weighted.
  # This is the panel's most informative row, because the connectome says the optic lobe is
  # where peptidergic neurons are RAREST (0.6-1.4% per neuron) -- so a machinery gene that is
  # near-universal here is being shown to be housekeeping rather than peptidergic.
  op <- "data/derived/optic_lobe/kurmangaliyev_type_machinery.csv"
  if (file.exists(op)) {
    k <- readr::read_csv(op, show_col_types = FALSE)
    ol <- vapply(ALL_GENES, function(g) {
      fc <- paste0(g, "_frac")
      if (!fc %in% names(k)) return(NA_real_)
      stats::weighted.mean(k[[fc]], k$n_cells)
    }, numeric(1))
    df <- dplyr::bind_rows(df, data.frame(
      gene = factor(ALL_GENES, levels = rev(ALL_GENES)),
      frac = as.numeric(ol), region = "optic lobe",
      kind = factor(GENE_KIND[ALL_GENES], levels = c("processing", "release", "fate")))) %>%
      dplyr::filter(!is.na(frac))
    # Name what this export lacks, from the data: a gene missing from an export loses its bar and the panel just
    # draws two where the others have three, so reporting it makes a drop visible.
    .miss_ol <- ALL_GENES[!paste0(ALL_GENES, "_frac") %in% names(k)]
    if (length(.miss_ol))
      message("  prevalence panel: optic-lobe export lacks ", paste(.miss_ol, collapse = ", "),
              " -- no optic-lobe bar for those genes.")
  } else {
    warning("prevalence panel: ", op, " ABSENT -- optic-lobe series omitted.")
  }
  df$region <- factor(df$region, levels = c("brain", "nerve cord",
                                            "optic lobe"))
  # Sidecar. The bars are the only record of what the panel computes, and a bar cannot be compared
  # with a variable. The comment at the top of this function asserts the agreement; this writes it,
  # so a number can be checked instead of trusting a comment.
  .pv_tab <- df %>%
    dplyr::mutate(percent = round(100 * frac, 3)) %>%
    dplyr::select(gene, region, percent, kind) %>%
    dplyr::arrange(region, dplyr::desc(percent))
  .dimm <- df$frac[df$gene == "dimm" & df$region == "brain"]
  write_stat_sidecar(
    file.path("figures", "figure_1", "links", "np_machinery_prevalence_combined"),
    "DCV-machinery gene prevalence: RAW detection fraction per gene, three datasets",
    c(sprintf("Cells: %s (Allen adult central brain, the series the manuscript quotes).",
              format(nrow(e_all), big.mark = ",")),
      "RAW detection over ALL cells, >= 1 read. NOT depth-matched, deliberately: absolute",
      "prevalence cannot be computed on thinned counts. So these are the right ABSOLUTE",
      "numbers and are NOT comparable BETWEEN the three datasets, which differ in depth.",
      if (length(.dimm) == 1)
        sprintf("dimm, adult central brain: %.3f%% -- this is the value `dimm_adult_brain_frac` carries.",
                100 * .dimm)
      else
        "dimm has NO adult-brain bar in this build -- `dimm_adult_brain_frac` cannot be checked against it.",
      "A gene absent from an export simply has no bar for that dataset; the table shows which."),
    table = .pv_tab)
  cols <- sapply(ALL_GENES, function(g) if (!is.na(paper.cols[g])) unname(paper.cols[g]) else unname(paper.cols[["mid_grey"]]))

  # Horizontal layout. Genes are on the x axis, the bars stand up, and the
  # `kind` facets sit side by side instead of stacked, so the panel is wide and short
  # rather than narrow and tall, which is what the 6/12 slot on figure 3 wants.
  # Fill = dataset, not gene. Encoding gene by hue needs ten hues with no key, and dataset by alpha gives legend
  # swatches that match nothing on the plot (transparency over ten hues makes thirty apparent colours). A ten-hue
  # gene palette also fails the palette checker: Cadps #7FBF4D against IA-2 #B5D96B is dE 10.3 in normal vision,
  # below the 15 floor, and they are adjacent bars inside the same bracket.
  #
  # The only distinction this panel asks a reader to make is which dataset,
  # so that takes the colour and the legend; gene identity is on the x axis and the
  # processing / release / fate grouping is carried by the facet brackets, in ink.
  #
  # The three region colours score, on the same checker:
  #   CVD separation      pass  worst adjacent vnc/central_brain dE 15.7 deutan (floor 8)
  #   Normal-vision floor pass  worst adjacent optic_lobe/vnc dE 20.4 (floor 15)
  #   Chroma floor        pass  all three, where 5 of the 10 gene hues read as grey
  #   Lightness band      fail  vnc #8FD40D at 0.794, and contrast warns for vnc and optic_lobe
  # The two residuals are properties of the house region palette, which is shared with
  # BANC-project and carries cross-paper identity, so it is not repainted here.
  # The three bars sit in a fixed left-to-right order inside every gene group, so position encodes dataset
  # independently of colour, and `colour = "black"` gives the light lime bar an edge against
  # the surface. Identity is therefore never colour-alone.
  ggplot(df, aes(gene, frac, fill = region)) +
    geom_col(width = 0.72, position = ggplot2::position_dodge2(preserve = "single"),
             colour = NA) +   # no black outlines
    # No per-bar percentages. Three dodged bars per gene are narrow columns, so labels on bars of
    # similar height collide sideways ("87.6%" into "91.6%", "47.3%" into "47.8%") no matter which
    # way the text runs. The y axis with its gridlines already carries the values to the precision
    # this panel needs, and the exact figures live in the subtitle and the stats sidecar.
    # The region keys the paper already has, not a new `atlas_*` family: these three atlases are
    # the central brain (Allen), optic lobe and nerve cord, so they take those three colours from
    # the CSV and the page agrees with every other region-coloured panel. A second definition of a
    # colour the CSV already carries would let one category draw in two colours across the paper.
    # S5(h) draws its nerve-cord and optic-lobe series in the same two keys.
    scale_fill_manual(values = c(`brain` = unname(paper.cols[["central_brain"]]),
                                 `nerve cord` = unname(paper.cols[["vnc"]]),
                                 `optic lobe` = unname(paper.cols[["optic_lobe"]])),
                      labels = c(brain = "central brain", `nerve cord` = "nerve cord", `optic lobe` = "optic lobe"),
                      name = NULL) +
    # No bar-end labels, so the expansion is 0.05 and the axis stops where the data do (100%).
    # plain-number ticks, the unit in the title
    scale_y_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = function(b) format(100 * b, trim = TRUE),
                       limits = c(0, 1), expand = expansion(mult = c(0, 0.05))) +
    facet_grid(. ~ kind, scales = "free_x", space = "free_x") +
    labs(title = "What each gene actually gates",
         # Three sources, named: the subtitle describes all three bars per gene.
         subtitle = paste("Fraction of neurons with >=1 read of each gene, in THREE datasets --",
                          "darkest = adult central brain (Allen); mid = pupal nerve cord",
                          "(Cachero, hemilineage fractions weighted by cell count); lightest =",
                          "pupal optic lobe (Kurmangaliyev, per-type fractions weighted by cell",
                          # Bar order within each gene, as position_dodge2 draws it: the brain bar is the bottom one (dimm reads
                          # 0.9 / 1.5 / 0.4 down the gene; the brain value is 0.38%), and darkest = brain.
                          "count). Within each gene the bars run optic lobe, cord, brain top to",
                          "bottom -- darkest at the bottom.",
                          # The sentence fragments below are joined by paste(); keep the sentence boundaries intact when editing.
                          "RAW detection, NOT depth-matched: absolute prevalence cannot be",
                          "computed on thinned counts, so these are the right ABSOLUTE numbers",
                          "but are NOT comparable between the three datasets, which differ in",
                          "sequencing depth (1,521 / 3,537 / 1,710 genes per cell).",
                          "Genes absent from an export simply have no bar for it -- CrebA has no",
                          "cord bar, Pal1 and IA-2 no optic-lobe bar.",
                          # Whose rule, stated explicitly: the manuscript rule is `amon` and `svr` and `Cadps` and >= 1 of the
                          # 52-gene panel, with no dimm/CrebA clause (that is the neuroendocrine rule). numbers.csv keeps both under their
                          # own names (`np_rich_frac` neuroendocrine, `np_rich_manuscript_*` current).
                          "The SUPERSEDED neuroendocrine rule gated on (dimm OR CrebA), which is",
                          "why both are drawn here; the manuscript's current rule has no such",
                          "clause. Both genes are rare, so where that clause was applied it was",
                          "in practice a CrebA clause."),
         x = NULL, y = "neurons expressing (%)") +
    # Strips on top (facet_grid(. ~ kind)), where a horizontal label has the full facet width to sit in: with
    # `kind ~ .` a facet's height is proportional to how many genes it holds, so a two-gene facet would be shorter
    # than its own rotated label.
    # Legend at the bottom. Beside the bars it would take a fifth of a half-page
    # slot for three dataset names; underneath, the bars get the width.
    # theme_house: 7 pt strips, 6 pt ticks and key, one-line key below
    theme_house(legend = "bottom") +
    theme(panel.grid.major.x = element_blank(),
          # gene names italic (FlyBase convention)
          axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, face = "italic"),
          panel.spacing.x = unit(1.2, "lines"), strip.clip = "off") +   # 'release' is wider than its two-bar facet   # 0.35 -> 1.2: 'release' and 'fate' strips read as one phrase
    # One row, short labels: the atlas sources are in the S4 legend.
    guides(fill = guide_house_keys(nrow = 1))
}

if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # local house helpers (.hx_w: gutter-net saved width)
build_np_machinery_panels <- function() {
  e <- .machinery_cells()
  if (is.null(e)) { message("machinery panels SKIPPED -- expression cache absent."); return(invisible(NULL)) }
  d <- .machinery_profile(e)
  message(sprintf("Building machinery panels: %d clusters, %s cells ...",
                  d$n_clusters, format(d$n_cells, big.mark = ",")))

  # Widths follow the figure build contract: save at slot_in / PANEL_SCALE (0.625), i.e.
  # 1.6x the width the panel will occupy. Figure 3 gives the landscape 7 of 12 columns
  # (4.375 in -> save 7.0) and the prevalence bar the remaining 5 (3.125 in -> save 5.0).
  # If these disagree with assemble_manuscript.R the two panels render at different apparent
  # type sizes side by side, which is the failure the contract exists to prevent.
  # The brain and VNC versions sit side by side in one row, with explicit tissue titles, so they read as two
  # tissues rather than two aggregation levels of one thing.
  e_all <- .machinery_cells(all_cells = TRUE)
  # Width is pinned to slot_in / PANEL_SCALE by the build contract: 4/12 of the page,
  # PAGE_W * 4/12 / PANEL_SCALE = 3.653, the same width its two row-mates are saved at.
  # The lever for using the page is the saved height, not the width: drawn size is
  # slot_in x slot_in/aspect, so raising h_main at a fixed w grows the plotting area and leaves
  # text size exactly where it was -- the legend blocks keep their inches and the extra all goes
  # to the data. The panel is horizontal, so the height does not have to hold ten stacked gene rows.
  save_panel(panel_machinery_prevalence(e_all), "np_machinery_prevalence_combined",
             .hx_w(4 / 12 * PAGE_W), 6.2, fig = "figure_1", h_main = 2.424, axis_one_line = TRUE)   # h_main sets the x axis on S5's bottom-row line
  # S5's bottom row is g, h, i, j, and the four x axes sit on one line 1.58 in (saved) below each
  # panel's ink top; (h)'s key under its axis sets the row height, and the row-mates' h_main are
  # set to the same line.
  pv <- vapply(ALL_GENES, function(g) mean(e[[paste0("dsexpr_", g)]] > 0), numeric(1))
  rho_cell <- vapply(ALL_GENES, function(g)
    suppressWarnings(cor(.order_score(e), e[[paste0("dsexpr_", g)]],
                         method = "spearman")), numeric(1))
  lines <- c(
    sprintf("Allen et al. 2026 adult central brain. Depth-matched cells: %s", format(nrow(e), big.mark = ",")),
    sprintf("Clustering: %s, %d clusters with >=%d cells, covering %s cells",
            CLUSTER_COL, d$n_clusters, MIN_CELLS, format(d$n_cells, big.mark = ",")),
    sprintf("Ordering: %s (replacing the single-gene Pal2 ordering, ASB 2026-08-11)", ORDER_LABEL),
    sprintf("Depth control: median nUMI per cluster spans %.0f to %.0f", min(d$cl$nUMI), max(d$cl$nUMI)),
    "",
    "gene    prevalence   rho_vs_panel_CLUSTER   rho_vs_panel_CELL",
    sprintf("%-7s %10.4f %20.4f %18.4f", ALL_GENES, pv, d$rho[ALL_GENES], rho_cell[ALL_GENES]),
    "",
    "The per-cell column is the null: dropout at this depth destroys the covariation, which",
    "is why the main panel aggregates to populations. Cluster values are stable across",
    "RNA_snn_res.1 / .5 / .20, so this is aggregation and not a clustering artefact.")
  writeLines(lines, file.path("figures", "figure_1", "links", "np_machinery_landscape_allen_stats.txt"))
  message("Machinery panels done.")
  invisible(d)
}
