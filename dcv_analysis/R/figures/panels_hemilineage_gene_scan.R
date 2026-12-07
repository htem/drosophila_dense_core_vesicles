########################################################################
#### The VNC hemilineage connectome x transcriptome gene scan ####
########################################################################
# Align the per-hemilineage DCV measure with the per-hemilineage
# transcriptome and ask (1) which expression rule agrees with the DCV-rich threshold,
# (2) which neuropeptide-processing genes best track DCV, (3) what else correlates that
# was not used to build the alignment.
#
# The unit is the hemilineage -- the only key BANC and Cachero share. n = 32, which is small
# for a 19,310-gene scan and is why the panel draws the significance threshold rather than
# implying every ranked gene is real.
#
# Input : data/derived/single_cell/hemilineage_dcv_gene_scan.csv (python/single_cell/hemilineage_dcv_gene_scan.py).
# Question 1 (rule agreement) draws no panel.
#   source("R/startup/load_light.R"); source("R/figures/panels_hemilineage_gene_scan.R")
#   build_hemilineage_gene_scan_panels()
suppressMessages({ library(dplyr); library(ggplot2) })

HGS_SCAN  <- "data/derived/single_cell/hemilineage_dcv_gene_scan.csv"
HGS_FIG   <- "figure_1"


#' (ii) The whole-transcriptome scan: rho against DCV count, by significance.
panel_hgs_volcano <- function() {
  if (!file.exists(HGS_SCAN)) {
    warning("panel_hgs_volcano: ", HGS_SCAN, " ABSENT -- panel SKIPPED, not faked.", call. = FALSE)
    return(NULL)
  }
  d <- readr::read_csv(HGS_SCAN, show_col_types = FALSE, progress = FALSE) %>%
    dplyr::filter(!is.na(.data$q_BH)) %>%
    dplyr::mutate(
      fam = dplyr::case_when(.data$family == "machinery" ~ "machinery",
                             .data$family == "neuropeptide" ~ "neuropeptide precursor",
                             TRUE ~ "everything else"),
      fam = factor(.data$fam, levels = c("machinery", "neuropeptide precursor",
                                         "everything else")),
      nlq = -log10(pmax(.data$q_BH, 1e-6)))
  # The family-wise bar, drawn beside the BH one. BH assumes an
  # independence these genes do not have (their median pairwise |correlation| is 0.47), so it
  # is anticonservative here: 285 genes clear q < 0.05 and only 22 clear the max-statistic
  # permutation threshold of |rho| >= 0.711. Showing BH alone would overstate by more than tenfold.
  .fw <- if ("clears_fwer_05" %in% names(d))
    suppressWarnings(min(abs(d$rho_dcv_density[as.logical(d$clears_fwer_05)]), na.rm = TRUE))
  else NA_real_
  if (!is.finite(.fw)) .fw <- NA_real_
  sig <- d %>% dplyr::filter(.data$q_BH < 0.05)
  # How many independent facts are in the hit set. At n = 32
  # hemilineages the significance bar is a near-perfect monotone relation, and the genes that
  # clear it are strongly inter-correlated -- so the count of hits badly overstates what has been
  # learned. Reported as the participation ratio of the hit genes' correlation eigenvalues,
  # computed here rather than typed so it moves with the scan.
  .effdim <- NA_real_
  .pbf <- "data/single_cell/cachero_hemilineage_pseudobulk.csv.gz"
  if (nrow(sig) > 5 && file.exists(.pbf)) {
    .pb <- read_csv_robust(.pbf, progress = FALSE) %>%   # readr 2.1.6 on O2 dies on .csv.gz
      dplyr::filter(.data$gene %in% sig$gene) %>%
      dplyr::select(gene, hemilineage, mean_cp10k) %>%
      tidyr::pivot_wider(names_from = hemilineage, values_from = mean_cp10k)
    M <- as.matrix(.pb[, -1, drop = FALSE])
    M <- M[stats::complete.cases(M), , drop = FALSE]
    if (nrow(M) > 5) {
      ev <- eigen(stats::cor(t(M)), symmetric = TRUE, only.values = TRUE)$values
      ev <- ev[is.finite(ev)]
      .effdim <- sum(ev)^2 / sum(ev^2)
    }
  }
  # Label the significant genes and the named machinery, never the 19,000 others.
  # Uncharacterised and repeat features are counted, not named: in the negative tail they are a pile-up of
  # CG/CR/lncRNA/asRNA/FBti identifiers that no reader can act on and that overprint each other.
  # The count is the informative part, and it is itself a finding: most of what clears the bar is uncharacterised.
  .anon <- function(g) grepl("^(CG[0-9]|CR[0-9]|lncRNA|asRNA|FBti|FBgn)", g)
  lab <- dplyr::bind_rows(
    sig,
    d %>% dplyr::filter(.data$family == "machinery", abs(.data$rho_dcv_density) > 0.4)) %>%
    dplyr::distinct(.data$gene, .keep_all = TRUE) %>%
    dplyr::filter(!.anon(.data$gene))
  .n_anon <- sum(.anon(sig$gene))
  # At most six names per side, by |rho| (more fan onto one point), plus
  # Nplp1, the gene the text discusses. Every other hit stays a point.
  lab <- dplyr::bind_rows(c(unname(lapply(split(lab, sign(lab$rho_dcv_density)), function(s)
    s[order(-abs(s$rho_dcv_density)), , drop = FALSE][seq_len(min(6, nrow(s))), , drop = FALSE])),
    list(dplyr::filter(lab, .data$gene == "Nplp1")))) %>% dplyr::distinct(.data$gene, .keep_all = TRUE)

  # Seeded: the labels contend in `_main` and the panel does not reproduce without it.
  # Without a seed, ggrepel's random starting jitter makes `hemilineage_gene_scan_volcano_singlecell_main` differ by
  # ~2% between processes (`python/checks/check_panel_determinism.py`), all gene-label placement.
  # Only `_main` is affected: `save_panel()` writes the panel twice, and `_main`, stripped of the title block, is
  # shorter, so the same labels have less room and contend. `_main` is the asset every page draws and every
  # content hash covers, so check determinism on `_main`, not the draft.
  set.seed(42)
  # Gene-class palette keys: `gene_machinery` / `gene_peptide` are the classes' own keys,
  # shared with the other gene panels. Everything else stays pale grey.
  .vol_cols <- c(`machinery` = unname(paper.cols[["gene_machinery"]]),
                 `neuropeptide precursor` = unname(paper.cols[["gene_peptide"]]),
                 `everything else` = house_col("context"))
  .lab_col <- c(`machinery` = unname(paper.cols[["gene_machinery"]]),
                `neuropeptide precursor` = unname(paper.cols[["gene_peptide"]]),
                # everything-else labels in ink, not dark grey (grey would encode nothing);
                # machinery and precursor labels keep their class colour, Nplp1 included, as their points do
                `everything else` = house_col("ink"))
  ggplot(d, aes(.data$rho_dcv_density, .data$nlq)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = paper_col("mid_grey"),
               linewidth = 0.4) +
    { if (is.finite(.fw))
        list(geom_vline(xintercept = c(-.fw, .fw), linetype = "dotted",
                        colour = house_col("ref"), linewidth = 0.4)) } +
    # Mapped, not a fixed colour, so "everything else" gets a key dot like the other two
    # (a fixed-colour layer adds nothing to the legend). The scale gives the class pale grey; the gene labels take
    # their colour as a direct parameter (`.lab_col`) rather than through this scale.
    geom_point(data = dplyr::filter(d, .data$fam == "everything else"),
               aes(colour = .data$fam), size = 0.45, alpha = 0.5) +
    geom_point(data = dplyr::filter(d, .data$fam != "everything else"),
               aes(colour = .data$fam), size = 1.4) +
    # Label colour is not the point colour for the discoveries: inheriting `fam` would paint them
    # grey70 on white, the least readable text on the panel, and the discoveries are the whole
    # reason it exists. Machinery and precursor keep their family colour because there the colour
    # carries meaning; everything else is black.
    # A white halo and real padding. At 300 dpi the gene names in
    # the left-hand cluster print into each other and over the grey point cloud; `bg.color`
    # separates a glyph from whatever is under it and the paddings buy the repeller room.
    #
    # `max.overlaps` stays at 30: ggrepel drops labels that exceed it, and dropping is what keeps this panel
    # legible. At `Inf` every gene in `lab` is forced onto the canvas and the upper-left becomes a solid mass of
    # overprinted names.
    # gene symbols italic (house notation), at the 6 pt label step
    # One label layer per arm, each confined outside its dotted permutation line, so no label lands on a
    # machinery point, runs its leader through the opposite cluster or crosses the -0.71 line. Left names sit left
    # of -|rho_fw|, right names (Nplp1 among them, so they repel one another) in the empty band right of
    # +|rho_fw|; the wider x expansion below pays for those bands out of the curve's empty middle.
    lapply(c(-1, 1), function(side) {
      ls <- dplyr::filter(lab, sign(.data$rho_dcv_density) == side)
      if (!nrow(ls)) return(NULL)
      .edge <- if (is.finite(.fw)) .fw + 0.03 else 0.8
      house_labels(data = ls, aes(label = .data$gene),
                   colour = unname(.lab_col[as.character(ls$fam)]),
                   fontface = "italic", max.overlaps = if (side > 0) Inf else 30, min.segment.length = 0,
                   box.padding = 0.12, point.padding = 0.15, force = 2, force_pull = 0.2,
                   max.time = 3, max.iter = 50000, seed = 42,
                   # a column per arm: each name is nudged out to x = +/-(.edge + 0.05) and repelled along y only,
                   # so names stack without overprinting and every leader runs outward, never across the curve
                   nudge_x = side * (.edge + 0.05) - ls$rho_dcv_density, direction = "y",
                   hjust = if (side > 0) 0 else 1,
                   ylim = c(-log10(0.05) + 0.15, NA),   # every name above the dashed q = 0.05 line (Nplp1 sat on it)
                   bg.color = "white", bg.r = 0.12,
                   segment.size = 0.25, segment.colour = paper_col("mid_grey"),
                   show.legend = FALSE)
    }) +
    scale_colour_manual(values = .vol_cols, name = NULL, drop = FALSE) +
    guides(colour = guide_house_keys(nrow = 1, override.aes = list(size = 1.4, alpha = 1))) +
    labs(title = "Every gene against vesicle load, across nerve-cord hemilineages",
         subtitle = paste0(
           "Spearman rho of each gene's per-hemilineage expression against BANC median cell body DCV ",
           "DENSITY, 32 hemilineages, over the genes detected in >= 5% of cells in at least half ",
           "of them. Density not count: x is counts per 10,000 UMI, a concentration, and a DCV ",
           "count is a total (count vs cell body volume rho +0.92; density +0.56). Dashed is BH ",
           "q = 0.05. At n = 32 the hits are not independent, so read ",
           "them as one axis. DOTTED VERTICAL is the family-wise permutation bar (|rho| >= ",
           ifelse(is.finite(.fw), sprintf("%.2f", .fw), "NA"), ", 2,000 max-statistic draws): ",
           nrow(sig), " genes clear BH (", .n_anon,
           " of them uncharacterized or repeat features, left unlabeled) but only ",
           sum(as.logical(d$clears_fwer_05), na.rm = TRUE), " clear it, one of them curated. Read ",
           "the ",
           nrow(sig), " genes clearing the bar carry about ",
           ifelse(is.finite(.effdim), sprintf("%.0f", .effdim), "a handful of"),
           " independent dimensions between them, not ", nrow(sig), "."),
         # One line (axis text on one row is a paper-wide rule). This panel sits at 5/12 of the page = 2.85 in, where
         # wrap_axis_titles' own budget is thirteen characters, so the title is shortened to fit; the referent it drops is
         # carried by the legend, where the house style puts the detail anyway.
         # no plotmath subscript: it printed the '10' at 4.9 pt, under the floor
         # names what is correlated: 46 characters fit one line at the 6/12 slot (5.3 in saved)
         x = "correlation with cell body DCV density (Spearman \u03c1)", y = expression(plain("\u2212log10")~italic(q))) +
    # Room for the two label clusters: the hits sit at both ends of the curve, and the default
    # 5% expansion pushes the right-hand names off the canvas and onto each other. The curve's
    # empty middle pays for it; 0.32/0.32 leaves label bands outside both permutation lines
    scale_x_continuous(expand = expansion(mult = c(0.32, 0.32)), labels = house_minus) +
    # Top headroom for the right-hand cluster, which otherwise stacks CtsB1 on Sfxn1-3 at the edge.
    scale_y_continuous(expand = expansion(mult = c(0.03, 0.22))) +
    # the three-family key on one line below the plot
    theme_house(legend = "bottom")
}

if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
build_hemilineage_gene_scan_panels <- function() {
  p2 <- panel_hgs_volcano()
  if (!is.null(p2)) {
    # 6/12 of the page: the volcano shares its S3 row with the hemilineage join at half width each.
    # Narrower than 5/12 leaves ggrepel no room for the gene labels ("Viewport has zero dimension(s)").
    save_panel(p2, "hemilineage_gene_scan_volcano_singlecell", .hx_w(PAGE_W / 2), 3.9,
               fig = HGS_FIG, h_main = 2.33, axis_one_line = TRUE)   # 2.33: S4 page budget; matches (f)
    write_stat_sidecar(
      file.path("figures", HGS_FIG, "links", "hemilineage_gene_scan_volcano_singlecell"),
      "Whole-transcriptome scan against per-hemilineage DCV density",
      # Density, not count: mean_cp10k is already library-size normalised, so pairing it with a
      # total imports soma size -- measured over 43 cord hemilineages, rho(count, soma volume) =
      # +0.921 against +0.556 for density. The family is the 7,290 genes clearing the detection floor.
      c("7,290 genes x 32 VNC hemilineages. Spearman rho vs BANC median cell body DCV DENSITY",
        "(density, not count: mean_cp10k is already normalised by library size, which tracks",
        "cell volume, so pairing it with a count imports cell body size.",
        "The gene family is the 7,290 clearing the",
        "detection floor of >=5% of cells in >=half the hemilineages, not all 19,310.)",
        "p is analytic (t-approximation on n-2 df) so that BH runs over the WHOLE family; a",
        "2,000-shuffle permutation p floors at 5.0e-4 and 5.0e-4 x 7,290 = 3.6, so no gene",
        "could ever reach q < 0.05 by permutation at this family size. The top 20 were checked",
        "against a permutation null and all sit at its floor.",
        "Every rho has a partial counterpart controlling per-hemilineage median nUMI; depth",
        "spans 3.3-fold and the partials barely move, so this is not a library-size artefact.",
        "CAUTION: n = 32 is small for a 7,290-gene scan, and the split-half column shows some",
        "hits can be unstable; read the split-half column beside any hit before quoting it.",
        "Source: data/derived/single_cell/hemilineage_dcv_gene_scan.csv",
        "  (python/single_cell/hemilineage_dcv_gene_scan.py)"))
  }
  invisible(p2)
}

HGS_CAL  <- "data/derived/single_cell/three_region_rule_calibration.csv"

#' Does a calibrated expression rule reproduce the connectome's DCV-rich rates?
panel_cell_rule_calibration <- function() {
  if (!file.exists(HGS_CAL)) {
    warning("panel_cell_rule_calibration: ", HGS_CAL, " ABSENT -- panel SKIPPED, not faked.",
            call. = FALSE)
    return(NULL)
  }
  d0 <- readr::read_csv(HGS_CAL, show_col_types = FALSE, progress = FALSE)
  # The RULE'S row gets a short label, and this is a repair, not a preference. The calibration
  # table names the composite "amon+Pal2+7B2 (geo. mean)" so its column headers are
  # self-describing; drawn as a y-axis category that string is 25 characters, and it pushed the
  # three facets so far right that every facet strip clipped to another readable word
  # ("ve co", "tral b", "tic lo") and the x ticks overprinted each other. That is the
  # looks-finished-but-is-wrong failure this file warns about elsewhere, and it appeared the
  # moment the trio entered the score list. The short form is the same length as
  # "lncRNA:CR45825", which the panel has always carried. The CSV is not renamed -- the sidecar
  # and the python step keep the long name, and RULE_SCORE below is the drawn label.
  RULE_SCORE_CSV <- "amon+Pal2+7B2 (geo. mean)"
  # The amon+Pal2+7B2 composite row is not drawn: the reference is Nplp1, and the composite is neither the
  # reference nor a candidate. Its three genes each have their own row, so drawing it would double-count amon,
  # Pal2 and 7B2 in a ranking. RULE_SCORE uses the exact string the calibration table writes
  # ("amon+Pal2+7B2 (geo. mean)"), the literal .rule_form_lines() uses, so `score == RULE_SCORE` matches.
  #   Its values are kept: the calibration table still carries the row and
  #      .rule_form_lines() reports it in the sidecar, so the comparison stays auditable.
  RULE_SCORE <- "amon+Pal2+7B2 (geo. mean)"
  if (!RULE_SCORE_CSV %in% d0$score)
    stop("panel_cell_rule_calibration: '", RULE_SCORE_CSV, "' is not a score in ", HGS_CAL,
         " -- refusing to draw the rule panel without the rule. Scores present: ",
         paste(unique(d0$score), collapse = ", "))
  d0$score[d0$score == RULE_SCORE_CSV] <- RULE_SCORE
  # Order by the cord's rho, computed outside mutate: `.data` is a pronoun, not a data frame, so
  # `.data[.data$region == "x", ]` errors rather than subsetting.
  .cd <- d0[d0$region == "nerve cord", ]
  .lv <- if (nrow(.cd)) .cd$score[order(.cd$rho_pred_vs_observed)] else unique(d0$score)
  d <- d0 %>%
    dplyr::mutate(region = factor(.data$region,
                                  levels = c("nerve cord", "central brain", "optic lobe")),
                  # Order by the cord's rho, the arm where the calibration holds, so the panel
                  # reads as a ranking rather than an alphabet. 12 scores: the eleven
                  # genes clearing q < 0.05 in (b), plus amon, plus the processing trio.
                  score = factor(.data$score, levels = .lv),
                  degenerate = as.logical(.data$degenerate),
                  # Why a row is unscorable, in the row itself. (b) and
                  # (d) ask different things of a gene. (b) rank-correlates a population mean
                  # against DCV count, which a gene detected in 1.5% of cells does perfectly
                  # well. (d) asks a single threshold on that gene to reproduce the fraction of
                  # cells a region calls DCV-rich (18% in the cord), and no cut on a gene seen
                  # in 1.5% of cells can call 18% of them. Printing the detection percentage next
                  # to the blank makes the answer readable off the panel.
                  # Short forms, because longer ones are clipped by the facet edge; the subtitle carries the full explanation, so
                  # the row only has to name which case it is.
                  why = ifelse(.data$detection_frac < .data$observed_frac_pooled,
                               sprintf("%.1f%% detected", 100 * .data$detection_frac),
                               "near-constant"),
                  # A degenerate arm gets no bar: a rho off a near-constant prediction is noise (at a 1.5% base rate the
                  # threshold calls 0.04% of cells and most populations predict exactly zero), and drawing it invites a wrong
                  # reading. Figure 3(b) has optic Pal2 at +0.488, clearing its bar. Plot NA and say so on the panel.
                  rho_draw = ifelse(.data$degenerate, NA_real_, .data$rho_pred_vs_observed))
  # Two bars per gene: predictive power, and correlation with the reference. The pair answers the question a
  # single bar leaves open: a gene may predict vesicle load on its own information, or because it is co-expressed
  # with the reference. The reference's own value is 1.0 by construction and is not drawn: the figure's largest bar
  # would sit on the one row that carries no information (the trap panels_np_machinery_landscape.R documents for its
  # ordering gene).
  #
  # The reference is whatever rule figure 2(a) uses, here Nplp1. The table carries several forms, all written by
  # python/single_cell/three_region_rule_calibration.py:
  #   rho_vs_switch      each gene's per-population mean expression against the per-population mean of Nplp1's own
  #       expression, both sides population means over the same cells. Drawn.
  #   rho_vs_rule_score  the same construction against the trio's per-cell geometric mean. Reported in the sidecar.
  #   rho_vs_rule_call   the same gene means against the fraction of cells carrying the trio module
  #       (>= 2 of 3 detected). Not drawn: it sets a mean against a rate, and the detection is
  #       at each arm's native depth, so it is depth-confounded where the score is not. It also
  #       compresses every gene downward (in the cord +0.07 to +0.52 where the score
  #       runs +0.49 to +0.87). Reported in the sidecar.
  #   rho_vs_rule_gene   the vs-amon column, kept in the table.
  if (!"rho_vs_switch" %in% names(d))
    stop("panel_cell_rule_calibration: ", HGS_CAL, " has no `rho_vs_switch` column -- re-run ",
         "python/single_cell/three_region_rule_calibration.py. Refusing to fall back to rho_vs_rule_score, ",
         "which would draw the RETIRED TRIO under an Nplp1 label.")
  d <- d %>%
    # Drop the amon+Pal2+7B2 composite. See the RULE_SCORE note above.
    dplyr::filter(as.character(.data$score) != RULE_SCORE) %>%
    dplyr::mutate(
    rho_rule = suppressWarnings(as.numeric(.data$rho_vs_switch)),
    # Nplp1 against itself is 1 by construction and carries no information, so it is blanked.
    rho_rule = ifelse(as.character(.data$score) %in% c(RULE_SCORE, "Nplp1"), NA_real_,
                      .data$rho_rule))
  # The band: with a Fisher-z 95% interval drawn, five of the nine genes scoreable in both arms are consistent
  # between cord and brain, and only orb, Irp-1B, CG9149 and amon genuinely differ. n here is the
  # number of populations (20 in the brain, 32 in the cord), so a rho of +0.45 carries an
  # interval of [-0.11, +0.79]. Drawn only on the predictive bar; a second set of whiskers on the vs-reference bar
  # would make the facet unreadable.
  dband <- d %>% dplyr::filter(!.data$degenerate) %>%
    dplyr::transmute(region, score,
                     lo = suppressWarnings(as.numeric(.data$rho_lo)),
                     hi = suppressWarnings(as.numeric(.data$rho_hi)))
  # The key names the gene: "correlates with Nplp1" fits the one-line key beside "predicts DCV-rich fraction".
  RULE_LAB <- "correlates with Nplp1"
  dl <- dplyr::bind_rows(
    d %>% dplyr::transmute(region, score, degenerate, why,
                           measure = "predicts DCV-rich fraction", val = .data$rho_draw),
    d %>% dplyr::transmute(region, score, degenerate, why,
                           measure = RULE_LAB, val = .data$rho_rule)) %>%
    dplyr::mutate(measure = factor(.data$measure,
                                   levels = c("predicts DCV-rich fraction", RULE_LAB)))
  .degen <- d %>% dplyr::filter(.data$degenerate) %>% dplyr::distinct(.data$region)
  # A region is "wholly unscorable" only when every one of its scores is degenerate.
  .all_bad <- d %>% dplyr::group_by(.data$region) %>%
    dplyr::summarise(all_bad = all(.data$degenerate), .groups = "drop") %>%
    dplyr::filter(.data$all_bad) %>% dplyr::pull(.data$region)
  .mlev <- levels(dl$measure)
  .tag <- function(x) dplyr::mutate(x, measure = factor(.mlev[1], levels = .mlev))
  .facet_wide <- d %>% dplyr::filter(.data$region %in% .all_bad) %>%
    dplyr::group_by(.data$region) %>% dplyr::slice(ceiling(dplyr::n() / 2)) %>%
    dplyr::ungroup() %>% .tag()
  .per_row <- d %>% dplyr::filter(.data$degenerate, !.data$region %in% .all_bad) %>% .tag()
  # Fill now encodes the measure, because region is already carried by the facet strip and a
  # colour that repeats the strip spends the channel on nothing. Two keys, from the palette.
  # House roles: two greys, dark for the measure the panel is about and pale for the
  # Nplp1 comparison -- the green carried no meaning the key did not already give it.
  cols <- setNames(c(house_col("mark_dark"), house_col("context")),
                   c("predicts DCV-rich fraction", RULE_LAB))
  ggplot(dl, aes(.data$val, .data$score, fill = .data$measure)) +
    geom_vline(xintercept = 0, colour = paper_col("mid_grey"), linewidth = 0.4) +
    geom_col(width = 0.72, position = position_dodge(width = 0.78), na.rm = TRUE) +
    geom_linerange(data = dband, inherit.aes = FALSE,
                   aes(y = .data$score, xmin = .data$lo, xmax = .data$hi),
                   position = position_nudge(y = -0.195),
                   linewidth = 0.35, colour = paper_col("dark_grey"), na.rm = TRUE) +
    # Labels always sit to the right of zero: anchored at a negative bar's own end, a label lands against the facet
    # edge and is clipped (the brain's one negative value, orb, -0.05). Anchoring at max(rho, 0) keeps every label
    # inside the facet; the sign is carried by the text and by which way the bar points.
    # No per-bar values (they would sit over the bars and error bars); the x axis carries them and the sidecar has
    # every rho.
    # Two kinds of note, because the two cases are different statements. Where every score in a
    # region fails, the failure belongs to the region (the optic lobe's 1.5% base rate defeats
    # any gene), so the region says so in its strip. Where only some fail, the failure
    # belongs to the gene, so each blank row gets a short 'n.d.' stub where its bar would be; the reason per gene
    # (detection / near-constant) is in the sidecar and the legend.
    # inherit.aes = FALSE: these two frames come from `d`, which has no `measure` column, while
    # the plot's global aes maps fill to it. They also need `y` supplied explicitly.
    # Nudge, not dodge: position_dodge() needs a ymax to collide against and geom_text
    # supplies none. A fixed offset reproduces the dodge exactly: two
    # groups at width 0.78 sit at the row centre -/+ 0.78/4.
    # Three across, not stacked: (c) is a wide 8/12 slot with 12 score rows, so regions go
    # side by side (stacked, twelve rows x three facets would be 36 rows in a panel two inches tall).
    house_text(data = .per_row, x = 0.02, aes(y = .data$score), label = "n.d.",
               inherit.aes = FALSE, hjust = 0, pt = HOUSE_PT$dense, colour = house_col("ink"),   # ink, not grey (grey n.d. reads as a faint bar)
               na.rm = TRUE, position = position_nudge(y = -0.195)) +
    facet_wrap(~ region, nrow = 1, labeller = ggplot2::as_labeller(function(r)
      ifelse(r %in% as.character(.all_bad), paste0(r, " \u2013 none calibratable"), r))) +
    # Key labels as plotmath so the gene is italic like every row label
    scale_fill_manual(values = cols, name = NULL,
                      labels = c(expression("predicts DCV-rich fraction"),
                                 expression("correlates with " * italic("Nplp1")))) +
    scale_x_continuous(expand = expansion(mult = c(0.06, 0.10)), labels = house_minus) +
    labs(title = "Which genes can be turned into a calibrated per-cell rule, and where",
         subtitle = paste0(
           "DARK GRAY: one global expression threshold per gene per region, set to call the same ",
           "overall fraction of cells that region's connectome calls DCV-rich, and the bar is how ",
           "well the resulting predicted proportions track the observed ones across populations. ",
           "A per-population threshold would match by construction, so a single global one is ",
           "what makes it a test. LIGHT GRAY: the same gene's correlation with Nplp1 -- the rule ",
           "the paper adopts -- across those populations, so a gene that predicts vesicle load ",
           "only because it travels with the switch readout can be told from one carrying its own ",
           "information. Nplp1 itself has no light-gray bar; its value is 1 by construction. ",
           # no project-history wording in legend text; the three-gene composite's numbers are in the sidecar
           "Every score is one gene: the eleven clearing BH in the hemilineage gene ",
           "scan (hemilineage_gene_scan_volcano_singlecell) plus amon, ordered by the nerve cord. n = 32 cord hemilineages (Cachero), 20 ",
           "brain hemilineages (Clowney) and 48 optic cell types (Kurmangaliyev), against BANC ",
           "and FAFB. A missing dark-gray bar is a gene that cannot be thresholded there at all, ",
           "marked n.d. in its place."),
         # one plain title for both bars; the key says what each correlates
         x = "Spearman correlation across populations", y = NULL) +
    theme_house(legend = "bottom") +
    theme(panel.grid.major.y = element_blank(),
          axis.text.y = element_text(face = "italic")) +   # gene names italic, 6 pt
    guides(fill = guide_house_keys(nrow = 1))
}


#' The two rule-correlation forms, per region, read from the calibration, so "the score form is the one drawn,
#' and the call form is worse for a stated reason" is a measurement in the sidecar.
#' The composite's own per-region values, so the subtitle's pointer to the sidecar resolves to numbers.
.trio_row_lines <- function(rule_score = "amon+Pal2+7B2 (geo. mean)") {
  d <- tryCatch(readr::read_csv(HGS_CAL, show_col_types = FALSE, progress = FALSE),
                error = function(e) { warning("panels_hemilineage_gene_scan.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(d)) return("  (calibration table unreadable -- no composite values to report)")
  r <- d[as.character(d$score) == rule_score, ]
  if (!nrow(r))
    return(paste0("  NOT IN THE TABLE under the label '", rule_score, "' -- if the producer ",
                  "renamed it, this line is the symptom and the label must be re-synced."))
  .n <- function(x) ifelse(is.na(suppressWarnings(as.numeric(x))), "--",
                           sprintf("%+.2f", suppressWarnings(as.numeric(x))))
  c("  region          predicts DCV-rich   vs Nplp1",
    sprintf("  %-15s %-19s %s", r$region, .n(r$rho_pred_vs_observed), .n(r$rho_vs_switch)))
}

.rule_form_lines <- function(rule_score = "amon+Pal2+7B2 (geo. mean)") {
  if (!file.exists(HGS_CAL)) return("  (calibration table absent -- no rule-form summary)")
  d <- readr::read_csv(HGS_CAL, show_col_types = FALSE, progress = FALSE)
  if (!all(c("rho_vs_rule_score", "rho_vs_rule_call") %in% names(d)))
    return("  (the calibration predates the rule-form columns -- re-run the python step)")
  # the rule's own row is 1.0 by construction in the score column and is excluded from both
  # ranges, or it would set the maximum of one column and not of the other.
  d <- d[d$score != rule_score, , drop = FALSE]
  vapply(unique(d$region), function(r) {
    s <- d[d$region == r, , drop = FALSE]
    .r <- function(x) suppressWarnings(range(as.numeric(x), na.rm = TRUE))
    sc <- .r(s$rho_vs_rule_score); ca <- .r(s$rho_vs_rule_call)
    sprintf("  %-14s vs SCORE (drawn) %+.2f to %+.2f   vs CALL %+.2f to %+.2f   over %d genes",
            r, sc[1], sc[2], ca[1], ca[2], nrow(s))
  }, character(1), USE.NAMES = FALSE)
}

#' One line per region for the stats sidecar, read from the calibration rather than typed.
.calibration_summary_lines <- function() {
  if (!file.exists(HGS_CAL)) return("  (calibration table absent -- no per-region summary)")
  d <- readr::read_csv(HGS_CAL, show_col_types = FALSE, progress = FALSE) %>%
    dplyr::mutate(degenerate = as.logical(.data$degenerate))
  vapply(c("nerve cord", "central brain", "optic lobe"), function(r) {
    s <- d[d$region == r, ]
    if (!nrow(s)) return(sprintf("  %-14s not in the table", r))
    ok <- s[!s$degenerate, ]
    if (!nrow(ok))
      return(sprintf("  %-14s %3d populations %8s cells  NO gene is calibratable (all %d",
                     r, s$n_populations[1], format(s$n_cells[1], big.mark = ","), nrow(s)))
    b <- ok[which.max(ok$rho_pred_vs_observed), ]
    sprintf("  %-14s %3d populations %8s cells  best %-8s rho %+.3f  MAE %.3f  (%d of %d genes scorable)",
            r, b$n_populations, format(b$n_cells, big.mark = ","), b$score,
            b$rho_pred_vs_observed, b$mean_abs_error, nrow(ok), nrow(s))
  }, character(1), USE.NAMES = FALSE)
}

build_cell_rule_panels <- function() {
  p1 <- panel_cell_rule_calibration()
  if (!is.null(p1)) {
    # 8/12 of PAGE_W: c and d share the row horizontally, c taking 2/3 and d 1/3.
    # h_main 4.1 keeps the page inside 9.0 in; this panel has twelve short rows.
    # Not narrower than this: at 4/12 the volcano fails (ggrepel: "Viewport has zero dimension(s)")
    # or this panel clips its facet strips to other readable strings ("erve co", "ntral bra"),
    # the dangerous failure because nothing on the page says it is wrong. The
    # volcano needs 5 columns of 12 and this panel 7, so they cannot share a row of 12 with a third.
    # axis_one_line: "rho, predicted vs observed" would wrap to two under the wrapper's budget
    # (canvas 3.65 in wide), while 26 characters at 7 pt is ~1.3 in against an x run of about 3 in.
    # The contract is save_panel(w = slot_in / PANEL_SCALE) at both ends, so this must equal
    # assemble_manuscript.R's slot for it: 6/12, sharing an S4 row with the regional-rates panel.
    # h_main and 7 pt gene labels: below ~3 in the gene rows overprint each other at half width.
    save_panel(p1, "cell_rule_calibration_combined", .hx_w(6 / 12 * PAGE_W), 5.4,
               fig = HGS_FIG, h_main = 3.2, axis_one_line = TRUE)   # 3.2 with compact_legend(): the height goes to the genes, not the key's dead band
    write_stat_sidecar(
      file.path("figures", HGS_FIG, "links", "cell_rule_calibration_combined"),
      "Calibrated per-cell rule against connectome DCV-rich rates, three regions",
      c("ONE global threshold per (region, gene), RATE-MATCHED -- set to call the same overall",
        "fraction of cells that region's connectome calls DCV-rich (an error-minimising",
        "threshold blanks the optic arm, whose base rate is low). The LEVEL is",
        "therefore matched by construction, so MAE is FITTED and only the ordering is a test",
        "(external review M3). Reported: Spearman of predicted",
        "vs observed proportions across populations.",
        "",
        "THE GREY BAR IS Nplp1 (ASB, 2026-09-28: \"Drop the trio from panel e, and actually",
        "re-create e, should be 'correlates with Nplp1'\"). It is drawn from rho_vs_switch: each",
        "gene's per-population mean expression against the per-population mean of Nplp1's own",
        "expression -- like for like, both sides population means of a continuous per-cell",
        "quantity over the same cells. Nplp1 against itself is blanked, being 1 by construction.",
        "",
        "WHAT THIS BAR USED TO BE, because the change is recent and a reader tracing it needs",
        "both. Until 2026-09-25 the reference was amon alone (ASB, 2026-09-21: 'In d we have",
        "correlates with amon, but we should have correlates with rule'); from 2026-09-25 to",
        "2026-09-28 it was the PROCESSING TRIO's geometric mean, amon x Pal2 x 7B2. Both columns",
        "are RETAINED in the CSV -- rho_vs_rule_gene and rho_vs_rule_score -- so either can be",
        "recovered without re-running the producer.",
        "",
        "THE RETIRED TRIO'S OWN ROW IS NO LONGER DRAWN on this panel either: with Nplp1 as the",
        "reference the composite is neither reference nor candidate, and it double-counts amon,",
        "Pal2 and 7B2, each of which keeps its own row. Its per-region values, which the panel's",
        "subtitle points here for:",
        .trio_row_lines(),
        "",
        "THE TRIO'S vs-CALL FORM IS COMPUTED AND NOT DRAWN, and here is why, per region:",
        .rule_form_lines(),
        "The call form correlates a mean expression against a per-population RATE of cells with",
        ">= 2 of 3 detected, at each arm's native depth, so it compresses every gene toward zero",
        "and reads as dropout rather than co-expression.",
        "",
        # Computed from the CSV, not typed, so these lines follow the gene set.
        .calibration_summary_lines(),
        "A BLANK ROW IS NOT A MISSING MEASUREMENT. It is a gene whose predicted proportions",
        "barely vary, so its rho is noise off a near-constant vector. Usually the gene is",
        "detected in fewer cells than the region has DCV-rich neurons: l(2)efl clears BH in (b),",
        "where a population MEAN is rank-correlated against DCV count, yet is detected in only",
        "1.5% of cord cells, so no threshold on it can call the 18% the connectome calls rich.",
        "ALL THREE ARMS ARE NOW cp10k, and every scored gene is measured per cell in all three",
        "(ASB, 2026-09-09). The brain comes from GSE298900's counts layer for that reason.",
        "Ambiguous mappings are POOLED ON BOTH SIDES (ASB, 2026-09-08).",
        "Source: data/derived/single_cell/three_region_rule_calibration.csv",
        "  (python/single_cell/three_region_rule_calibration.py)"))
  }
  invisible(p1)
}


