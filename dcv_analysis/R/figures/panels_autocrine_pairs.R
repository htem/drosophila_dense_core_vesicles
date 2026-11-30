###########################################################################
####  S7(b): can a neuropeptidergic cell hear its own peptide?         ####
###########################################################################
# ASB, 2026-10-06: "Figure S6b needs to be made, with a simple auto-receptor analysis."
#
# THE DOC ALREADY ASKS FOR THIS PANEL BY NAME and carries a literal `[build]` marker on the
# sentence: "...a neuropeptide transcript together with one of its de-orphaned receptors, the
# chance the two co-occur no more often than chance (**Figure S6b**) [build]". So the panel's job
# is fixed by the prose: show whether co-detection beats chance, pair by pair.
#
# NOTHING IS RE-DERIVED HERE. `python/single_cell/autocrine_peptide_receptor.py` already computed it and its
# outputs are committed; this file only draws them. Re-deriving would risk a second, disagreeing
# version of a number the Doc quotes.
#
#   source("R/startup/load_light.R"); source("R/figures/panels_autocrine_pairs.R")
#   build_autocrine_pairs_panel()
suppressMessages({ library(dplyr); library(ggplot2) })

AC_SRC  <- "data/derived/single_cell/allen_autocrine_pairs.csv"
AC_SUM  <- "data/derived/single_cell/allen_autocrine_summary.csv"
AC_FIG  <- "figure_1"                    # S7 draws from figure_2/links
AC_NAME <- "np_autocrine_pairs_singlecell"
if (!exists(".hx_w")) source("R/figures/house_soma_dcv_helpers.R")   # house migration local helpers (.hx_w: gutter-net saved width)
AC_W    <- .hx_w(PAGE_W)                 # full width less the 8 pt tag gutter, / 0.625 (lead correction 2026-10-21)
# The pairs run along x, where the full page width gives each of the 49 a 0.22 in saved pitch --
# room for 9 pt rotated names -- and the panel stays short so S7(a) can take the height its 59
# gene labels need.
AC_H    <- 2.3   # 2.3 (ASB 2026-11-14: room for S7(c), the exosome genes); the plot band above 2x is mostly empty, labels keep their height

build_autocrine_pairs_panel <- function() {
  if (!file.exists(AC_SRC)) stop("panels_autocrine_pairs: ", AC_SRC, " ABSENT -- build it with ",
                                 "python3 python/single_cell/autocrine_peptide_receptor.py")
  d <- readr::read_csv(AC_SRC, show_col_types = FALSE, progress = FALSE)
  s <- readr::read_csv(AC_SUM, show_col_types = FALSE, progress = FALSE)
  getq <- function(q) { v <- s$value[s$quantity == q]; if (length(v)) as.numeric(v[1]) else NA_real_ }

  # SIGNIFICANCE IS THE PANEL'S SUBJECT, so it is drawn rather than filtered away. The Doc's
  # sentence is about whether co-occurrence beats CHANCE, and 19 of the 49 pairs do not -- hiding
  # them would answer a different question from the one the prose asks.
  # BH OVER THE DRAWN PAIRS (ASB 2026-11-04, "Correct P-values as needed"): the filter below is applied first so q is
  # taken over exactly the pairs on the panel.
  d <- d %>%
    filter(is.finite(obs_over_exp), obs_over_exp > 0) %>%
    mutate(pair = paste0(peptide, " -> ", receptor),
           q_bh = stats::p.adjust(p_hypergeom_enriched, "BH"),
           sig  = q_bh < 0.05,
           # no statistic in the key (ASB 2026-11-09 panel rule): the test (BH q < 0.05, one-sided hypergeometric)
           # is in the legend; every significant pair sits above chance, so "enriched" is exact
           lab  = ifelse(sig, "enriched", "not enriched"),
           # CONFIDENCE IS DRAWN, not left to the legend. Without it a deorphanized pair and a
           # best-guess one plot alike, which overstates how much of this rests on established
           # pharmacology. `confidence` rides along in the producer's output from
           # data/reference/peptide_receptor_pairs.csv (40 high, 9 medium among the scorable).
           conf = factor(ifelse(confidence == "high", "deorphanized", "weaker evidence"),
                         levels = c("deorphanized", "weaker evidence"))) %>%
    filter(is.finite(obs_over_exp), obs_over_exp > 0) %>%
    arrange(obs_over_exp) %>%
    mutate(pair = factor(pair, levels = pair))
  n_sig <- sum(d$sig); n_up <- sum(d$sig & d$obs_over_exp > 1)

  p <- ggplot(d, aes(pair, obs_over_exp)) +
    # CHANCE IS THE REFERENCE, so it is a drawn rule and not an axis label the reader must infer.
    geom_hline(yintercept = 1, linewidth = 0.4, colour = unname(paper.cols[["dark_grey"]])) +
    geom_segment(aes(y = 1, yend = obs_over_exp, xend = pair), linewidth = 0.3,
                 colour = unname(paper.cols[["line_grey"]])) +
    geom_point(aes(fill = lab, size = frac_pep_cells_with_receptor, shape = conf),
               stroke = 0.25, colour = "grey25") +
    # 21 circle / 24 triangle: both FILLED, so the significance fill still reads on either.
    scale_shape_manual(values = c("deorphanized" = 21, "weaker evidence" = 24), name = NULL) +
    # dark grey vs pale (house style 2026-10-16): FAFB red is a dataset colour, not "significant"
    scale_fill_manual(values = c("enriched" = house_col("mark_dark"),
                                 "not enriched" = house_col("context")), name = NULL) +
    # PEPTIDE UPRIGHT, RECEPTOR GENE ITALIC (FlyBase convention, ASB): "Ilp5 -> InR" is a
    # product and a gene, so the label is plotmath, peptide in FlyBase case via np_symbol().
    scale_x_discrete(labels = function(x) {
      pr <- strsplit(as.character(x), " -> ", fixed = TRUE)
      pep <- np_symbol(vapply(pr, `[`, "", 1)); rec <- vapply(pr, `[`, "", 2)
      # 'peptide/receptor', receptor italic: the plotmath arrow drew from a non-Helvetica symbol font
      parse(text = sprintf('plain("%s/")*italic("%s")', pep, rec))
    }) +
    scale_size_continuous(range = c(0.8, 3.0), name = "peptide+ cells also receptor+",   # ONE-line title
                          labels = scales::percent_format(accuracy = 1)) +
    labs(title = "Neuropeptide and cognate receptor co-detection, against chance",
         subtitle = sprintf(paste(
           "One point per curated peptide/receptor pair (%d scorable of %d in",
           "data/reference/peptide_receptor_pairs.csv) in the Allen central-brain atlas. y is observed",
           "co-detection over the independence expectation, so 1 is chance. %d of %d pairs clear",
           "BH q < 0.05 (one-sided hypergeometric) and all %d of those sit above 1. Point size is the share of",
           "peptide-expressing cells that also carry the receptor, which is 5-25%% for most pairs:",
           "the enrichment is consistent but modest. Shape separates deorphanized pairs from those",
           "resting on weaker evidence, so the two are not read as equally established."),
           nrow(d), round(getq("n_pairs_scorable") + getq("n_pairs_unscorable")),
           n_sig, nrow(d), n_up),
         # 'obs / exp' (review must-fix S7 a: the full title ran off the page top); the legend defines it
         # the meaning on the axis, the ratio in brackets (ASB 2026-11-01: axes say what they measure, units in brackets)
         y = "co-detection (obs / exp)", x = NULL) +
    # THE FILL KEY LOSES ITS COLOUR ONCE `shape` IS MAPPED -- ggplot draws the fill guide with the
    # default shape 19, which has no fill, so "not significant" and "P < 0.05" both came out as
    # identical dark dots and the significance distinction vanished FROM THE KEY while remaining
    # correct in the data. Found by opening the PNG. `override.aes` puts a fillable shape back.
          # 49 pair names, NONE dropped: the Doc's sentence asks whether co-occurrence beats chance,
          # so the 19 non-significant pairs are the point. (Flipped 2026-10-15: the names now run along x at a 0.22 in saved pitch, so they get
          # 9 pt saved, ~5.6 pt drawn, rotated to read bottom-up.)
          # ARIAL FOR THESE LABELS ONLY (2026-10-16, S7 aesthetic review): Helvetica has no U+2192,
          # so cairo_pdf drew plotmath's %->% as a .notdef BOX in the tracked _main.pdf ("CNMa []
          # CNMaR"), and any page rasterised from that PDF printed 49 boxes. The PNG device fell back
          # to another font, which is why the 00:36 page looked right. Arial carries the arrow and
          # is metric-identical to Helvetica, so nothing else on the axis moves.
    # the three keys on ONE line below (review should-fix S7 a: they ran together, with a two-line size title)
    guides(fill  = guide_house_keys(nrow = 1, order = 1, override.aes = list(shape = 21, size = 2.6)),
           # open swatches: filled grey70 would match the "not significant" key and the two would read as one
           shape = guide_house_keys(nrow = 1, order = 2, override.aes = list(fill = "white", size = 2.6)),
           size  = guide_house_keys(nrow = 1, order = 3)) +
    theme_house(legend = "bottom") +
    # pair names at 60 degrees, 6 pt, Helvetica (were 90 degrees, 9 pt authored, Arial): a third less height
    theme(panel.grid.major.x = element_blank(), legend.spacing.x = grid::unit(.pu(6), "pt"),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))   # 90, never 60 (style spec 2026-11-09)

  save_panel(p, AC_NAME, AC_W, AC_H + label_block_height(plot_label_text(p), AC_W),
             fig = AC_FIG, h_main = AC_H)   # two-line y title allowed (ASB); one line clips it

  write_stat_sidecar(file.path("figures", AC_FIG, "links", AC_NAME),
    "Autocrine capability: neuropeptide and cognate receptor co-detection (Allen central brain)", c(
    sprintf("Pairs drawn: %d. Significant (one-sided hypergeometric, BH q < 0.05 over the drawn pairs): %d, of which above chance: %d.",
            nrow(d), n_sig, n_up),
    sprintf("Autocrine-capable share of all central-brain neurons: %.1f%% of %s.",
            100 * getq("autocrine_capable_frac_all_neurons"),
            format(s$n[s$quantity == "autocrine_capable_frac_all_neurons"][1], big.mark = ",")),
    sprintf("Top pairs by obs/exp: %s",
            paste(utils::tail(sprintf("%s %.2f", d$pair, d$obs_over_exp), 5), collapse = "; ")),
    # COMPUTED, not typed, so the count and the pairs above obs/exp 2 follow the data.
    sprintf("ENRICHMENT IS MOSTLY MODEST -- %d of %d significant pairs sit below obs/exp 2 (above 2: %s),",
            sum(d$sig & d$obs_over_exp < 2), n_sig,
            paste(d$pair[d$obs_over_exp >= 2], collapse = ", ")),
    "on co-detection rates of 5-25% for most pairs. The panel draws the non-significant pairs too, because the Doc's sentence asks",
    "whether co-occurrence beats chance and hiding the ones that do not would answer a different",
    "question.",
    sprintf("Pair confidence IS drawn (shape): %d deorphanized, %d on weaker evidence.",
            sum(d$conf == "deorphanized"), sum(d$conf == "weaker evidence")),
    "Source: data/derived/single_cell/allen_autocrine_pairs.csv (python/single_cell/autocrine_peptide_receptor.py).",
    "NOT re-derived here -- this file only draws the committed table."))
  cat("wrote", AC_NAME, "-- OPEN THE PNG\n")
  invisible(d)
}
