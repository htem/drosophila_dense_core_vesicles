#!/usr/bin/env Rscript
########################################################################
#### Figure 3(e): proctolin is enriched in motor neurons            ####
########################################################################
# ASB, 2026-09-01: "In figure_3e,f we have the proctolin result, but we have a logical gap: a
# simple analysis that shows proctolin is enriched in motor neurons in vnc and brain transcriptome
# data. Can this join the row, so we have e,f,g, where e is now that analysis?"
#
# THE GAP THIS CLOSES. (f) and (g) are microscopy -- a reporter line and an anti-Proc stain in
# motor neurons. An image shows PRESENCE in the cells you looked at; it cannot show ENRICHMENT,
# which is a claim about the cells you did not look at. Two transcriptomes supply the comparison,
# one per region, and they agree.
#
# EVERY PEPTIDE IS RANKED, NOT JUST PROCTOLIN, because a single gene's ratio means nothing without
# the field it sits in. Enrichment is DEPTH-MATCHED; the drawn ranking keeps genes detected in at
# least 5% of motor neurons (ASB 2026-11-24), and the sidecar lists every scored gene. Each point
# carries a 95% interval on its ratio.
#
# Input : data/derived/single_cell/proctolin_motor_enrichment.csv (python/connectivity/proctolin_motor_enrichment.py)
#   source("R/startup/load_light.R"); source("R/figures/panels_proc_motor_enrichment.R")
#   build_proc_motor_enrichment()
suppressMessages({ library(dplyr); library(ggplot2) })

PROC_SRC <- "data/derived/single_cell/proctolin_motor_enrichment.csv"

# 24/96 of the page, h_main 2.85: figure 4's first row is four across -- this panel, the two
# microscopy images and the brain-cord agreement plot. Brain ticks every 3x, the class key on
# two rows and right-aligned strips make it fit; narrower, the ticks, strips and key clip
# ("central brain", "packaging"). The height brings the row toward the images' height.
build_proc_motor_enrichment <- function(slot_in = 24 / 96 * PAGE_W, h_main = 2.85) {   # h_main: see the note above
  if (!file.exists(PROC_SRC))
    stop("proctolin panel: ", PROC_SRC, " is absent -- run ",
         "python/connectivity/proctolin_motor_enrichment.py")
  d <- readr::read_csv(PROC_SRC, show_col_types = FALSE)
  # DEPTH-MATCHED ENRICHMENT IS THE ONE DRAWN (external review M5, 2026-09-09). The three-marker
  # AND rule that defines "motor" selects deeply sequenced cells -- median nUMI 6,063 against
  # 2,448 -- so on RAW detection every gene is enriched and the median gene sits at 1.53, making
  # the dashed null at 1.0 the wrong reference. On the depth-matched columns, which already
  # existed upstream and were simply not carried through, the median gene falls to 0.88 (brain)
  # and 1.14 (cord) -- so 1.0 IS the right null once matched -- while proctolin RISES, 3.80 to
  # 6.08 in the brain and 3.02 to 3.55 in the cord. The raw column stays in the CSV.
  if (!"enrichment_ds" %in% names(d) || all(!is.finite(d$enrichment_ds))) {
    warning("proctolin panel: no depth-matched enrichment in ", PROC_SRC, " -- FALLING BACK to ",
            "raw enrichment, where the median gene is 1.53 and the 1.0 reference line is wrong. ",
            "Re-run python/connectivity/proctolin_motor_enrichment.py.", call. = FALSE)
  } else {
    # THE FRACTIONS TRAVEL WITH THE RATIO. Point size and the caption's "x% of motor vs y% of
    # other" read frac_mn / frac_other; drawing a depth-matched ratio beside RAW fractions gave
    # "50% vs 13%, 6.1x", which is not one measurement (50/13 is 3.8). All three are now the
    # depth-matched values, so the label multiplies out.
    d$enrichment <- d$enrichment_ds
    d$frac_mn    <- d$frac_mn_ds
    d$frac_other <- d$frac_other_ds
    # the depth-matched fractions are over the depth-matched cells, so the interval uses their counts
    if (all(c("n_mn_ds", "n_other_ds") %in% names(d))) { d$n_mn <- d$n_mn_ds; d$n_other <- d$n_other_ds }
    else warning("proctolin panel: no n_mn_ds / n_other_ds in ", PROC_SRC, " -- the 95% interval uses ALL cells ",
                 "as the group sizes. Re-run python/connectivity/proctolin_motor_enrichment.py.", call. = FALSE)
  }
  # DETECTION THRESHOLD (ASB 2026-11-24): reads a gene needs in a cell to count as detected, and the
  # common library size the cells were thinned to first; both are stated on the panel.
  min_reads <- if ("min_reads" %in% names(d)) unique(d$min_reads) else 1L
  if (length(min_reads) != 1) stop("proctolin panel: more than one min_reads in ", PROC_SRC)
  ds_depth <- if ("ds_depth_umi" %in% names(d)) {
    dd <- d %>% dplyr::distinct(region, ds_depth_umi)
    paste(sprintf("%s UMI (%s)", format(round(dd$ds_depth_umi), big.mark = ","),
                  ifelse(dd$region == "brain", "brain", "nerve cord")), collapse = " and ")
  } else { warning("proctolin panel: no ds_depth_umi in ", PROC_SRC, call. = FALSE); "a common library size" }
  det_rule <- sprintf("detected = at least %d read%s in a cell (after depth matching to %s)",
                      min_reads, if (min_reads == 1) "" else "s", ds_depth)
  # Only a gene with no detection in EITHER group (NaN ratio) is unscoreable and drops here; the 5% floor on
  # what is DRAWN comes after the intervals, below.
  d <- d %>% dplyr::filter(is.finite(enrichment))
  if (!nrow(d)) stop("proctolin panel: no finite enrichment values")
  # 95% INTERVAL ON THE RATIO OF DETECTION FRACTIONS (review C3 asked for intervals). This is
  # the log-scale interval for a ratio of two proportions (Katz et al. 1978), on the
  # depth-matched detection counts: SE(log RR) = sqrt(1/a - 1/n_mn + 1/c - 1/n_other). NOT the
  # Fisher-exact interval, which is on the ODDS ratio -- a different quantity from the one on
  # the axis, and for proctolin (36% of motor cells) visibly so. Counts are recovered from the
  # fractions and the group sizes the upstream table carries.
  d <- d %>% dplyr::mutate(
    .a  = pmax(round(frac_mn * n_mn), 0.5),        # half-count floor keeps a zero cell finite
    .c  = pmax(round(frac_other * n_other), 0.5),
    .se = sqrt(1 / .a - 1 / n_mn + 1 / .c - 1 / n_other),
    ci_lo = enrichment * exp(-1.96 * .se),
    ci_hi = enrichment * exp( 1.96 * .se)) %>%
    dplyr::select(-.a, -.c, -.se)
  # 5% FLOOR ON THE DRAWN RANKING (ASB 2026-11-24): a gene enters the ranking only if it is detected in at least
  # 5% of motor neurons (depth-matched). A ratio off a handful of cells is not a peptide motor neurons express.
  # The full table, floor or not, goes to the sidecar and stays in the CSV.
  min_frac_mn <- 0.05
  d_all <- d %>% dplyr::mutate(drawn_floor = frac_mn >= min_frac_mn)
  d <- d %>% dplyr::filter(frac_mn >= min_frac_mn)
  if (!any(d$gene == "Proc")) warning("proctolin panel: Proc falls below the 5% motor-detection floor", call. = FALSE)
  # region order: brain first, to match the rest of the paper
  d$region <- factor(d$region, levels = intersect(c("brain", "nerve cord"), unique(d$region)))
  # GROUP BY region AND gene_class. With both classes in one frame a region-only grouping ranks
  # a transporter against a precursor, and the `rank <= 5` / `rank <= 4` cuts below would then
  # mean nothing -- the same mixing the upstream script's own log had to be split for.
  d <- d %>% dplyr::group_by(region, gene_class) %>%
    dplyr::arrange(dplyr::desc(enrichment), .by_group = TRUE) %>%
    dplyr::mutate(rank = dplyr::row_number()) %>% dplyr::ungroup() %>%
    dplyr::mutate(is_proc = gene == "Proc",
                  .key = dplyr::case_when(gene == "Proc" ~ "proctolin",
                                          gene_class == "amine" ~ "amine",
                                          TRUE ~ "other neuropeptide"))
  # HOW MANY GENES TO DRAW. All of them is unreadable; the top SIX per region carries the ranking
  # and the caption states the denominator, so a reader sees proctolin is first of N rather than
  # first of six. Six not ten because ASB put this panel in a THREE-panel row (e, f, g) beside two
  # microscopy images that need ~2.2 in each, leaving ~2.3 in here.
  # AMINE GENES ADDED 2026-09-05 (ASB: "include vmat, vglut and amine related genes"). They are
  # ranked SEPARATELY from the precursors upstream, because a vesicular transporter expressed in
  # most neurons has a different baseline from a peptide expressed in a few; one ranking over both
  # would order them by rarity rather than by enrichment.
  # WHY 5 + 4 AND NOT 6 + ALL. Row 3 is jointly bound: this panel draws 1.69 in and the two
  # microscopy images 1.67 in, so every extra gene row raises the ROW and therefore the page,
  # 1:1, against 0.50 in of headroom. Nine rows per facet is what fits. Five precursors still
  # carries the ranking -- the caption gives the denominator -- and four amines is enough to
  # include Vmat in both regions and VGlut in the brain, which are the two ASB named.
  n_all <- d %>% dplyr::count(region, gene_class, name = "n_expressed")
  # DEEPER (ASB, 2026-09-16: "In f maybe we could go deeper down the list a bit?"). 5 + 4 -> 8 + 5,
  # so thirteen rows a facet instead of nine. Height pays for it, which is the same request's
  # other half; the two rankings stay SEPARATE, because a vesicular transporter expressed in most
  # neurons and a peptide expressed in a few do not share a baseline.
  top <- d %>% dplyr::filter((gene_class == "neuropeptide" & rank <= 8) |
                             (gene_class == "amine"        & rank <= 5))
  proc <- d %>% dplyr::filter(is_proc)
  .np <- n_all %>% dplyr::filter(gene_class == "neuropeptide")
  lab <- paste(sprintf("%s: %.2g%% of motor vs %.2g%% of other, %.3gx (95%% CI %.3g-%.3g), rank %d of %d",
                       proc$region, 100 * proc$frac_mn, 100 * proc$frac_other,
                       proc$enrichment, proc$ci_lo, proc$ci_hi, proc$rank,
                       .np$n_expressed[match(proc$region, .np$region)]), collapse = "; ")
  message("proctolin: ", lab)

  # ORDER WITHIN EACH REGION, NOT ACROSS THEM. `reorder(gene, enrichment)` ranks a gene by its
  # MEAN over both facets, so proctolin (6.08 brain, 3.55 cord; mean 4.8) drew BELOW Ilp7 (5.84,
  # brain only) in the brain facet -- the panel's headline ordering inverted by a factor-level
  # artefact. The gene label is suffixed with its region so each facet gets its own levels, and
  # the axis strips the suffix back off.
  top <- top %>% dplyr::arrange(enrichment) %>%
    dplyr::mutate(gene_f = factor(paste0(gene, "___", region),
                                  levels = unique(paste0(gene, "___", region))))
  p <- ggplot(top, aes(x = enrichment, y = gene_f)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = paper_col("line_grey"),
               linewidth = 0.3) +
    geom_segment(aes(x = 1, xend = enrichment, yend = gene_f),
                 colour = paper_col("line_grey"), linewidth = 0.25) +
    # the 95% interval on the ratio, drawn UNDER the point so a tight interval reads as a point
    geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi, y = gene_f),
                  width = 0, colour = paper_col("line_grey"), linewidth = 0.35,
                  orientation = "y") +
    # GENE SYMBOLS, the FlyBase form every row uses: the source names natalisin by its full name, so it is
    # mapped to its symbol here (aesthetic review 2026-11-04; "natalisin" was the one lower-case word in a column
    # of symbols)
    scale_y_discrete(labels = function(x) { g <- sub("___.*$", "", x); g[g == "natalisin"] <- "Ntl"; g }) +
    # single-character ticks: the intervals stretch the axis to ~8 and the default 2.5/5.0/7.5
    # labels collided into "2.55.07.5" at this panel's 2.28 in drawn width; breaks_pretty(3)
    # left one tick. Odd integers keep the dashed 1.0 reference on a labelled tick.
    # FREE x PER REGION (aesthetic review 2026-11-04): on one shared 1-8 axis the cord facet's data stopped near 4
    # and left a dead right band. Breaks by each facet's own range: odd integers on the wide brain axis (the panel
    # is now saved at its 4/12 slot, so they no longer crowd), unit steps on the short cord one.
    # FOLD TICKS WITH x (fmt_fold, style spec 2026-11-09), so the axis carries its unit and the title says what over
    # Brain ticks every 3x since figure 4 row 1 was re-cut (ASB 2026-11-09, "a and d can reduce width"): at 23/96
    # the odd-integer labels ran together ("1x3x5x7x9x").
    scale_x_continuous(breaks = function(lim) { b <- if (lim[2] > 5) c(1, 4, 7) else 1:4; b[b <= lim[2]] },
                       labels = function(b) fmt_fold(b)) +
    # THREE states now, not two: proctolin, other precursor, amine/packaging. Colour carries the
    # CARGO CLASS, which is what a reader needs to not read the two rankings as one list.
    # INK / GREY / OPEN, NOT RED / BLUE / PURPLE: proctolin
    # is the one class the title names, so it is the dark highlight (mark_dark's role: a highlight
    # that is not DCV identity); other precursors are grey, and amines OPEN so the third state does
    # not rest on a third shade of grey.
    geom_point(aes(colour = .key, fill = .key, size = frac_mn), shape = 21, stroke = 0.5) +
    scale_colour_manual(values = c(proctolin = house_col("ink"),
                                   `other neuropeptide` = house_col("mark"),
                                   amine = house_col("mark_dark")),
                        breaks = c("proctolin", "other neuropeptide", "amine"),
                        labels = c("proctolin", "peptide", "amine / packaging"),
                        name = NULL) +
    scale_fill_manual(values = c(proctolin = house_col("ink"),
                                 `other neuropeptide` = house_col("mark"),
                                 amine = "white"),
                      breaks = c("proctolin", "other neuropeptide", "amine"),
                      labels = c("proctolin", "peptide", "amine / packaging"),   # VGlut and Vmat are packaging genes
                      name = NULL) +
    # FEWER SIZE KEYS: five swatches at 10-50% was most of the legend's width on a half-page panel.
    # NO SIZE KEY. Even three swatches ran off the right edge of a 2.28 in panel. Size still
    # carries the detection fraction -- proctolin's dot is the biggest in both regions, which is
    # the point -- and the subtitle says so, which is where descriptive text belongs anyway.
    # A SIZE KEY AGAIN, ON A SECOND KEY LINE (Wei-Chung Lee, Doc comment 2026-11-03: "size, fraction
    # detecting" needs a dot to calibrate it). It cannot share the first line (above), and an inside
    # key collided with the cord facet's gene labels (tried 2026-11-04: the facets are too narrow), so
    # it takes its own line under the class key, inside the same canvas height. 5% and 30% bracket the
    # drawn range (proctolin 17% cord, 36% brain).
    scale_size_continuous(range = c(1.1, 3.4), breaks = c(0.05, 0.3), labels = c("5%", "30%"),
                          limits = c(0.05, NA),   # the 5% floor is the smallest dot, so its key dot stays on
                          name = "motor neurons detecting",
                          guide = ggplot2::guide_legend(nrow = 1, order = 2,
                                                        override.aes = list(shape = 21, stroke = 0.5,
                                                                            colour = house_col("mark"),
                                                                            fill = house_col("mark")))) +
    # ONE ROW (ASB, 2026-09-16: "the legend one line"). Three keys on one line clipped the last
    # to "amine / p" at 2.28 in when the middle key read "other neuropeptide"; shortening it to
    # "other peptide" takes the three keys from ~34 characters to ~27, which fits. The full
    # wording is in the figure legend, where a definition belongs.
    # THE LEGEND AND THE STRIP ARE WIDTH-DEPENDENT, and this panel now has two widths.
    # Measured 2026-09-21 at slot 3/12 (the four-panel last row ASB asked for): the gene
    # labels and the x ticks are FINE -- the note above that predicted they would run out of
    # room was wrong about which element breaks -- but the three legend keys on one row lose
    # "amine or packaging" off the right edge, and "nerve cord" loses its first two letters.
    # So at a quarter-page slot the keys stack and the strip uses the short region name.
    # Both stay as they were at a third of a page, where they fit.
    # ONE LINE AT ANY SLOT (ASB, 2026-09-28: "The legends to f and g should be on one line.").
    # The `slot_in <= 2` branch below sent this panel to one COLUMN -- three stacked keys -- and
    # 3/12 of the page is 1.71 in, so that branch was always taken. Forcing three columns needs
    # the labels to fit: "proctolin / other peptide / amine" is 27 characters and does not, so
    # the middle key drops to "peptide" (21 characters total). What that loses is the word
    # "other", and the caption already says the class is "other neuropeptide precursor", so the
    # information is not lost from the panel -- only from the key.
    # TWO KEY ROWS since figure 4 row 1 was re-cut (ASB 2026-11-09, "a and d can reduce width to make space" for the
    # microscopy): at 23/96 the one-row class key lost "packaging" off the right edge, so amine / packaging wraps.
    guides(colour = ggplot2::guide_legend(nrow = 2, byrow = TRUE, order = 1),
           fill = ggplot2::guide_legend(nrow = 2, byrow = TRUE, order = 1)) +
    # REGION NAMES AS ON (b), "central brain" / "nerve cord", at every slot (aesthetic review 2026-11-04: "cord"
    # beside (b)'s "nerve cord", and the brain arm is the Allen CENTRAL-brain atlas)
    facet_wrap(~ region, scales = "free", nrow = 1,
               labeller = ggplot2::as_labeller(c(brain = "central brain", `nerve cord` = "nerve cord"))) +
    # TITLE. On the full 52-gene panel Ilp7 enters the BRAIN arm at 4.73x against proctolin's
    # 3.80x, so proctolin is not the most motor-enriched neuropeptide in both regions; it is
    # rank 1 in the cord. The title leads with the claim that is both true and stronger, and is
    # the one this panel already encodes as POINT SIZE: proctolin is in 50.0% of brain motor
    # neurons against Ilp7's 2.2%.
    labs(title = "Proctolin is the peptide motor neurons express, and the most enriched in the cord",
         subtitle = paste("Detection in MOTOR neurons over detection in all other neurons, gene by gene,",
                          "in two independent atlases: adult central",
                          "brain (Allen et al. 2026) and pupal nerve cord (Cachero et al. 2026).",
                          "Motor neurons are rhea & futsch & twit, the manuscript's own call.",
                          # THE THIRD TEXT. The page strips this subtitle, so it must be kept
                          # true by hand: `.labs.tsv` feeds
                          # figure_3.txt, which is what a reviewer reads beside the panel alone.
                          "Color is the cargo class: proctolin, other neuropeptide precursor, and",
                          "amine or packaging gene. The classes are ranked SEPARATELY -- a vesicular",
                          "transporter expressed in most neurons and a peptide expressed in a few do",
                          "not share a baseline -- and the top eight precursors and top five amines",
                          "are drawn per region. VGlut, VAChT and Gad1 appear for the brain only:",
                          "the nerve-cord source carries no rows for them.",
                          # "Top ten shown" was WRONG and contradicted "Top six per region" three
                          # lines above it: the panel draws rank <= 6 and only the SIDECAR table
                          # lists ten. Corrected to name the 1% floor, which is what this clause
                          # is actually about.
                          "Detection is DEPTH-MATCHED: motor and other cells are thinned to a",
                          "common library size before counting, because the three-marker rule",
                          "selects deeply sequenced cells and on raw detection every gene looks",
                          paste0("enriched; ", det_rule, ". Cells below that library size are left out."),
                          "The motor call itself uses any read of rhea, futsch and twit.",
                          "Genes detected in at least 5% of motor neurons are ranked (the full table is in the sidecar); point",
                          "size is the fraction of motor neurons detecting the gene (key dots, 5% and 30%).",
                          "Horizontal bars are 95% intervals",
                          "on the ratio of detection fractions. Dashed line, no enrichment."),
         # ONE LINE (ASB, 2026-09-16). `wrap_axis_titles()` budgets about 20 characters for an
         # x title at this saved width, and "fold enrichment in motor neurons" is 31, so it wrapped
         # to two. The subtitle and the figure legend both say what it is enrichment OVER.
         # "enrichment in motor neurons" with x ticks (2026-11-09 style pass): what is enriched where, the unit on the ticks
         x = "enrichment in motor neurons", y = NULL) +
    # HOUSE STYLE (2026-10-21 pilot): theme_house() sets the ladder and the one-line key; only gene italics are local.
    theme_house() +
    # key anchored at the plot's left edge, not the panel's: at the gutter-corrected width (lead 2026-10-21) the
    # one-line key overran the right edge by its last word (width change only; the pilot's chart is unchanged)
    # plain strips (aesthetic review 2026-11-04): bold means DCV-rich in this paper.
    # ONE KEY LINE WAS ASKED FOR AND IS NOT POSSIBLE: the class key and the size key together measure ~5.5 in at
    # this 3.5 in canvas, so the size key keeps its own second line (rejected 2026-11-04; row a-c is x-aligned instead).
    # strip.clip off (2026-11-09): at 28/96 "central brain" is a hair wider than its facet and runs into the gap
    # HOUSE STRIPS (7 pt bold, left) since the 2026-11-09 style spec: the paper-wide strip style, no plain override.
    # The size key keeps its own second line (two lines allowed): the class key fills the first.
    # STRIPS RIGHT-ALIGNED to the facet's right edge since figure 4 row 1 was re-cut (ASB 2026-11-09, "a and d can reduce
    # width"): left-aligned, "nerve cord" is wider than its facet and ran off the canvas; right-aligned it overhangs the
    # empty band above the gene names instead.
    theme(axis.text.y = element_text(face = "italic"), strip.clip = "off", strip.text = element_text(hjust = 1),
          legend.location = "plot",
          legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(1, "pt"))
  # SAVE WIDTH (lead, 2026-10-21): (slot - 8 pt tag gutter) / 0.625, so the panel is not shrunk at placement
  w <- (slot_in - 8 / 72) / 0.625
  # h_main (set in the signature) holds 13 gene rows a facet at the fixed 0.625 scale within
  # the row; `axis_one_line` keeps the x title on one line at this width rather than letting
  # the wrapper split it.
  save_panel(p, "np_proc_motor_enrichment_combined", w = w, h = 4.4, fig = "figure_2",
             h_main = h_main, axis_one_line = TRUE)   # h_main: see the signature
  st <- file.path("figures", "figure_2", "links",
                  "np_proc_motor_enrichment_combined_stats.txt")
  writeLines(c("Proctolin enrichment in motor neurons, two atlases",
               "--------------------------------------------------",
               paste("Date:", format(Sys.time())),
               "Motor call: rhea & futsch & twit all detected (Nguyen et al. 2024), the same",
               "definition behind mn_brain_n and mn_vnc_any_peptide_frac.",
               "Genes restricted to data/reference/np_gene_panel.csv; every scored gene is ranked (no",
               "detection floor) on DEPTH-MATCHED enrichment; fractions are depth-matched too.",
               "ci_lo/ci_hi: 95% log-scale interval on the ratio of detection fractions.",
               paste0("Detection rule: ", det_rule, "."),
               "Drawn ranking: genes detected in at least 5% of motor neurons (depth-matched); the table below lists every",
               "scored gene, with drawn_floor marking those that pass.",
               "", lab, "",
               knitr::kable(d_all %>% dplyr::arrange(region, gene_class, dplyr::desc(enrichment)) %>%
                 dplyr::transmute(region, gene_class, gene, drawn_floor,
                                  frac_mn = round(frac_mn, 3), frac_other = round(frac_other, 3),
                                  enrichment = round(enrichment, 2),
                                  ci_lo = round(ci_lo, 2), ci_hi = round(ci_hi, 2)),
                 format = "pipe")), st)
  message("wrote ", st)
  invisible(p)
}
if (identical(environment(), globalenv())) invisible(build_proc_motor_enrichment())
