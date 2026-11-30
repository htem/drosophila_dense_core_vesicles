# =============================================================================
#### Figure 2: which transcriptomic rule recovers the connectome's DCV-rich rate  ####
# =============================================================================
# The argument this panel exists to draw:
#
#   *"We also need this figure offering to capture the 'whether' a neuron is peptidergic vs. the
#   'how much' distinction. As I understand it, neuropeptide transcripts and machinery are often
#   expressed in neurons that do not make DCVs. About 25% of all cell types / neurons make DCVs,
#   but dimm massively under-predicts it, and things like Amon over-predict. Oddly, one of the
#   best interpretable correlates is Nplp1. As it is transcribed downstream of dimm activation,
#   which might be quite transient, I think Nplp1 (which is some sort of signal peptide) might
#   indicate if the DCV-making programme is active in a cell, whereas then the machinery
#   expression might indicate 'how much' is then made."*
#
# The panel draws the first half of that -- whether -- because that half is a like-for-like
# comparison the data supports outright: four candidate rules, three regions, one observed rate
# per region, no statistics needed to read it. The second half (how much) is a different
# quantity measured on a different set and is the weaker half; it is not drawn here (see the
# sidecar).
#
# Why a panel rather than a sentence. The failure of the machinery rules is the reason the switch
# rule is credible: showing the rule that won without what it beat would leave the reader to
# take the choice on trust.
#
# Every number is read, none is typed. The three depth-matched rules come from the calibration
# producer's own transfer table, so this panel and panel (a) cannot disagree about what a rule
# calls. dimm is not in that table (it is not a candidate rule there) and comes from the dimm
# test table instead.
#
# Usage:
#   source("R/startup/load_light.R"); source("R/figures/panels_rule_candidates.R")
#   build_rule_candidates_panel()
# =============================================================================
source("R/startup/load_light.R")
if (!exists(".hx_logticks")) source("R/figures/house_soma_dcv_helpers.R")   # local house helpers
suppressMessages({ library(ggplot2); library(dplyr); library(readr) })

RC_TRANSFER <- "data/derived/single_cell/cord_rule_transfer.csv"
RC_DIMM     <- "data/derived/single_cell/dimm_optic_test.csv"
RC_EM       <- "data/derived/single_cell/dcv_rich_region_rates.csv"

# The rule labels, in the order the argument needs them, matching the text: fate factors, the neuropeptides
# themselves, machinery, then Nplp1:
#   Fate factors      dimm, CrebA        -- what you would reach for first, and they under-call
#   Cargo             any neuropeptide   -- the naive reading, and it saturates
#   Machinery         amon, Pal2, 7B2, svr, Phm, ... -- each gene separately, and they over-call
#   Switch readout    Nplp1              -- the rule that lands
# The amon+Pal2+7B2 composite is not a level; its numbers are in cord_rule_transfer.csv and in
# cell_rule_calibration_combined's sidecar.
#   The machinery block runs in pathway order (amon cuts at the dibasic site, svr trims the C-terminal basics, Phm
#   amidates), with Pal2 and 7B2, the chaperone and the PC2 helper, alongside, then IA-2, Cadps and Pal1, so the
#   panel reads top to bottom as a cell's progress from fate to release: what decides it will be peptidergic, what
#   cargo it makes, whether it can process that cargo, whether it has a vesicle to put it in, and whether it can
#   release it (Lee 2023, PMID 37364299).
RC_LEVELS <- c("dimm", "CrebA",
               "any neuropeptide", "Nplp1",
               "amon", "svr", "Phm", "Pal1", "Pal2", "7B2",
               "IA-2", "Cadps")
RC_REGIONS <- c("optic lobe", "central brain", "nerve cord")

#' Assemble predicted-versus-observed rates for every candidate rule, in every region.
#'
#' Returns a long data frame with one row per rule x region, or NULL if an input is missing --
#' never a partial frame silently missing a rule, because the panel's whole point is the
#' comparison between them.
# The rates come from one producer: python/dcv_appearance/rule_candidate_rates.py computes every rule at the
# paper's common depth with the depth, cell count and source recorded per row. rho is taken from the transfer
# table, for the three rules that have one.
RC_RULES <- file.path("data/derived", "single_cell/rule_candidate_rates.csv")

rc_data <- function() {
  if (file.exists(RC_RULES)) return(rc_data_from_producer())
  warning("panels_rule_candidates: ", RC_RULES, " absent -- falling back to the FOUR-rule ",
          "reconstruction from cord_rule_transfer.csv. Run python/dcv_appearance/rule_candidate_rates.py to ",
          "restore CrebA, separated Pal2/7B2 and the any-neuropeptide row.", call. = FALSE)
  rc_data_legacy()
}

#' The seven-rule table, straight from its producer.
rc_data_from_producer <- function() {
  rr <- readr::read_csv(RC_RULES, show_col_types = FALSE, progress = FALSE)
  # rho lives in the transfer table and exists for three rules only; a missing rho is a missing
  # rank test, not a zero, so it stays NA and the sidecar reports which rules have one.
  rho <- NULL
  if (file.exists(RC_TRANSFER)) {
    rho <- readr::read_csv(RC_TRANSFER, show_col_types = FALSE, progress = FALSE) %>%
      dplyr::filter(grepl("thinned", .data$normalisation)) %>%
      dplyr::mutate(rule = dplyr::case_when(
        .data$rule_gene == "Nplp1 detected" ~ "Nplp1",
        .data$rule_gene == "amon detected"  ~ "amon",
        grepl("^amon\\+Pal2\\+7B2.*\\[>= 2 of 3\\]$", .data$rule_gene) ~ "amon+Pal2+7B2",
        TRUE ~ NA_character_)) %>%
      dplyr::filter(!is.na(.data$rule)) %>%
      dplyr::transmute(rule = .data$rule, region = .data$apply_region,
                       rho = as.numeric(.data$rho_pred_vs_observed))
  }
  d <- rr %>%
    dplyr::transmute(rule = .data$rule, region = .data$region,
                     pred = as.numeric(.data$pct)) %>%
    dplyr::filter(.data$rule %in% RC_LEVELS)
  d <- if (is.null(rho)) dplyr::mutate(d, rho = NA_real_) else
       dplyr::left_join(d, rho, by = c("rule", "region"))
  rc_finish(d)
}

rc_data_legacy <- function() {
  if (!file.exists(RC_TRANSFER)) {
    warning("panels_rule_candidates: ", RC_TRANSFER, " absent. Run ",
            "python/single_cell/three_region_rule_calibration.py.", call. = FALSE); return(NULL)
  }
  tf <- readr::read_csv(RC_TRANSFER, show_col_types = FALSE, progress = FALSE) %>%
    dplyr::filter(grepl("thinned", .data$normalisation))
  # The transfer table names rules by their drawn form. Map to the short labels, and keep only
  # the ">= 2 of 3" form of the trio -- "all 3" and "any of 3" are its rejected forms and live
  # in data/derived/single_cell/trio_rule_forms.csv, not on the page.
  tf <- tf %>% dplyr::mutate(rule = dplyr::case_when(
      .data$rule_gene == "Nplp1 detected"        ~ "Nplp1",
      .data$rule_gene == "amon detected"         ~ "amon",
      grepl("^amon\\+Pal2\\+7B2.*\\[>= 2 of 3\\]$", .data$rule_gene) ~ "amon+Pal2+7B2",
      TRUE ~ NA_character_)) %>%
    dplyr::filter(!is.na(.data$rule)) %>%
    dplyr::transmute(rule = .data$rule, region = .data$apply_region,
                     pred = 100 * as.numeric(.data$predicted_frac_cellweighted),
                     rho = as.numeric(.data$rho_pred_vs_observed))

  # dimm, from the stage-resolved test table. For the optic lobe the only available measurement
  # is pupal, so the latest stage is used and the sidecar says so; an adult optic atlas would
  # replace it. Using an earlier stage would flatter dimm, since its optic detection falls
  # 15-fold across pupal development.
  dm <- NULL
  if (file.exists(RC_DIMM)) {
    d <- readr::read_csv(RC_DIMM, show_col_types = FALSE, progress = FALSE)
    pick <- function(pat, stage) {
      r <- d[grepl(pat, d$atlas) & d$stage == stage, ]
      if (nrow(r)) 100 * as.numeric(r$frac_dimm[1]) else NA_real_
    }
    dm <- data.frame(
      rule = "dimm",
      region = c("optic lobe", "central brain", "nerve cord"),
      pred = c(pick("optic", "96h"), pick("central brain", "adult"), pick("nerve cord", "adult")),
      rho = NA_real_, stringsAsFactors = FALSE)
  } else {
    warning("panels_rule_candidates: ", RC_DIMM, " absent, so dimm -- the rule ASB names as the ",
            "under-predictor -- is OMITTED from the panel rather than drawn at zero.",
            call. = FALSE)
  }

  # The EM rate, the fold and the verdict are rc_finish's job, for both paths.
  rc_finish(dplyr::bind_rows(tf, dm))
}

#' Attach the EM rate, the fold and the verdict. Shared by both paths so the producer route and
#' the fallback route cannot disagree about what "over-predicts" means.
rc_finish <- function(d) {
  em <- readr::read_csv(RC_EM, show_col_types = FALSE, progress = FALSE)
  key <- c(`optic lobe` = "optic_lobe", `central brain` = "central_brain",
           `nerve cord` = "ventral_nerve_cord")
  emv <- vapply(RC_REGIONS, function(r) {
    x <- em[[grep("^frac|rate", names(em), value = TRUE)[1]]][em[[1]] == key[[r]]]
    if (length(x)) 100 * as.numeric(x[1]) else NA_real_
  }, numeric(1))
  out <- d %>%
    dplyr::filter(.data$region %in% RC_REGIONS) %>%
    dplyr::mutate(rule = factor(.data$rule, levels = RC_LEVELS),
                  region = factor(.data$region, levels = RC_REGIONS),
                  observed = emv[as.character(.data$region)],
                  fold = .data$pred / .data$observed,
                  verdict = dplyr::case_when(
                    .data$fold >= 2   ~ "over-predicts",
                    .data$fold <= 0.5 ~ "under-predicts",
                    TRUE              ~ "within 2-fold")) %>%
    dplyr::arrange(.data$region, .data$rule)
  # A rule missing from a region is a hole in the comparison, so say which rather than drop it.
  gaps <- out[!is.finite(out$pred), c("rule", "region")]
  if (nrow(gaps))
    warning("panels_rule_candidates: no rate for ",
            paste(sprintf("%s in %s", gaps$rule, gaps$region), collapse = "; "),
            " -- drawn as a gap, not as zero.", call. = FALSE)
  out
}

# PAGE_W lives in assemble_manuscript.R, not in R/startup/, so a producer sourced on its own
# cannot see it. Read the definition out of the assembler rather than copying the number --
# the pattern panels_within_neuron_placement.R uses, and for the reason recorded there: a
# hardcoded second copy drifts silently and changes every saved panel width when it does.
# Sourcing the assembler instead would define every figure builder as a side effect.
# PAGE_W is defined in R/startup/theme.R (load_light.R sources it), and the
# assembler's own line is guarded: `if (!exists('PAGE_W')) PAGE_W <- 6.85`, so a grep
# anchored at line start finds nothing. Take the theme.R value
# when it is already defined, else parse the guarded assembler line -- the alternation
# panels_within_neuron_placement.R uses, for the reason recorded there.
if (!exists("PAGE_W")) {
  .assembler <- readLines("R/figures/assemble_manuscript.R", warn = FALSE)
  .pw <- grep("(^|\\) *)PAGE_W *<- *[0-9.]+", .assembler, value = TRUE)
  if (length(.pw) != 1L)
    stop("panels_rule_candidates: expected one PAGE_W definition in assemble_manuscript.R, found ",
         length(.pw), " -- the panel would be saved at a guessed width.")
  eval(parse(text = sub(".*PAGE_W *<-", "PAGE_W <-", .pw)))
}

# Full page width, not half. The panel opens figure 2 on its own row: four
# rules x three regions with a fold label beside each point needs the width.
build_rule_candidates_panel <- function(slot_in = PAGE_W) {
  d <- rc_data()
  if (is.null(d)) return(invisible(NULL))
  dd <- d[is.finite(d$pred), ]
  # Colour by gene family, not by verdict: the distance from the dashed line already encodes the error, and
  # family is the biological grouping the argument uses.
  # Cargo gets its own hue rather than being folded into machinery: "any neuropeptide gene" is what a reader
  # would try first and it fails for a different reason (it saturates: 100% of adult central-brain cells express at
  # least one), so collapsing it into the machinery colour would hide the one row whose failure mode is not
  # over-calling by a factor.
  # Every rule needs a family, or it draws under an "NA" key. svr, Phm and Pal1 join the machinery block; IA-2 and
  # Cadps get their own, because they are not processing: IA-2 is a transmembrane resident of the granule and Cadps
  # primes its exocytosis, so between them they report having a vesicle and being able to release it.
  FAM <- c(dimm = "fate factor", CrebA = "fate factor",
           `any neuropeptide` = "neuropeptide cargo",
           amon = "processing machinery", svr = "processing machinery",
           Phm = "processing machinery", Pal1 = "processing machinery",
           Pal2 = "processing machinery", `7B2` = "processing machinery",
           `IA-2` = "vesicle and release", Cadps = "vesicle and release",
           Nplp1 = "switch readout")
  dd$family <- factor(FAM[as.character(dd$rule)],
                      levels = c("fate factor", "neuropeptide cargo", "switch readout",
                                 "processing machinery", "vesicle and release"))
  # House style: the accent on the switch readout (Nplp1), the rule the paper adopts.
  # The two families with a gene-class key take it:
  # cargo `gene_peptide`, machinery `gene_machinery` (as figure 1(m) and S4). Fate factors and
  # release have no class key and stay ink / pale grey; the switch readout keeps the accent.
  cols <- c(`fate factor` = house_col("ink"),
            `neuropeptide cargo` = unname(paper.cols[["gene_peptide"]]),
            # not accent (`dcv`, reserved for DCV identity and the threshold) and not the gene's
            # own key `Nplp1` (amber #E8A33D): on S5 that sat beside the FAFB afferent orange of the
            # DCV-rich-by-region panel, two variables in one hue
            `switch readout` = unname(paper.cols[["switch_readout"]]),
            `processing machinery` = unname(paper.cols[["gene_machinery"]]),
            # a second neutral, not a fifth hue: vesicle-and-release is a sibling of processing
            # machinery rather than a different kind of claim, so it reads as a darker grey
            # beside it instead of competing with the three semantic colours.
            `vesicle and release` = house_col("context"))

  # Horizontal, because the four rule names are long. Rotated 30-degree x labels cost two thirds
  # of the panel height to blank space (criterion 15) and still collided with the log ticks.
  # On y they read straight, and the value labels sit to the right of each point with room.
  dd$rule <- factor(as.character(dd$rule), levels = rev(RC_LEVELS))
  p <- ggplot(dd, aes(y = .data$rule)) +
    geom_vline(aes(xintercept = .data$observed), data = dd,
               linetype = "22", linewidth = 0.3, colour = paper_col("line_grey")) +
    geom_segment(aes(yend = .data$rule, x = .data$observed, xend = .data$pred),
                 linewidth = 0.4, colour = paper_col("line_grey")) +
    geom_point(aes(x = .data$pred, colour = .data$family), size = 1.6) +
    # Fold-error labels ("Nx high/low") cut: readers read the x axis.
    scale_colour_manual(values = cols, name = NULL, drop = FALSE, guide = guide_house_keys(nrow = 1)) +
    scale_x_log10(breaks = c(0.1, 1, 10, 100), labels = c("0.1", "1", "10", "100"),
                  expand = expansion(mult = c(0.10, 0.10))) +
    # gene rows italic via plotmath, 'any neuropeptide' (a rule, not a gene) plain
    scale_y_discrete(expand = expansion(add = c(1.0, 0.6)),   # room so the bottom row's fold labels do not sit on the x axis
                     labels = function(x) lapply(x, function(g)
                       if (g == "any neuropeptide") bquote(plain(.(g))) else bquote(italic(.(g))))) +
    .hx_logticks("b") +
    # strips name the region only: the connectome rate is the dotted line
    facet_wrap(~ region, nrow = 1) +
    labs(# "neurons", not "cells": every arm is subset to neurons
       # All three arms are neurons: the optic arm filters class == "N" (excluding 15,689 glia,
       # 11,354 C and 3,975 retina); the Allen central-brain subset is neurons by construction,
       # its 243 subclusters all being transmitter classes (Achl, GABA, Glut, Mono,
       # Neuroendocrine, Motor) with no glial label among them; and the Cachero source is
       # VNC.neurons.loom, which carries zero glia and is additionally filtered to mature
       # neurons for the any-neuropeptide row.
       x = "neurons called (%)", y = NULL,
         title = "Which rule recovers the connectome's DCV-rich rate",
         subtitle = paste("Per region, the percentage of transcriptome cells each candidate rule",
                          "calls peptidergic, against the connectome's own DCV-rich rate for that",
                          "region (dotted line). All rules are depth-matched detection at a common",
                          "2,817 UMI. The optic dimm value is pupal 96 h, the",
                          "latest stage available.")) +
          # 7 pt: at h_main 2.6 on S4 the twelve gene rows would overprint at 11 pt.
          # gene names italic at the 6 pt step; family key on one line below
    theme_house(legend = "bottom") +
    theme(panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
          axis.text.y = element_text(face = "plain"))   # face set per label by the plotmath above
  attr(p, "stats") <- list(d = d)
  # Taller, for the rule rows: at too small a height the y labels collide with each other and the fold
  # annotations overlap their own points.
  # h_main is the one that matters: save_panel() writes two assets, the titled draft at `h` and the text-stripped
  # `_main` at `h_main`, and the page uses _main.
  # At h_main 3.20 the rows keep a ~9 pt pitch with 7 pt gene labels and the fold annotations clear each other
  # (about 0.85 in is fixed furniture: x axis, title strip, one-line legend). The draft carries a title and caption
  # the _main variant drops.
  save_panel(p, "rule_candidates_by_region", .hx_w(slot_in), 3.8,
             fig = "figure_1", h_main = 2.6, axis_one_line = TRUE)   # h_main 2.6: the twelve row labels clear each other, with compact_legend()

# The graded screen, one line per gene of interest, read from the table so the text cannot drift from it.
.graded_correlate_lines <- function(f = "data/derived/single_cell/celltype_gene_correlates.csv") {
  screen <- read.csv(f, stringsAsFactors = FALSE)
  gene_line <- function(gene) {
    r <- screen[screen$gene == gene, ]
    stopifnot(nrow(r) == 1L)
    sprintf("  %-6s Z = %+.2f, p = %.3f, q = %.2f, over %d atlas arms", gene, r$Z, r$p, r$q_BH, r$n_arms)
  }
  top <- screen[which.min(screen$p), ]
  c(vapply(c("7B2", "Pal2", "amon", "Nplp1"), gene_line, character(1), USE.NAMES = FALSE),
    sprintf("  Strongest of %d genes: %s, Z = %+.2f. Lowest q = %.2f, so none clears a 10%% false-discovery rate.",
            nrow(screen), top$gene, top$Z, min(screen$q_BH)))
}

#' One line per (region, rule) carrying the producer's own source / depth / note columns, so the
#' sidecar's rates are auditable without opening the CSV.
.provenance_lines <- function() {
  # RC_RULES, the constant this file already uses for the producer's table, not a re-derived path.
  f <- RC_RULES
  if (!file.exists(f)) return("  (producer table absent -- provenance unavailable)")
  p <- readr::read_csv(f, show_col_types = FALSE, progress = FALSE)
  if (!all(c("region", "rule", "source", "note") %in% names(p)))
    return("  (producer table lacks source/note columns -- re-run python/dcv_appearance/rule_candidate_rates.py)")
  dep <- if ("depth_umi" %in% names(p)) p$depth_umi else rep(NA, nrow(p))
  vapply(seq_len(nrow(p)), function(i) {
    nt <- as.character(p$note[i])
    nt <- if (is.na(nt) || !nzchar(nt)) "" else paste0("  |  ", nt)
    sprintf("  %-14s %-18s %-46s %6s UMI%s", p$region[i], p$rule[i],
            substr(as.character(p$source[i]), 1, 46),
            ifelse(is.na(dep[i]), "--", format(dep[i])), nt)
  }, character(1))
}

  .f <- function(rule, reg) {
    r <- d[as.character(d$rule) == rule & as.character(d$region) == reg, ]
    if (!nrow(r) || !is.finite(r$pred[1])) return("--")
    sprintf("%.2f%%", r$pred[1])
  }
  .fold <- function(rule, reg) {
    r <- d[as.character(d$rule) == rule & as.character(d$region) == reg, ]
    if (!nrow(r) || !is.finite(r$fold[1])) return("--")
    sprintf("%.1fx", r$fold[1])
  }
  write_stat_sidecar(
    file.path("figures", "figure_1", "links", "rule_candidates_by_region"),
    "Which transcriptomic rule recovers the connectome's DCV-rich rate, and how the others fail",
    c("WHAT THIS PANEL IS FOR. The switch rule drawn in panel (a) was chosen over these three,",
      "and until 2026-09-28 the page showed the winner without showing what it beat. Three of",
      "the four were drawn on this page at some point in the preceding three weeks.",
      "",
      sprintf("%-16s %14s %14s %14s", "rule", RC_REGIONS[1], RC_REGIONS[2], RC_REGIONS[3]),
      paste(vapply(RC_LEVELS, function(r)
        sprintf("%-16s %14s %14s %14s", r,
                .f(r, RC_REGIONS[1]), .f(r, RC_REGIONS[2]), .f(r, RC_REGIONS[3])),
        character(1)), collapse = "\n"),
      # Read d$observed, not .f(): .f() returns the predicted rate, and every fold and verdict in this sidecar is
      # computed against d$observed.
      sprintf("%-16s %14s %14s %14s", "OBSERVED (EM)",
              sprintf("%.2f%%", d$observed[match(RC_REGIONS[1], as.character(d$region))]),
              sprintf("%.2f%%", d$observed[match(RC_REGIONS[2], as.character(d$region))]),
              sprintf("%.2f%%", d$observed[match(RC_REGIONS[3], as.character(d$region))])),
      "",
      # The producer's per-row provenance, carried here rather than left in the CSV. Each row of
      # rule_candidate_rates.csv records its source, its depth and a note (which atlas it came
      # from, which developmental stage, what was done about depth), so a reader can tell, e.g., that the cord
      # any-neuropeptide row is 48h pupal while the other cord rows are stage-pooled, or that the
      # brain arm is Allen rather than Elkahlah. The rates and their provenance travel together.
      "PER-ROW PROVENANCE (source, depth, and what was done about stage):",
      .provenance_lines(),
      "",
      "AS FOLD OF THE OBSERVED RATE:",
      paste(vapply(RC_LEVELS, function(r)
        sprintf("  %-16s %10s %10s %10s", r,
                .fold(r, RC_REGIONS[1]), .fold(r, RC_REGIONS[2]), .fold(r, RC_REGIONS[3])),
        character(1)), collapse = "\n"),
      "",
      "THE TWO FAILURE MODES, which are opposite and both informative.",
      "  dimm UNDER-PREDICTS by two orders of magnitude. It is the fate-specifying switch, so on",
      "  the face of it, it should be the rule -- but it marks a fraction of a percent of adult",
      "  neurons against an observed 6-25%. The most likely reading is that dimm expression is",
      "  TRANSIENT: it specifies the fate and is then dispensable, which fits the smaller number",
      "  of c929-GAL4 neurons in the adult than the larva, and in the optic lobe fits the",
      "  dimm+ population being cleared by apoptosis before eclosion (Ozel et al. 2021, Fig 2).",
      "  A switch you can only catch while it is being thrown cannot count the cells it threw.",
      "  THE MACHINERY RULES OVER-PREDICT (fold of the observed rate per region: table above).",
      "  Processing capacity is close to universal -- 7B2 is detected in 88.7% of adult",
      "  central-brain cells and 79.2% of optic cells at this depth -- so a machinery rule",
      "  cannot separate regions that differ in how much neuropeptide they make.",
      "",
      "WHY Nplp1 SITS BETWEEN THEM. It is a direct transcriptional target of dimm",
      "(col > ap/eya > dimm > Nplp1; Gabilondo 2016, Stratmann 2017), so it reports that the",
      "switch WAS thrown without having to be caught in the act, and it is not part of the",
      "capacity that every neuron carries.",
      "",
      "WHAT THIS PANEL DOES NOT SHOW: 'HOW MUCH'. ASB's framing is that the switch says whether",
      "a neuron runs the programme and the machinery says how much cargo it then makes. This",
      "panel tests only the first, because a RATE is the quantity it compares. The second needs",
      "a graded measure per cell type, measured here on the 106 cell types carrying both an EM",
      "vesicle measure and a transcriptome (R/process/celltype_gene_correlates.R):",
      .graded_correlate_lines(),
      "This is a weak lean on a thin set, not a result, and it is reported that way.",
      "",
      "INPUTS. The three depth-matched rules are read from data/derived/single_cell/cord_rule_transfer.csv",
      "so this panel and panel (a) cannot disagree about what a rule calls. dimm is read from",
      "data/derived/single_cell/dimm_optic_test.csv. The observed rates are the same per-region rates panel",
      "(a) draws, from data/derived/single_cell/dcv_rich_region_rates.csv."))
  invisible(p)
}