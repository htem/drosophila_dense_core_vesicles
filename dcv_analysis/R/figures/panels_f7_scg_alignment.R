# =============================================================================
# A DCV-rich group moves sensory drive toward the senses that drive the group itself (Figure S20i)
# -----------------------------------------------------------------------------
# Figure 7's BANC model raises the gain of the partners of each of 35 shared connectivity groups (SCGs, drawn as C1-C35) of
# DCV-rich cell types and reads the change in each sense's share of drive at 46 target groups, among 24 sensory body parts.
# For each SCG, python/influence/fig7_scg_shift_summary.py correlates (Spearman, over the 24 senses) the specificity of the SCG's own
# sensory input (a sense's share of the SCG's input minus its mean share over SCGs) with the mean shift it causes per sense
# (percentage points over the 46 targets, centred per sense over SCGs, so a sense every SCG raises does not count).
# The flow table behind it is Figure 7e's, so efferent member neurons are not sources (rule 17b). This panel draws that correlation for every SCG ("matched": an SCG's
# inputs against its OWN shifts), ranked, over the same correlation between DIFFERENT SCGs ("mismatched": one SCG's inputs
# against another's shifts; band = 5th-95th percentile, dashed line = median). Zero is the solid line.
# Named on the plot: C32, C8, C2, C1 (the examples the Results name, refit ids of 2026-11-29); every SCG is listed in the stats sidecar.
# Design: one ranked dot plot (not example scatters + two distributions): it shows all 35 SCGs, the sign of each, and the
# comparison distribution in one frame, and it fits the one free cell of S20 (4/12 of the page, under panel b).
# Input:  data/derived/fig7_scg_shift_alignment_null.csv (input_scg, shift_scg, rho, matched),
#         data/derived/fig7_scg_shift_by_scg.csv (cluster names; alignment_rho cross-check),
#         data/derived/fig7_scg_shift_stats.csv (the producer's own summary; cross-check and permutation P).
#         Read as written by python/influence/fig7_scg_shift_summary.py; nothing is recomputed from the model here.
# Output: figures/figure_7/links/f7scg_alignment.* and f7scg_alignment_stats.txt.
#   source("R/startup/load_light.R"); source("R/figures/panels_f7_scg_alignment.R"); build_f7scg_alignment()
# =============================================================================
suppressMessages({ library(ggplot2); library(dplyr); library(readr) })
if (!exists("theme_paper")) {
  source("R/startup/get_colours.R"); source("R/startup/theme.R"); source("R/startup/stats_sidecar.R")
}

F7SCG_DIR   <- "data/derived"
F7SCG_NULL  <- file.path(F7SCG_DIR, "fig7_scg_shift_alignment_null.csv")
F7SCG_BYSCG <- file.path(F7SCG_DIR, "fig7_scg_shift_by_scg.csv")
F7SCG_STATS <- file.path(F7SCG_DIR, "fig7_scg_shift_stats.csv")
F7SCG_N     <- 35L                                   # SCGs in the Figure 7 BANC model; the panel is not drawn for any other count
# The four SCGs the Results name. Each is drawn as "Cn <name>" with the name exactly as in data/derived/clusters/cluster_names.csv
# (read through fig7_scg_shift_by_scg.csv, and checked against the CSV in f7scg_read()), never a hand-shortened form (ASB 2026-11-29).
F7SCG_NAMED <- c("C32", "C8", "C2", "C1")

#' Read the three tables and check them against each other. Stops (never draws) when a table is absent, when the matched
#' count is not 35, or when the tables disagree with the producer's own summary.
f7scg_read <- function() {
  for (f in c(F7SCG_NULL, F7SCG_BYSCG, F7SCG_STATS))
    if (!file.exists(f)) stop("panels_f7_scg_alignment: ", f, " absent -- run python/influence/fig7_scg_shift_summary.py.")
  nl <- read_csv(F7SCG_NULL, col_types = cols(input_scg = "c", shift_scg = "c", rho = "d", matched = "c")) %>%
    mutate(matched = tolower(matched) == "true")
  by <- read_csv(F7SCG_BYSCG, show_col_types = FALSE)
  st <- read_csv(F7SCG_STATS, show_col_types = FALSE)
  stat <- function(k) { v <- st$value[st$key == k]; if (length(v) != 1) stop("panels_f7_scg_alignment: key '", k, "' absent from ", F7SCG_STATS); v }
  m <- nl %>% filter(matched); mm <- nl %>% filter(!matched)
  if (nrow(m) != F7SCG_N)
    stop(sprintf("panels_f7_scg_alignment: %d matched rows in %s, expected %d -- not drawn.", nrow(m), F7SCG_NULL, F7SCG_N))
  if (any(m$input_scg != m$shift_scg) || anyDuplicated(m$input_scg) || nrow(mm) != F7SCG_N * (F7SCG_N - 1L) || anyNA(nl$rho))
    stop("panels_f7_scg_alignment: ", F7SCG_NULL, " is not a complete 35 x 35 table of input-shift correlations -- not drawn.")
  m <- m %>% left_join(by %>% select(cluster, name, alignment_rho), by = c("input_scg" = "cluster"))
  if (anyNA(m$name) || max(abs(m$rho - m$alignment_rho)) > 1e-9)
    stop("panels_f7_scg_alignment: matched rho in ", F7SCG_NULL, " and alignment_rho in ", F7SCG_BYSCG, " disagree -- not drawn.")
  s <- list(n = nrow(m), n_mm = nrow(mm), med = stats::median(m$rho), n_pos = sum(m$rho > 0),
            mm_med = stats::median(mm$rho), mm_lo = unname(stats::quantile(mm$rho, 0.05)), mm_hi = unname(stats::quantile(mm$rho, 0.95)),
            perm_p = stat("alignment_perm_p"), n_senses = stat("n_senses_in_alignment"), n_targets = stat("n_targets"))
  # The producer's summary is the reference for the numbers the text quotes.
  if (abs(s$med - stat("alignment_matched_median")) > 1e-9 || abs(s$mm_med - stat("alignment_mismatched_median")) > 1e-9 ||
      s$n_pos != stat("alignment_n_positive") || stat("n_scg") != F7SCG_N)
    stop("panels_f7_scg_alignment: medians / counts from ", F7SCG_NULL, " disagree with ", F7SCG_STATS, " -- not drawn.")
  miss <- setdiff(F7SCG_NAMED, m$input_scg)
  if (length(miss)) stop("panels_f7_scg_alignment: named SCG(s) absent from the table: ", paste(miss, collapse = ", "))
  # The by-SCG table carries the names it was summarised with; a name that has since changed in cluster_names.csv means the
  # table is stale (rerun python/influence/fig7_scg_shift_summary.py), so stop rather than draw an old name.
  live <- cluster_names()
  stale <- m$input_scg[m$input_scg %in% names(live) & m$name != live[m$input_scg]]
  if (length(stale)) stop("panels_f7_scg_alignment: names in ", F7SCG_BYSCG, " differ from ", CLUSTER_NAMES_CSV, " for ",
                          paste(stale, collapse = ", "), " -- rerun python/influence/fig7_scg_shift_summary.py.")
  m <- m %>% arrange(rho) %>% mutate(rank = row_number(), named = input_scg %in% F7SCG_NAMED,
                                     label = ifelse(named, paste(input_scg, name), ""))
  s$n_above_mm_med <- sum(m$rho > s$mm_med); s$n_above_mm_hi <- sum(m$rho > s$mm_hi); s$n_below_mm_lo <- sum(m$rho < s$mm_lo)
  list(m = m, s = s)
}

#' The ranked dot plot. Returns the ggplot; saving is left to build_f7scg_alignment().
plot_f7scg_alignment <- function(d = f7scg_read()) {
  m <- d$m; s <- d$s
  xr <- c(0.3, s$n + 0.7)
  # Labels: SCGs above the mismatched band are named up and to the left (empty above the ranked points), the others down
  # and to the right (empty below them); ggrepel sees every point (unnamed ones carry "") so no name lands on a dot.
  # Each name ends beside its own dot (a short, steep leader): neighbours in rank can sit at almost the same rho
  # (a named group and its rank neighbour), and a long shallow leader would cross them.
  up <- m$named & m$rho > s$mm_hi
  up_ny <- rep(0, nrow(m)); iu <- which(up)[order(-m$rho[up])]
  up_ny[iu] <- (1 - 0.11 * (seq_along(iu) - 1)) - m$rho[iu]
  lab_layer <- function(sel, nx, ny, hj) house_labels(
    data = m %>% mutate(label = ifelse(sel, label, "")), aes(rank, rho, label = label), inherit.aes = FALSE,
    nudge_x = ifelse(sel, nx, 0), nudge_y = if (length(ny) == 1) ifelse(sel, ny, 0) else ny, hjust = hj, direction = "y", colour = house_col("ink"),
    min.segment.length = 0, box.padding = 0.12, point.padding = 0.1, force = if (length(ny) == 1) 0.6 else 0, force_pull = 2)
  ggplot(m, aes(rank, rho)) +
    annotate("rect", xmin = xr[1], xmax = xr[2], ymin = s$mm_lo, ymax = s$mm_hi, fill = house_col("context"), alpha = 0.45) +
    geom_hline(yintercept = 0, colour = house_col("mark_dark"), linewidth = 0.3) +
    annotate("segment", x = xr[1], xend = xr[2], y = s$mm_med, yend = s$mm_med, linetype = "dashed",
             colour = house_col("mark_dark"), linewidth = 0.3) +
    geom_point(aes(colour = named), size = 1.1, stroke = 0) +
    scale_colour_manual(values = c(`FALSE` = house_col("mark"), `TRUE` = house_col("ink")), guide = "none") +
    # Names above the band are stacked in FIXED slots, 0.11 apart from y = 1 down in order of rho: repel left the C2 and C8
    # names touching in the PDF (refit, 2026-11-29). Names below the band still repel.
    lab_layer(up, -0.8, up_ny, 1) + lab_layer(m$named & !up, 1.3, -0.10, 0) +
    # the comparison, named inside the band where no point falls: the band, and the dashed line at its right end
    annotate("text", x = xr[2] - 0.4, y = s$mm_lo + 0.03, hjust = 1, vjust = 0, lineheight = 0.95, family = "Helvetica",
             size = pt_size(HOUSE_PT$text), colour = "grey30",
             label = "paired with another group\n(5th\u201395th percentile)") +
    annotate("text", x = xr[2] - 0.4, y = s$mm_med + 0.025, hjust = 1, vjust = 0, family = "Helvetica",
             size = pt_size(HOUSE_PT$text), colour = "grey30", label = "median") +
    scale_x_continuous(breaks = NULL, limits = xr, expand = c(0, 0)) +
    scale_y_continuous(breaks = c(-0.5, 0, 0.5, 1), labels = house_minus, limits = c(-0.6, 1.02), expand = c(0, 0)) +
    labs(title = "Each group moves drive toward the senses that drive it",
         # short: the draft asset is 3.5 in wide, so the subtitle wraps at about 30 characters; definitions are in the sidecar
         subtitle = sprintf(paste("BANC, gain x1.34 at each group's partners. Points: Spearman rho over %d senses, a group's",
                                  "sensory input vs its own shifts (median %.2f; %d of %d positive).",
                                  "Band: vs another group's shifts (median %.2f)."),
                            s$n_senses, s$med, s$n_pos, s$n, s$mm_med),
         x = sprintf("%d DCV-rich groups, ranked", s$n),
         # Two lines of <= 25 characters: the rotated title has the plot's height (about 1.1 in printed) and no more
         # (27 characters, "the group", ran into the top edge at this h_main). save_panel() re-flows the title, and its
         # character estimate (16 per line here) still warns CLIPPED; the estimate assumes x tick labels and a key
         # under the axis, which this panel does not have. Checked on the render: 0.07 in (saved) clear at each end.
         y = "senses driving a group vs senses gaining drive (\u03c1)") +
    coord_cartesian(clip = "off") + theme_house(legend = "none")
}

#' Build `f7scg_alignment` and its stats sidecar.
#' @param fig output figure directory; where assemble_manuscript.R reads it (figure_7).
#' @param slot_in width of the panel's cell on the page (S20: 4 of 12 columns, under panel b).
#' @param h_main saved height of the page asset (in). The cell under S20b holds 1.33 in of drawn ink = 2.12 in saved (row 1
#'   2.91 in, less b's 1.48 in and the 0.10 in row gap); figure_7_supplement() in assemble_manuscript.R stops if this
#'   panel would make row 1 taller. At 2.1 the trimmed ink draws 1.27 in.
build_f7scg_alignment <- function(fig = "figure_7", name = "f7scg_alignment", slot_in = 4 / 12 * PAGE_W, h_main = 2.1) {
  d <- f7scg_read(); m <- d$m; s <- d$s
  save_panel(plot_f7scg_alignment(d), name, w = house_w(slot_in), h = 4.6, fig = fig, h_main = h_main)
  write_stat_sidecar(
    file.path("figures", fig, "links", name),
    "Alignment of each DCV-rich group's sensory input with the senses that gain drive when its partners' gain is raised",
    c(sprintf("Model: BANC, gain x1.34 at the partners of each of %d shared connectivity groups (SCGs; drawn as C1-C%d) of DCV-rich cell types.", s$n, s$n),
      sprintf("Per SCG: Spearman rho over %d sensory body parts between input specificity (a sense's share of the SCG's own sensory input minus its mean share over SCGs) and the mean shift in that sense's share of drive over %d target groups (percentage points, centred per sense over SCGs).",
              s$n_senses, s$n_targets),
      "Efferent rule (rule 17b): the flow table is Figure 7e's (fig6_cluster_sensory_effector_flow_unsigned_sil.csv), in which efferent member neurons are not sources; counts in the f7ce_realloc sidecar.",
      sprintf("Points (matched, an SCG's inputs against its own shifts): n = %d; median rho %.4f; range %.4f to %.4f; %d of %d positive.",
              s$n, s$med, min(m$rho), max(m$rho), s$n_pos, s$n),
      sprintf("Band and dashed line (mismatched, one SCG's inputs against another's shifts): n = %s ordered pairs; 5th percentile %.4f, median %.4f, 95th percentile %.4f.",
              format(s$n_mm, big.mark = ","), s$mm_lo, s$mm_med, s$mm_hi),
      sprintf("Matched SCGs above the mismatched median: %d of %d; above the mismatched 95th percentile: %d of %d; below its 5th percentile: %d.",
              s$n_above_mm_med, s$n, s$n_above_mm_hi, s$n, s$n_below_mm_lo),
      sprintf("Permutation P (mean matched rho against 10,000 shuffled pairings of inputs with shifts, seed 0; %s, alignment_perm_p): %.4g. Not drawn.",
              F7SCG_STATS, s$perm_p),
      "Solid line: zero. The band's ends are type-7 quantiles (R default) of the 1,190 mismatched rho values.",
      sprintf("Named on the plot, with the names in %s: %s.", CLUSTER_NAMES_CSV,
              paste(m$label[match(F7SCG_NAMED, m$input_scg)], collapse = "; ")),
      sprintf("Source: %s, %s and %s, read as written by python/influence/fig7_scg_shift_summary.py; nothing is recomputed from the model here.",
              F7SCG_NULL, F7SCG_BYSCG, F7SCG_STATS)),
    table = m %>% transmute(rank, group = input_scg, name, rho = round(rho, 4), named_on_plot = ifelse(named, "yes", "")) %>% as.data.frame())
  invisible(d)
}

if (identical(environment(), globalenv()) && !interactive()) build_f7scg_alignment()
