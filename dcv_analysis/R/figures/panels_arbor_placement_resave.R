# Figure S13: placement along the arbour, DCV packets, and DCV class/kind placement on one page of at most 9 in.
# Each panel keeps its own producer's plot unchanged; this file re-saves it at its S13 slot under a
# cell_dcv_s13v3_* stem, so no asset another page draws is touched. Slots in 28ths of PAGE_W, drawn heights in inches:
#
#   row 1  a  cell_dcv_s13v3_placement_axes_fafb       28/28, 1.40   (panels_within_neuron_placement.R)
#   row 2  b  cell_dcv_s13v3_transit_excess_fafb       10/28, 1.80   (panels_within_neuron_placement.R)
#          c  cell_dcv_s13v3_cluster_share_by_type_fafb 9/28, 1.80   (panels_within_neuron_placement.R)
#          d  cell_dcv_s13v3_size_distance_fafb         9/28, 1.80   (panels_dcv_size_distance.R)
#   row 3  e  cell_dcv_s13v3_cluster_exemplar_fb1a_fafb 9/28, fixed aspect (panels_cluster_exemplar_mesh.R)
#          f  cell_dcv_cluster_exemplar_ipc_fafb       19/28, as saved (not re-saved)
#   row 4  g  cell_dcv_s13v3_class_compartments_fafb   14/28, 2.00   (panels_class_compartments.R)
#          h  cell_dcv_class_mito_presyn_combined      14/28, as saved (python on O2; not re-saved)
#   row 5  i  cell_dcv_s13v3_kinds_er_halves_combined   9/28, 1.75   (kind_placement_panels.R)
#          j  cell_dcv_s13v3_kinds_pair_similarity_combined 9/28, 1.75
#          k  cell_dcv_s13v3_kinds_twokind_shares_combined 10/28, 1.75
#
# The page draws a-g; h (class-mito) and i-k (kinds) are not on it. Three antennal-lobe panels join as rows 4-5:
#          S14a cell_dcv_s13v3_al_density_combined        14/28, 2.00   (al_tbar_load_continuous_panels.R, density re-save)
#          S14b cell_dcv_s13v3_al_tbar_loaded_somhegyi_combined 12/28, 1.90 (al_tbar_load_panels.R)
#          S14e cell_dcv_s13v3_al_pn_rn_ratio_combined     16/28, 1.90   (al_tbar_load_continuous_panels.R)
#
# Producers that are top-level scripts (panels_within_neuron_placement.R, kind_placement_panels.R) are sourced into a
# private environment whose save_panel(), write_stat_sidecar() and writeLines() only record, so sourcing them writes
# nothing; the recorded plots are then saved here. Each new stem's _stats.txt is the original's, with a header line
# naming the re-save, because the statistics are unchanged.
#
# Run: source("R/startup/load_light.R"); source("R/figures/panels_arbor_placement_resave.R"); build_fig3_v3_s13_panels()

source("R/figures/panels_dcv_size_distance.R")

S12V3_LINKS <- file.path("figures", "figure_3", "links")
.s13v3_w <- function(cols28) (cols28 / 28 * PAGE_W - 8 / 72) / 0.625   # saved width for a slot of cols28/28
.s13v3_h <- function(drawn_in) drawn_in / 0.625                         # saved h_main for a drawn height

#' Source a top-level panel script without letting it write; return its plots by stem. The script's own save_panel()
#' arguments and file writes ride along as attributes "save_args" (stem -> list) and "writes" (path -> lines), so
#' .s13v3_replay() can re-save chosen stems at their original slot without re-running the rest.
.s13v3_capture <- function(script, cmd_args = character()) {
  env <- new.env(parent = globalenv())
  rec <- new.env(); args <- new.env(); wr <- new.env()
  # scripts that pick their panels from the command line (al_tbar_load*_panels.R: `want`) see `cmd_args` instead
  if (length(cmd_args)) env$commandArgs <- function(trailingOnly = FALSE) cmd_args
  env$save_panel <- function(p, name, ...) { assign(name, p, envir = rec); assign(name, list(...), envir = args) }
  env$write_stat_sidecar <- function(...) invisible(NULL)
  env$writeLines <- function(text, con = stdout(), ...) if (identical(con, stdout())) base::writeLines(text) else
    if (is.character(con)) assign(con, text, envir = wr) else invisible(NULL)
  sys.source(script, envir = env, keep.source = FALSE)
  got <- as.list(rec)
  if (!length(got)) stop(".s13v3_capture: ", script, " recorded no plots")
  structure(got, save_args = as.list(args), writes = as.list(wr))
}

#' Re-save `stems` of a captured script exactly as it saves them (same plot, slot and h_main), and write their _stats.txt.
.s13v3_replay <- function(pl, stems) {
  a <- attr(pl, "save_args"); w <- attr(pl, "writes")
  for (s in stems) {
    if (is.null(pl[[s]]) || is.null(a[[s]])) stop(".s13v3_replay: ", s, " was not saved by the captured script")
    do.call(save_panel, c(list(pl[[s]], s), a[[s]]))
    sc <- grep(paste0("/", s, "_stats.txt$"), names(w), value = TRUE)
    if (length(sc) != 1) warning(".s13v3_replay: ", s, " has ", length(sc), " recorded sidecars; none written", call. = FALSE) else
      base::writeLines(w[[sc]], sc)
  }
  invisible(stems)
}

#' The original stem's statistics, under the new stem, with a line naming the re-save.
.s13v3_stats_from <- function(old, new) {
  src <- file.path(S12V3_LINKS, paste0(old, "_stats.txt"))
  # The statistics are "unchanged" only if the original's sidecar was written by the build that drew the original. An absent
  # sidecar, or one older than the original panel, would leave or copy the statistics of an earlier build under the new stem.
  if (!file.exists(src)) stop(".s13v3_stats_from: ", src, " is ABSENT, so ", new, " would keep whatever sidecar it had. Run the producer of ", old, " first.")
  png <- file.path(S12V3_LINKS, paste0(old, "_main.png"))
  if (file.exists(png) && file.mtime(src) < file.mtime(png) - 600)
    stop(".s13v3_stats_from: ", src, " (", format(file.mtime(src)), ") is older than the panel it describes (", format(file.mtime(png)),
         "); the producer of ", old, " drew the panel without writing its sidecar. Nothing copied to ", new, ".")
  orig <- readLines(src, warn = FALSE)
  # an "NP-DCVs only" header stays the first line (the first line says the data are NP-DCVs)
  np1 <- length(orig) && grepl("^NP-DCVs only", orig[1])
  writeLines(c(if (np1) orig[1],
               sprintf("Re-save of %s at its figure S12 v3 slot (R/figures/panels_arbor_placement_resave.R); statistics unchanged.", old),
               if (np1) orig[-1] else orig),
             file.path(S12V3_LINKS, paste0(new, "_stats.txt")))
}

.s13v3_save <- function(p, old, cols28, drawn_in, axis_one_line = TRUE, new = sub("^cell_dcv_", "cell_dcv_s13v3_", old)) {
  hm <- .s13v3_h(drawn_in)
  save_panel(p, new, .s13v3_w(cols28), hm + 3.5,   # titled draft: the subtitle wraps longer at a narrow slot
             fig = "figure_3", h_main = hm, axis_one_line = axis_one_line)
  .s13v3_stats_from(old, new)
  new
}

#' `only`: panel letters to build (default all); `pl`: a .s13v3_capture() of panels_within_neuron_placement.R already made.
#' The page draws a-g and three antennal-lobe panels ("s14a", "s14b", "s14e"); i-k (kinds) are not on the page but
#' stay buildable by name.
build_fig3_v3_s13_panels <- function(only = c(letters[1:7], "s14a", "s14b", "s14e"), pl = NULL) {
  want <- function(l) l %in% only
  # a-c: the arbour and packet panels (runnable from committed derived tables)
  if (any(want(c("a", "b", "c"))) && is.null(pl)) pl <- .s13v3_capture("R/figures/panels_within_neuron_placement.R")
  # a 1.30 in, b 1.75 in, c 12.25 / 28 at 2.00 in (11 class rows need it), S12g 13 / 28 at 2.30 in (fills the e-over-f
  # height); the page gives e/f, j and l the room
  if (want("a")) .s13v3_save(pl[["cell_dcv_placement_axes_fafb"]], "cell_dcv_placement_axes_fafb", 28, 1.30)
  if (want("b")) .s13v3_save(pl[["cell_dcv_transit_excess_fafb"]], "cell_dcv_transit_excess_fafb", 10, 1.80)
  # at 9/28 the one-row key clipped "no reported neuropeptide": two rows
  if (want("c")) .s13v3_save(pl[["cell_dcv_cluster_share_by_type_fafb"]] +
                ggplot2::guides(colour = guide_house_keys(nrow = 2, override.aes = list(size = 1.4))),
              "cell_dcv_cluster_share_by_type_fafb", 9, 1.80)

  # d: size against distance. At 9/28 "50" and "200" ran together; label the 0, 10 and 200 um edges only.
  if (want("d")) {
  p <- suppressMessages(panel_dcv_size_distance(dcv_size_distance()) +
    ggplot2::scale_x_continuous(breaks = seq(0.5, 7.5, 1), labels = c("0", "", "10", "", "", "", "200", ""),
                                limits = c(0.5, 8.5), expand = ggplot2::expansion(0)))
  save_panel(p, "cell_dcv_s13v3_size_distance_fafb", .s13v3_w(8.75), .s13v3_h(1.75), fig = "figure_3",
             h_main = .s13v3_h(1.75), axis_one_line = TRUE)
  .s13v3_stats_from("cell_dcv_size_distance_fafb", "cell_dcv_s13v3_size_distance_fafb")   # build_fig3_dcv_size_distance() first
  }
  if (!any(want(c("e", "g", "s14a", "s14b", "s14e", "i", "j", "k")))) return(invisible(NULL))

  # e: FB1A packets exemplar (whole + zoom, fixed aspect) at 9/28; the height scales with the width
  if (want("e")) {
  source("R/figures/panels_cluster_exemplar_mesh.R")
  w <- .s13v3_w(9); hh <- CXM_H * w / CXM_W
  save_panel(.cxm_pair(CXM_EXEMPLARS[["FB1A"]], "FB1A"), "cell_dcv_s13v3_cluster_exemplar_fb1a_fafb", w, hh,
             fig = "figure_3", h_main = hh)
  .s13v3_stats_from("cell_dcv_cluster_exemplar_fb1a_fafb", "cell_dcv_s13v3_cluster_exemplar_fb1a_fafb")
  }

  # g: the placement classes by compartment (S11c; the placement-class panel by decision, never called NP-DCV; writes its own sidecar)
  if (want("g")) {
  source("R/figures/panels_class_compartments.R")
  build_figure6_cell_compartments(slot_in = 12.25 / 28 * PAGE_W - 8 / 72,   # that producer takes the ink width (no gutter)
                                  h_main = .s13v3_h(2.00),
                                  stub = "cell_dcv_s13v3_class_compartments_fafb", fig = "figure_3", placement = TRUE)
  }
  # S14 a, b, e: the antennal-lobe producers' plots unchanged, re-saved at this page's slots
  # (a at 2.00 in beside g; b and e at 1.90 in).
  # a (density, with the page's one FAFB/BANC key) 14/28; b (occupancy at Somhegyi's radius) 12/28; e (per PN) 16/28.
  if (want("s14a") || want("s14e")) {
    av3 <- .s13v3_capture("R/figures/al_tbar_load_continuous_panels.R", cmd_args = c("j", "s"))
    if (want("s14a")) .s13v3_save(av3[["cell_dcv_v3_al_density_combined"]], "cell_dcv_v3_al_density_combined", 13, 2.30,
                                  axis_one_line = FALSE, new = "cell_dcv_s13v3_al_density_combined")
    # at 1.90 in the y title wrapped to three lines: two, broken by hand
    if (want("s14e")) .s13v3_save(av3[["cell_dcv_v3_al_pn_rn_ratio_combined"]] + ggplot2::labs(y = "NP-DCV load:\nRN T-bars \u00f7 other T-bars"),
                                  "cell_dcv_v3_al_pn_rn_ratio_combined", 16, 1.90, new = "cell_dcv_s13v3_al_pn_rn_ratio_combined")
  }
  if (want("s14b")) {
    av2 <- .s13v3_capture("R/figures/al_tbar_load_panels.R", cmd_args = "s")
    .s13v3_save(av2[["cell_dcv_al_row_tbar_loaded_somhegyi_combined"]], "cell_dcv_al_row_tbar_loaded_somhegyi_combined", 12, 1.90,
                axis_one_line = FALSE, new = "cell_dcv_s13v3_al_tbar_loaded_somhegyi_combined")
  }
  if (!any(want(c("i", "j", "k")))) return(invisible(NULL))

  # i-k: the kinds row
  kd <- .s13v3_capture("R/figures/kind_placement_panels.R")
  # i carries the page's one dataset key; "size | surround" in words
  .s13v3_save(kd[["cell_dcv_kinds_er_halves_combined"]] +
                ggplot2::scale_x_discrete(labels = function(x) sub("size | surround", "size, surround-adjusted", x, fixed = TRUE)),
              "cell_dcv_kinds_er_halves_combined", 9, 1.75)
  # wider tick spacing so "0.25" and "0.75" do not run together at 9/28; US spelling in the axis title
  .s13v3_save(suppressMessages(kd[["cell_dcv_kinds_pair_similarity_combined"]] +
                ggplot2::scale_x_continuous(breaks = c(0.25, 0.75, 1.5), labels = c(".25", ".75", "1.5"), limits = c(0.1, 2.1)) +
                ggplot2::labs(x = "neighbor distance, bin center (µm)") + ggplot2::theme(legend.position = "none")),
              "cell_dcv_kinds_pair_similarity_combined", 9, 1.75)
  # k: the "|" axis titles in words; no key (i has it)
  .s13v3_save(kd[["cell_dcv_kinds_twokind_shares_combined"]] +
                ggplot2::labs(x = "kind-A share: dendrite, or beyond 1 µm", y = "axon, or within 1 µm") +
                ggplot2::theme(legend.position = "none"),
              "cell_dcv_kinds_twokind_shares_combined", 10, 1.75)
  invisible(NULL)
}
