# The statistics sidecar of the antennal-lobe density panel (NP-DCVs per um of cable by class, FAFB and BANC), written from the
# summary table the panel draws. Two producers draw that chart at two slots (R/figures/al_tbar_load_panels.R,
# cell_dcv_al_row_density_combined; R/figures/al_tbar_load_continuous_panels.R, cell_dcv_v3_al_density_combined) and each
# writes its own sidecar through this function, so neither depends on the other having run. Source it with local = TRUE:
# it calls the write_stat_sidecar() of the script that sources it (the re-save capture of
# R/figures/panels_arbor_placement_resave.R replaces that function to record without writing).
#' @param stub panel path without suffix (figures/figure_3/links/<stem>)
#' @param sm   rows of data/derived/al_tbar_load/al_tbar_load_density_summary.csv with subset == "all"
#' @param lab  named vector, class5 -> the class name drawn
al_density_sidecar <- function(stub, sm, lab, heading = "NP-DCV density by antennal-lobe class") {
  ord <- names(lab)
  if (!all(ord %in% sm$class5) || !all(c("FAFB", "BANC") %in% sm$dataset))
    stop("al_density_sidecar: the summary table lacks a class or a dataset the panel draws (classes ", paste(setdiff(ord, sm$class5), collapse = ", "), ")")
  t <- sm[order(dataset, match(class5, ord)), .(dataset, class = lab[class5], n, mean = signif(mean, 3), sd = signif(sd, 3),
          cv = signif(cv, 2), median = signif(median, 3), q25 = signif(q25, 3), q75 = signif(q75, 3), sd_log10 = signif(sd_log10, 3),
          sd_log10_95ci = sprintf("%.3f-%.3f", sd_log10_lo, sd_log10_hi))]
  v <- function(dd, cl, col) sm[dataset == dd & class5 == cl][[col]]
  top <- function(dd, col) { x <- sm[dataset == dd]; x$class5[which.max(x[[col]])] }   # the class with the highest value, read from the table
  source("R/startup/skeleton_source.R"); source("R/startup/o2_paths.R")
  write_stat_sidecar(stub, heading,
    c(skeleton_source_line("data/derived/al_tbar_load/al_tbar_load_density_neurons.csv", "BANC AL neurons with cable"),
      paste0("NP-DCVs per um of cable (", np_dcv_vintage(), ", settings/np_dcv_source.csv), data/derived/compartment/compartment_measure_<dataset>.csv.gz;"),
      { source("R/startup/arbor_cable.R"); ARBOR_RULE_LINE },
      "classes from data/derived/al/al_dcv_neuron_density.csv (receptor = ORN+HRN+TRN). Table: data/derived/al_tbar_load/al_tbar_load_density_summary.csv",
      "(R/analysis/al_tbar_load_density.R).",
      sprintf("LN mean +/- SD: FAFB %.2f +/- %.2f, BANC %.2f +/- %.2f per um; LN median: FAFB %.2f, BANC %.2f per um.",
              v("FAFB", "LN", "mean"), v("FAFB", "LN", "sd"), v("BANC", "LN", "mean"), v("BANC", "LN", "sd"), v("FAFB", "LN", "median"), v("BANC", "LN", "median")),
      sprintf("Class with the highest mean: FAFB %s, BANC %s; with the highest SD: FAFB %s, BANC %s; with the highest SD of log10 density: FAFB %s, BANC %s.",
              lab[top("FAFB", "mean")], lab[top("BANC", "mean")], lab[top("FAFB", "sd")], lab[top("BANC", "sd")],
              lab[top("FAFB", "sd_log10")], lab[top("BANC", "sd_log10")]),
      sprintf("SD of log10 density, LN vs receptor: FAFB %.2f vs %.2f; BANC %.2f vs %.2f.", v("FAFB", "LN", "sd_log10"), v("FAFB", "RN", "sd_log10"),
              v("BANC", "LN", "sd_log10"), v("BANC", "RN", "sd_log10")),
      "Somhegyi 2018 DM6 means (crosses; DM6 DCVs / DM6 path length, hand annotation): LN 1.60 +/- 0.83, ORN 0.32 (L) / 0.38 (R), PN 0.21.",
      "Her PN value is dendrite-only (DM6); ours is whole-cell (axon in LH and MB calyx included), so PN values are not like for like.",
      "Key: FAFB, BANC (box fill) and the cross, \"DM6 (hand)\" = Somhegyi 2018 DM6 class means, on one line below the plot; the legend should name Somhegyi 2018."),
    table = t)
}
