# --- Monoamines and the DCV-rich call (Methods "Monoamines vs. NP-DCVs"), Figure 6a without
#     same-cell-type pairs, and proctolin with VGlut in motor-neuron transcriptomes ---------------------------------------------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row).
# Isolated run (writes the rows it would append, touches nothing else):
#   LC_ALL=en_US.UTF-8 Rscript -e 'source("R/text/numbers_monoamines.R")'   -> data/derived/monoamine_soma_dcv/numbers_monoamines_rows.csv
# Inputs: data/derived/monoamine_soma_dcv/monoamine_summary.csv (R/analysis/monoamine_soma_dcv.R) and
#         data/derived/connectivity/assortativity_same_type.csv (python/connectivity/dcv_assortativity_same_type.py). Each block skips with a warning when absent.
.mono_isolated <- !exists("df") || !exists("add_row")
if (.mono_isolated) {
  df <- data.frame(name = character(), value = character(), type = character(), description = character())
  add_row <- function(df, name, val, type = "auto", desc = "") rbind(df, data.frame(name = name, value = as.character(val), type = type, description = desc))
}
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  big <- function(v) format(round(as.numeric(v)), big.mark = ",", trim = TRUE)
  pc1 <- function(v) sprintf("%.1f%%", as.numeric(v)); pc0 <- function(v) sprintf("%.0f%%", as.numeric(v))
  sup <- function(e) paste(c("-" = "\u207b", "0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2", "3" = "\u00b3", "4" = "\u2074", "5" = "\u2075", "6" = "\u2076",
                             "7" = "\u2077", "8" = "\u2078", "9" = "\u2079")[strsplit(as.character(e), "")[[1]]], collapse = "")
  pv <- function(p) { p <- as.numeric(p)
                      if (!is.finite(p) || p <= 0) { warning("numbers_monoamines: p value ", p, " cannot be formatted -- the row is NA", call. = FALSE); return(NA_character_) }
                      if (p >= 1e-4) return(formatC(signif(p, 2), format = "fg"))
                      e <- floor(log10(p)); sprintf("%.0f \u00d7 10%s", p / 10^e, sup(e)) }
  f <- "data/derived/monoamine_soma_dcv/monoamine_summary.csv"
  if (!file.exists(f)) warning("numbers_monoamines: ", f, " ABSENT -- monoamine rows SKIPPED", call. = FALSE) else {
    S <- utils::read.csv(f, stringsAsFactors = FALSE)
    src <- "Methods, Monoamines. data/derived/monoamine_soma_dcv/monoamine_summary.csv (R/analysis/monoamine_soma_dcv.R)."
    for (ds in c("BANC", "FAFB")) {
      g <- function(k) { v <- S$value[S$dataset == ds & S$key == k]; if (length(v) != 1) { warning("numbers_monoamines: ", ds, "/", k, " not found"); NA } else v }
      k <- function(n) sprintf("monoamine_%s_%s", n, tolower(ds))
      put(k("verified_types"), big(g("n_veram_types")), paste(ds, "cell types (non-sensory, soma-scored) in which most neurons carry a literature-verified monoamine.", src))
      put(k("rich_verified_types"), big(g("n_rich_veram_types")), paste(ds, "DCV-rich cell types with a verified monoamine.", src))
      put(k("rich_types"), big(g("n_rich_types")), paste(ds, "DCV-rich cell types in the same universe (denominator of the next row).", src))
      put(k("rich_verified_pct"), pc1(g("pct_rich_veram")), paste(ds, "percent of DCV-rich cell types with a verified monoamine.", src))
      put(k("rich_verified_with_neuropeptide"), big(g("n_veram_rich_known_np")), paste(ds, "DCV-rich verified aminergic cell types that also have neuropeptide evidence (any level) in the ground truth.", src))
      put(k("verified_rich_pct"), pc0(g("pct_veram_rich")), paste(ds, "percent of verified aminergic cell types that are DCV-rich.", src))
      put(k("rich_pct_all_types"), pc1(g("pct_types_rich_all")), paste0(ds, ": percentage of all cell types that are DCV-rich. Methods, Monoamines."))
      put(k("rich_pct_without_verified"), pc1(g("pct_types_rich_no_veram")), paste(ds, "percent of cell types DCV-rich with verified aminergic types left out.", src))
      for (a in c("octopamine", "serotonin", "dopamine", "tyramine")) {
        put(k(paste0(a, "_types")), big(g(paste0("n_types_", a))), paste(ds, "verified", a, "cell types.", src))
        put(k(paste0(a, "_rich_types")), big(g(paste0("n_rich_types_", a))), sprintf("%s: number of cell types with a verified %s transmitter that are DCV-rich. Methods, Monoamines.", ds, c(octopamine = "octopaminergic", serotonin = "serotonergic", dopamine = "dopaminergic", tyramine = "tyraminergic")[[a]]))
      }
      put(k("np_kind_share_verified_rich"), pc0(100 * g("np_share_median_veram_rich")), paste(ds, "median share of soma detections of neuropeptidergic kinds, DCV-rich verified aminergic types (>= 20 soma detections).", src))
      put(k("np_kind_share_protein_np"), pc0(100 * g("np_share_median_protein_np")), paste0(ds, ": median, over cell types with at least 20 soma DCV detections, of the percentage of a type's soma detections that fall in neuropeptidergic DCV classes, for cell types with protein-level neuropeptide evidence. Methods, Monoamines."))
      put(k("np_kind_share_poor"), pc0(100 * g("np_share_median_poor")), paste0(ds, ": median, over cell types with at least 20 soma DCV detections, of the percentage of a type's soma detections that fall in neuropeptidergic DCV classes, for cell types that are not DCV-rich. Methods, Monoamines."))
      put(k("np_only_rank_rho"), sprintf("%.2f", floor(100 * g("np_only_spearman")) / 100), paste(ds, "Spearman across cell types, median soma DCV density from all detections vs from neuropeptidergic kinds only.", src))
      put(k("np_only_rich_overlap"), pc0(g("np_only_rich_overlap_pct")), paste(ds, "percent of DCV-rich types among the same number of types densest in neuropeptidergic-kind soma detections.", src))
      put(k("overcall_neurons"), big(g("n_verified_nonamine_neurons")), paste(ds, "neurons whose verified transmitter names no amine (Kenyon cells left out): the set in which an aminergic prediction is an error.", src))
      put(k("overcall_pct_rich"), pc1(g("pred_amine_pct_rich")), paste0(ds, ": among neurons whose verified transmitter names no amine (Kenyon cells excluded), the percentage predicted aminergic by the neurotransmitter classifier, for neurons of DCV-rich cell types. Methods, Monoamines."))
      put(k("overcall_pct_other"), pc1(g("pred_amine_pct_other")), paste0(ds, ": among neurons whose verified transmitter names no amine (Kenyon cells excluded), the percentage predicted aminergic by the neurotransmitter classifier, for neurons of cell types that are not DCV-rich. Methods, Monoamines."))
      put(k("overcall_or"), sprintf("%.1f", g("pred_amine_mh_or")), paste(ds, "Mantel-Haenszel odds ratio of an erroneous aminergic prediction, DCV-rich vs other types, stratified by super class.", src))
      put(k("overcall_p"), pv(g("pred_amine_mh_p")), paste(ds, "its P value.", src))
    }
  }
  f2 <- "data/derived/connectivity/assortativity_same_type.csv"
  if (!file.exists(f2)) warning("numbers_monoamines: ", f2, " ABSENT -- same-type wiring rows SKIPPED", call. = FALSE) else {
    A <- utils::read.csv(f2, stringsAsFactors = FALSE, check.names = FALSE)
    r <- A[A$pre_bracket == ">99" & A$post_bracket == ">99", ]; stopifnot(nrow(r) == 1)
    put("wiring_top1_oe_degree_all_pairs", sprintf("%.1f", r$oe_all), "Ratio of observed to expected synapses among BANC intrinsic neurons with somatic DCV density above the 99th percentile, all pairs, with the expectation from each neuron's synapse degree. Methods, DCV-percentile wiring.")
    put("wiring_top1_oe_degree_diff_type", sprintf("%.1f", r$oe_diff_type), "Ratio of observed to expected synapses among BANC intrinsic neurons with somatic DCV density above the 99th percentile, with pairs of the same cell type removed from both observed and expected, the expectation from each neuron's synapse degree. Methods, DCV-percentile wiring.")
    put("wiring_top1_same_type_share", pc0(100 * r$same_type_share_observed), "Percentage of synapses among BANC intrinsic neurons with somatic DCV density above the 99th percentile that connect two neurons of the same cell type. Methods, DCV-percentile wiring.")
  }
  f3 <- "data/derived/single_cell/proctolin_vglut_codetection.csv"
  if (!file.exists(f3)) warning("numbers_monoamines: ", f3, " ABSENT -- proctolin/VGlut rows SKIPPED", call. = FALSE) else {
    P <- utils::read.csv(f3, stringsAsFactors = FALSE)
    src3 <- "Methods, Motor-neuron transcriptomes. data/derived/single_cell/proctolin_vglut_codetection.csv (python/single_cell/proctolin_vglut_codetection.py); Allen et al. 2026 adult central brain, >= 1 read."
    m <- P[P$measure == "detected (>= 1 read)" & P$population == "motor", ]; o <- P[P$measure == "detected (>= 1 read)" & P$population == "non-motor", ]
    stopifnot(nrow(m) == 1, nrow(o) == 1)
    put("mn_brain_vglut_given_proc_frac", pc0(100 * m$frac_vglut_given_proc), paste("Share of Proc-positive brain motor-neuron transcriptomes that also detect VGlut.", src3))
    put("mn_brain_vglut_given_no_proc_frac", pc0(100 * m$frac_vglut_given_no_proc), paste("Share of Proc-negative brain motor-neuron transcriptomes that detect VGlut.", src3))
    put("mn_brain_proc_vglut_odds_ratio", sprintf("%.1f", m$odds_ratio), paste("Odds ratio of Proc and VGlut co-detection within brain motor-neuron transcriptomes.", src3))
    put("nonmn_brain_proc_vglut_odds_ratio", sprintf("%.1f", o$odds_ratio), "Odds ratio of Proc and VGlut co-detection (at least 1 read each) in non-motor-neuron transcriptomes of the Allen et al. 2026 adult central brain atlas, the baseline set by sequencing depth. Methods, Motor-neuron transcriptomes.")
  }
})
if (.mono_isolated) {
  utils::write.csv(df, "data/derived/monoamine_soma_dcv/numbers_monoamines_rows.csv", row.names = FALSE, fileEncoding = "UTF-8")
  print(df[, 1:2], row.names = FALSE)
}
