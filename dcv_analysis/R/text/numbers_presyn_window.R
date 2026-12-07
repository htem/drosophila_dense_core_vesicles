# --- Near-presynapse window: the placement results at cut-offs other than 1 um (Methods; one legend sentence) --------------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row).
# Isolated run (writes the rows it would append, touches nothing else):
#   LC_ALL=en_US.UTF-8 Rscript -e 'source("R/text/numbers_presyn_window.R")'   -> data/derived/presyn_window/numbers_presyn_window_rows.csv
# Input: data/derived/presyn_window/presyn_window_sweep_summary.csv (R/analysis/presyn_window_sweep.R).
# ONLY rows with status "final" become numbers. Rows the analysis marks "provisional" (measured from a substituted NP-DCV
# table before the O2 job has run) are never written, and their absence is warned about.
.pws_isolated <- !exists("df") || !exists("add_row")
if (.pws_isolated) {
  df <- data.frame(name = character(), value = character(), type = character(), description = character())
  add_row <- function(df, name, val, type = "auto", desc = "") rbind(df, data.frame(name = name, value = as.character(val), type = type, description = desc))
}
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  big <- function(v) format(round(as.numeric(v)), big.mark = ",", trim = TRUE)
  pc0 <- function(v) sprintf("%.0f%%", 100 * as.numeric(v)); pc1 <- function(v) sprintf("%.1f%%", 100 * as.numeric(v))
  f1 <- function(v) sprintf("%.1f", as.numeric(v)); f2 <- function(v) sprintf("%.2f", as.numeric(v))
  wl <- function(w) sub(".", "p", formatC(w, format = "g"), fixed = TRUE)      # 0.5 -> 0p5
  f <- "data/derived/presyn_window/presyn_window_sweep_summary.csv"
  if (!file.exists(f)) { warning("numbers_presyn_window: ", f, " ABSENT -- near-presynapse window rows SKIPPED", call. = FALSE); return(invisible()) }
  S <- utils::read.csv(f, stringsAsFactors = FALSE)
  S <- S[S$status == "final", ]
  g <- function(ds, source, w, metric, col = "value") {
    r <- S[S$dataset == ds & S$source == source & !is.na(S$window_um) & abs(S$window_um - w) < 1e-9 & S$metric == metric, ]
    if (nrow(r) != 1) { warning("numbers_presyn_window: ", ds, " / ", source, " / ", w, " um / ", metric, " not found (", nrow(r), " rows)", call. = FALSE); return(NA) }
    r[[col]]
  }
  src <- "data/derived/presyn_window/presyn_window_sweep_summary.csv (R/analysis/presyn_window_sweep.R; efferent neurons excluded)."
  # ---- other windows, final NP call only: 0.5 and 2 um from the per-DCV sweep (R/process/presyn_window_sweep_measure.R, O2);
  #      5 um from the committed strata tables (cable within 5 um of an own presynaptic point; every neuron, both datasets)
  if (!any(S$source == "window_sweep" & !is.na(S$window_um)))
    warning("numbers_presyn_window: no per-DCV window-sweep rows on the FINAL NP call in ", f,
            " -- the 0.5 um and 2 um rows are SKIPPED (the O2 job O2 script presyn_window/presyn_window_sweep.sh has not run; provisional rows are never written)", call. = FALSE)
  for (sx in list(list("window_sweep", c(0.5, 2)), list("presyn_pools_strata", 5))) for (ds in c("banc", "fafb")) {
    so <- sx[[1]]
    for (w in intersect(sx[[2]], S$window_um[S$source == so & S$dataset == ds])) {
      D <- toupper(ds); k <- function(n) sprintf("near_presyn_window_%sum_%s_%s", wl(w), n, ds)
      wh <- sprintf("%s, near-presynapse window %g um instead of 1 um:", D, w)
      put(k("axon_dcv_share"), pc0(g(ds, so, w, "axon_dcv_share_near_pooled")), paste(wh, "share of axonal NP-DCVs within the window of the neuron's own presynaptic sites, pooled over", big(g(ds, so, w, "axon_dcv_share_near_pooled", "n")), "neurons of DCV-rich brain-intrinsic cell types. Methods.", src))
      put(k("axon_cable_share"), pc0(g(ds, so, w, "axon_cable_share_near_pooled")), paste(wh, "share of axonal cable within the window, same neurons. Methods.", src))
      put(k("near_over_primary_neurite_types"), big(g(ds, so, w, "types_near_over_pn_median", "n")), paste(wh, "cell types behind the next two rows. Methods.", src))
      put(k("near_over_primary_neurite_median"), f1(g(ds, so, w, "types_near_over_pn_median")), paste(wh, "median over cell types of NP-DCVs per um of cable within the window over NP-DCVs per um of primary neurite. Methods.", src))
      put(k("near_over_primary_neurite_types_above_one"), pc1(g(ds, so, w, "types_near_over_pn_frac_above1")), paste(wh, "share of cell types with more NP-DCVs per um near presynaptic sites than on the primary neurite. Methods.", src))
      put(k("near_over_away_median"), f1(g(ds, so, w, "types_near_over_away_median")), paste(wh, "median over cell types of NP-DCVs per um of cable within the window over NP-DCVs per um of cable beyond it. Methods.", src))
      put(k("near_over_away_types_above_one"), pc1(g(ds, so, w, "types_near_over_away_frac_above1")), paste(wh, "share of cell types denser within the window than beyond it. Methods.", src))
      put(k("extrasynaptic_candidate_types"), big(g(ds, so, w, "two_pools_candidates")), paste(wh, "cell types with more extrasynaptic NP-DCVs than the fit predicts (the candidate call of the extrasynaptic-against-presynaptic panel, refitted at this window). Methods.", src))
      put(k("extrasynaptic_candidate_types_shared_with_1um"), big(g(ds, so, w, "two_pools_candidates_shared_with_1um")), paste(wh, "of those candidates, the number that are also candidates at 1 um. Methods.", src))
    }
  }
  # ---- cut-offs already in committed tables (final NP call)
  for (ds in c("banc", "fafb")) for (w in c(0.2, 0.3, 1)) if (any(S$source == "tbar_bands_counts" & S$dataset == ds)) {
    D <- toupper(ds); k <- function(n) sprintf("near_presyn_cutoff_%sum_%s_%s", wl(w), n, ds)
    wh <- sprintf("%s: NP-DCVs within %g um of the neuron's nearest own presynaptic point (arbor, cell body excluded),", D, w)
    put(k("dcv_share"), pc0(g(ds, "tbar_bands_counts", w, "arbour_dcv_share_within_pooled")), paste(wh, "share of NP-DCVs, pooled over", big(g(ds, "tbar_bands_counts", w, "arbour_dcv_share_within_pooled", "n")), "neurons of DCV-rich brain-intrinsic cell types. Methods.", src))
    put(k("volume_share"), pc0(g(ds, "tbar_bands_counts", w, "arbour_volume_share_within_pooled")), paste(wh, "share expected if NP-DCVs filled the cable volume uniformly, same neurons. Methods.", src))
    put(k("types_enriched_over_volume"), pc1(g(ds, "tbar_bands_counts", w, "arbour_types_oe_volume_frac_above1")), paste(wh, "share of", big(g(ds, "tbar_bands_counts", w, "arbour_types_oe_volume_frac_above1", "n")), "cell types whose median neuron holds more NP-DCVs there than uniform filling of the cable volume predicts. Methods.", src))
    put(k("types_enrichment_over_volume_median"), f2(g(ds, "tbar_bands_counts", w, "arbour_types_oe_volume_median")), paste(wh, "median over cell types of observed over volume-expected share. Methods.", src))
  }
  if (any(S$source == "arbour_enrichment_decay")) for (w in c(1, 2)) {
    put(sprintf("axon_dcv_share_within_%sum_geodesic_fafb", wl(w)), pc0(g("fafb", "arbour_enrichment_decay", w, "axon_dcv_share_within_geodesic_pooled")), sprintf("FAFB: share of axonal NP-DCVs within %g um along the cable (geodesic) of the neuron's nearest own presynaptic site, pooled over %s neurons. Methods. %s", w, big(g("fafb", "arbour_enrichment_decay", w, "axon_dcv_share_within_geodesic_pooled", "n")), src))
    put(sprintf("axon_cable_share_within_%sum_geodesic_fafb", wl(w)), pc0(g("fafb", "arbour_enrichment_decay", w, "axon_cable_share_within_geodesic_pooled")), sprintf("FAFB: share of axonal cable within %g um along the cable of the nearest own presynaptic site, same neurons. Methods. %s", w, src))
    put(sprintf("axon_dcv_density_within_over_beyond_%sum_geodesic_fafb", wl(w)), f1(g("fafb", "arbour_enrichment_decay", w, "axon_density_within_over_beyond_geodesic")), sprintf("FAFB: axonal NP-DCVs per um of cable within %g um (geodesic) of the nearest own presynaptic site over NP-DCVs per um beyond it, pooled. Methods. %s", w, src))
  }
  if (any(S$source == "offsyn_cutoff_sweep")) for (w in c(0.5, 1, 2))
    put(sprintf("axon_dcv_share_within_%sum_euclidean_fafb", wl(w)), pc0(g("fafb", "offsyn_cutoff_sweep", w, "axon_dcv_share_within_pooled")), sprintf("FAFB: share of axonal NP-DCVs within %g um (Euclidean) of the neuron's nearest own presynaptic site, pooled over %s neurons. Methods. %s", w, big(g("fafb", "offsyn_cutoff_sweep", w, "axon_dcv_share_within_pooled", "n")), src))
})
if (.pws_isolated) {
  utils::write.csv(df, "data/derived/presyn_window/numbers_presyn_window_rows.csv", row.names = FALSE, fileEncoding = "UTF-8")
  print(df[, 1:2], row.names = FALSE)
}
