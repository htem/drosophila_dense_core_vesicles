# --- DCV-percentile wiring within super class, cell class and hemilineage (Methods "DCV-percentile wiring"; the
#     percentile wiring matrix of Figure 6). ----------------
# To be sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row). NOT YET SOURCED THERE.
# Isolated run (writes the rows it would append, touches nothing else):
#   LC_ALL=en_US.UTF-8 Rscript -e 'source("R/text/numbers_assortativity_stratified.R")'
#     -> data/derived/connectivity/numbers_assortativity_stratified_rows.csv
# Input: data/derived/connectivity/assortativity_stratified_summary.csv (python/connectivity/dcv_assortativity_stratified.py).
# Skips with a warning when absent. Every description names the synapse set the table was built from (column synapse_set).
.strat_isolated <- !exists("df") || !exists("add_row")
if (.strat_isolated) {
  df <- data.frame(name = character(), value = character(), type = character(), description = character())
  add_row <- function(df, name, val, type = "auto", desc = "") rbind(df, data.frame(name = name, value = as.character(val), type = type, description = desc))
}
local({
  f <- "data/derived/connectivity/assortativity_stratified_summary.csv"
  if (!file.exists(f)) { warning("numbers_assortativity_stratified: ", f, " ABSENT -- stratified wiring rows SKIPPED", call. = FALSE); return(invisible()) }
  S <- utils::read.csv(f, stringsAsFactors = FALSE)
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  big <- function(v) format(round(as.numeric(v)), big.mark = ",", trim = TRUE)
  pc1 <- function(v) sprintf("%.1f%%", 100 * as.numeric(v))
  set <- c(dataverse = "the Harvard Dataverse copy of the BANC synapse table (not the copy the matrix is drawn from)",
           gcs = "the synapse table the matrix is drawn from")[[unique(S$synapse_set)]]
  src <- paste0("Methods, DCV-percentile wiring. Synapses: ", set, ". data/derived/connectivity/assortativity_stratified_summary.csv ",
                "(python/connectivity/dcv_assortativity_stratified.py).")
  row <- function(a) { r <- S[S$arm == a, ]; if (nrow(r) != 1) stop("numbers_assortativity_stratified: arm ", a, " not found once"); r }
  bracket <- c(top = "above the 99th percentile", bottom = "below the 1st percentile")
  # observed / expected among neurons of one extreme bracket, the expectation from rewiring within strata
  rewired <- function(key, arm, strata) for (tag in c("top", "bottom")) {
    r <- row(arm); v <- r[[paste0(tag, "_oe_edge_w")]]; lo <- r[[paste0(tag, "_oe_edge_w_lo")]]; hi <- r[[paste0(tag, "_oe_edge_w_hi")]]
    if (!is.finite(v) || r[[paste0(tag, "_observed")]] < 100) next      # too few synapses for a ratio: no row, the count says why
    d <- sprintf("Observed over expected synapses among BANC intrinsic neurons with somatic DCV density %s; expectation from 1,000 degree-preserving rewirings of connections within %s and synapse count.",
                 bracket[[tag]], strata)
    put(sprintf("wiring_%s1_oe_rewired_%s", tag, key), sprintf("%.2f", v), paste(d, src))
    put(sprintf("wiring_%s1_oe_rewired_%s_interval", tag, key), sprintf("%.2f-%.2f", lo, hi),
        paste("Its interval: observed over the 97.5th and 2.5th percentiles of the rewirings.", src))
  }
  rewired("neuropil", "published", "neuropil")
  rewired("super_class_pair", "super_class_pair", "neuropil and (source super class, target super class)")
  rewired("same_super_class", "same_super_class", "neuropil and super class pair, synapses between neurons of the same super class only")
  rewired("hemilineage_annotated", "hemilineage_annotated", "neuropil, synapses whose source and target both carry a hemilineage only")
  rewired("hemilineage_source", "hemilineage_source", "neuropil and source hemilineage")
  rewired("hemilineage_target", "hemilineage_target", "neuropil and target hemilineage")
  rewired("hemilineage_pair", "hemilineage_pair", "neuropil and (source hemilineage, target hemilineage)")
  rewired("cell_class_annotated", "cell_class_annotated", "neuropil, synapses whose source and target both carry a cell class only")
  rewired("cell_class_pair", "cell_class_pair", "neuropil and (source cell class, target cell class)")
  # calibration: the same strata with labels permuted (analytic expectation), beside the real strata's analytic ratio
  for (lab in c("hemilineage", "cell_class")) for (tag in c("top", "bottom")) {
    r <- row(paste0(lab, "_pair")); p <- row(paste0(lab, "_pair_labels_permuted"))
    if (r[[paste0(tag, "_observed")]] < 100) next
    what <- gsub("_", " ", lab)
    put(sprintf("wiring_%s1_oe_composition_%s_pair", tag, lab), sprintf("%.2f", r[[paste0(tag, "_oe_analytic")]]),
        sprintf("Observed over expected synapses among BANC intrinsic neurons with somatic DCV density %s; expectation from the bracket composition of each neuropil and (source %s, target %s) stratum. %s", bracket[[tag]], what, what, src))
    put(sprintf("wiring_%s1_oe_composition_%s_pair_labels_permuted", tag, lab), sprintf("%.2f", p[[paste0(tag, "_oe_analytic")]]),
        sprintf("The same ratio with %s labels permuted among annotated neurons within super class (mean of 20 permutations): what strata of this size cost with no %s in them. %s", what, what, src))
  }
  p <- row("published"); d <- row("different_super_class"); h <- row("hemilineage_pair"); k <- row("cell_class_pair")
  put("wiring_stratified_synapses", big(p$n_synapses), paste("Synapses between bracketed BANC intrinsic neurons in the stratified wiring analysis.", src))
  put("wiring_stratified_rewirings", big(p$n_draws), paste("Rewirings per arm of the stratified wiring analysis.", src))
  put("wiring_different_super_class_synapse_pct", sprintf("%.2f%%", 100 * d$share_of_synapses), paste("Percentage of synapses between bracketed BANC intrinsic neurons that join neurons of different super classes.", src))
  put("wiring_top1_different_super_class_synapses", big(d$top_observed), paste("Synapses among neurons above the 99th DCV percentile that join different super classes (too few for a ratio).", src))
  put("wiring_bottom1_different_super_class_synapses", big(d$bottom_observed), paste("Synapses among neurons below the 1st DCV percentile that join different super classes (too few for a ratio).", src))
  put("wiring_neuroendocrine_motor_neurons_in_set", big(p$n_neuroendocrine_motor_removed), paste("Neurons of the motor or visceral/circulatory super classes among the bracketed BANC intrinsic neurons.", src))
  put("wiring_hemilineage_neurons_without_pct", pc1(p$hemilineage_neurons_without_share), paste("Percentage of bracketed BANC intrinsic neurons with no hemilineage annotation (putative_primary and primary counted as none).", src))
  put("wiring_top1_hemilineage_neurons_pct", pc1(p$top_bracket_hemilineage_share), paste("Percentage of neurons above the 99th DCV percentile that carry a hemilineage.", src))
  put("wiring_bottom1_hemilineage_neurons_pct", pc1(p$bottom_bracket_hemilineage_share), paste("Percentage of neurons below the 1st DCV percentile that carry a hemilineage.", src))
  put("wiring_hemilineage_pair_synapse_pct", pc1(h$share_of_synapses), paste("Percentage of synapses whose source and target both carry a hemilineage.", src))
  put("wiring_top1_hemilineage_pair_synapses", big(h$top_observed), paste("Synapses among neurons above the 99th DCV percentile whose source and target both carry a hemilineage.", src))
  put("wiring_bottom1_hemilineage_pair_synapses", big(h$bottom_observed), paste("Synapses among neurons below the 1st DCV percentile whose source and target both carry a hemilineage.", src))
  put("wiring_top1_same_hemilineage_synapse_pct", pc1(h$top_same_label_share), paste("Of those top-bracket synapses, the percentage joining two neurons of the same hemilineage.", src))
  put("wiring_cell_class_neurons_without_pct", pc1(p$cell_class_neurons_without_share), paste("Percentage of bracketed BANC intrinsic neurons with no cell class annotation.", src))
  put("wiring_top1_cell_class_neurons_pct", pc1(p$top_bracket_cell_class_share), paste("Percentage of neurons above the 99th DCV percentile that carry a cell class.", src))
  put("wiring_bottom1_cell_class_neurons_pct", pc1(p$bottom_bracket_cell_class_share), paste("Percentage of neurons below the 1st DCV percentile that carry a cell class.", src))
  put("wiring_cell_class_pair_synapse_pct", pc1(k$share_of_synapses), paste("Percentage of synapses whose source and target both carry a cell class.", src))
})
if (.strat_isolated) {
  utils::write.csv(df, "data/derived/connectivity/numbers_assortativity_stratified_rows.csv", row.names = FALSE, fileEncoding = "UTF-8")
  print(df[, 1:2], row.names = FALSE)
}
