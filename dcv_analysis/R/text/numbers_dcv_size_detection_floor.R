# --- Numbers for the 2026-10-16 text: DCV size, BANC detection floor, Figure 4a null, efferent cut CV,
# arbour vesicle shape. Sourced by R/text/numbers.R (local = TRUE; appends rows to `df`); each row is
# linked in the Doc as var/<name>. O2 outputs are read from data/derived/, or from DCV_O2_SCRATCH if set.
# A missing table skips its rows with a warning; nothing defaults.

local({
  put <- function(name, value, desc) {
    if (is.null(value) || length(value) != 1 || is.na(value)) {
      warning("numbers_dcv_size_detection_floor.R: ", name, " NOT written (source missing).", call. = FALSE); return(invisible())
    }
    df <<- add_row(df, name, value, "auto", desc)
  }
  path <- function(p) {
    if (file.exists(p)) return(p)
    s <- file.path(Sys.getenv("DCV_O2_SCRATCH"), basename(p))
    if (nzchar(Sys.getenv("DCV_O2_SCRATCH")) && file.exists(s)) return(s)
    warning("numbers_dcv_size_detection_floor.R: ", p, " ABSENT -- its rows SKIPPED.", call. = FALSE); NULL
  }
  csv <- function(p) { q <- path(p); if (is.null(q)) NULL else utils::read.csv(q, stringsAsFactors = FALSE, check.names = FALSE) }
  r2 <- function(x, d) formatC(round(x, d), format = "f", digits = d)

  # ---- Results and Methods: Figure 4a against the degree-preserving null (Q3, Q4; O2 O9) ----------------
  a4 <- csv("data/derived/connectivity/assortativity_matrix_degree_gcs.csv")
  if (!is.null(a4)) {
    top <- a4[a4$pre_bracket == ">99" & a4$post_bracket == ">99", ]
    stopifnot(nrow(top) == 1, nrow(a4) == 64)
    R <- unique(a4$n_rewirings); stopifnot(length(R) == 1)
    put("assort_degree_top_oe", r2(top$oe, 2), "Observed over expected BANC synapses from neurons above the 99th percentile of somatic DCV density onto neurons above the 99th percentile, under a degree-preserving null in which targets are permuted within neuropil and synapse-count strata. Results.")
    put("assort_degree_top_ci95", sprintf("%s-%s", r2(top$oe_lo95, 2), r2(top$oe_hi95, 2)),
        "95% interval of the observed over expected BANC synapses between neurons above the 99th percentile of somatic DCV density, from the 2.5% and 97.5% quantiles of the degree-preserving null. Results.")
    put("assort_degree_rewirings", format(R, big.mark = ","), "Number of rewirings in the degree-preserving null for BANC synapses between somatic DCV density percentile groups. Methods.")
    put("assort_degree_max_dev_pct", sprintf("%.0f%%", 100 * max(abs(a4$oe / a4$oe_neuropil_composition - 1))), "Largest relative difference, over the 64 cells of the BANC somatic DCV density percentile wiring matrix, between observed over expected synapses under the degree-preserving null and under the neuropil-composition expectation. Methods.")
  }

  # ---- Methods and Figure 5a: the efferent cut, cross-validated (A8) -----------------------------------
  a8 <- csv("data/derived/dcv_calls/efferent_cut_cross_validation_summary.csv")
  if (!is.null(a8)) {
    m <- function(k, col) a8[[col]][startsWith(a8$metric, k)]
    put("efferent_cut_cv_sens", r2(m("sensitivity", "cv_mean"), 2), "Cross-validated sensitivity of the somatic DCV density threshold separating BANC visceral or circulatory from motor efferent cell types known from light microscopy, refitted in each fold. Methods.")
    put("efferent_cut_cv_spec", r2(m("specificity", "cv_mean"), 2), "Cross-validated specificity of the somatic DCV density threshold separating BANC visceral or circulatory from motor efferent cell types known from light microscopy, refitted in each fold. Methods.")
    put("efferent_cut_auc_boot_ci", sprintf("%s-%s", r2(m("AUC", "boot_lo"), 2), r2(m("AUC", "boot_hi"), 2)),
        "95% stratified bootstrap interval (2,000 resamples) of the AUC of somatic DCV density for separating BANC visceral or circulatory from motor efferent cell types known from light microscopy.")
  }
})
