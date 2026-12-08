# --- Afferent axonal DCV density on NP-DCVs only, beside all detections ---
# Written to be sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row); the source() line is NOT yet in numbers.R.
# Isolated run (writes the rows it would append, touches nothing else):
#   LC_ALL=en_US.UTF-8 Rscript -e 'source("R/text/numbers_afferent_np_dcv.R")'   -> data/derived/afferent_np_dcv/numbers_afferent_np_dcv_rows.csv
# Inputs (data/derived/afferent_np_dcv/): afferent_np_dcv_threshold_fits.csv, afferent_np_dcv_summary.csv, afferent_np_dcv_share_by_group.csv
#   (R/analysis/afferent_np_dcv_density.R) and afferent_np_dcv_connectivity_stats.csv (python/connectivity/afferent_connectivity_np.py).
# The block skips with a warning when an input is absent. NP-DCV here is the class call counted over every detection (variant np_class);
# the triage-call rows are written only for a connectome whose triage variant was fitted, and say which share they rest on.
.anpn_isolated <- !exists("df") || !exists("add_row")
if (.anpn_isolated) {
  df <- data.frame(name = character(), value = character(), type = character(), description = character())
  add_row <- function(df, name, val, type = "auto", desc = "") rbind(df, data.frame(name = name, value = as.character(val), type = type, description = desc))
}
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  pc0 <- function(v) sprintf("%.0f%%", as.numeric(v)); pc1 <- function(v) sprintf("%.1f%%", as.numeric(v))
  r2 <- function(v) sub("-", "\u2212", sprintf("%.2f", as.numeric(v)), fixed = TRUE)
  dir <- "data/derived/afferent_np_dcv"
  f <- file.path(dir, c("afferent_np_dcv_threshold_fits.csv", "afferent_np_dcv_summary.csv", "afferent_np_dcv_share_by_group.csv",
                        "afferent_np_dcv_connectivity_stats.csv"))
  if (!all(file.exists(f))) { warning("numbers_afferent_np_dcv: ", paste(f[!file.exists(f)], collapse = ", "), " ABSENT -- afferent NP-DCV rows SKIPPED", call. = FALSE); return(invisible()) }
  fits <- utils::read.csv(f[1], stringsAsFactors = FALSE); S <- utils::read.csv(f[2], stringsAsFactors = FALSE)
  sh <- utils::read.csv(f[3], stringsAsFactors = FALSE); st <- utils::read.csv(f[4], stringsAsFactors = FALSE)
  src <- "Methods, sensory afferents. data/derived/afferent_np_dcv/ (R/analysis/afferent_np_dcv_density.R; python/connectivity/afferent_connectivity_np.py)."
  npdef <- "NP-DCVs by the class call counted over every detection of the neuron"
  g <- function(ds, v, k) { x <- S$value[S$dataset == ds & S$variant == v & S$key == k]; if (length(x) != 1) { warning("numbers_afferent_np_dcv: ", ds, "/", v, "/", k, " not found"); NA } else x }
  fit <- function(ds, v) { x <- fits[fits$dataset == ds & fits$variant == v, ]; if (nrow(x) != 1) stop("numbers_afferent_np_dcv: no single fit row for ", ds, "/", v); x }
  rho <- function(ds, v, side, control) { x <- st$rho[st$dataset == ds & st$variant == v & st$side == side & st$measure == "partner_dcv_wmean" & st$control == control]
    if (length(x) != 1) { warning("numbers_afferent_np_dcv: rho ", ds, "/", v, "/", side, "/", control, " not found"); NA } else x }
  for (ds in c("banc", "fafb")) {
    DS <- toupper(ds); k <- function(n) sprintf("afferent_np_dcv_%s_%s", n, ds)
    a <- fit(ds, "all"); n <- fit(ds, "np_class")
    d <- sh[sh$dataset == ds & sh$grouping == "dataset", ]; m <- sh[sh$dataset == ds & sh$grouping == "modality" & sh$n_neurons >= 20, ]
    put(k("np_share_axonal_detections"), pc0(100 * d$np_share_class_pooled),
        sprintf("%s: percentage of the whole-cell detections on sensory afferent axons that are NP-DCVs (%s), pooled over %s sensory neurons. %s", DS, npdef, format(d$n_neurons, big.mark = ","), src))
    lo <- m[which.min(m$np_share_class_pooled), ]; hi <- m[which.max(m$np_share_class_pooled), ]
    put(k("np_share_lowest_modality"), pc0(100 * lo$np_share_class_pooled),
        sprintf("%s: the lowest percentage of axonal detections that are NP-DCVs among sensory modalities with at least 20 neurons (%s). %s", DS, lo$group, src))
    put(k("np_share_highest_modality"), pc0(100 * hi$np_share_class_pooled),
        sprintf("%s: the highest percentage of axonal detections that are NP-DCVs among sensory modalities with at least 20 neurons (%s). %s", DS, hi$group, src))
    put(k("threshold"), sprintf("%.1f", n$threshold),
        sprintf("%s: threshold for calling a sensory cell type DCV-rich when only NP-DCVs are counted, in axonal NP-DCVs per cubic micrometer of axon, fitted by the same Youden's J procedure as the all-detection threshold (%.1f). %s", DS, a$threshold, src))
    put(k("rich_types"), n$n_sensory_rich, sprintf("%s: number of sensory cell types (at least 2 measured neurons) that are DCV-rich when only NP-DCVs are counted (%d on all detections, of %d). %s", DS, a$n_sensory_rich, a$n_sensory_types, src))
    put(k("rich_frac"), pc0(n$pct_sensory_rich), sprintf("%s: percentage of sensory cell types that are DCV-rich when only NP-DCVs are counted (%s on all detections). %s", DS, pc0(a$pct_sensory_rich), src))
    put(k("types_entering"), g(ds, "np_class", "types_entering"), sprintf("%s: number of sensory cell types that are DCV-rich on NP-DCVs but not on all detections. %s", DS, src))
    put(k("types_leaving"), g(ds, "np_class", "types_leaving"), sprintf("%s: number of sensory cell types that are DCV-rich on all detections but not on NP-DCVs. %s", DS, src))
    put(k("type_rank_rho"), sprintf("%.2f", floor(100 * as.numeric(g(ds, "np_class", "type_density_spearman_all_vs_np"))) / 100),
        sprintf("%s: Spearman rho across sensory cell types between axonal DCV density counted on all detections and on NP-DCVs only. %s", DS, src))
    for (site in c("internal", "external")) {
      put(sprintf("afferent_dcv_rich_frac_%s_%s", site, ds), pc0(g(ds, "all", paste0("rich_pct_", site))),
          sprintf("%s: percentage of sensory cell types of %s that are DCV-rich on all detections (%s types). %s", DS,
                  if (site == "internal") "internal organs" else "the external body surface", g(ds, "all", paste0("rich_types_", site)), src))
      put(k(paste0("rich_frac_", site)), pc0(g(ds, "np_class", paste0("rich_pct_", site))),
          sprintf("%s: percentage of sensory cell types of %s that are DCV-rich when only NP-DCVs are counted (%s types). %s", DS,
                  if (site == "internal") "internal organs" else "the external body surface", g(ds, "np_class", paste0("rich_types_", site)), src))
    }
    put(k("targets_rho"), r2(rho(ds, "np_class", "targets", "pooled")),
        sprintf("%s: type-level Spearman rho between afferent axonal NP-DCV density and the synapse-weighted soma NP-DCV density of intrinsic postsynaptic targets (%s on all detections). %s", DS, r2(rho(ds, "all", "targets", "pooled")), src))
    put(k("targets_rho_within_function"), r2(rho(ds, "np_class", "targets", "cell_function")),
        sprintf("%s: the same correlation computed within cell-function groups (%s on all detections). %s", DS, r2(rho(ds, "all", "targets", "cell_function")), src))
    if (any(fits$dataset == ds & fits$variant == "np_triage")) {
      tsrc <- g(ds, "np_triage", "triage_share_source"); tr <- fit(ds, "np_triage")
      tdef <- sprintf("NP-DCVs by the triage network's call on up to 256 sampled DCVs per neuron (share from %s)", tsrc)
      put(k("np_share_axonal_detections_triage"), pc0(100 * d$np_share_triage_pooled), sprintf("%s: percentage of detections on sensory afferent axons that are NP-DCVs (%s). %s", DS, tdef, src))
      put(k("rich_types_triage"), tr$n_sensory_rich, sprintf("%s: number of sensory cell types that are DCV-rich when only NP-DCVs are counted (%s). %s", DS, tdef, src))
      put(k("targets_rho_triage"), r2(rho(ds, "np_triage", "targets", "pooled")), sprintf("%s: type-level Spearman rho between afferent axonal NP-DCV density (%s) and the soma NP-DCV density of intrinsic postsynaptic targets. %s", DS, tdef, src))
    }
  }
})
if (.anpn_isolated) {
  utils::write.csv(df, "data/derived/afferent_np_dcv/numbers_afferent_np_dcv_rows.csv", row.names = FALSE, fileEncoding = "UTF-8")
  print(df[, 1:2], row.names = FALSE)
}
