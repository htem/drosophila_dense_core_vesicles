# --- DCV size along the neuron (Figure 3f), where s-LNv DCVs sit (Figure S13j).
# Sourced by R/text/numbers.R (local = TRUE; appends rows to `df`); linked in the Doc as var/<name>.
# A missing table skips its rows with a warning; nothing defaults.

local({
  put <- function(name, val, desc) df <<- add_row(df, name, val, "auto", desc)
  csv <- function(p) { if (!file.exists(p)) { warning("numbers_dcv_size_along_neuron: missing ", p, " -- rows skipped"); return(NULL) }
                       utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE) }

  # Figure 3f: per-neuron median size of trunk / dendritic / axonal DCVs relative to perisomatic
  # (R/figures/panels_dcv_size_gradient.R -> data/derived/presynapse/dcv_size_gradient_summary.csv)
  g <- csv("data/derived/presynapse/dcv_size_gradient_summary.csv")
  if (!is.null(g)) {
    v <- function(cl, m) { x <- g$median_pct[g$cls == cl & g$metric == m]; stopifnot(length(x) == 1); x }
    put("axon_dcv_smaller_by_pct", sprintf("%.0f%%", 100 - v("axon", "DCV diameter")),
        "Median percentage by which a FAFB neuron's axonal whole-cell NP-DCV diameter falls short of its perisomatic NP-DCVs, from per-neuron medians. Results.")
    put("axon_dcv_core_smaller_by_pct", sprintf("%.0f%%", 100 - v("axon", "core fraction")),
        "Median percentage by which a FAFB neuron's axonal whole-cell NP-DCV core fraction falls short of its perisomatic NP-DCVs, from per-neuron medians. Results; Methods.")
    nd <- g$n[g$metric == "DCV diameter"]; stopifnot(length(nd) == 3)
  }

  # Figure S12j: DCV density on scored cable within 1 um of each target type / the neuron's mean
  # (python/presynapse/omega_slnv_targets.py -> data/derived/presynapse/omega_slnv_targets_union_density.csv)
  u <- csv("data/derived/presynapse/omega_slnv_targets_union_density.csv")
  if (!is.null(u)) {
    u <- u[u$radius_um == 1, ]
    md <- function(t) { x <- u$density_ratio[u$target == t]; stopifnot(length(x) >= 5); stats::median(x) }
  }
})
