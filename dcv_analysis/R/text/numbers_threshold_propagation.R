# --- Numbers for the 2026-10-19 review: propagating the DCV-rich threshold through Figures 4a, 4b, 5a and 6h.
# Sourced by R/text/numbers.R (local = TRUE; appends rows to `df`). Read from data/derived/threshold_propagation_*.csv:
#   R/analysis/threshold_propagation_sets.R      -> _scenarios.csv, _efferent.csv, _screen.csv
#   R/analysis/threshold_propagation_wiring_labels.R + python/influence/threshold_propagation_wiring.py -> _wiring.csv
#   R/analysis/threshold_propagation_clusters.R  -> _clusters.csv
# Scenarios: the paper's cuts; the 2.5% ("low") and 97.5% ("high") ends of the bootstrap interval of the REFITTED cut
# (data/derived/dcv_calls/dcv_rich_prevalence_bootstrap.csv); BANC's own Youden cut with FAFB unchanged. A missing table SKIPS its rows.

local({
  put <- function(name, val, desc) df <<- add_row(df, name, val, "auto", desc)
  csv <- function(p) { if (!file.exists(p)) { warning("numbers_threshold_propagation: missing ", p, " -- rows skipped"); return(NULL) }
                       utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE) }
  one <- function(x) { stopifnot(length(x) == 1); x }
  pct <- function(x) sprintf("%.0f%%", 100 * x)

  sc <- csv("data/derived/influence/threshold_propagation_scenarios.csv")
  if (!is.null(sc)) {
    s <- function(k, col) one(sc[[col]][sc$scenario == k])
  }

  w <- csv("data/derived/influence/threshold_propagation_wiring.csv")
  if (!is.null(w)) {
    oe <- function(k, g) one(w$oe_rr[w$labelling == "type" & w$scenario == k & w$group == g])
    for (k in c("paper", "cut_low", "cut_high", "banc_own_youden"))
      put(paste0("thrprop_wiring_oe_cns_", k), sprintf("%.2f", oe(k, "whole CNS")),
          sprintf("Observed/expected DCV-rich -> DCV-rich synapses, whole BANC CNS, intrinsic neurons, DCV-rich = cell-type median above the %s cut, against the neuropil-composition expectation (Dataverse synapse table). Review response.", k))
    put("thrprop_wiring_oe_cns_min", sprintf("%.2f", min(sapply(c("paper", "cut_low", "cut_high", "banc_own_youden"), oe, g = "whole CNS"))),
        "Smallest observed over expected BANC synapses from DCV-rich onto DCV-rich intrinsic neurons, whole CNS, against the neuropil-composition expectation, over four DCV-rich thresholds (the paper's threshold, the low and high ends of its bootstrap interval, and BANC's own Youden threshold). Results; Methods.")
    put("thrprop_wiring_oe_cns_max", sprintf("%.2f", max(sapply(c("paper", "cut_low", "cut_high", "banc_own_youden"), oe, g = "whole CNS"))),
        "BANC whole CNS, intrinsic neurons: largest observed/expected ratio of synapses from DCV-rich to DCV-rich neurons over 4 choices of the DCV-rich threshold (the paper threshold, the low and high ends of its bootstrap interval, and a BANC-only Youden cut), with the expectation from neuropil composition. Results; Methods.")
    # The direction is read from the value: it said "DEPLETED (below 1)" as a literal, and on the plateau rule
    # (2026-10-24) the value became 1.10, so the description asserted the opposite of the number beside it.
  }

  cl <- csv("data/derived/influence/threshold_propagation_clusters.csv")
  if (!is.null(cl)) {
    md <- function(k) sprintf("%.2f", stats::median(cl$ari_vs_paper[cl$scenario == k]))
    # counts read from the table, not typed (the typed "1,276 of the 4,050" and "adds 894" went stale with the rule)
    cnt <- function(k, col) format(cl[[col]][cl$scenario == k][1], big.mark = ",")
  }

  e <- csv("data/derived/influence/threshold_propagation_efferent.csv")
  if (!is.null(e)) {
    vc <- e[e$grp == "known VC", ]; mo <- e[e$grp == "known motor", ]
  }

  sr <- csv("data/derived/influence/threshold_propagation_screen.csv")
  if (!is.null(sr)) {
    t <- function(k, col) one(sr[[col]][sr$scenario == k])
  }
})
