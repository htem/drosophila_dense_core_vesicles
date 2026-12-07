# --- Figure S9, neurons at the surface of the nerve cord (BANC): DNg28 neurons and their triage calls ----------------------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row).
# Input: data/derived/neurohemal/neurohemal_calls_banc.csv (python/presynapse/neurohemal_sites.py) via R/startup/neurohemal_calls.R.
local({
  source("R/startup/neurohemal_calls.R", local = TRUE)
  s <- dng28_call_shares()
  df <<- add_row(df, "dng28_neurons_banc", nrow(s), "auto",
                 "BANC: number of DNg28 neurons, the efferent serotonergic type drawn at the surface of the nerve cord (the right neuron is two segments, pooled). Legend.")
  for (sd in c("left", "right")) for (k in c("np", "ser"))
    df <<- add_row(df, sprintf("dng28_%s_call_pct_neck_and_cord_%s_banc", k, sd), sprintf("%.0f%%", s[sd, paste0(k, "_pct")]), "auto",
                   sprintf("BANC: share of the whole-cell DCVs of the %s DNg28 neuron on its cable in the neck connective and nerve cord (cell body and brain cable left out) that the per-DCV triage network calls %s; every DCV on that cable is the denominator. Legend.",
                           sd, c(np = "neuropeptide (NP)", ser = "serotonergic (5-HT)")[[k]]))
})
