# --- Which CNS networks hold the DCV-rich neurons (ASB, 2026-10-24). Sourced by R/text/numbers.R (local = TRUE).
# From data/banc/cns_network_dcv_richness.csv (R/analysis/cns_network_dcv_richness.R). One row per network:
# the share of its scored neurons that belong to a DCV-rich cell type. A missing table SKIPS the rows.
local({
  f <- "data/banc/cns_network_dcv_richness.csv"
  if (!file.exists(f)) { warning("numbers_cns_network: missing ", f, " -- rows skipped"); return(invisible()) }
  x <- utils::read.csv(f, stringsAsFactors = FALSE)
  key <- function(n) gsub("[^a-z0-9]+", "_", tolower(n))
  pct <- function(v) sprintf("%.0f%%", 100 * v)
  for (i in seq_len(nrow(x)))
    df <<- add_row(df, paste0("cns_net_rich_", key(x$network[i])), pct(x$frac_in_rich_type[i]), "auto",
                   sprintf("Share of scored BANC neurons in '%s' (%s) that belong to a DCV-rich cell type (%s neurons). Results, figure 6 / S21 network strip.",
                           x$network[i], ifelse(x$group_source[i] == "cns_network", "a BANC CNS network", "no CNS network; grouped by super class"),
                           format(x$n_neurons[i], big.mark = ",")))
})
