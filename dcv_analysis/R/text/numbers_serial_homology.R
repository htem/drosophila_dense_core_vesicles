# --- Numbers for the 2026-10-19 text: serial homology and soma DCV phenotype / peptide genes (after Marin et al.
# 2026, bioRxiv 10.64898/2026.10.13.758796; not Figure S7). Sourced by R/text/numbers.R (local = TRUE; appends rows
# to `df`). Read from the tables python/connectivity/serial_homology_dcv.py writes to data/derived/; a missing table skips its rows.

local({
  put <- function(name, val, desc) df <<- add_row(df, name, val, "auto", desc)
  csv <- function(p) { if (!file.exists(p)) { warning("numbers_serial_homology: missing ", p, " -- rows skipped"); return(NULL) }
                       utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE) }
     # median |d log10 density| as a % difference

  # Nerve-cord neuron pairs (data/derived/single_cell/serial_homology_pairs_neuron.csv)
  s <- csv("data/derived/single_cell/serial_homology_pairs_neuron.csv")
  if (!is.null(s)) {
    g <- function(cat, rd, col = "median") { x <- s[[col]][s$level == "A" & s$readout == rd & s$category == cat]; stopifnot(length(x) == 1); x }
  }

  # Nerve-cord units and peptide genes (data/derived/single_cell/serial_homology_levelA_tests.csv)
  a <- csv("data/derived/single_cell/serial_homology_levelA_tests.csv")
  if (!is.null(a)) {
    gn <- a[grepl("^np_gene", a$readout), ]; stopifnot(nrow(gn) == 1)
  }
  pg <- csv("data/derived/single_cell/serial_homology_genes_unit_pairs.csv")
  if (!is.null(pg)) {
    pg$same_hl <- as.logical(pg$same_hl); pg$same_nmr <- as.logical(pg$same_nmr)
  }
  u <- csv("data/derived/single_cell/serial_homology_units_vnc.csv")
  if (!is.null(u)) {
    w <- stats::reshape(u[, c("hemilineage", "nmr4", "med_logd")], idvar = "hemilineage", timevar = "nmr4", direction = "wide")
    ok <- stats::complete.cases(w[, c("med_logd.T1", "med_logd.T2")])
  }

  # Brain <-> nerve cord (data/derived/single_cell/serial_homology_levelB_tests.csv; Marin Table 1)
  b <- csv("data/derived/single_cell/serial_homology_levelB_tests.csv")
  if (!is.null(b)) {
    v <- function(rd, col) { x <- b[[col]][b$vnc_set == "all neuromeres" & b$readout == rd]; stopifnot(length(x) == 1); x }
  }
  rr <- csv("data/derived/single_cell/serial_homology_levelB_rows.csv")
  if (!is.null(rr)) {
    nc <- unique(rr$n_vnc_candidates[rr$vnc_set == "all neuromeres" & rr$readout == "density"]); stopifnot(length(nc) == 1)
  }
})
