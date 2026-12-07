# arbor_cable.R -- cable and NP-DCVs of a neuron OUTSIDE its cell-body zone, for densities over the whole neuron.
# The skeleton of a large cell body is filled with short branches, so cable inside the zone is not neurite. One rule, both datasets:
# the zone is everything within 5 um along the skeleton OR 10 um straight-line of the root (R/process/compartment_shares_measure.R,
# the rule of the presynapse-pool measures). Values per neuron come from data/derived/compartment/compartment_measure_<ds>.csv.gz:
#   cable_um_arbor = cable outside the zone (axon + dendrite + linker + primary neurite + other)
#   n_np_arbor     = NP-DCVs outside the zone (n_np - n_soma)
# arbor_measure(ds): data.table(id, cable_um_arbor, n_np_arbor), neurons with status ok. arbor_join(d, ds): adds both columns to a
# per-neuron table with an `id` column and WARNS with the number of rows left without a value. ARBOR_RULE_LINE: the sidecar line.
ARBOR_FILE <- "data/derived/compartment/compartment_measure_%s.csv.gz"
ARBOR_RULE_LINE <- paste("Cable and NP-DCVs are counted outside the cell-body zone (within 5 um along the skeleton or 10 um straight-line of the",
                         "root), in both datasets; the whole-skeleton values are kept beside them in the table.")
arbor_measure <- function(ds) {
  ds <- tolower(ds); f <- sprintf(ARBOR_FILE, ds)
  if (!file.exists(f)) stop("arbor_measure: ", f, " ABSENT (O2 stage comp_", ds, "; O2 script npdcv/laptop_fetch.py)")
  cols <- c("id", "status", "n_np", "n_soma", "cable_axon_um", "cable_dendrite_um", "cable_linker_um", "cable_pn_um", "cable_other_um")
  d <- data.table::fread(f, select = cols, colClasses = list(character = "id"))
  d <- d[status == "ok"]
  if (anyDuplicated(d$id)) stop("arbor_measure: duplicated ids in ", f)
  d[, .(id, cable_um_arbor = cable_axon_um + cable_dendrite_um + cable_linker_um + cable_pn_um + cable_other_um, n_np_arbor = n_np - n_soma)]
}
arbor_join <- function(d, ds, what = "neurons") {
  d <- data.table::as.data.table(d); a <- arbor_measure(ds); k <- match(as.character(d$id), a$id)
  d[, `:=`(cable_um_arbor = a$cable_um_arbor[k], n_np_arbor = a$n_np_arbor[k])]
  miss <- sum(is.na(k))
  if (miss > 0) warning(sprintf("arbor_join (%s): %d of %d %s have NO row in %s and carry NA cable_um_arbor / n_np_arbor",
                                ds, miss, nrow(d), what, sprintf(ARBOR_FILE, tolower(ds))), call. = FALSE)
  d[]
}
