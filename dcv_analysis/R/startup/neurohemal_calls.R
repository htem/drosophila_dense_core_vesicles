# Triage calls of the DCVs of DNg28 (BANC) on its cable in the neck connective and the nerve cord, per neuron, for the
# cytoneme supplement's legend (R/figures/assemble_manuscript.R) and R/text/numbers_neurohemal.R.
# Two neurons: the right one is two segments pooled under one root_id in the table.
dng28_call_shares <- function(f = "data/derived/neurohemal/neurohemal_calls_banc.csv") {
  d <- utils::read.csv(f, colClasses = c(root_id = "character"), stringsAsFactors = FALSE)
  d <- d[d$cell_type == "DNg28" & d$region %in% c("neck", "cord"), ]
  s <- stats::aggregate(cbind(n_dcv, n_np, call_ser) ~ side, d, sum)
  stopifnot(length(unique(d$root_id)) == 2, identical(sort(s$side), c("left", "right")))
  s$np_pct <- 100 * s$n_np / s$n_dcv; s$ser_pct <- 100 * s$call_ser / s$n_dcv
  rownames(s) <- s$side
  s
}
