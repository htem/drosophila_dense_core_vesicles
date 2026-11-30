# --- 2026-10-20 text suggestions: off-synapse DCVs on NP classes only (O17; Cell referee M3, Q.E.D. 4.2) -------------
#
# Sourced by R/text/numbers.R (local = TRUE; appends to `df`) after the 2026-10-19 blocks. Every row backs a number in a
# 2026-10-20 Doc suggestion, linked there as var/<name>. Source: O2's O17 analysis (
# O2 script O17_offsyn_by_np.py), which reproduces the paper's 35.0% pooled off-synapse share exactly before
# splitting it. A missing table SKIPS its rows with a warning; nothing defaults.

local({
  put <- function(name, val, desc) df <<- add_row(df, name, val, "auto", desc)
  csv <- function(p) { if (!file.exists(p)) { warning("numbers_offsyn_np_classes: missing ", p, " -- rows skipped"); return(NULL) }
                       utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE) }
  pct <- function(x) sprintf("%.0f%%", 100 * x)

  s <- csv("data/derived/presynapse/offsyn_np_sensitivity.csv")
  if (!is.null(s)) {
    g <- function(cut, sub) { x <- s$pooled[s$cut == cut & s$subset == sub]; stopifnot(length(x) == 1); x }
    stopifnot(abs(g("1um", "all") - 0.4308) < 0.003)           # all-class pooled share of the same cohort at the pin, 22,903,124 of 53,169,096: O17 reproduces it before splitting it
    # 2026-10-21: the paper's headline share (cell_dcv_extrasynaptic_frac) is NP-only since the non-NP carve-out
    # so the Methods now give the ALL-class value for comparison and the sensitivity checks as point
    # changes on the NP share (absolute O17 NP values differ slightly from the rebuilt cohort's).
  }
  b <- csv("data/derived/presynapse/offsyn_by_np.csv")
  if (!is.null(b)) {
    e <- b[b$section == "4 enrichment within 0.5 um of own presynapses vs cable", ]
    f <- function(sub) { x <- e$pooled[e$subset == sub]; stopifnot(length(x) == 1); sprintf("%.1f", x) }
    p <- b[b$section == "1b paired NP minus non-NP off-synapse share (1um)", ]; stopifnot(nrow(p) == 1)
  }
})
