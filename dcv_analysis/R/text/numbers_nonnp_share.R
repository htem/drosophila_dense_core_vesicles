# --- Non-neuropeptidergic classes: where they sit, and what they measure ---------------------------------------------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row). Reads committed tables only, so these rows do
# not depend on which machine runs them. A missing input SKIPS its rows with a warning.
#   Why somatic detections are preferred over whole-cell ones (Results, "Validating DCV predictions"), and what the classes
#   that failed the NP criteria probably are (Results, DCV appearance). The calls are call_final.
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  pct <- function(v) sprintf("%.0f%%", 100 * v)
  calls <- function(fam) { x <- .rd_csv(sprintf("data/derived/dcv_appearance/fig2_step1_np_classes_%s.csv", fam)); x$class_id[x$call_final == "non-NP"] }

  # FAFB: S12d's table, on the 30-class fit.
  f <- "data/derived/dcv_appearance/figure5cell_class_compartments.csv"
  if (!file.exists(f)) warning("numbers_nonnp_share: ", f, " ABSENT -- FAFB rows SKIPPED") else {
    d <- .rd_csv(f)
    non_np <- calls("fafbcellcore3")
    share <- function(feature) { x <- d[d$feature == feature, ]; sum(x$observed[x$discovered_class %in% non_np]) / sum(x$observed) }
  }

  # BANC: the core3 fit, 20 classes.
  f <- "data/derived/dcv_appearance/fig2_step1_class_inclusion_banccellcore3.csv"
  if (!file.exists(f)) warning("numbers_nonnp_share: ", f, " ABSENT -- BANC rows SKIPPED") else {
    d <- .rd_csv(f)
    non_np <- calls("banccellcore3")
  }

  # FAFB: size of the non-NP classes, O2 script fig3_class_identity.py.
  f <- "data/derived/non_np_class_identity_fafbcellcore3.csv"
  if (!file.exists(f)) warning("numbers_nonnp_share: ", f, " ABSENT -- identity rows SKIPPED") else {
    d <- .rd_csv(f)
  }
})
