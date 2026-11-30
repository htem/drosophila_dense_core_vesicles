# --- Numbers for the 2026-10-19 review: do gene vs soma DCV density associations survive soma-size and depth control?
# Sourced by R/text/numbers.R (local = TRUE; appends rows to `df`). Read from the tables python/single_cell/gene_dcv_size_control.py
# writes (after R/analysis/hemilineage_soma_size_covariates.R). Unit: the 32 nerve-cord hemilineages of figure S3e/f.
# A missing table skips its rows with a warning; nothing defaults.

local({
  put <- function(name, val, desc) df <<- add_row(df, name, val, "auto", desc)
  csv <- function(p) { if (!file.exists(p)) { warning("numbers_gene_soma_size_control: missing ", p, " -- rows skipped"); return(NULL) }
                       utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE) }
  POS <- c("Nplp1", "Pal2", "amon", "7B2", "Rab3", "CtsB1", "Vha68-1", "Vha16-1")

  g <- csv("data/derived/single_cell/gene_dcv_size_control.csv")
  st <- if (file.exists("data/derived/single_cell/gene_dcv_size_control_stats.txt"))
          readLines("data/derived/single_cell/gene_dcv_size_control_stats.txt") else NULL
  if (!is.null(g) && !is.null(st)) {
    h <- g[g$level == "hemilineage", ]
    stopifnot(all(POS %in% h$readout), all(h$n_units == 32))
    v <- function(r, col) { x <- h[[col]][h$readout == r]; stopifnot(length(x) == 1, is.finite(x)); x }
    # covariate structure, from the hemilineage block of the stats file
    cv <- grep("^  covariates:", st, value = TRUE)[1]
    num <- function(pat) as.numeric(sub(".*= *", "", regmatches(cv, regexpr(pat, cv))))
    pd <- sapply(POS, v, col = "rho_vol_depth")
    put("gsz_partial_min", sprintf("%.2f", min(pd)),
        "Smallest partial Spearman rho, across 32 nerve-cord hemilineages, between transcript expression (Cachero et al. 2026) and median BANC somatic DCV density, controlling for median soma volume and median UMI per cell, among 8 genes (Nplp1, Pal2, amon, 7B2, Rab3, CtsB1, Vha68-1, Vha16-1). Results; Methods.")
    put("gsz_partial_max", sprintf("%.2f", max(pd)),
        "Largest partial Spearman rho, across 32 nerve-cord hemilineages, between transcript expression (Cachero et al. 2026) and median BANC somatic DCV density, controlling for median soma volume and median UMI per cell, among 8 genes (Nplp1, Pal2, amon, 7B2, Rab3, CtsB1, Vha68-1, Vha16-1). Results; Methods.")
  }

  s <- csv("data/derived/single_cell/gene_dcv_size_control_sets.csv")
  if (!is.null(s)) {
    r <- s[s$level == "hemilineage" & s$set == "all eight named positives" & s$statistic == "rho_vol_depth", ]
    stopifnot(nrow(r) == 1)
  }
})
