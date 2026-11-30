# --- Numbers for the 2026-10-19 text: sensitivity of Figure 6 to the largest eigenvalue and the gain step.
# Sourced by R/text/numbers.R (local = TRUE; appends rows to `df`). Read from the tables the S22 i-k panels draw
# (data/derived/influence/neuromod_sensitivity_{summary,claims}.csv; regenerate with Rscript R/figures/build_figure6_sensitivity.R (removed in 536d2ba12e)).
# A missing table skips its rows with a warning; nothing defaults.

local({
  put <- function(name, val, desc) df <<- add_row(df, name, val, "auto", desc)
  csv <- function(p) { if (!file.exists(p)) { warning("numbers_influence_sensitivity: missing ", p, " -- rows skipped"); return(NULL) }
                       utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE) }
  PIN_MAIN <- 0.851677; GAIN_MAIN <- 1.3416
  at <- function(x, p, g) abs(x$pin - p) < 1e-6 & abs(x$gain - g) < 1e-3
  s <- csv("data/derived/influence/neuromod_sensitivity_summary.csv")
  if (!is.null(s)) {
    v <- function(arm, met) s[s$arm == arm & s$metric == met, ]
    one <- function(arm, met, p, g) { x <- v(arm, met); x <- x$value[at(x, p, g)]; stopifnot(length(x) == 1); x }
    nonmain <- function(x) x[!at(x, PIN_MAIN, GAIN_MAIN) & is.finite(x$value), ]
    x <- v("screen", "best_alln_rank")
    x <- v("screen", "alln_in_top10")
    al <- rbind(v("al_mip", "spearman_vs_main|lowered|lateral horn"), v("al_mip", "spearman_vs_main|raised|lateral horn"))
    al <- nonmain(al)
  }
  cl <- csv("data/derived/influence/neuromod_sensitivity_claims.csv")
  if (!is.null(cl)) {
    b <- cl[cl$arm == "banc", ]; b$keep <- b$same_sign %in% TRUE | is.na(b$value)
    per <- tapply(b$keep, b$claim, all)
    a <- cl[cl$arm == "al_mip", ]
    f <- function(lab) { x <- a[a$claim == lab, ]; sprintf("%d of %d", sum(x$same_sign %in% TRUE), sum(!is.na(x$value))) }
  }
})
