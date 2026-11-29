#!/usr/bin/env Rscript
########################################################################
#### Does the aminergic soma-DCV result reproduce in FAFB as in BANC?  ####
########################################################################
# Per amine class (predicted top_nt, or verified transmitter for the pooled set): fraction of
# neurons below the DCV-rich threshold vs the dataset's non-aminergic neurons, plus a Wilcoxon p.
# Each dataset uses its OWN threshold and reference, because FAFB and BANC soma densities are on
# different scales: only the direction of each class's departure is compared across datasets.
# FlyWire predicts six transmitters, so histamine and tyramine cannot be tested in FAFB.
# Classes with < 20 neurons are omitted with a warning.
#
#   Rscript R/analysis/aminergic_soma_dcv_crossdataset.R
# Writes: data/derived/dcv_appearance/aminergic_soma_dcv_crossdataset.csv
suppressMessages({ library(dplyr); library(readr) })
source("R/startup/load_light.R")

AMINES <- c("dopamine", "serotonin", "octopamine", "tyramine", "histamine")
OUT <- "data/derived/dcv_appearance/aminergic_soma_dcv_crossdataset.csv"
th <- readRDS("data/peptidergic_threshold.rds")

# Amines named in a comma-separated `neurotransmitter_verified` string, joined with "+".
.ver <- function(x) vapply(strsplit(tolower(ifelse(is.na(x), "", x)), ","),
                           function(v) paste(intersect(trimws(v), AMINES), collapse = "+"), "")

# One row per amine class (and "ALL aminergic") for one dataset.
one <- function(d, dens, thr, label) {
  d <- d[!is.na(d[[dens]]) & d[[dens]] > 0, , drop = FALSE]
  v <- d[[dens]]
  isam <- (d$top_nt %in% AMINES) | (.ver(d$neurotransmitter_verified) != "")
  ref <- v[!isam]
  rows <- list()
  add <- function(cls, x, note = "") {
    if (length(x) < 20) {
      warning(label, "/", cls, ": ", length(x), " neurons, under the 20 floor -- ROW OMITTED ",
              "rather than written from a handful.", call. = FALSE)
      return()
    }
    rows[[cls]] <<- data.frame(
      dataset = label, amine_class = cls, n = length(x),
      median_density = median(x), frac_below_thr = mean(x < thr),
      ref_median = median(ref), ref_frac_below_thr = mean(ref < thr),
      # the sign of the departure, which is the only thing comparable across datasets
      enriched = mean(x < thr) < mean(ref < thr),
      p_wilcox = suppressWarnings(stats::wilcox.test(x, ref)$p.value),
      threshold = thr, note = note)
  }
  for (a in AMINES) add(a, v[d$top_nt %in% a])
  add("ALL aminergic", v[isam])
  dplyr::bind_rows(rows)
}

# density and cut are both soma NP-DCV density (ROADMAP §790): the threshold is fitted on that metric
.rf <- dcv_rich_cut("fafb", th); .rb <- dcv_rich_cut("banc", th)
res <- dplyr::bind_rows(
  one(fafb.meta, .rf$col, .rf$cut, "FAFB"),
  one(banc.dcv,  .rb$col, .rb$cut, "BANC"))

# Name the classes FAFB could not test, so an absent row is not read as a failed one.
absent <- setdiff(AMINES, res$amine_class[res$dataset == "FAFB"])
if (length(absent))
  message("FAFB cannot test: ", paste(absent, collapse = ", "),
          " -- FlyWire's classifier predicts six transmitters and these are not among them.")

readr::write_csv(res, OUT)
message("wrote ", OUT, " (", nrow(res), " rows)")
print(as.data.frame(res %>% dplyr::transmute(
  dataset, amine_class, n, med = signif(median_density, 3),
  pct_below = round(100 * frac_below_thr, 1),
  ref_pct_below = round(100 * ref_frac_below_thr, 1), enriched,
  p = signif(p_wilcox, 3))), row.names = FALSE)
