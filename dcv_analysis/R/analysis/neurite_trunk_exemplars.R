########################################################################
#### neurite_trunk_exemplars.R -- panel-d exemplar candidates, chosen by  ####
#### declared rules, and their per-DCV / per-piece trunk tables        ####
########################################################################
#
# RULES (cohort neurons only; ties broken by lower root id)
#   ipc       m_NSC_DILP: trunk NP-DCV count nearest the type median.
#   lln       lLN1_bc with p_periodic_pptrend < 0.05: trunk NP-DCV count nearest the median of those neurons.
#   speckled  not clumped (BH q_clump >= 0.05, trunk_waves_calls) and trunk >= 100 um: trunk NP-DCV count nearest the
#             cohort median.
#   packets   typical packet neuron: clumped, >= 3 packets, p_regular >= 0.05, p_periodic_pptrend >= 0.05, trunk >= 100 um;
#             nearest the cohort medians of (log10 density, share_in_packets, log10 g0), each scaled by its cohort SD.
#
#   Rscript R/analysis/neurite_trunk_exemplars.R <ds> <dir> <outdir>
#     dir: trunk_neurons/_waves/_waves_calls_<ds>.csv and trunk_dcv/_cable_<ds>.parquet (O2: $DCV_SSL_DATA1/f3r_trunk/<ds>)
# Writes <outdir>/trunk_exemplars_<ds>.csv, trunk_dcv_<ds>_exemplars.parquet, trunk_cable_<ds>_exemplars.parquet and
# <outdir>/exemplar_ids.txt (comma list, for the spectra run of neurite_trunk_waves.R).

args <- commandArgs(TRUE)
ds <- args[1]; DIR <- args[2]; OUTD <- args[3]
suppressPackageStartupMessages({ library(data.table); library(arrow) })
rd <- function(f) fread(file.path(DIR, f), colClasses = c(id = "character"))
W <- rd(sprintf("trunk_waves_%s.csv", ds)); K <- rd(sprintf("trunk_waves_calls_%s.csv", ds))
W <- merge(W, K[, .(id, clumped, q_clump)], by = "id")
nearest <- function(g, v, target) { g <- copy(g); g[, d := abs(get(v) - target)]; g[order(d, id)][1] }
pick <- list()
g <- W[cell_type == "m_NSC_DILP"]; if (nrow(g)) pick$ipc <- nearest(g, "n", stats::median(g$n))
g <- W[cell_type == "lLN1_bc" & p_periodic_pptrend < 0.05]; if (nrow(g)) pick$lln <- nearest(g, "n", stats::median(g$n))
g <- W[clumped == FALSE & L >= 100]; if (nrow(g)) pick$speckled <- nearest(g, "n", stats::median(W$n))
g <- W[clumped == TRUE & n_packets >= 3 & p_regular >= 0.05 & p_periodic_pptrend >= 0.05 & L >= 100]
if (nrow(g)) {
  V <- W[, .(ld = log10(density), sp = share_in_packets, lg = log10(g0))]
  mu <- sapply(V, stats::median); sdv <- sapply(V, stats::sd)
  g[, d := ((log10(density) - mu[["ld"]]) / sdv[["ld"]])^2 + ((share_in_packets - mu[["sp"]]) / sdv[["sp"]])^2 +
          ((log10(g0) - mu[["lg"]]) / sdv[["lg"]])^2]
  pick$packets <- g[order(d, id)][1]
}
for (r in c("ipc", "lln", "speckled", "packets")) if (is.null(pick[[r]])) warning("neurite_trunk_exemplars: no neuron for rule ", r, " -- SKIPPED", call. = FALSE)
E <- rbindlist(lapply(names(pick), function(r) pick[[r]][, .(role = r, id, cell_type, super_class, side, n, L, density, g0,
  n_packets, share_in_packets, spacing_cv, spacing_cv_null, wavelength_um, wavelength_pptrend_um, p_periodic,
  p_periodic_pptrend, p_regular, clumped)]), fill = TRUE)
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
fwrite(E, file.path(OUTD, sprintf("trunk_exemplars_%s.csv", ds)))
writeLines(paste(E$id, collapse = ","), file.path(OUTD, "exemplar_ids.txt"))
for (k in c("dcv", "cable")) {
  t <- arrow::open_dataset(file.path(DIR, sprintf("trunk_%s_%s.parquet", k, ds))) |> dplyr::filter(id %in% E$id) |> dplyr::collect()
  arrow::write_parquet(t, file.path(OUTD, sprintf("trunk_%s_%s_exemplars.parquet", k, ds)))
  message(sprintf("%s: %d rows for %d neurons", k, nrow(t), length(unique(t$id))))
}
print(E)
