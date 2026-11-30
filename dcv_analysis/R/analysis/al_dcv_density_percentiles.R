#!/usr/bin/env Rscript
########################################################################
#### Dataset-wide percentiles of whole-cell DCV density (S14a)       ####
########################################################################
# ASB 2026-11-03 on S14(a) (cell_dcv_al_density_by_class_combined): "DCV density percentiles should be shown."
# The panel draws whole-cell DCV detections per micrometre of cable for antennal lobe neurons
# (data/derived/al/al_dcv_neuron_density.csv, al_dcv_questions.R). This script writes the 1st-99th percentiles of the SAME
# measure over EVERY neuron of the dataset with a cable length (zero detections kept), so the dotted lines on the
# panel say where an antennal lobe neuron sits among all neurons.
#   Both datasets: NP-DCVs per neuron / cable, data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz (final call).
#   The script STOPS if the panel table no longer matches it.
#   Rscript R/analysis/al_dcv_density_percentiles.R
# Writes data/derived/al/al_dcv_density_percentiles.csv (dataset x percentile: density, n reference neurons).
suppressMessages({ library(dplyr); library(arrow) })
source("R/startup/load_light.R")
OUT <- "data/derived/al/al_dcv_density_percentiles.csv"
PCT_CUTS <- c(1, 5, 25, 50, 75, 95, 99)

panel_tab <- readr::read_csv("data/derived/al/al_dcv_neuron_density.csv", show_col_types = FALSE, col_types = readr::cols(id = "c"))

# every neuron with a cable length; FAFB through fafb.meta, the population al_class_dcv_percentile.R ranks against
np_tab <- read_csv_robust("data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz", col_types = readr::cols(id = "c"))
fa <- np_tab %>% dplyr::filter(dataset == "FAFB", id %in% as.character(fafb.meta$root_783)) %>% dplyr::transmute(id, cable_um, n_dcv = n_np)
ba <- np_tab %>% dplyr::filter(dataset == "BANC") %>% dplyr::transmute(id, cable_um, n_dcv = n_np)
W <- list(FAFB = fa, BANC = ba)

rows <- list()
for (ds in names(W)) {
  w <- W[[ds]] %>% dplyr::mutate(density = n_dcv / cable_um)
  # vintage guard: every antennal lobe neuron the panel draws must carry the reference's density
  p <- panel_tab %>% dplyr::filter(dataset == ds)
  j <- dplyr::inner_join(p %>% dplyr::select(id, d_panel = density), w %>% dplyr::select(id, density), by = "id")
  dmax <- max(abs(j$d_panel - j$density))
  message(sprintf("%s: %d reference neurons; %d of %d panel neurons joined; max |density diff| %.3g",
                  ds, nrow(w), nrow(j), nrow(p), dmax))
  if (nrow(j) < nrow(p) || dmax > 1e-9)
    stop(ds, ": the S14(a) table does not match the percentile reference (", nrow(p) - nrow(j), " unjoined, max diff ",
         signif(dmax, 3), "). Rebuild the two on one vintage before drawing percentile lines.")
  rows[[ds]] <- data.frame(dataset = ds, pct = PCT_CUTS, density = unname(stats::quantile(w$density, PCT_CUTS / 100)),
                           n_ref_neurons = nrow(w))
}
out <- dplyr::bind_rows(rows)
readr::write_csv(out, OUT)
print(out, digits = 3)
