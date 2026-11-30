########################################################################
#### Per-unit DCV targets on the FINER key (hemilineage x neuromere)
########################################################################
# Connectome side of the hemilineage gene scan at hemilineage x neuromere resolution (more units
# than hemilineage alone, so more power after BH). Per BANC nerve-cord unit:
# neuron count, fraction of neurons above the BANC threshold, and median soma DCV count.
#
# Abdominal segments A1-A10 are folded into one `A` to match Cachero's soma_neuromere (A, T1-T3),
# so abdominal units are coarser than thoracic ones.
#
#   Rscript R/analysis/unit_dcv_targets_fine.R
# Writes: data/derived/single_cell/unit_dcv_targets_fine.csv
suppressMessages({ library(dplyr) })
source("R/startup/load_light.R")
source("R/startup/load_meta.R")

OUT <- "data/derived/single_cell/unit_dcv_targets_fine.csv"
MIN_N <- 10
.rc <- dcv_rich_cut("banc"); thr <- .rc$cut   # cut on soma NP-DCV density

d <- banc.dcv.all %>%
  dplyr::filter(banc_region %in% "ventral_nerve_cord",
                !is.na(hemilineage), hemilineage != "",
                !is.na(neuromere), neuromere != "",
                !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0) %>%
  dplyr::mutate(nmr = ifelse(grepl("^A", .data$neuromere), "A", .data$neuromere),
                unit = paste(.data$hemilineage, .data$nmr, sep = "|"))

out <- d %>%
  dplyr::group_by(unit, hemilineage, nmr) %>%
  dplyr::summarise(n = dplyr::n(),
                   frac_rich = mean(.data[[.rc$col]] > thr, na.rm = TRUE),
                   med_dcv_count = stats::median(.data$banc_soma_dcv_count, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::filter(n >= MIN_N) %>%
  dplyr::arrange(dplyr::desc(n))

readr::write_csv(out, OUT)
message("wrote ", OUT, " (", nrow(out), " units, >= ", MIN_N, " neurons each)")
message(sprintf("  DCV-rich fraction %.1f%%-%.1f%%; median count %.0f-%.0f; neurons %d-%d",
                100 * min(out$frac_rich), 100 * max(out$frac_rich),
                min(out$med_dcv_count), max(out$med_dcv_count), min(out$n), max(out$n)))
message("  neuromeres: ", paste(sort(unique(out$nmr)), collapse = ", "))
