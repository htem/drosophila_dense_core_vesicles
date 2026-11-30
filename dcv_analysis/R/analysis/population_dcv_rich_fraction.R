########################################################################
#### Per-population DCV-rich FRACTION: the calibration target for the expression rule ####
########################################################################
# A per-cell expression rule is calibrated so the proportion of cells it calls matches the
# connectome's DCV-rich fraction, in all three regions (ASB, 2026-09-08). This writes the target:
# per population (BANC cord hemilineage, brain hemilineage, optic cell type), the fraction of
# neurons with soma NP-DCV density > the dataset's threshold (read from peptidergic_threshold.rds).
# FAFB optic is written too, labelled as a comparison only.
#
# Ambiguous Clowney <-> BANC hemilineage mappings are pooled on both sides to the coarser common
# unit (ASB, 2026-09-08), so no cell is assigned to a hemilineage it might not be in.
#
# Second part: one DCV-rich rate per region and dataset (see below).
#   Rscript R/analysis/population_dcv_rich_fraction.R
# Writes: data/derived/single_cell/population_dcv_rich_fraction.csv, data/derived/single_cell/dcv_rich_region_rates.csv
suppressMessages({ library(dplyr) })
source("R/startup/load_light.R")
source("R/startup/load_meta.R")

OUT <- "data/derived/single_cell/population_dcv_rich_fraction.csv"
MIN_N <- 5

thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
message("thresholds: FAFB ", signif(thr$threshold, 4), "  BANC ", signif(thr$banc_threshold, 4))
# The cuts are on soma NP-DCV density: `frac_rich` compares THAT column, med_dcv_* stay all-DCV.
BNP <- dcv_rich_density_col("banc", thr); FNP <- dcv_rich_density_col("fafb", thr)
stopifnot(BNP %in% names(banc.dcv.all), FNP %in% names(fafb.meta))

# Clowney -> BANC brain hemilineage. Only the pooling decisions live here; exact-name matches
# need no entry. A vector of length > 1 means "pool these BANC hemilineages together".
BRAIN_POOL <- list(
  ALad1B         = "ALad1",
  ALv1A          = "ALv1",
  PSa1_PCD       = "PSa1",
  SLPpm3B        = "SLPpm3",
  SMPad1A        = "SMPad1",
  SMPad2_PCD     = "SMPad2",
  ALl1A          = c("ALl1_dorsal", "ALl1_ventral"),
  `ALl1B-PNs`    = c("ALl1_dorsal", "ALl1_ventral"),
  `ALl1B-nonPNs` = c("ALl1_dorsal", "ALl1_ventral"),
  CREa1A         = c("CREa1_dorsal", "CREa1_ventral"),
  CREa1B         = c("CREa1_dorsal", "CREa1_ventral"),
  `SMPp&v1A`     = c("SMPp&v1_posterior", "SMPp&v1_ventral"))

rows <- list()

# ---- CORD: BANC nerve-cord hemilineages -------------------------------------------------
cord <- banc.dcv.all %>%
  dplyr::filter(banc_region %in% "ventral_nerve_cord",
                !is.na(hemilineage), hemilineage != "",
                !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0) %>%
  dplyr::group_by(population = hemilineage) %>%
  dplyr::summarise(n = dplyr::n(),
                   frac_rich = mean(.data[[BNP]] > thr$banc_threshold, na.rm = TRUE),
                   med_dcv_count = stats::median(banc_soma_dcv_count, na.rm = TRUE),
                   med_dcv_density = stats::median(banc_soma_dcv_density, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::filter(n >= MIN_N) %>%
  dplyr::mutate(region = "nerve cord", key = "hemilineage", dataset = "BANC")
rows$cord <- cord
message("cord: ", nrow(cord), " hemilineages (n >= ", MIN_N, ")")

# ---- BRAIN: BANC cerebral hemilineages, pooled to the Clowney vocabulary ----------------
brain_raw <- banc.dcv.all %>%
  dplyr::filter(!banc_region %in% "ventral_nerve_cord",
                !is.na(hemilineage), hemilineage != "",
                !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0)

# expand the pooling map to BANC -> unit, leaving unlisted hemilineages as themselves
pool_tbl <- dplyr::bind_rows(lapply(names(BRAIN_POOL), function(cl)
  tibble::tibble(unit = cl, banc_hemilineage = BRAIN_POOL[[cl]])))
# a BANC hemilineage feeding two Clowney units (ALl1_dorsal serves ALl1A and ALl1B-*) is a
# genuine many-to-many; collapse those Clowney names into ONE pooled unit so no BANC neuron is
# counted twice in the same region.
grp <- pool_tbl %>%
  dplyr::group_by(banc_hemilineage) %>%
  dplyr::mutate(sig = paste(sort(unique(unit)), collapse = "+")) %>%
  dplyr::ungroup() %>%
  dplyr::group_by(sig) %>%
  dplyr::mutate(unit_pooled = paste(sort(unique(banc_hemilineage)), collapse = "+")) %>%
  dplyr::ungroup()
map_bh <- grp %>% dplyr::distinct(banc_hemilineage, unit_pooled)

brain <- brain_raw %>%
  dplyr::left_join(map_bh, by = c("hemilineage" = "banc_hemilineage")) %>%
  dplyr::mutate(population = dplyr::coalesce(unit_pooled, hemilineage)) %>%
  dplyr::group_by(population) %>%
  dplyr::summarise(n = dplyr::n(),
                   frac_rich = mean(.data[[BNP]] > thr$banc_threshold, na.rm = TRUE),
                   med_dcv_count = stats::median(banc_soma_dcv_count, na.rm = TRUE),
                   med_dcv_density = stats::median(banc_soma_dcv_density, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::filter(n >= MIN_N) %>%
  dplyr::mutate(region = "central brain", key = "hemilineage", dataset = "BANC")
rows$brain <- brain
message("brain: ", nrow(brain), " hemilineage units after pooling (",
        dplyr::n_distinct(map_bh$unit_pooled), " of them pooled from an ambiguous mapping)")

# ---- OPTIC: BANC optic cell types -------------------------------------------------------
# BANC for all three regions, so one connectome and one threshold (ASB, 2026-09-09).
# Population key: `fafb_cell_type`, else BANC's own `cell_type` (which reaches more optic types).
banc_optic <- banc.dcv.all %>%
  dplyr::filter(banc_region %in% "optic_lobe",
                !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0) %>%
  dplyr::mutate(population = dplyr::coalesce(
    dplyr::na_if(as.character(.data$fafb_cell_type), ""),
    dplyr::na_if(as.character(.data$cell_type), ""))) %>%
  dplyr::filter(!is.na(.data$population)) %>%
  dplyr::group_by(population) %>%
  dplyr::summarise(n = dplyr::n(),
                   frac_rich = mean(.data[[BNP]] > thr$banc_threshold, na.rm = TRUE),
                   med_dcv_count = stats::median(banc_soma_dcv_count, na.rm = TRUE),
                   med_dcv_density = stats::median(banc_soma_dcv_density, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::filter(n >= MIN_N) %>%
  dplyr::mutate(region = "optic lobe", key = "cell type", dataset = "BANC")
rows$optic <- banc_optic
message("optic (BANC): ", nrow(banc_optic), " cell types (n >= ", MIN_N, "), pooled DCV-rich ",
        sprintf("%.1f%%", 100 * stats::weighted.mean(banc_optic$frac_rich, banc_optic$n)))

# ---- OPTIC, FAFB: KEPT AS A LABELLED COMPARISON, not as the target ------------------------
# Kept under its own region label for comparison; consumers filter on region and get BANC.
optic_fafb <- fafb.meta %>%
  dplyr::filter(super_class %in% c("optic_lobe_intrinsic", "visual_projection"),
                !is.na(cell_type), cell_type != "",
                !is.na(soma_dcv_density), soma_dcv_density > 0) %>%
  dplyr::group_by(population = cell_type) %>%
  dplyr::summarise(n = dplyr::n(),
                   frac_rich = mean(.data[[FNP]] > thr$threshold, na.rm = TRUE),
                   med_dcv_count = stats::median(soma_dcv_count, na.rm = TRUE),
                   med_dcv_density = stats::median(soma_dcv_density, na.rm = TRUE),
                   .groups = "drop") %>%
  dplyr::filter(n >= MIN_N) %>%
  dplyr::mutate(region = "optic lobe (FAFB, comparison)", key = "cell type",
                dataset = "FAFB")
rows$optic_fafb <- optic_fafb
message("optic (FAFB, comparison only): ", nrow(optic_fafb), " cell types, pooled DCV-rich ",
        sprintf("%.1f%%", 100 * stats::weighted.mean(optic_fafb$frac_rich, optic_fafb$n)))

out <- dplyr::bind_rows(rows) %>%
  dplyr::select(region, dataset, key, population, n, frac_rich, med_dcv_count,
                med_dcv_density) %>%
  dplyr::arrange(region, dplyr::desc(frac_rich))
readr::write_csv(out, OUT)
message("wrote ", OUT, " (", nrow(out), " populations)")
for (r in unique(out$region)) {
  s <- out[out$region == r, ]
  message(sprintf("  %-14s %3d populations, DCV-rich fraction %.1f%%-%.1f%% (pooled %.1f%%)",
                  r, nrow(s), 100 * min(s$frac_rich), 100 * max(s$frac_rich),
                  100 * stats::weighted.mean(s$frac_rich, s$n)))
}

########################################################################
#### ONE DCV-RICH RATE PER REGION -- the panel's bar and the rho's base ####
########################################################################
# One rate per region so the panel's bar and the correlation beneath it use the same measurement
# (ASB, 2026-09-21): the PER-NEURON rate, i.e. the share of scored neurons in the region whose soma
# DCV density exceeds the dataset threshold. Per neuron rather than the cell-type-median census
# rule because the calibration target above is per neuron, and in the optic lobe a population IS a
# cell type, so a type-level call would collapse to 0/1. The census rate is written beside it
# (`frac_rich_celltype_median`) for audit. FAFB has no nerve cord: that row is absent, not zero.
OUT_REG <- "data/derived/single_cell/dcv_rich_region_rates.csv"
source("R/process/peptidergic_classes.R")

# Per-neuron DCV-rich rate per region for one dataset.
.region_rate <- function(dat, region_col, dens_col, thr_v, dataset) {
  rg <- as.character(dat[[region_col]])
  de <- dat[[dens_col]]
  ok <- !is.na(rg) & rg != "" & !is.na(de) & de > 0
  rg <- rg[ok]; de <- de[ok]
  do.call(rbind, lapply(c("optic_lobe", "central_brain", "ventral_nerve_cord"), function(k) {
    i <- rg == k
    if (!any(i)) return(NULL)
    data.frame(region = k, dataset = dataset, n_neurons = sum(i),
               frac_rich = mean(de[i] > thr_v), threshold = thr_v,
               stringsAsFactors = FALSE)
  }))
}

reg_rates <- dplyr::bind_rows(
  .region_rate(banc.dcv.all, "banc_region", BNP,
               thr$banc_threshold, "BANC"),
  .region_rate(fafb.meta, "region", FNP, thr$threshold, "FAFB"))

# The census rule, for audit only. Its denominator (annotated neurons) is a different set from the
# scored-soma one, neither nested in the other.
.census <- dplyr::bind_rows(
  pep_region_rates(banc.dcv, "banc") %>% dplyr::mutate(dataset = "BANC"),
  pep_region_rates(fafb.meta, "fafb") %>% dplyr::mutate(dataset = "FAFB")) %>%
  dplyr::transmute(region, dataset, n_annotated = n, frac_rich_celltype_median = frac)

reg_rates <- reg_rates %>%
  dplyr::left_join(.census, by = c("region", "dataset")) %>%
  dplyr::mutate(definition = "per-neuron soma DCV density > dataset threshold") %>%
  dplyr::arrange(dataset, region)
readr::write_csv(reg_rates, OUT_REG)
message("wrote ", OUT_REG, " (", nrow(reg_rates), " rows)")
for (i in seq_len(nrow(reg_rates))) with(reg_rates[i, ], message(sprintf(
  "  %-5s %-18s per-neuron %5.2f%% (n = %6d)   census rule %5.2f%% (n = %6d)",
  dataset, region, 100 * frac_rich, n_neurons,
  100 * frac_rich_celltype_median, n_annotated)))
