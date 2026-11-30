#!/usr/bin/env Rscript
########################################################################
#### DCV-free reference for the antennal-lobe density panel          ####
########################################################################
# 2026-10-25 review of Figure S15 (data/derived/al_s15_review.md, item a). The whole-cell detector finds
# at least one neuropeptidergic DCV in EVERY neuron of both connectomes, so "every AL neuron carries
# DCVs" describes the detector, not the biology. The reference that IS informative is the whole-cell
# density of neurons whose SOMATA a reviewer judged DCV-free (the paper's manual soma review,
# data/ground_truth/dcv_detection_manual_review/DCV_assessment_SC_{fafb,banc}.csv; Methods' *_nodcv_review_* rows).
# Their arbours may still hold some DCVs, so the reference is an upper bound on the detector floor.
# Same measure as al_dcv_questions.R: NP whole-cell detections per micrometre of cable, one rule in both datasets, from
# data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz (final call).
# Also: the share of ALL neurons (and of Kenyon cells, optic lobe intrinsic neurons) with >= 1 detection.
#   Rscript R/analysis/al_dcv_reference.R
# Writes data/derived/al/al_dcv_free_reference.csv (one row per reviewed DCV-free neuron) and
#        data/derived/al/al_dcv_any_detection.csv (dataset x group: n, share with >= 1 detection, median density).
suppressMessages({ library(dplyr); library(arrow) })
source("R/startup/load_light.R")
OUT_DIR <- "data/derived/al"
rd <- function(f) utils::read.csv(f, colClasses = "character", check.names = FALSE)   # ids as text; read_csv_robust's fallback ignores cols(.default = "c"), which cost 747 of 761 FAFB ids to precision

np_tab <- read_csv_robust("data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz", col_types = readr::cols(id = "c"))
fm <- fafb.meta %>% dplyr::transmute(id = as.character(root_783), cell_class, super_class) %>%
  dplyr::inner_join(np_tab %>% dplyr::filter(dataset == "FAFB") %>% dplyr::transmute(id, n_dcv = n_np, cable_um), by = "id") %>%
  dplyr::mutate(density = n_dcv / cable_um)
rv <- rd("data/ground_truth/dcv_detection_manual_review/DCV_assessment_SC_fafb.csv")
f_ref <- fm %>% dplyr::filter(id %in% rv$root_783[rv$No == "1"]) %>% dplyr::mutate(dataset = "FAFB")

bx <- np_tab %>% dplyr::filter(dataset == "BANC") %>% dplyr::transmute(id, n_dcv = n_np, cable_um) %>%
  dplyr::left_join(banc.meta.all %>% dplyr::transmute(id = as.character(root_id), nucleus_id = as.character(nucleus_id),
                                                      cell_class, super_class), by = "id") %>%
  dplyr::mutate(density = n_dcv / cable_um)
rvb <- rd("data/ground_truth/dcv_detection_manual_review/DCV_assessment_SC_banc.csv")
b_ref <- bx %>% dplyr::filter(nucleus_id %in% rvb$nucleus_id[rvb$No == "1"]) %>% dplyr::mutate(dataset = "BANC")

ref <- dplyr::bind_rows(f_ref %>% dplyr::select(dataset, id, cell_class, n_dcv, cable_um, density),
                        b_ref %>% dplyr::select(dataset, id, cell_class, n_dcv, cable_um, density))
readr::write_csv(ref, file.path(OUT_DIR, "al_dcv_free_reference.csv"))

grp <- function(x, ds) dplyr::bind_rows(
  x %>% dplyr::mutate(group = "all neurons"),
  x %>% dplyr::filter(cell_class %in% "kenyon_cell") %>% dplyr::mutate(group = "Kenyon cells"),
  x %>% dplyr::filter(super_class %in% "optic_lobe_intrinsic") %>% dplyr::mutate(group = "optic lobe intrinsic")) %>%
  dplyr::group_by(group) %>% dplyr::summarise(n = dplyr::n(), share_any = mean(n_dcv > 0), median_density = stats::median(density),
                                              .groups = "drop") %>% dplyr::mutate(dataset = ds, .before = 1)
any_det <- dplyr::bind_rows(grp(fm, "FAFB"), grp(bx, "BANC"),
  ref %>% dplyr::group_by(dataset) %>% dplyr::summarise(group = "soma judged DCV-free", n = dplyr::n(), share_any = mean(n_dcv > 0),
                                                        median_density = stats::median(density), .groups = "drop"))
readr::write_csv(any_det, file.path(OUT_DIR, "al_dcv_any_detection.csv"))
message(paste(capture.output(print(any_det)), collapse = "\n"))
