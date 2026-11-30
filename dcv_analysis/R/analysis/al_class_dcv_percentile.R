#!/usr/bin/env Rscript
########################################################################
#### Antennal lobe classes: DCV percentile and DCV-rich cell types   ####
########################################################################
# ASB 2026-11-02 (review of Wei-Chung Lee's figure 3 mockup): "Perhaps give the median DCV percentile of the classes,
# and say how many are DCV rich?" -- to replace the sentence that every antennal lobe cell type has DCVs.
#
# PERCENTILE: WHOLE-CELL, not soma, because that is what S14(a) (cell_dcv_al_density_by_class_combined; S15 before the 2026-11-02 renumber) plots and the
#   only measure every class has -- receptor neurons have no soma in either volume (flow afferent, NA-out). The
#   measure is S14(a)'s: whole-cell NP-DCVs per micrometre of cable, one rule in both datasets, from
#   data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz (O2 script np_count_cable_per_neuron.py, final call), and the reference is
#   EVERY neuron of the dataset with a cable length (zero detections kept). Percentile = 100 x the share of all
#   neurons with density <= the neuron's (ecdf). Per class: the median of its neurons' percentiles.
# DCV-RICH: the paper's call -- dcv_rich_celltypes() (panels_dcv_rich_counts.R) on SOMA NP-DCV density (loader column
#   thr$density_col_<ds>) over the whole dataset, cut at data/thresholds/peptidergic_threshold.rds (BANC: banc_threshold, the reference cut; FAFB: threshold,
#   the kappa-matched cut); a type is DCV-rich iff its median soma density exceeds the cut. Applied to CELL types:
#   connectivity types (`_` + one lower-case letter) are pooled, as on S14 (a cell type is
#   the unit); the unpooled count is written beside it. A type's class is the modal class of its antennal lobe
#   neurons (receptor = ORN + HRN + TRN; projection neurons split uniglomerular / multiglomerular by cell_sub_class).
#   Receptor-neuron types have no soma score, so they are counted as "not scored", never as DCV-poor.
#
#   Rscript R/analysis/al_class_dcv_percentile.R
# Writes data/derived/al/al_class_dcv_percentile.csv (one row per dataset x class) and
#        data/derived/al/al_celltype_dcv_rich.csv (one row per dataset x antennal lobe cell type).
suppressMessages({ library(dplyr); library(arrow) })
source("R/startup/load_light.R")
source("R/figures/panels_dcv_rich_counts.R")
OUT_DIR <- "data/derived/al"
AL_CLASSES <- c(ORN = "olfactory_receptor_neuron", HRN = "hygrosensory_receptor_neuron",
                TRN = "thermosensory_receptor_neuron", PN = "antennal_lobe_projection_neuron",
                LN = "antennal_lobe_local_neuron", CN = "antennal_lobe_centrifugal_neuron")
G5 <- c("RN", "uPN", "mPN", "LN", "CN")
.g5 <- function(cc, sc) {
  k <- names(AL_CLASSES)[match(cc, AL_CLASSES)]
  ifelse(k %in% c("ORN", "HRN", "TRN"), "RN",
         ifelse(k %in% "PN", ifelse(sc %in% "uniglomerular_projection_neuron", "uPN",
                                    ifelse(sc %in% "multiglomerular_projection_neuron", "mPN", NA)), k))
}
.pool <- function(x) sub("_[a-z]$", "", x)
.modal <- function(x) names(sort(table(x), decreasing = TRUE))[1]
thr <- readRDS("data/thresholds/peptidergic_threshold.rds")

# ---- whole-cell density of every neuron, per dataset ---------------------------------------------------------
np_tab <- read_csv_robust("data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz", col_types = readr::cols(id = "c"))
fa_all <- fafb.meta %>% dplyr::transmute(id = as.character(root_783), cell_type, cell_class, cell_sub_class) %>%
  dplyr::inner_join(np_tab %>% dplyr::filter(dataset == "FAFB") %>% dplyr::transmute(id, n_dcv = n_np, cable_um), by = "id")
ba_all <- np_tab %>% dplyr::filter(dataset == "BANC") %>% dplyr::transmute(id, n_dcv = n_np, cable_um) %>%
  dplyr::left_join(banc.meta.all %>% dplyr::transmute(id = as.character(root_id), cell_type, cell_class, cell_sub_class), by = "id")
W <- list(FAFB = fa_all, BANC = ba_all)

cls_rows <- list(); type_rows <- list()
for (ds in names(W)) {
  w <- W[[ds]] %>% dplyr::mutate(density = n_dcv / cable_um)
  ecdf_fn <- stats::ecdf(w$density)
  w$pct <- 100 * ecdf_fn(w$density)
  w$g5 <- .g5(w$cell_class, w$cell_sub_class)
  al <- w %>% dplyr::filter(!is.na(g5))
  # check against the S14(a) table: same neurons, same densities
  s15 <- readr::read_csv(file.path(OUT_DIR, "al_dcv_neuron_density.csv"), show_col_types = FALSE, col_types = readr::cols(id = "c")) %>%
    dplyr::filter(dataset == ds)
  j <- dplyr::inner_join(al, s15 %>% dplyr::select(id, d15 = density), by = "id")
  message(sprintf("%s: %d neurons in the reference; %d antennal lobe neurons, %d in the S14(a) table, %d joined, max |density diff| %.3g",
                  ds, nrow(w), nrow(al), nrow(s15), nrow(j), max(abs(j$density - j$d15))))
  # soma DCV-rich call on the whole dataset, cell types pooled and unpooled
  # soma NP-DCV density from the loaders (fafb.meta / banc.dcv), the table the threshold is fitted on (
  # R/process/compute_threshold.R reads the same frames, and thr$soma_md5 records their soma exports). The 10-27 pin bank
  # (dcv_rich_bank_20261027) is the networks' population (Option A) and carries all-DCV density only, so it is no longer used here.
  rc <- dcv_rich_cut(tolower(ds), thr); col <- rc$col; cut <- rc$cut
  sd <- if (ds == "FAFB") fafb.meta else banc.dcv
  if (!col %in% names(sd)) stop(ds, ": no `", col, "` column (NP-DCV soma density) in the loader table.")
  sd <- sd %>% dplyr::filter(!grepl("^KC", cell_type))   # as compute_threshold.R
  rich_unp <- dcv_rich_celltypes(sd, col, cut, character(0))
  rich_pool <- dcv_rich_celltypes(sd %>% dplyr::mutate(cell_type = .pool(cell_type)), col, cut, character(0))
  n_fit <- sum(thr[[paste0("celltypes_", tolower(ds))]]$rich)
  if (sum(rich_unp$dcv_rich) != n_fit)
    stop(ds, ": the rule on the loader table gives ", sum(rich_unp$dcv_rich), " DCV-rich types, the threshold fit records ", n_fit)
  # antennal lobe cell types and their class (modal over the type's antennal lobe neurons, all neurons of the type in meta)
  meta_al <- (if (ds == "FAFB") fafb.meta else banc.meta.all) %>%
    dplyr::transmute(cell_type, g5 = .g5(cell_class, cell_sub_class)) %>% dplyr::filter(!is.na(g5), !is.na(cell_type), cell_type != "")
  ty <- meta_al %>% dplyr::mutate(cell_type = .pool(cell_type)) %>% dplyr::group_by(cell_type) %>%
    dplyr::summarise(g5 = .modal(g5), n_neurons = dplyr::n(), .groups = "drop") %>%
    dplyr::left_join(rich_pool %>% dplyr::select(cell_type, soma_median = med, n_soma = n, dcv_rich), by = "cell_type") %>%
    dplyr::mutate(dataset = ds, scored = !is.na(dcv_rich), dcv_rich = dplyr::coalesce(dcv_rich, FALSE))
  ty_unp <- meta_al %>% dplyr::group_by(cell_type) %>% dplyr::summarise(g5 = .modal(g5), .groups = "drop") %>%
    dplyr::left_join(rich_unp %>% dplyr::select(cell_type, dcv_rich), by = "cell_type")
  type_rows[[ds]] <- ty
  cls_rows[[ds]] <- dplyr::bind_rows(lapply(G5, function(g) {
    a <- al[al$g5 == g, ]; t <- ty[ty$g5 == g, ]; u <- ty_unp[ty_unp$g5 == g, ]
    data.frame(dataset = ds, class = g, n_neurons = nrow(a), median_pct = stats::median(a$pct),
               q25_pct = unname(stats::quantile(a$pct, 0.25)), q75_pct = unname(stats::quantile(a$pct, 0.75)),
               median_density = stats::median(a$density),
               n_types = nrow(t), n_types_scored = sum(t$scored), n_types_rich = sum(t$dcv_rich),
               rich_types = paste(sort(t$cell_type[t$dcv_rich]), collapse = "; "),
               n_types_unpooled = nrow(u), n_types_rich_unpooled = sum(u$dcv_rich %in% TRUE),
               n_ref_neurons = nrow(w), soma_cut = cut, dataset_rich_types_unpooled = sum(rich_unp$dcv_rich))
  }))
}
out <- dplyr::bind_rows(cls_rows)
readr::write_csv(out, file.path(OUT_DIR, "al_class_dcv_percentile.csv"))
readr::write_csv(dplyr::bind_rows(type_rows), file.path(OUT_DIR, "al_celltype_dcv_rich.csv"))
print(as.data.frame(out %>% dplyr::select(-rich_types)), digits = 3)
cat(paste(out$dataset, out$class, out$rich_types, sep = " | "), sep = "\n")
