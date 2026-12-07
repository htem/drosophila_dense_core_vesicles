#!/usr/bin/env Rscript
########################################################################
#### Antennal lobe PNs: where they sit in the DCV distribution       ####
########################################################################
# Percentile placement of antennal lobe PNs, which are not DCV-rich.
# Two measures, each against EVERY neuron of the dataset that has that measure, percentile = 100 x ecdf:
#   soma      soma NP-DCV density (soma DCV density x the neuron's triage NP share; loader column thr$density_col_<ds>,
#             the measure the DCV-rich rule cuts (type median; data/thresholds/peptidergic_threshold.rds: BANC
#             banc_threshold = plateau-start reference cut, FAFB threshold = kappa-matched).
#   cell      whole-cell DCVs per um of cable, detections outside the metric classes enriched in DCV-poor neurons (the
#             Figure 3 set; data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz, the S14a / f3c measure,
#             R/analysis/al_class_dcv_percentile.R).
# Neuron level: the class median of its neurons' percentiles (zeros kept for cell; the soma-rule
# reference keeps every scored neuron, as the bank does). Type level: each CELL type's median soma density (the rule;
# connectivity types pooled, as f3c) placed among all types' medians; DCV-rich = median > cut.
# Classes: as al_class_dcv_percentile.R (.g5): receptor (RN), uniglomerular PN (uPN), multiglomerular PN (mPN),
# local (LN), centrifugal (CN), from meta cell_class / cell_sub_class.
#
#   /Library/Frameworks/R.framework/Resources/bin/Rscript R/analysis/al_pn_np_percentile.R
# Writes data/derived/al/al_pn_np_class_percentiles.csv (dataset x class x measure)
#        data/derived/al/al_pn_np_types.csv (dataset x antennal lobe PN/LN/CN cell type: medians, percentiles, hemilineage)
suppressMessages({ library(dplyr); library(readr) })
source("R/startup/load_light.R")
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
.modal <- function(x) { x <- x[!is.na(x) & x != ""]; if (!length(x)) NA_character_ else names(sort(table(x), decreasing = TRUE))[1] }
thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
np_tab <- read_csv_robust("data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz", col_types = readr::cols(id = "c"))

cls_rows <- list(); type_rows <- list()
for (ds in c("FAFB", "BANC")) {
  meta <- if (ds == "FAFB") fafb.meta %>% transmute(root_id = as.character(root_783), cell_type, cell_class, cell_sub_class, hemilineage)
          else banc.meta.all %>% transmute(root_id = as.character(root_id), cell_type, cell_class, cell_sub_class, hemilineage)
  meta <- meta %>% distinct(root_id, .keep_all = TRUE) %>% mutate(g5 = .g5(cell_class, cell_sub_class))
  # The rule's measure is soma NP-DCV density: the loader column thr$density_col_<ds>, every scored neuron
  # (fafb.meta / banc.dcv.all). Below, `soma_dcv_density` in `bank` holds that NP-DCV density.
  rc <- dcv_rich_cut(tolower(ds), thr); cut <- rc$cut
  bank <- (if (ds == "FAFB") fafb.meta %>% transmute(root_id = as.character(root_783), cell_type, soma_dcv_density = .data[[rc$col]])
           else banc.dcv.all %>% transmute(root_id = as.character(banc_root_id), cell_type, soma_dcv_density = .data[[rc$col]])) %>%
    filter(!is.na(root_id), root_id != "") %>% distinct(root_id, .keep_all = TRUE)
  soma <- bank %>% filter(!is.na(soma_dcv_density)) %>% transmute(root_id, bank_type = cell_type, soma = soma_dcv_density)
  cel <- np_tab %>% filter(dataset == ds, cable_um > 0) %>% transmute(root_id = id, cell = n_np / cable_um)
  M <- list(soma = soma %>% select(root_id, v = soma), cell = cel %>% rename(v = cell))
  pct <- list()
  for (k in names(M)) {
    x <- M[[k]]; e <- stats::ecdf(x$v); x$pct <- 100 * e(x$v)
    j <- inner_join(x, meta, by = "root_id")
    miss <- 1 - nrow(j) / nrow(x)
    if (miss > 0.5) warning(ds, " ", k, ": ", round(100 * miss), "% of neurons miss meta", call. = FALSE)
    pct[[k]] <- j
    cls_rows[[paste(ds, k)]] <- bind_rows(lapply(G5, function(g) {
      a <- j[j$g5 %in% g, ]
      data.frame(dataset = ds, class = g, measure = k, n_ref = nrow(x), n_neurons = nrow(a),
                 median_pct = if (nrow(a)) median(a$pct) else NA, q25_pct = if (nrow(a)) unname(quantile(a$pct, .25)) else NA,
                 q75_pct = if (nrow(a)) unname(quantile(a$pct, .75)) else NA,
                 median_value = if (nrow(a)) median(a$v) else NA, ref_median_value = median(x$v),
                 share_zero = if (nrow(a)) mean(a$v == 0) else NA)
    }))
  }
  # ---- type level, the rule: pooled CELL types over the whole bank ----
  bt <- bank %>% filter(!is.na(soma_dcv_density), soma_dcv_density > 0, !is.na(cell_type), cell_type != "") %>%
    mutate(cell_type = .pool(cell_type)) %>% group_by(cell_type) %>%
    summarise(soma_med = median(soma_dcv_density), n_soma = n(), .groups = "drop") %>%
    mutate(dcv_rich = soma_med > cut, type_pct = 100 * stats::ecdf(soma_med)(soma_med))
  al_types <- meta %>% filter(!is.na(g5), !is.na(cell_type), cell_type != "") %>% mutate(cell_type = .pool(cell_type)) %>%
    group_by(cell_type) %>% summarise(g5 = .modal(g5), hemilineage = .modal(hemilineage), n_neurons = n(), .groups = "drop")
  tmed <- function(k) pct[[k]] %>% filter(!is.na(cell_type)) %>% mutate(cell_type = .pool(cell_type)) %>% group_by(cell_type) %>%
    summarise(med = median(v), medpct = median(pct), .groups = "drop") %>% setNames(c("cell_type", paste0(k, "_med"), paste0(k, "_neuron_pct")))
  ty <- al_types %>% left_join(bt, by = "cell_type")
  ty <- ty %>% left_join(tmed("cell"), by = "cell_type") %>% mutate(dataset = ds, cut = cut, soma_med_over_cut = soma_med / cut)
  type_rows[[ds]] <- ty
  for (g in G5) {
    t <- ty[ty$g5 %in% g, ]
    cls_rows[[paste(ds, "type", g)]] <- data.frame(dataset = ds, class = g, measure = "soma_type_median", n_ref = nrow(bt),
      n_neurons = nrow(t), median_pct = median(t$type_pct, na.rm = TRUE), q25_pct = unname(quantile(t$type_pct, .25, na.rm = TRUE)),
      q75_pct = unname(quantile(t$type_pct, .75, na.rm = TRUE)), median_value = median(t$soma_med, na.rm = TRUE),
      ref_median_value = median(bt$soma_med), share_zero = NA,
      n_types = nrow(t), n_types_scored = sum(!is.na(t$soma_med)), n_types_rich = sum(t$dcv_rich %in% TRUE),
      rich_types = paste(sort(t$cell_type[t$dcv_rich %in% TRUE]), collapse = "; "),
      max_over_cut = suppressWarnings(max(t$soma_med_over_cut, na.rm = TRUE)), median_over_cut = median(t$soma_med_over_cut, na.rm = TRUE),
      cut = cut, ref_rich_pct = 100 * mean(bt$dcv_rich))
  }
}
out <- bind_rows(cls_rows)
write_csv(out, file.path(OUT_DIR, "al_pn_np_class_percentiles.csv"))
write_csv(bind_rows(type_rows), file.path(OUT_DIR, "al_pn_np_types.csv"))
print(as.data.frame(out %>% select(dataset, class, measure, n_ref, n_neurons, median_pct, q25_pct, q75_pct, n_types, n_types_rich, median_over_cut, max_over_cut)), digits = 3)
