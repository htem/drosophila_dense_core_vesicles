#!/usr/bin/env Rscript
###########################################################################
####  Monoamines and the DCV-rich call (Methods: "Monoamines")          ####
###########################################################################
# A. Crown's comments on the 2026-11-05 draft: are the DCV-rich cell types monoaminergic rather than
# neuropeptidergic (EL is octopaminergic), and should the two be analysed apart?
# ASB 2026-11-22: "this can be a new methods section, as I do not wish to clutter the text with it.
# Neurotransmitter predictions can be confused by seeing DCVs for neuropeptides, and so over-predict
# serotonin and dopamine, etc." and "For monoamines, the main consideration is DCVs in the soma, as those
# should not be monoamines."
#
# The DCV-rich call is made on SOMA DCV density, so the questions are asked of the soma:
#  1. How many DCV-rich cell types have a literature-verified monoamine, and what share of verified
#     aminergic cell types is DCV-rich?
#  2. Does the DCV-rich share of cell types change when verified aminergic types are left out?
#  3. Are the soma detections of verified aminergic types of the neuropeptidergic (NP) kinds? Compared with
#     cell types that have protein-level neuropeptide evidence, other DCV-rich types and DCV-poor types
#     (kind table: data/derived/dcv_appearance/kind_filtered_density_<cohort>.csv.gz, O2 script kind_filtered_density.py).
#  4. Does the DCV-rich ranking survive restricting soma density to NP kinds (rank correlation; overlap of
#     the same number of top types)?
#  5. Are DCV-rich neurons over-called as aminergic by the synapse-level transmitter prediction? Among
#     neurons whose VERIFIED transmitter names no amine, the share PREDICTED aminergic, DCV-rich vs other
#     cell types, stratified by super class (Mantel-Haenszel), because one class (Kenyon cells, predicted
#     dopaminergic) otherwise dominates the comparison.
# A cell type is "verified aminergic" when more than half of its scored neurons carry an amine in
# `neurotransmitter_verified`. DCV-rich calls are the paper's: dcv_rich_types() (R/startup/theme.R), a type whose
# median soma NP-DCV density (thr$density_col_*, ROADMAP §790) over its scored neurons exceeds the dataset's threshold;
# `dens` stays the all-DCV soma density, the quantity the questions below rank. The universe is every
# non-sensory cell type with a scored neuron. Neuropeptide evidence is read from the DCV-rich census.
#
#   Rscript R/analysis/monoamine_soma_dcv.R
#   -> data/derived/monoamine_soma_dcv/monoamine_types.csv     one row per verified aminergic cell type x dataset
#      data/derived/monoamine_soma_dcv/monoamine_summary.csv   key, dataset, value, note (read by R/text/numbers_monoamines.R)
suppressMessages({ library(dplyr); library(readr) })
suppressMessages(suppressWarnings(source("R/startup/load_light.R")))

AMINES <- c("dopamine", "serotonin", "octopamine", "tyramine", "histamine")
OUTD <- "data/derived/monoamine_soma_dcv"; dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
CENSUS <- "data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv"
stopifnot(file.exists(CENSUS))
cz <- readr::read_csv(CENSUS, show_col_types = FALSE)
istrue <- function(x) toupper(as.character(x)) %in% c("TRUE", "1")
ver_amine <- function(x) vapply(strsplit(tolower(ifelse(is.na(x), "", x)), ","),
                                function(v) paste(sort(intersect(trimws(v), AMINES)), collapse = "+"), "")
has_ver <- function(x) !is.na(x) & nzchar(trimws(x))
mode1 <- function(x) { x <- x[!is.na(x) & nzchar(x)]; if (!length(x)) NA_character_ else names(sort(table(x), decreasing = TRUE))[1] }

# rich_all_dcv (Option A, ROADMAP §790 review fix): the same type call on ALL-DCV soma density with the all-DCV cut
# ($all_dcv_threshold_*). The triage network's 'ser' class (O2 script fig2_final/triage/triage_labels.py) is built from it and the
# networks are not retrained, so it must not move with the NP switch; `rich` is the paper's NP-DCV call.
THR_ALL_DCV <- local({
  t <- readRDS("data/peptidergic_threshold.rds")
  if (!is.numeric(t$all_dcv_threshold_banc) || !is.numeric(t$all_dcv_threshold_fafb) ||
      !is.finite(t$all_dcv_threshold_banc) || !is.finite(t$all_dcv_threshold_fafb))
    stop("monoamine_soma_dcv.R: data/peptidergic_threshold.rds has no all_dcv_threshold_banc/_fafb; rerun R/process/compute_threshold.R")
  t$density_col_banc <- "banc_soma_dcv_density"; t$banc_threshold <- t$all_dcv_threshold_banc
  t$density_col_fafb <- "soma_dcv_density";      t$threshold      <- t$all_dcv_threshold_fafb
  t
})

one <- function(d, id, dens, pred, cohort, key, label) {
  d$cell_type <- cell_type_from_connectivity(as.character(d$cell_type))
  # all-DCV call on the WHOLE loader table, as dcv_rich_types() calls on it (so before the filter below)
  rich_all_types <- dcv_rich_call_types(d, tolower(label), thr = THR_ALL_DCV)
  d <- d %>% dplyr::filter(is.finite(.data[[dens]]), .data[[dens]] > 0, !is.na(.data$cell_type), nzchar(.data$cell_type),
                           !grepl("glia|sensory", .data$super_class))
  k <- np_kind_table(cohort, key); names(k)[names(k) == key] <- id
  d[[id]] <- as.character(d[[id]]); d <- d %>% dplyr::left_join(k, by = id)
  d$amine <- ver_amine(d$neurotransmitter_verified); d$is_am <- nzchar(d$amine)
  d$pred_am <- tolower(d[[pred]]) %in% AMINES
  rich_types <- dcv_rich_types(tolower(label))
  prot <- cz$cell_type[!is.na(cz$known_peptides) & grepl("immuno", cz$peptide_evidence, ignore.case = TRUE)]
  ty <- d %>% dplyr::group_by(.data$cell_type) %>%
    dplyr::summarise(n = dplyr::n(), frac_am = mean(.data$is_am), amine = mode1(.data$amine),
                     super_class = mode1(.data$super_class), dens = stats::median(.data[[dens]]),
                     n_det_all = sum(.data$n_det_all, na.rm = TRUE), n_det_np = sum(.data$n_det_np, na.rm = TRUE),
                     dens_np = stats::median(.data[[dens]] * .data$np_vox_share, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(dataset = label, rich = .data$cell_type %in% rich_types,
                  rich_all_dcv = .data$cell_type %in% rich_all_types, ver_am = .data$frac_am > 0.5,
                  np_share = dplyr::if_else(.data$n_det_all > 0, .data$n_det_np / .data$n_det_all, NA_real_),
                  protein_np = .data$cell_type %in% prot) %>%
    dplyr::left_join(cz %>% dplyr::select("cell_type", "known_peptides", "peptide_evidence"), by = "cell_type")
  S <- list(); put <- function(key, value, note) S[[length(S) + 1]] <<- data.frame(key = key, dataset = label, value = value, note = note)
  # 1
  put("n_types", nrow(ty), "scored non-sensory cell types"); put("n_rich_types", sum(ty$rich), "DCV-rich cell types among them")
  put("n_veram_types", sum(ty$ver_am), "cell types with a verified monoamine (majority of scored neurons)")
  put("n_rich_veram_types", sum(ty$rich & ty$ver_am), "DCV-rich cell types with a verified monoamine")
  put("pct_rich_veram", 100 * mean(ty$ver_am[ty$rich]), "percent of DCV-rich cell types with a verified monoamine")
  put("pct_veram_rich", 100 * mean(ty$rich[ty$ver_am]), "percent of verified aminergic cell types that are DCV-rich")
  put("n_veram_rich_known_np", sum(ty$rich & ty$ver_am & !is.na(ty$known_peptides)), "DCV-rich verified aminergic types with any neuropeptide evidence in the ground truth")
  for (a in c("octopamine", "serotonin", "dopamine", "tyramine")) {
    s <- ty$ver_am & grepl(a, ty$amine)
    put(paste0("n_types_", a), sum(s), paste("verified", a, "cell types (alone or with another transmitter)"))
    put(paste0("n_rich_types_", a), sum(s & ty$rich), paste("of which DCV-rich"))
  }
  # 2
  put("pct_types_rich_all", 100 * mean(ty$rich), "percent of cell types DCV-rich, all types")
  put("pct_types_rich_no_veram", 100 * mean(ty$rich[!ty$ver_am]), "percent of cell types DCV-rich, verified aminergic types left out")
  # 3
  grp <- dplyr::case_when(ty$ver_am & ty$rich ~ "veram_rich", ty$protein_np ~ "protein_np", ty$rich ~ "other_rich", TRUE ~ "poor")
  for (g in c("veram_rich", "protein_np", "other_rich", "poor")) {
    x <- ty$np_share[grp == g & ty$n_det_all >= 20]
    put(paste0("np_share_median_", g), stats::median(x, na.rm = TRUE), sprintf("median share of soma detections of NP kinds, %d cell types with >= 20 soma detections", sum(!is.na(x))))
  }
  x <- ty$np_share[grp == "veram_rich" & ty$n_det_all >= 20]; y <- ty$np_share[grp == "protein_np" & ty$n_det_all >= 20]
  put("np_share_veram_vs_protein_p", if (length(x) > 2 && length(y) > 2) suppressWarnings(stats::wilcox.test(x, y)$p.value) else NA, "Wilcoxon, verified aminergic DCV-rich vs protein-evidence neuropeptide types")
  # 4
  ok <- !is.na(ty$dens_np)
  put("np_only_spearman", suppressWarnings(stats::cor(ty$dens[ok], ty$dens_np[ok], method = "spearman")), "Spearman, cell-type median soma density: all detections vs NP kinds only")
  nr <- sum(ty$rich[ok]); top_np <- rank(-ty$dens_np[ok], ties.method = "first") <= nr
  put("np_only_rich_overlap_pct", 100 * mean(top_np[ty$rich[ok]]), sprintf("percent of DCV-rich types among the %d types densest in NP-kind soma detections", nr))
  # 5
  # Kenyon cells are left out: they are verified cholinergic, DCV-poor and almost all predicted dopaminergic, and
  # would otherwise set the "other types" rate on their own.
  v <- d %>% dplyr::filter(has_ver(.data$neurotransmitter_verified), !.data$is_am, !grepl("^KC", .data$cell_type)) %>%
    dplyr::mutate(rich = .data$cell_type %in% rich_types)
  put("n_verified_nonamine_neurons", nrow(v), "neurons whose verified transmitter names no amine, Kenyon cells left out")
  put("pred_amine_pct_rich", 100 * mean(v$pred_am[v$rich]), sprintf("percent predicted aminergic, DCV-rich types (%d neurons)", sum(v$rich)))
  put("pred_amine_pct_other", 100 * mean(v$pred_am[!v$rich]), sprintf("percent predicted aminergic, other types (%d neurons)", sum(!v$rich)))
  keep <- v %>% dplyr::count(.data$super_class, .data$rich) %>% dplyr::count(.data$super_class) %>% dplyr::filter(.data$n == 2) %>% dplyr::pull(.data$super_class)
  vv <- v[v$super_class %in% keep, ]
  tab <- table(factor(vv$rich, c(TRUE, FALSE)), factor(vv$pred_am, c(TRUE, FALSE)), vv$super_class)
  storage.mode(tab) <- "double"
  mh <- tryCatch(stats::mantelhaen.test(tab), error = function(e) NULL)
  put("pred_amine_mh_or", if (is.null(mh)) NA else unname(mh$estimate), sprintf("Mantel-Haenszel odds ratio (DCV-rich vs other) of an aminergic prediction, stratified by super class (%d strata)", length(keep)))
  put("pred_amine_mh_p", if (is.null(mh)) NA else mh$p.value, "its P value")
  list(types = ty %>% dplyr::filter(.data$ver_am) %>% dplyr::arrange(dplyr::desc(.data$dens)), summary = dplyr::bind_rows(S))
}

b <- one(banc.dcv, "banc_id", "banc_soma_dcv_density", "neurotransmitter_predicted", "bancsoma", "nucleus_id", "BANC")
f <- one(fafb.meta, "root_783", "soma_dcv_density", "top_nt", "fafbsomav2", "root_id", "FAFB")
readr::write_csv(dplyr::bind_rows(b$types, f$types), file.path(OUTD, "monoamine_types.csv"))
readr::write_csv(dplyr::bind_rows(b$summary, f$summary), file.path(OUTD, "monoamine_summary.csv"))
print(as.data.frame(dplyr::bind_rows(b$summary, f$summary) %>% dplyr::mutate(value = signif(.data$value, 3)) %>% dplyr::select("dataset", "key", "value")), row.names = FALSE)
