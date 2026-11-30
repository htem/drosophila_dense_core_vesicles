# Supplemental Data 3: the DCV-rich cell-type census, one row per cell type, in four tiers:
#   known     carries a literature peptide annotation (with citation / evidence / confidence from
#             drosophila_neuropeptides gt_np_data.csv), whether or not it is DCV-rich
#   high      no literature peptide, DCV-rich in BOTH connectomes (joined on fafb_cell_type)
#   banc_vnc  no literature peptide, DCV-rich in BANC, nerve-cord type (FAFB is brain-only)
#   single    no literature peptide, DCV-rich in one dataset where both could have spoken
# DCV-rich = cell-type median soma NP-DCV density above that dataset's threshold, both read from
# data/thresholds/peptidergic_threshold.rds (density_col_fafb / density_col_banc name the loader column the cut was fitted on).
# fafb_med / banc_med and the percentiles are on that same density. fafb_med_all_dcv / banc_med_all_dcv are the medians of
# all soma DCVs (soma_dcv_density / banc_soma_dcv_density) over the same neurons, descriptive only.
# Output: data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv (numbers.R reads it).
#   Rscript R/process/discovery_table.R
suppressMessages({ library(dplyr) })

OUT <- "data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv"

main <- function() {
  source("R/startup/load_light.R", local = FALSE)
  GT_NP <- np_truth_file("gt_np_data.csv")   # local clone, else fetched (R/startup/gcs_functions.R)
  th <- readRDS("data/thresholds/peptidergic_threshold.rds")
  fcol <- th$density_col_fafb; bcol <- th$density_col_banc
  if (is.null(fcol) || is.null(bcol))
    stop("discovery_table.R: data/thresholds/peptidergic_threshold.rds names no density_col_fafb/_banc; refit with R/process/compute_threshold.R")
  if (!fcol %in% names(fafb.meta) || !bcol %in% names(banc.dcv))
    stop(sprintf("discovery_table.R: loader column %s (FAFB) or %s (BANC) is missing", fcol, bcol))

  fa <- fafb.meta %>%
    dplyr::filter(!is.na(cell_type), cell_type != "", !is.na(.data[[fcol]]),
                  .data[[fcol]] > 0) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(
      fafb_n = dplyr::n(),
      fafb_med = stats::median(.data[[fcol]]),
      fafb_med_all_dcv = stats::median(soma_dcv_density, na.rm = TRUE),  # all soma DCVs, descriptive; not the call
      fafb_known = any(!is.na(known_peptides) & known_peptides != ""),
      fafb_peptides = paste(sort(unique(known_peptides[!is.na(known_peptides) &
                                                       known_peptides != ""])), collapse = "; "),
      super_class = names(sort(table(super_class[!is.na(super_class)]), decreasing = TRUE))[1],
      .groups = "drop") %>%
    dplyr::mutate(fafb_rich = fafb_med > th$threshold,
                  fafb_pct = 100 * rank(fafb_med, ties.method = "average") / dplyr::n())

  ba <- banc.dcv %>%
    dplyr::mutate(ct = dplyr::coalesce(as.character(fafb_cell_type), as.character(cell_type))) %>%
    dplyr::filter(!is.na(ct), ct != "", !is.na(.data[[bcol]]),
                  .data[[bcol]] > 0) %>%
    dplyr::group_by(cell_type = ct) %>%
    dplyr::summarise(
      banc_n = dplyr::n(),
      banc_med = stats::median(.data[[bcol]]),
      banc_med_all_dcv = stats::median(banc_soma_dcv_density, na.rm = TRUE),  # all soma DCVs, descriptive; not the call
      banc_known = any(!is.na(known_peptides) & known_peptides != ""),
      banc_peptides = paste(sort(unique(known_peptides[!is.na(known_peptides) &
                                                       known_peptides != ""])), collapse = "; "),
      banc_region_mode = names(sort(table(banc_region[!is.na(banc_region)]),
                                    decreasing = TRUE))[1],
      .groups = "drop") %>%
    dplyr::mutate(banc_rich = banc_med > th$banc_threshold,
                  banc_pct = 100 * rank(banc_med, ties.method = "average") / dplyr::n())

  # Literature citations: one row per (cell_type, source) collapsed to one per type. Same curation
  # known_peptides comes from, so this documents the annotation rather than adding one.
  cit <- readr::read_csv(GT_NP, show_col_types = FALSE) %>%
    dplyr::filter(neuropeptide) %>%   # rows that are not neuropeptide calls (Arc1) are not cited for one
    dplyr::filter(!neuropeptide_verified_source %in% c("", "0", "NA"),
                  !is.na(neuropeptide_verified_source)) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(
      peptide_citation = paste(unique(neuropeptide_verified_source), collapse = "; "),
      peptide_evidence = paste(unique(neuropeptide_verified_evidence), collapse = "; "),
      peptide_confidence = max(suppressWarnings(
        as.numeric(neuropeptide_verified_confidence)), na.rm = TRUE),
      .groups = "drop")

  j <- dplyr::full_join(fa, ba, by = "cell_type") %>%
    dplyr::mutate(known = dplyr::coalesce(fafb_known, FALSE) | dplyr::coalesce(banc_known, FALSE),
                  fafb_rich = dplyr::coalesce(fafb_rich, FALSE),
                  banc_rich = dplyr::coalesce(banc_rich, FALSE),
                  vnc = banc_region_mode %in% "ventral_nerve_cord") %>%
    dplyr::left_join(cit, by = "cell_type")

  # warn on known types whose citation did not join (curation gap), rather than drop them
  miss <- j %>% dplyr::filter(known, is.na(peptide_citation))
  if (nrow(miss) > 0)
    warning(sprintf(paste0("%d known-peptidergic cell types have no citation row in gt_np_data.csv",
                           " (e.g. %s) -- known_peptides came from a source the curated table",
                           " does not carry; their peptide_citation is left NA, NOT dropped."),
                    nrow(miss), paste(head(miss$cell_type, 5), collapse = ", ")))

  census <- j %>%
    dplyr::filter(known | fafb_rich | banc_rich) %>%
    dplyr::mutate(
      known_peptides = dplyr::if_else(
        dplyr::coalesce(fafb_peptides, "") != "", fafb_peptides, banc_peptides),
      tier = dplyr::case_when(
        known ~ "known",
        fafb_rich & banc_rich ~ "high",
        banc_rich & vnc ~ "banc_vnc",
        TRUE ~ "single")) %>%
    dplyr::arrange(factor(tier, levels = c("known", "high", "banc_vnc", "single")),
                   dplyr::desc(pmax(dplyr::coalesce(fafb_pct, 0), dplyr::coalesce(banc_pct, 0)))) %>%
    dplyr::select(cell_type, tier, super_class, banc_region = banc_region_mode,
                  known_peptides, peptide_citation, peptide_evidence, peptide_confidence,
                  fafb_n, fafb_med, fafb_med_all_dcv, fafb_pct, fafb_rich,
                  banc_n, banc_med, banc_med_all_dcv, banc_pct, banc_rich)

  dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(census, OUT)
  tb <- table(census$tier)
  message(sprintf(paste0("Supplemental Data 3: %d cell types -- %d known peptidergic (cited), ",
                         "%d high-confidence discoveries (DCV-rich in both connectomes), ",
                         "%d nerve-cord BANC-only, %d single-dataset candidates"),
                  nrow(census), tb[["known"]] %||% 0, tb[["high"]] %||% 0,
                  tb[["banc_vnc"]] %||% 0, tb[["single"]] %||% 0))
  message("wrote ", OUT)
  invisible(census)
}

# NULL/NA fallback, used for absent tiers in the summary message.
`%||%` <- function(a, b) if (is.null(a) || is.na(a)) b else a
if (sys.nframe() == 0) main()
