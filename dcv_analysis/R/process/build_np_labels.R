#!/usr/bin/env Rscript
# Deploy the neuropeptide ground-truth peptide maps into data/ from the upstream truth,
# drosophila_neuropeptides/gt_np_data.csv (one row per cell type, wide 0/1/-1 peptide matrix; edit
# it there, never here). Writes the same table twice:
#   data/fafb/fafb_783_peptide_map.csv   (fafb_load_meta.R joins on cell_type)
#   data/banc/banc_888_peptide_map.csv   (banc_load_meta.R joins on fafb_cell_type)
# The maps change only when this is re-run.
#   Rscript R/process/build_np_labels.R   (from the repo root)
# Truth location: a local clone ($DROSOPHILA_NEUROPEPTIDES or the np_ground_truth key), else the
# commit the paper used, fetched through data/sources/data_sources.csv (np_truth_file(), R/startup/gcs_functions.R).

suppressMessages({ library(dplyr); library(tidyr); library(readr) })
source("R/startup/gcs_functions.R")

## --- 1. locate the truth --------------------------------------------------------------------
gt_path <- np_truth_file("gt_np_data.csv")
gt <- readr::read_csv(gt_path, show_col_types = FALSE)
# Calls on record that are not neuropeptides (Arc1) carry `neuropeptide` = FALSE on their own rows.
# They reach no label, count, panel or threshold here (ASB, 2026-11-06).
if (!is.logical(gt$neuropeptide))
  stop("gt_np_data.csv has no TRUE/FALSE `neuropeptide` column: pull drosophila_neuropeptides.")
gt <- dplyr::filter(gt, neuropeptide)

# Normalise as the truth repo now does: strip trailing non-breaking spaces (trimws() does not) and
# spell the nerve cord "ventral_nerve_cord", which banc_load_meta.R's VNC route keys on.
gt$cell_type <- trimws(gsub(" ", " ", gt$cell_type))
gt$region <- trimws(tolower(as.character(gt$region)))
gt$region[gt$region %in% "vnc"] <- "ventral_nerve_cord"

## --- 2. reshape the wide peptide matrix -> one comma-list per cell type ----------------------
meta_cols <- c("species", "region", "hemilineage", "cell_type",
               "neuropeptide_verified_source", "neuropeptide_verified_evidence",
               "neuropeptide_verified_confidence", "neuropeptide")
peptide_cols <- setdiff(colnames(gt), meta_cols)
# Excluded peptides (ASB, 2026-08-19): nplp1 (not a neuropeptide) and spab (not in FlyBase's
# neuropeptide group). A type whose only peptide was one of these leaves the positive set, which
# reaches the threshold fit and every DCV-rich count downstream.
peptide_cols <- setdiff(peptide_cols, c("nplp1", "spab"))

long <- gt %>%
  dplyr::select(cell_type, dplyr::all_of(peptide_cols)) %>%
  tidyr::pivot_longer(-cell_type, names_to = "peptide", values_to = "expressed") %>%
  dplyr::mutate(expressed = suppressWarnings(as.numeric(expressed))) %>%
  dplyr::filter(expressed == 1)              # 1 = expressed; 0 = untested, -1 = negative -> excluded

peptides <- long %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(known_peptides = paste(sort(unique(peptide)), collapse = ", "), .groups = "drop")

# The peptides attested at PROTEIN level only (immuno etc., same regex as section 3), per cell type.
# known_peptides above pools every source, so a type with immuno for one peptide and FISH for another
# lists both; figure 1(l) names only the protein-level ones (ASB 2026-10-30).
protein_peptides <- gt %>%
  dplyr::filter(grepl("immuno|antibody|protein|peptide|maldi|mass.?spec",
                      tolower(as.character(neuropeptide_verified_evidence)))) %>%
  dplyr::select(cell_type, dplyr::all_of(peptide_cols)) %>%
  tidyr::pivot_longer(-cell_type, names_to = "peptide", values_to = "expressed") %>%
  dplyr::filter(suppressWarnings(as.numeric(expressed)) == 1) %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(protein_peptides = paste(sort(unique(peptide)), collapse = ", "), .groups = "drop")

## --- 3. evidence: immuno -> protein-level; reporter/RNA -> gene-level ------------------------
ev <- gt %>%
  dplyr::select(cell_type, region, neuropeptide_verified_source, neuropeptide_verified_evidence,
                neuropeptide_verified_confidence) %>%
  dplyr::mutate(
    ev_lc = tolower(as.character(neuropeptide_verified_evidence)),
    neuropeptide_verified_evidence_type = dplyr::case_when(
      grepl("immuno|antibody|protein|peptide|maldi|mass.?spec", ev_lc) ~ "protein",
      # "fish"/"easi-fish" (RNA in situ) are gene-level evidence too.
      grepl("transgen|gal4|reporter|rna|scrna|in.?situ|hybrid|fish|fsh|express", ev_lc) ~ "gene",
      TRUE ~ NA_character_),
    known_peptides_evidence = dplyr::recode(neuropeptide_verified_evidence_type,
                                            protein = "protein_expression",
                                            gene = "gene_expression",
                                            .default = NA_character_)) %>%
  dplyr::select(-ev_lc) %>%
  # Several rows per cell_type (one per source): keep ONE (protein evidence first, then highest
  # confidence) so the loader joins are 1:1.
  dplyr::mutate(.protein = as.integer(known_peptides_evidence == "protein_expression"),
                .conf = suppressWarnings(as.numeric(neuropeptide_verified_confidence))) %>%
  dplyr::arrange(cell_type, dplyr::desc(.protein), dplyr::desc(.conf)) %>%
  dplyr::distinct(cell_type, .keep_all = TRUE) %>%
  dplyr::select(-.protein, -.conf)

## --- 4. assemble the map (schema the loaders consume) ---------------------------------------
map <- peptides %>%
  dplyr::inner_join(ev, by = "cell_type") %>%
  dplyr::mutate(neuropeptide_verified = known_peptides) %>%   # verified list == the expressed peptides
  dplyr::left_join(protein_peptides, by = "cell_type") %>%
  # `region` lets banc_load_meta.R reach nerve-cord types by BANC's own cell_type, since FAFB
  # (brain only) has no fafb_cell_type for them.
  dplyr::select(cell_type, region, known_peptides, known_peptides_evidence,
                neuropeptide_verified, neuropeptide_verified_source,
                neuropeptide_verified_evidence, neuropeptide_verified_confidence,
                neuropeptide_verified_evidence_type, protein_peptides) %>%
  dplyr::arrange(cell_type)

message(sprintf("Built peptide map: %d cell types (%d protein-evidence, %d gene, %d no tier); %d nerve-cord.",
                nrow(map), sum(map$known_peptides_evidence %in% "protein_expression"),
                sum(map$known_peptides_evidence %in% "gene_expression"),
                sum(is.na(map$known_peptides_evidence)),
                sum(map$region %in% "ventral_nerve_cord")))

## --- 5. deploy to data/ ---------------------------------------------------------------------
dir.create("data/fafb", showWarnings = FALSE, recursive = TRUE)
dir.create("data/banc", showWarnings = FALSE, recursive = TRUE)
readr::write_csv(map, "data/fafb/fafb_783_peptide_map.csv")
readr::write_csv(map, "data/banc/banc_888_peptide_map.csv")
message("Wrote data/fafb/fafb_783_peptide_map.csv and data/banc/banc_888_peptide_map.csv")

## --- 6. known negatives -----------------------------------------------------------------------
# Cell types the truth marks as expressing NO neuropeptide (`neuropeptides == -1`, e.g. C3 and Dm2
# from type-level scRNA-seq) and no peptide anywhere. They are not in the map; figure 1's strip
# plots draw them beside the positives as a negative control.
# ONLY TYPE-LEVEL scRNA-seq NEGATIVES (ASB 2026-10-30): the central-complex EASI-FISH negatives
# (ExR1, ExR3, FB5B, FB5J, FB6R; Wolff 2024 / Janelia) are not sufficient data to treat a type as
# expressing no neuropeptide -- ExR3 shows somatic DCVs in many neurons. Only the optic-lobe types
# with whole-transcriptome evidence (C3, Dm2) are supportable. The truth keeps its -1 calls; this
# is our filter on what we draw as a negative control.
NEG_EVIDENCE <- "scRNA-seq"
neg_cols <- intersect("neuropeptides", colnames(gt))
neg_dropped <- gt %>%
  dplyr::filter(suppressWarnings(as.numeric(.data[[neg_cols]])) == -1, !cell_type %in% peptides$cell_type,
                !neuropeptide_verified_evidence %in% NEG_EVIDENCE) %>% dplyr::pull(cell_type) %>% unique()
neg_dropped <- setdiff(neg_dropped, gt$cell_type[gt$neuropeptide_verified_evidence %in% NEG_EVIDENCE &
                                                 suppressWarnings(as.numeric(gt[[neg_cols]])) == -1])
if (length(neg_dropped))
  warning("known negatives: ", length(neg_dropped), " type(s) marked -1 on evidence other than ",
          NEG_EVIDENCE, " are NOT used as negatives: ", paste(sort(neg_dropped), collapse = ", "), call. = FALSE)
neg <- gt %>%
  dplyr::filter(suppressWarnings(as.numeric(.data[[neg_cols]])) == -1, !cell_type %in% peptides$cell_type,
                neuropeptide_verified_evidence %in% NEG_EVIDENCE) %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(region = dplyr::first(region),
                   evidence = paste(sort(unique(neuropeptide_verified_evidence)), collapse = "; "),
                   sources = paste(sort(unique(neuropeptide_verified_source)), collapse = "; "),
                   .groups = "drop")
readr::write_csv(neg, "data/reference/np_negative_types.csv")
message(sprintf("Wrote data/reference/np_negative_types.csv: %d known-negative cell types (%s)",
                nrow(neg), paste(neg$cell_type, collapse = ", ")))
message("NOTE: point fafb_load_meta.R / banc_load_meta.R at these paths (see upgrade.md); ",
        "the legacy data/banc/cell_type_peptide_map.csv is superseded by this build.")
