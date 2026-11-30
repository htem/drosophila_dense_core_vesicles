#!/usr/bin/env Rscript
# The Supplemental Data files, in manuscript/supplemental_data/.
#   1, every BANC v888 neuron; 2, every FAFB v783 neuron: identity, whole-cell and soma DCV counts and densities, volumes.
#      Whole-cell counts come from O2 script supplemental_data_np_counts.py. Per-neuron NP-DCV columns sit beside the soma
#      DCV density (ASB 2026-11-29): soma_np_share (the share of the neuron's sampled DCVs the triage network calls
#      neuropeptidergic), soma_np_share_source ("soma" when >= 10 soma DCVs were sampled, else "whole" neuron) and
#      soma_np_dcv_density = soma_dcv_density x soma_np_share, the density the DCV-rich threshold is fitted on (R/startup/np_dcv_density.R).
#   3, cell-type census; 4, connectivity-cluster membership: copies of data/derived/supplemental_data/, whose file names other scripts read.
#   5, neuropeptide genes, mature peptides and receptors: data/external/Neuropeptide_meta.xlsx, data/reference/np_gene_panel.csv and the pairs table.
# dcv_density = DCV volume / cell volume, soma_dcv_density = DCV volume / soma volume (soma model), as in the Results.
# BANC cell volume is the 08-28 banc_888_metrics.feather, as the meta's volume_nm3 holds
# the pre-fix values (9,815 negative).
#   Rscript R/process/build_supplemental_data.R
suppressMessages({source("R/startup/startup.R"); source("R/startup/load_meta.R")})
OUT <- "manuscript/supplemental_data"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
census <- readr::read_csv("data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv", show_col_types = FALSE)
VOXEL_NM3 <- c(banc = 8 * 8 * 45, fafb = 8 * 8 * 40)    # the export's `area` is in 8 nm-equivalent pixels, at each volume's section thickness

#' Cell types the census calls DCV-rich in this dataset, by the name it carries there.
rich_type <- function(ct, fafb_ct, rich) {
  base <- function(x) sub("_[a-z]$", "", x)
  named <- c(rich, sub("^auto:", "", rich), trimws(unlist(strsplit(sub("^auto:", "", rich), ","))))
  ct %in% named | base(ct) %in% named | fafb_ct %in% named
}

#' Join the NP table on, derive the densities, order the columns, and report what fell outside the neuron table.
finish <- function(x, ds) {
  np <- readr::read_csv(sprintf("data/derived/supplemental_data/supplemental_data_np_%s.csv.gz", ds), show_col_types = FALSE, col_types = readr::cols(root_id = "c"))
  message(ds, ": ", sum(!np$root_id %in% x$root_id), " of ", nrow(np), " neurons with detections are not in the neuron table and are left out (",
          sum(np$dcv_count[!np$root_id %in% x$root_id]), " detections)")
  m <- match(x$root_id, np$root_id)
  um3 <- function(v) v * VOXEL_NM3[[ds]] / 1e9
  zero <- function(v) ifelse(is.na(v), 0, v)
  x$dcv_count <- zero(np$dcv_count[m])
  ok <- !is.na(x$cell_volume) & x$cell_volume > 0
  x$dcv_density <- ifelse(ok, um3(zero(np$dcv_voxels[m])) / x$cell_volume, NA)
  dplyr::select(x, root_id, nucleus_id, cell_type, dplyr::any_of("fafb_cell_type"), super_class, cell_class, flow, side, region, hemilineage,
                neurotransmitter_predicted, known_peptides, dcv_rich,
                dcv_count, dcv_density, soma_dcv_count, soma_dcv_density, soma_np_share, soma_np_share_source, soma_np_dcv_density,
                soma_volume, cell_volume, cable_length_um)
}

check <- function(x, ds) {
  stopifnot(!anyDuplicated(x$root_id))
  message(ds, ": ", nrow(x), " neurons; median cell volume ", signif(stats::median(x$cell_volume, na.rm = TRUE), 3), " um3; DCVs ", sum(x$dcv_count),
          "; with soma score ", sum(!is.na(x$soma_dcv_density)), "; DCV-rich types ", length(unique(x$cell_type[x$dcv_rich])))
  x
}

# BANC
sb <- banc.dcv.all %>% dplyr::transmute(root_id = as.character(root_id), soma_dcv_count = banc_soma_dcv_count, soma_dcv_density = banc_soma_dcv_density,
                                        soma_np_share = banc_soma_np_share, soma_np_share_source = banc_soma_np_share_source,
                                        soma_np_dcv_density = banc_soma_np_dcv_density, soma_volume = soma_vol_um3)
sb <- sb[!duplicated(sb$root_id), ]
pep <- banc.dcv %>% dplyr::transmute(root_id = as.character(root_id), known_peptides)
pep <- pep[!duplicated(pep$root_id), ]
vol <- as.data.frame(arrow::read_feather("data/banc/banc_888_metrics.feather"))
vid <- intersect(c("root_id", "banc_888_id", "id"), names(vol))[1]
banc <- banc.meta.all %>% dplyr::transmute(root_id = as.character(root_id), nucleus_id = as.character(nucleus_id), cell_type, fafb_cell_type, super_class, cell_class, flow, side, region,
                                           hemilineage, neurotransmitter_predicted, cable_length_um = l2_cable_length_um)
banc <- banc %>% dplyr::left_join(sb[, c("root_id", "soma_dcv_count", "soma_dcv_density", "soma_np_share", "soma_np_share_source", "soma_np_dcv_density", "soma_volume")], by = "root_id") %>% dplyr::left_join(pep, by = "root_id")
banc$cell_volume <- vol$volume_nm3[match(banc$root_id, as.character(vol[[vid]]))] / 1e9
if (any(banc$cell_volume <= 0, na.rm = TRUE)) warning("build_supplemental_data: ", sum(banc$cell_volume <= 0, na.rm = TRUE), " BANC volumes are not positive; density left NA", call. = FALSE)
# The paper's call on the basis it uses for the neuron: afferents on the axonal cut, every other neuron on the soma cut.
axonal_rich <- function(rds) { st <- readRDS(rds)$sensory_types; st$cell_type[st$dcv_rich %in% TRUE] }
call_rich <- function(x, soma_rich, rds) {
  fafb_ct <- if ("fafb_cell_type" %in% names(x)) x$fafb_cell_type else NA
  ifelse(x$flow %in% "afferent", rich_type(x$cell_type, fafb_ct, axonal_rich(rds)), rich_type(x$cell_type, fafb_ct, soma_rich))
}
banc$dcv_rich <- call_rich(banc, census$cell_type[census$banc_rich %in% TRUE], "data/thresholds/cell_dcv_threshold_banc.rds")
banc <- check(finish(banc, "banc"), "banc")
readr::write_csv(banc, file.path(OUT, "supplemental_data_file_1.csv"))

# FAFB
fafb <- fafb.meta %>% dplyr::transmute(root_id = as.character(root_783), nucleus_id = as.character(nucleus_id), cell_type, super_class, cell_class, flow, side, region, hemilineage,
                                       neurotransmitter_predicted = top_nt, known_peptides, cable_length_um = cable_length,
                                       soma_dcv_count, soma_dcv_density, soma_np_share, soma_np_share_source, soma_np_dcv_density,
                                       soma_volume = soma_volume_um3, cell_volume = volume_nm3 / 1e9)
fafb$dcv_rich <- call_rich(fafb, census$cell_type[census$fafb_rich %in% TRUE], "data/thresholds/cell_dcv_threshold.rds")
fafb <- check(finish(fafb, "fafb"), "fafb")
readr::write_csv(fafb, file.path(OUT, "supplemental_data_file_2.csv"))

# 3: the census without BANC's provisional "auto:" FAFB names (ASB, 2026-11-07). Lines are filtered as text so the
# remaining rows keep the census's bytes; cell_type is the first column.
census_lines <- readLines("data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv")
auto_rows <- grepl('^"?auto:', census_lines)
message("Supplemental Data 3: ", sum(auto_rows), " auto: rows left out, ", length(census_lines) - 1 - sum(auto_rows), " rows written")
writeLines(census_lines[!auto_rows], file.path(OUT, "supplemental_data_file_3.csv"))
file.copy("data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv", file.path(OUT, "supplemental_data_file_4.csv"), overwrite = TRUE)

# 5: everything we hold on neuropeptides: the transcriptomic gene panel, Meet Zandawala's table and the cited receptor pairs.
meta <- as.data.frame(readxl::read_excel("data/external/Neuropeptide_meta.xlsx", sheet = "Sheet1"), check.names = FALSE)
meta <- meta[!is.na(meta$Symbol), ]
# Columns by header, not position (Meet Zandawala's table; "Is neuropeptide" added in his 2026-11-09 corrections).
META_COLS <- c(Symbol = "gene", Name = "name", `Other names` = "other_names", `Annotation ID` = "annotation_id", Cytology = "cytology",
               Scaffold = "scaffold", `Mature peptide sequence*` = "mature_peptide_sequence", `Molecular mass` = "molecular_mass_da",
               Receptors = "receptor_annotation_ids", `Vertebrate ortholog` = "vertebrate_ortholog", `Ortholog abbreviation` = "ortholog_abbreviation",
               Family = "family", `Is neuropeptide` = "is_neuropeptide", `Expressed in brain` = "expressed_in_brain",
               `Coexpressed with other peptide` = "coexpressed_with_other_peptide")
if (length(setdiff(names(META_COLS), names(meta)))) stop("build_supplemental_data: data/external/Neuropeptide_meta.xlsx lacks ",
                                                          paste(setdiff(names(META_COLS), names(meta)), collapse = ", "))
meta <- stats::setNames(meta[names(META_COLS)], unname(META_COLS))
spell <- function(g) g   # one spelling everywhere since Meet's corrections ("natalisin", lower case, in the table too)
panel <- spell(readr::read_csv("data/reference/np_gene_panel.csv", show_col_types = FALSE)$gene)
pairs <- readr::read_csv("data/derived/supplemental_data/supplemental_data_3_peptide_receptor_pairs.csv", show_col_types = FALSE)
pairs$neuropeptide <- spell(pairs$neuropeptide)
genes <- sort(union(panel, meta$gene), method = "radix")
if (length(setdiff(pairs$neuropeptide, genes))) warning("build_supplemental_data: peptides with receptor pairs but no gene row: ", paste(setdiff(pairs$neuropeptide, genes), collapse = ", "), call. = FALSE)
np5 <- dplyr::left_join(data.frame(gene = genes), meta, by = "gene")
np5$in_transcriptomic_panel <- np5$gene %in% panel
# one row per neuropeptide-receptor pair, each with its gene's columns; a gene with no pair row keeps one row with no receptor
np5 <- dplyr::left_join(np5, dplyr::rename(as.data.frame(pairs), gene = neuropeptide, receptor_status = status, receptor_confidence = confidence,
                                           receptor_evidence = evidence, receptor_citation = citation, receptor_pmid = pmid, receptor_doi = doi,
                                           receptor_reference = reference, receptor_comment = comment), by = "gene")
message("Supplemental Data 5: ", nrow(np5), " rows, ", length(unique(np5$gene)), " genes; in the panel ", length(unique(np5$gene[np5$in_transcriptomic_panel])),
        ", in the table ", length(unique(np5$gene[!is.na(np5$annotation_id)])), "; ", sum(np5$receptor_status %in% "established"), " established pairs")
readr::write_csv(np5, file.path(OUT, "supplemental_data_file_5.csv"))
print(file.info(list.files(OUT, full.names = TRUE))[, "size", drop = FALSE])
