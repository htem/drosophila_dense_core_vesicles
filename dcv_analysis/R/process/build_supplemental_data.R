#!/usr/bin/env Rscript
# The Supplemental Data files, in manuscript/supplemental_data/.
#   1, every BANC v888 neuron; 2, every FAFB v783 neuron: identity, whole-cell and soma DCV counts and densities, volumes.
#      Whole-cell counts come from O2 script supplemental_data_np_counts.py. Per-neuron NP-DCV columns sit beside the soma
#      DCV density: soma_np_share (the share of the neuron's sampled DCVs the triage network calls
#      neuropeptidergic), soma_np_share_source ("soma" when >= 10 soma DCVs were sampled, else "whole" neuron) and
#      soma_np_dcv_density = soma_dcv_density x soma_np_share, the density the DCV-rich threshold is fitted on (R/startup/np_dcv_density.R).
#   3, cell-type census; 4, connectivity-cluster membership: copies of data/derived/supplemental_data/, whose file names other scripts read.
#   5, neuropeptide genes, mature peptides and receptors: data/external/Neuropeptide_meta.xlsx, data/reference/np_gene_panel.csv and the pairs table.
# dcv_density = DCV volume / cell volume, soma_dcv_density = DCV volume / soma volume over the cell-body subset of the whole-cell detections, as in the Results.
# dcv_rich is a cell-type call: every neuron carries its own cell_type's call, so no type is split. BANC non-afferent
#   neurons: the type's median soma NP-DCV density above the BANC cut of data/thresholds/peptidergic_threshold.rds, through
#   dcv_rich_call_types() (R/startup/theme.R; connectivity subtypes pooled), on this table's own neurons. Afferents: the type's axonal call in
#   data/thresholds/cell_dcv_threshold_banc.rds. A neuron with no cell_type, or with a placeholder name that is not a cell type (a cut
#   nerve, "_cut"; dcv_rich_placeholder_type()), has no call (NA). FAFB keeps the census call (below).
# soma_np_share and its source are NA where the cell body has no DCV sample (soma DCV count 0 or no soma DCV density), as soma_np_dcv_density is.
# BANC cell volume is the 08-28 banc_888_metrics.feather, as the meta's volume_nm3 holds
# the pre-fix values (9,815 negative).
#   Rscript R/process/build_supplemental_data.R
suppressMessages({source("R/startup/startup.R"); source("R/startup/load_meta.R")})
OUT <- "manuscript/supplemental_data"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
VOXEL_NM3 <- c(banc = 8 * 8 * 45, fafb = 8 * 8 * 40)    # the export's `area` is in 8 nm-equivalent pixels, at each volume's section thickness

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
  # A share with no cell body DCV sample behind it (afferents, whose soma scores the loaders blank, and somata with no DCV) is not a soma share.
  no_sample <- is.na(x$soma_dcv_density) | x$soma_dcv_count %in% 0
  if (any(no_sample & !is.na(x$soma_np_share)))
    message(ds, ": soma_np_share and its source set NA for ", sum(no_sample & !is.na(x$soma_np_share)), " neurons with no cell body DCV sample (",
            sum(no_sample & !is.na(x$soma_np_share) & x$flow %in% "afferent"), " afferent)")
  x$soma_np_share[no_sample] <- NA
  x$soma_np_share_source[no_sample] <- NA
  dplyr::select(x, root_id, nucleus_id, cell_type, dplyr::any_of("fafb_cell_type"), super_class, cell_class, flow, side, region, hemilineage,
                neurotransmitter_predicted, known_peptides, dcv_rich,
                dcv_count, dcv_density, soma_dcv_count, soma_dcv_density, soma_np_share, soma_np_share_source, soma_np_dcv_density,
                soma_volume, cell_volume, cable_length_um)
}

check <- function(x, ds) {
  stopifnot(!anyDuplicated(x$root_id))
  message(ds, ": ", nrow(x), " neurons; median cell volume ", signif(stats::median(x$cell_volume, na.rm = TRUE), 3), " um3; DCVs ", sum(x$dcv_count),
          "; with soma score ", sum(!is.na(x$soma_dcv_density)), "; DCV-rich types ", length(unique(x$cell_type[x$dcv_rich %in% TRUE])))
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
# The paper's call on the basis it uses for the neuron: afferents on the type's axonal cut, every other neuron on its type's median soma
# NP-DCV density. Keyed on the neuron's own cell_type (connectivity subtypes pooled), never on a cross-dataset name, so one type carries one call.
call_rich <- function(x, ds, rds) {
  ct <- cell_type_from_connectivity(as.character(x$cell_type))
  soma_rich <- dcv_rich_call_types(dcv_rich_soma_input(x, ds), ds)   # the same input the Data S1 gallery's printed facts use
  st <- readRDS(rds)$sensory_types
  axonal_rich <- st$cell_type[st$dcv_rich %in% TRUE]
  out <- ifelse(x$flow %in% "afferent", ct %in% axonal_rich | x$cell_type %in% axonal_rich, ct %in% soma_rich)
  out[is.na(ct) | !nzchar(ct)] <- NA
  # A placeholder name (a cut nerve, "_cut"; dcv_rich_placeholder_type() in R/startup/theme.R) is not a cell type, so it has no call.
  ph <- dcv_rich_placeholder_type(x$cell_type) | dcv_rich_placeholder_type(ct)
  if (any(ph)) message(ds, ": ", sum(ph), " neurons under a placeholder name that is not a cell type (", paste(sort(unique(x$cell_type[ph])), collapse = ", "),
                       ") have no call")
  out[ph] <- NA
  message(ds, ": DCV-rich types ", length(unique(ct[out %in% TRUE])), " (soma-rich ", length(soma_rich), ", axonal-rich ", length(axonal_rich),
          "); ", sum(is.na(out)), " neurons with no cell type have no call")
  out
}
# Row ids: a BANC root id carries its chunkedgraph layer in its top byte; a v888 root is layer 10. Anything else (a layer-2 chunk id) is not a neuron.
layer <- as.integer(bit64::as.integer64(banc$root_id) %/% bit64::as.integer64("72057594037927936"))
if (any(layer != 10L | is.na(layer))) {
  warning("build_supplemental_data: ", sum(layer != 10L | is.na(layer)), " BANC rows have an id that is not a v888 root id (layer ",
          paste(unique(layer[layer != 10L | is.na(layer)]), collapse = ", "), "): ", paste(banc$root_id[layer != 10L | is.na(layer)], collapse = ", "),
          "; dropped", call. = FALSE)
  banc <- banc[layer %in% 10L, ]
}
# Nucleus ids are 17-digit; a short value is a placeholder.
bad_nuc <- !is.na(banc$nucleus_id) & !grepl("^[0-9]{15,}$", banc$nucleus_id)
if (any(bad_nuc)) {
  warning("build_supplemental_data: ", sum(bad_nuc), " BANC nucleus_id values are not nucleus ids (", paste(unique(banc$nucleus_id[bad_nuc]), collapse = ", "),
          "); set NA", call. = FALSE)
  banc$nucleus_id[bad_nuc] <- NA
}
banc$dcv_rich <- call_rich(banc, "banc", "data/thresholds/cell_dcv_threshold_banc.rds")
banc <- check(finish(banc, "banc"), "banc")
readr::write_csv(banc, file.path(OUT, "table_s1_banc_888_neuron_dcv.csv"))

# FAFB
fafb <- fafb.meta %>% dplyr::transmute(root_id = as.character(root_783), nucleus_id = as.character(nucleus_id), cell_type, super_class, cell_class, flow, side, region, hemilineage,
                                       neurotransmitter_predicted = top_nt, known_peptides, cable_length_um = cable_length,
                                       soma_dcv_count, soma_dcv_density, soma_np_share, soma_np_share_source, soma_np_dcv_density,
                                       soma_volume = soma_volume_um3, cell_volume = volume_nm3 / 1e9)
# FAFB keeps the census call (data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv, fafb_rich), matched on the FAFB cell_type
# and its connectivity subtypes. It splits no type; call_rich() would pool 19 connectivity subtypes differently (89 neurons). Not changed here.
census <- readr::read_csv("data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv", show_col_types = FALSE)
census_rich <- census$cell_type[census$fafb_rich %in% TRUE]
st_fafb <- readRDS("data/thresholds/cell_dcv_threshold.rds")$sensory_types
rich_type <- function(ct, rich) {
  named <- c(rich, sub("^auto:", "", rich), trimws(unlist(strsplit(sub("^auto:", "", rich), ","))))
  ct %in% named | sub("_[a-z]$", "", ct) %in% named
}
fafb$dcv_rich <- ifelse(fafb$flow %in% "afferent", rich_type(fafb$cell_type, st_fafb$cell_type[st_fafb$dcv_rich %in% TRUE]), rich_type(fafb$cell_type, census_rich))
fafb <- check(finish(fafb, "fafb"), "fafb")
readr::write_csv(fafb, file.path(OUT, "table_s2_fafb_783_neuron_dcv.csv"))

# 3: the census without BANC's provisional "auto:" FAFB names. Lines are filtered as text so the
# remaining rows keep the census's bytes; cell_type is the first column.
census_lines <- readLines("data/derived/supplemental_data/supplemental_data_1_dcv_rich_census.csv")
auto_rows <- grepl('^"?auto:', census_lines)
message("Table S3: ", sum(auto_rows), " auto: rows left out, ", length(census_lines) - 1 - sum(auto_rows), " rows written")
writeLines(census_lines[!auto_rows], file.path(OUT, "table_s3_cell_type_census.csv"))
file.copy("data/derived/supplemental_data/supplemental_data_2_cluster_membership.csv", file.path(OUT, "table_s5_shared_connectivity_groups.csv"), overwrite = TRUE)

# 5: everything we hold on neuropeptides: the transcriptomic gene panel, the curated neuropeptide table and the cited receptor pairs.
meta <- as.data.frame(readxl::read_excel("data/external/Neuropeptide_meta.xlsx", sheet = "Sheet1"), check.names = FALSE)
meta <- meta[!is.na(meta$Symbol), ]
# Columns by header, not position (the curated peptide table, including its "Is neuropeptide" column).
META_COLS <- c(Symbol = "gene", Name = "name", `Other names` = "other_names", `Annotation ID` = "annotation_id", Cytology = "cytology",
               Scaffold = "scaffold", `Mature peptide sequence*` = "mature_peptide_sequence", `Molecular mass` = "molecular_mass_da",
               Receptors = "receptor_annotation_ids", `Vertebrate ortholog` = "vertebrate_ortholog", `Ortholog abbreviation` = "ortholog_abbreviation",
               Family = "family", `Is neuropeptide` = "is_neuropeptide", `Expressed in brain` = "expressed_in_brain",
               `Coexpressed with other peptide` = "coexpressed_with_other_peptide")
if (length(setdiff(names(META_COLS), names(meta)))) stop("build_supplemental_data: data/external/Neuropeptide_meta.xlsx lacks ",
                                                          paste(setdiff(names(META_COLS), names(meta)), collapse = ", "))
meta <- stats::setNames(meta[names(META_COLS)], unname(META_COLS))
spell <- function(g) g   # one spelling everywhere ("natalisin", lower case, in the table too)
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
message("Table S4: ", nrow(np5), " rows, ", length(unique(np5$gene)), " genes; in the panel ", length(unique(np5$gene[np5$in_transcriptomic_panel])),
        ", in the table ", length(unique(np5$gene[!is.na(np5$annotation_id)])), "; ", sum(np5$receptor_status %in% "established"), " established pairs")
readr::write_csv(np5, file.path(OUT, "table_s4_neuropeptide_receptor_pairs.csv"))
print(file.info(list.files(OUT, full.names = TRUE))[, "size", drop = FALSE])
