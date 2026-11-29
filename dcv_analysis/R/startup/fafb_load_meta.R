# fafb_load_meta.R -- build fafb.meta (one row per FAFB v783 neuron, keyed root_783), fafb.ct.meta
# (cell types with known peptides) and fafb.edgelist. Sourced by load_meta.R / load_light.R.
# Sources: GCS meta feather (cached under local_data_root), verified-annotation CSV, KMD's soma DCV
# export (reannot_v2), v2 whole-cell DCV aggregate, supplement CSV (morphology, synapses, NT
# probabilities), peptide map (R/process/build_np_labels.R), SA_ label map, simple edgelist.
# Root ids are always character: as doubles they lose precision and every join misses.

# ---- 1. Load GCS meta (primary source) ----

fafb.meta.cache <- file.path(local_data_root, "fafb", "fafb_783_meta.feather")
fafb.meta.gcs <- construct_path(gcs_data_path, "fafb_783", "meta")

if (file.exists(fafb.meta.cache)) {
  fafb.meta <- arrow::read_feather(fafb.meta.cache)
  message("FAFB meta loaded from local cache (n = ", nrow(fafb.meta), ")")
} else {
  tryCatch({
    gcs_fs <- setup_gcs_filesystem()
    fafb.meta <- read_feather_smart(fafb.meta.gcs, gcs_filesystem = gcs_fs)
    dir.create(dirname(fafb.meta.cache), showWarnings = FALSE, recursive = TRUE)
    arrow::write_feather(fafb.meta, fafb.meta.cache)
    message("FAFB meta streamed from GCS and cached (n = ", nrow(fafb.meta), ")")
  }, error = function(e) {
    stop("Could not load FAFB meta from GCS or local cache: ", e$message,
         "\nTo download manually: gsutil -m cp ", fafb.meta.gcs, " ", fafb.meta.cache)
  })
}

# ---- 2. Rename columns for downstream compatibility ----

fafb.meta <- fafb.meta %>%
  dplyr::rename(root_783 = fafb_783_id,
                top_nt = neurotransmitter_predicted) %>%
  dplyr::mutate(
    root_783 = as.character(root_783)
  )

# Verified transmitter/peptide annotations (literature curation). The GCS feather dropped these
# columns on 2026-08-21, so they come from a CSV extracted from the last vintage that had them.
.va.path <- "data/fafb/fafb_783_verified_annotations.csv"
if (file.exists(.va.path)) {
  .va <- readr::read_csv(.va.path, col_types = readr::cols(.default = readr::col_character()))
  .va.cols <- setdiff(names(.va), "fafb_783_id")
  # Drop same-named columns first, or the join makes .x/.y and the bare names disappear
  fafb.meta <- fafb.meta %>%
    dplyr::select(-dplyr::any_of(.va.cols)) %>%
    dplyr::left_join(.va %>% dplyr::rename(root_783 = fafb_783_id), by = "root_783")
  message("FAFB verified annotations restored from ", .va.path, ": ",
          sum(!is.na(fafb.meta$neurotransmitter_verified)), " neurons with a verified transmitter, ",
          sum(!is.na(fafb.meta$neuropeptide_verified)), " with a verified neuropeptide")
  rm(.va, .va.cols)
} else {
  warning("fafb_load_meta: ", .va.path, " ABSENT. The published fafb_783_meta.feather has not ",
          "carried neuropeptide_verified / neurotransmitter_verified(_source) since 2026-08-21, ",
          "so these are now EMPTY and fafb.ct.meta will summarise nothing. They cannot be ",
          "re-fetched from GCS -- recover the CSV from git history.")
}
rm(.va.path)

# ---- 3. Filters ----

fafb.meta <- fafb.meta %>%
  dplyr::mutate(
    super_class = ifelse(is.na(super_class), "other", super_class),
    cell_class = ifelse(is.na(cell_class), "other", cell_class),
    flow = ifelse(is.na(flow), "other", flow),
    status = ifelse(is.na(status), "unknown", status)
  ) %>%
  dplyr::filter(
    !super_class %in% c("trachea", "glia", "not_a_neuron"),
    !is.na(cell_type), cell_type != "unknown"
  )

# ---- 4. Join neuron volumes ----

volume.path   <- "data/fafb/fafb_neuron_volumes.csv"

if (file.exists(volume.path)) {
  vol <- readr::read_csv(volume.path, col_types = readr::cols(
    root_783 = "c", volume_nm3 = "d"))
  # Convert nm^3 to voxels (FAFB voxel: 4 x 4 x 40 nm = 640 nm^3)
  vol$volume_voxels <- vol$volume_nm3 / 640
  # The meta feather's volume_nm3 (all neurons) wins; the CSV, the same computation, only fills
  # gaps. Joined as csv_volume_nm3 to avoid a .x/.y clash that would delete the bare column.
  .feather_vol <- "volume_nm3" %in% names(fafb.meta) && any(!is.na(fafb.meta$volume_nm3))
  if (.feather_vol) {
    .n_feather <- sum(!is.na(fafb.meta$volume_nm3))
    fafb.meta <- fafb.meta %>%
      dplyr::left_join(vol %>% dplyr::select(root_783, csv_volume_nm3 = volume_nm3),
                       by = "root_783") %>%
      dplyr::mutate(volume_nm3 = dplyr::coalesce(volume_nm3, csv_volume_nm3)) %>%
      dplyr::select(-csv_volume_nm3)
    message("Neuron volumes from the meta feather (", .n_feather, " of ", nrow(fafb.meta),
            "); the CSV filled ", sum(!is.na(fafb.meta$volume_nm3)) - .n_feather, " more")
  } else {
    warning("fafb_load_meta: the meta feather carries NO volume_nm3, so volumes fall back to ",
            volume.path, ", which covers only ", nrow(vol), " neurons. Refresh the feather from ",
            "GCS -- fafbpipeline completed this backfill on 2026-08-28.", call. = FALSE)
    fafb.meta <- fafb.meta %>%
      dplyr::left_join(vol %>% dplyr::select(root_783, volume_nm3), by = "root_783")
  }
  # FAFB voxel: 4 x 4 x 40 nm = 640 nm^3
  fafb.meta$volume_voxels <- fafb.meta$volume_nm3 / 640
  message("Neuron volumes available for ", sum(!is.na(fafb.meta$volume_nm3)), " neurons")
}

# ---- 4b. FAFB soma DCV scores -- KMD's export (dcv-segmentation DATA_CATALOG.md) ----
# The reannot_v2 export (ASB, 2026-10-21); the only soma source. Columns used:
#   dcv_density_score = dcv_vol_nm3 / soma_vol_nm3 (a volume fraction; same definition as BANC)
#   dcv_3d_count      = distinct 3D vesicles (dcv_2d_count counts one row per z-slice, ~1.2-1.4x more)
# fafb_783_id is not unique (several nuclei can share a root): keep the LARGEST soma per root,
# never sum. Ids are uint64, so they are cast to string inside arrow, before reaching R.
.fafb_dcv_name  <- "fafb_783_soma_dcv_density_scores_reannot_v2.parquet"
.fafb_dcv_gcs   <- paste0("gs://brain-and-nerve-cord_exports/dcv/", .fafb_dcv_name)
.fafb_dcv_cache <- file.path(local_data_root, "fafb", .fafb_dcv_name)

# Download the export to the local cache if absent
if (!file.exists(.fafb_dcv_cache)) {
  tryCatch({
    gcs_fs <- setup_gcs_filesystem()
    tmp <- tempfile(fileext = ".parquet")
    gcs_file <- gcs_fs$open(sub("^gs://", "", .fafb_dcv_gcs), "rb")
    py_bytes <- gcs_file$read(); gcs_file$close()
    builtins <- reticulate::import_builtins()
    out_file <- builtins$open(tmp, "wb"); out_file$write(py_bytes); out_file$close()
    dir.create(dirname(.fafb_dcv_cache), showWarnings = FALSE, recursive = TRUE)
    file.copy(tmp, .fafb_dcv_cache); unlink(tmp)
    message("FAFB soma DCV scores downloaded from GCS and cached")
  }, error = function(e)
    stop("FAFB soma DCV: could not read the v2 export from the local cache (", .fafb_dcv_cache,
         ") or from GCS (", .fafb_dcv_gcs, "): ", conditionMessage(e), ". Only the v2 export is ",
         "supported; run `gcloud auth application-default login` or copy the file into the cache.",
         call. = FALSE))
}

# cast in arrow, never in R: a uint64/int64 id that reaches R as a double has lost its last digits
.new_dcv <- arrow::read_parquet(.fafb_dcv_cache, as_data_frame = FALSE) %>%
  dplyr::mutate(fafb_783_id = cast(cast(fafb_783_id, arrow::int64()), arrow::utf8())) %>%
  dplyr::collect()
.n_raw <- nrow(.new_dcv)
.new_dcv <- .new_dcv %>%
  dplyr::mutate(root_783 = fafb_783_id) %>%
  dplyr::filter(!is.na(root_783), root_783 != "", root_783 != "0")
.n_dup <- sum(duplicated(.new_dcv$root_783))
# Largest soma per root id. Only the ~1.5k shared ids need the per-group slice; slicing all ~110k
# groups cost ~7 s per load. Same rows, same root_783 order as the all-groups slice_max.
.dup_ids <- unique(.new_dcv$root_783[duplicated(.new_dcv$root_783)])
.new_dcv <- dplyr::bind_rows(
    dplyr::filter(.new_dcv, !root_783 %in% .dup_ids),
    .new_dcv %>%
      dplyr::filter(root_783 %in% .dup_ids) %>%
      dplyr::group_by(root_783) %>%
      dplyr::slice_max(soma_vol_nm3, n = 1, with_ties = FALSE) %>%
      dplyr::ungroup()) %>%
  dplyr::arrange(root_783) %>%
  dplyr::transmute(root_783,
                   new_csv_soma_dcv_density = dcv_density_score,
                   new_csv_dcv_3d_count     = dcv_3d_count,
                   new_csv_dcv_2d_count     = dcv_2d_count,
                   new_csv_dcv_volume_um3   = dcv_vol_nm3 / 1e9,
                   new_csv_soma_volume_um3  = soma_vol_um3,
                   new_csv_dcv_per_um3      = dcv_3d_per_um3)
message("FAFB soma DCV scores loaded (", .n_raw, " somata, ", .n_dup,
        " sharing a root id with another soma -- largest soma kept)")
fafb.meta <- fafb.meta %>% dplyr::left_join(.new_dcv, by = "root_783")
message("Joined FAFB soma DCV: ",
        sum(!is.na(fafb.meta$new_csv_soma_dcv_density)), " neurons matched")

# ---- 5. Join supplement columns from old CSV ----

# Resolved through settings/data_sources.csv (deposit_only: the local copy, else the Dataverse deposit).
supplement.path <- tryCatch(dcv_source_file("fafb_783_meta_np.csv"), error = function(e) {
  warning("fafb_load_meta: dcv_source_file('fafb_783_meta_np.csv') failed (", conditionMessage(e),
          "); falling back to the local path data/fafb/fafb_783_meta_np.csv", call. = FALSE)
  "data/fafb/fafb_783_meta_np.csv"
})
if (file.exists(supplement.path)) {
  supplement.cols <- c(
    "root_783",
    # Position
    "soma_x", "soma_y", "soma_z",
    # Morphology
    "cable_length", "soma_volume", "axon_length", "dend_length", "pd_length",
    "segregation_index", "projection_score", "branchpoints", "endpoints",
    # Synapse
    "total_outputs", "total_inputs",
    "axon_outputs", "dend_outputs", "axon_inputs", "dend_inputs",
    "total_outputs_density", "total_inputs_density",
    "axon_outputs_density", "dend_outputs_density",
    "axon_inputs_density", "dend_inputs_density",
    # NT probabilities
    "gaba", "acetylcholine", "glutamate", "octopamine", "serotonin", "dopamine",
    "conf_nt_p", "top_p",
    # DCV counts (v2, from Supplemental Data 2; both are recomputed from the v2 tables below)
    "dcv_count", "soma_dcv_count",
    # IDs
    "nucleus_id"
  )

  # col_select: parse only the ~37 needed columns of the wide CSV (was the slowest step of the load)
  fafb.supplement <- readr::read_csv(supplement.path,
                                   col_types = readr::cols(.default = "c"),
                                   col_select = dplyr::any_of(supplement.cols)) %>%
    dplyr::select(dplyr::any_of(supplement.cols)) %>%
    dplyr::distinct(root_783, .keep_all = TRUE) %>%
    dplyr::mutate(root_783 = as.character(root_783))

  # Convert numeric columns
  numeric.cols <- setdiff(supplement.cols, c("root_783", "nucleus_id"))
  for (col in intersect(numeric.cols, colnames(fafb.supplement))) {
    fafb.supplement[[col]] <- as.numeric(fafb.supplement[[col]])
  }

  # Only join columns not already in fafb.meta
  existing.cols <- colnames(fafb.meta)
  new.cols <- setdiff(colnames(fafb.supplement), c("root_783", existing.cols))
  if (length(new.cols) > 0) {
    fafb.meta <- fafb.meta %>%
      dplyr::left_join(fafb.supplement %>% dplyr::select(root_783, dplyr::all_of(new.cols)),
                       by = "root_783")
  }
  message("Joined supplement columns from old CSV: ", paste(new.cols, collapse = ", "))
} else {
  warning("fafb_load_meta: SUPPLEMENT CSV NOT FOUND at ", supplement.path, ".\n",
          "  fafb_783_meta_np.csv (173 MB, gitignored) comes from this paper's Dataverse deposit (manifest row B2):\n",
          "  python3 python/fetch_data.py fafb_783_meta_np.csv\n",
          "  Without it fafb.meta has NO soma position (soma_x/y/z), NO morphology (cable_length, soma_volume, ...),\n",
          "  NO synapse counts and NO neurotransmitter probabilities; the loader continues, but any panel needing\n",
          "  those columns will skip or error.", call. = FALSE)
}

# ---- 6. Compute DCV densities ----
# One scale per column: no fallback chain mixing units. Unmeasured neurons are NA.
# soma_dcv_density = DCV volume / soma volume; soma_dcv_count = 3D count (vesicles, not slices)
fafb.meta$soma_dcv_density   <- fafb.meta$new_csv_soma_dcv_density
fafb.meta$soma_dcv_count     <- as.numeric(fafb.meta$new_csv_dcv_3d_count)
fafb.meta$soma_dcv_count_2d  <- as.numeric(fafb.meta$new_csv_dcv_2d_count)
fafb.meta$soma_dcv_volume_um3 <- fafb.meta$new_csv_dcv_volume_um3
fafb.meta$soma_volume_um3    <- fafb.meta$new_csv_soma_volume_um3
fafb.meta$soma_dcv_per_um3   <- fafb.meta$new_csv_dcv_per_um3
fafb.meta$soma_dcv_source    <- dplyr::if_else(
  is.na(fafb.meta$soma_dcv_density), NA_character_, "dcv_vol_nm3 / soma_vol_nm3")
message("Soma DCV density = dcv_vol_nm3 / soma_vol_nm3 for ",
        sum(!is.na(fafb.meta$soma_dcv_density)), " neurons; ",
        sum(is.na(fafb.meta$soma_dcv_density)), " left NA (not measured)")

# ---- Cell (whole-neuron) DCV ----
# dcv_density is DCV COUNT PER MICRON OF CABLE: the v2 per-neuron count (reannot_v2, KMD;
# python/process/build_fafb_cell_dcv_v2_agg.py) over cable_length. Only v2 is supported.
.v2_agg <- "data/fafb/fafb_783_cell_dcv_v2_agg.csv"
if (!identical(Sys.getenv("DCV_CELL_MODEL", "v2"), "v2"))
  stop("DCV_CELL_MODEL=", Sys.getenv("DCV_CELL_MODEL"), " is not supported: only the v2 cell DCV ",
       "export is kept. Unset DCV_CELL_MODEL.", call. = FALSE)
if (!file.exists(.v2_agg))
  stop("FAFB cell DCV: ", .v2_agg, " is absent. Build it with python3 python/process/build_fafb_cell_dcv_v2_agg.py.",
       call. = FALSE)
if (!"cable_length" %in% colnames(fafb.meta))
  stop("FAFB cell DCV: fafb.meta has no cable_length (it comes from the supplement CSV, ",
       supplement.path, "), so dcv_density (count per micron of cable) cannot be computed.",
       call. = FALSE)
.v2 <- readr::read_csv(.v2_agg, col_types = readr::cols(root_783 = "c", .default = readr::col_double()))
fafb.meta <- fafb.meta %>% dplyr::left_join(.v2, by = "root_783") %>%
  dplyr::mutate(
    dcv_count   = dplyr::if_else(!is.na(cell_dcv_n_v2), as.numeric(cell_dcv_n_v2), NA_real_),
    dcv_density = dplyr::if_else(!is.na(cell_dcv_n_v2) & !is.na(cable_length) & cable_length > 0,
                                 cell_dcv_n_v2 / cable_length, NA_real_),
    dcv_source  = dplyr::if_else(is.na(dcv_density), NA_character_, "v2_count_per_um_cable"))
message(sprintf("Cell DCV = v2 (reannot_v2, KMD): %s neurons scored, %s detections; ",
                format(sum(!is.na(fafb.meta$dcv_count)), big.mark = ","),
                format(sum(fafb.meta$dcv_count, na.rm = TRUE), big.mark = ",")),
        "dcv_density = dcv_count / cable_length.")

# Ensure DCV columns are numeric
fafb.meta <- fafb.meta %>%
  dplyr::mutate(
    soma_dcv_density = as.numeric(soma_dcv_density),
    dcv_density = as.numeric(dcv_density),
    soma_dcv_count = as.numeric(soma_dcv_count),
    dcv_count = as.numeric(dcv_count)
  )

# ---- 6b. NP kind carve-out: OFF by default (R/startup/np_carveout.R) ----
# Soma and whole-cell density/count use ALL detections; these calls only copy them to *_all.
# DCV_NP_CARVEOUT=1 re-applies the fafbsomav2 / fafbcellv2 NP shares for comparison, with a warning.
if (!exists("np_carveout")) source("R/startup/np_carveout.R")
fafb.meta <- np_carveout(fafb.meta, "fafbsomav2", by = "root_783", key = "root_id",
                         dens = "soma_dcv_density", count = "soma_dcv_count")
fafb.meta <- np_carveout(fafb.meta, "fafbcellv2", by = "root_783", key = "root_id",
                         dens = "dcv_density", count = "dcv_count", mode = "cell")

# ---- 7. NA-out soma DCV fields for neurons with no soma in the volume ----
# FAFB labels ISN flow "intrinsic"; it is afferent (ASB, 2026-10-19), so relabel it here.
.isn <- fafb.meta$cell_type %in% "ISN" & !fafb.meta$flow %in% "afferent"
if (any(.isn)) {
  message("fafb_load_meta: relabelled ", sum(.isn), " ISN neuron(s) flow -> afferent (FAFB annotation error)")
  fafb.meta$flow[.isn] <- "afferent"
}
rm(.isn)
# No soma in volume = ascending super_class (soma in the VNC) or flow "afferent". NOT super_class
# "sensory" (ASB, 2026-10-19): sensory neurons with a brain soma (ISNs, AC thermosensors) keep
# their score. Columns that are not loaded (optional supplement CSV) are skipped with a warning.
.no_soma_cols <- c("soma_dcv_density", "soma_dcv_count", "soma_volume")
.have <- intersect(.no_soma_cols, names(fafb.meta))
.absent <- setdiff(.no_soma_cols, .have)
if (length(.absent))
  warning("fafb_load_meta: the no-soma NA-out is SKIPPING ", paste(.absent, collapse = ", "),
          " because those columns are not loaded (see the supplement-CSV note above). Any ",
          "analysis using them will silently include neurons whose soma is outside the ",
          "volume, which is the exact filter this step exists to apply.", call. = FALSE)
fafb.meta <- fafb.meta %>%
  dplyr::mutate(.no_soma = grepl("ascending", super_class) | flow %in% "afferent") %>%
  dplyr::mutate(dplyr::across(dplyr::any_of(.have),
                              ~ dplyr::if_else(.no_soma, NA_real_, as.numeric(.x)))) %>%
  dplyr::select(-.no_soma)
rm(.no_soma_cols, .have, .absent)

# ---- 7a. NP-DCV soma density (ASB 2026-11-28, ROADMAP §790): the metric the DCV-rich threshold is fitted on ----
# soma_np_dcv_density = soma_dcv_density x NP share (R/startup/np_dcv_density.R); after the NA-out above, so the exclusions carry.
if (!exists("attach_np_dcv_density")) source("R/startup/np_dcv_density.R")
fafb.meta <- attach_np_dcv_density(fafb.meta, "fafb", id_col = "root_783", dens_col = "soma_dcv_density",
                                   out_col = "soma_np_dcv_density", share_col = "soma_np_share")

# ---- 7b. Resolve FAFB's "SA_" labels against BANC, or drop them (ASB, 2026-08-11) ----
# "SA_<tract>_<nerve>_<n>" names a nerve bundle, not a cell type (it can pool sensory and
# ascending neurons). Each neuron takes its BANC cell type via fafb_match, precomputed by
# R/process/sa_celltype_resolution.R (BANC cannot be loaded here without a circular dependency);
# unresolved neurons get cell_type NA.
SA_MAP <- "data/fafb/fafb_sa_celltype_from_banc.csv"
if (any(grepl("^SA_", fafb.meta$cell_type))) {
  if (!file.exists(SA_MAP)) {
    warning("fafb_load_meta: ", SA_MAP, " is ABSENT, so FAFB's SA_ nerve-bundle labels are ",
            "being left AS THEY ARE -- they will appear as if they were cell types. Run ",
            "Rscript R/process/sa_celltype_resolution.R to resolve them.", call. = FALSE)
  } else {
    .sa <- readr::read_csv(SA_MAP, show_col_types = FALSE,
                           col_types = readr::cols(root_783 = "c", .default = readr::col_guess()))
    .before <- sum(grepl("^SA_", fafb.meta$cell_type))
    fafb.meta <- fafb.meta %>%
      dplyr::left_join(.sa %>% dplyr::select(root_783, banc_cell_type),
                       by = c(root_783 = "root_783")) %>%
      dplyr::mutate(
        cell_type = dplyr::case_when(
          !grepl("^SA_", cell_type)        ~ cell_type,
          !is.na(banc_cell_type)           ~ banc_cell_type,
          TRUE                             ~ NA_character_)) %>%
      dplyr::select(-banc_cell_type)
    .kept <- sum(!is.na(.sa$banc_cell_type))
    message(sprintf("SA_ labels resolved against BANC: %d of %d given their BANC cell type, %d dropped to NA",
                    .kept, .before, .before - .kept))
    # BANC's own SA placeholders (SApp/SAxx) stand, but are reported as unidentified
    .ph <- sum(grepl("^SA", .sa$banc_cell_type), na.rm = TRUE)
    if (.ph) message(sprintf("  NB %d of those are BANC's own SA placeholders, not identified types", .ph))
    rm(.sa, .before, .kept, .ph)
  }
}

# ---- 8. Neuropeptide annotations ----
# known_peptides / known_peptides_evidence come from the truth-derived peptide map
# (R/process/build_np_labels.R), keyed on FAFB cell_type, the same truth BANC joins via
# fafb_cell_type. neuropeptide_verified prefers the map and falls back to the GCS value (display
# only; the DCV-rich filter uses known_peptides_evidence, which is map-only).
pep.map.path <- "data/fafb/fafb_783_peptide_map.csv"
if (file.exists(pep.map.path)) {
  # One row per cell_type, preferring a protein_expression row when a type has several
  pep.map <- readr::read_csv(pep.map.path, col_types = readr::cols(.default = "c")) %>%
    dplyr::select(cell_type, known_peptides, known_peptides_evidence,
                  map_neuropeptide_verified = neuropeptide_verified) %>%
    dplyr::arrange(cell_type, known_peptides_evidence != "protein_expression") %>%
    dplyr::distinct(cell_type, .keep_all = TRUE)

  # Drop any pre-existing peptide columns to avoid a silent .x/.y collision on join.
  fafb.meta <- fafb.meta %>%
    dplyr::select(-dplyr::any_of(c("known_peptides", "known_peptides_evidence"))) %>%
    dplyr::left_join(pep.map, by = "cell_type")

  if ("neuropeptide_verified" %in% colnames(fafb.meta)) {
    fafb.meta$neuropeptide_verified <- dplyr::coalesce(fafb.meta$map_neuropeptide_verified,
                                                     fafb.meta$neuropeptide_verified)
  } else {
    fafb.meta$neuropeptide_verified <- fafb.meta$map_neuropeptide_verified
  }
  fafb.meta$map_neuropeptide_verified <- NULL

  message("Neuropeptide annotations from peptide map: ",
          sum(!is.na(fafb.meta$known_peptides) & fafb.meta$known_peptides != ""),
          " neurons with known_peptides")
} else {
  fafb.meta$known_peptides <- NA_character_
  fafb.meta$known_peptides_evidence <- NA_character_
  message("Note: FAFB peptide map not found (", pep.map.path, "); known_peptides set to NA")
}

# ---- 9. Compute derived columns ----

# Hemilineage
fafb.meta <- fafb.meta %>%
  dplyr::mutate(ito_lee_hemilineage = ifelse(grepl("prim|Prim", hemilineage),
                                              "putative_primary", hemilineage))

# Percentile brackets for soma DCV density
fafb.meta <- fafb.meta %>%
  dplyr::mutate(
    soma_dcv_99 = soma_dcv_density >= quantile(soma_dcv_density, 0.99, na.rm = TRUE),
    soma_dcv_95 = soma_dcv_density >= quantile(soma_dcv_density, 0.95, na.rm = TRUE),
    soma_dcv_75 = soma_dcv_density >= quantile(soma_dcv_density, 0.75, na.rm = TRUE),
    soma_dcv_50 = soma_dcv_density >= quantile(soma_dcv_density, 0.50, na.rm = TRUE),
    soma_dcv_25 = soma_dcv_density >= quantile(soma_dcv_density, 0.25, na.rm = TRUE),
    soma_dcv_05 = soma_dcv_density >= quantile(soma_dcv_density, 0.05, na.rm = TRUE),
    soma_dcv_01 = soma_dcv_density >= quantile(soma_dcv_density, 0.01, na.rm = TRUE)
  ) %>%
  dplyr::mutate(soma_dcv_bracket = dplyr::case_when(
    # unmeasured is NA, not "<1st"
    is.na(soma_dcv_density) ~ NA_character_,
    soma_dcv_99 ~ "99th",
    soma_dcv_95 ~ "95th",
    soma_dcv_75 ~ "75th",
    soma_dcv_50 ~ "50th",
    soma_dcv_25 ~ "25th",
    soma_dcv_05 ~ "5th",
    soma_dcv_01 ~ "1st",
    TRUE ~ "<1st"
  ))

# Percentile brackets for cell DCV density
fafb.meta <- fafb.meta %>%
  dplyr::mutate(
    dcv_99 = dcv_density >= quantile(dcv_density, 0.99, na.rm = TRUE),
    dcv_95 = dcv_density >= quantile(dcv_density, 0.95, na.rm = TRUE),
    dcv_75 = dcv_density >= quantile(dcv_density, 0.75, na.rm = TRUE),
    dcv_50 = dcv_density >= quantile(dcv_density, 0.50, na.rm = TRUE),
    dcv_25 = dcv_density >= quantile(dcv_density, 0.25, na.rm = TRUE),
    dcv_05 = dcv_density >= quantile(dcv_density, 0.05, na.rm = TRUE),
    dcv_01 = dcv_density >= quantile(dcv_density, 0.01, na.rm = TRUE)
  ) %>%
  dplyr::mutate(dcv_bracket = dplyr::case_when(
    is.na(dcv_density) ~ NA_character_,   # unmeasured is not "lowest"
    dcv_99 ~ "99th",
    dcv_95 ~ "95th",
    dcv_75 ~ "75th",
    dcv_50 ~ "50th",
    dcv_25 ~ "25th",
    dcv_05 ~ "5th",
    dcv_01 ~ "1st",
    TRUE ~ "<1st"
  ))

# Per-cell-type mean density and summed count; an all-NA cell type stays NA (not NaN or 0)
.mean_or_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
.sum_or_na  <- function(x) if (all(is.na(x))) NA_real_ else sum(x, na.rm = TRUE)

fafb.meta <- fafb.meta %>%
  dplyr::group_by(cell_type) %>%
  dplyr::mutate(
    soma_dcv_density_ct_mean = .mean_or_na(soma_dcv_density),
    soma_dcv_count_ct_sum    = .sum_or_na(soma_dcv_count),
    dcv_density_ct_mean      = .mean_or_na(dcv_density),
    dcv_count_ct_sum         = .sum_or_na(dcv_count)
  ) %>%
  dplyr::ungroup()

# Cell-type level brackets
fafb.meta <- fafb.meta %>%
  dplyr::mutate(
    soma_dcv_ct_99 = soma_dcv_density_ct_mean >= quantile(soma_dcv_density_ct_mean, 0.99, na.rm = TRUE),
    soma_dcv_ct_95 = soma_dcv_density_ct_mean >= quantile(soma_dcv_density_ct_mean, 0.95, na.rm = TRUE),
    soma_dcv_ct_75 = soma_dcv_density_ct_mean >= quantile(soma_dcv_density_ct_mean, 0.75, na.rm = TRUE),
    soma_dcv_ct_50 = soma_dcv_density_ct_mean >= quantile(soma_dcv_density_ct_mean, 0.50, na.rm = TRUE),
    soma_dcv_ct_25 = soma_dcv_density_ct_mean >= quantile(soma_dcv_density_ct_mean, 0.25, na.rm = TRUE),
    soma_dcv_ct_05 = soma_dcv_density_ct_mean >= quantile(soma_dcv_density_ct_mean, 0.05, na.rm = TRUE),
    soma_dcv_ct_01 = soma_dcv_density_ct_mean >= quantile(soma_dcv_density_ct_mean, 0.01, na.rm = TRUE)
  ) %>%
  dplyr::mutate(soma_dcv_ct_bracket = dplyr::case_when(
    is.na(soma_dcv_density_ct_mean) ~ NA_character_,   # unmeasured is not "lowest"
    soma_dcv_ct_99 ~ "99th",
    soma_dcv_ct_95 ~ "95th",
    soma_dcv_ct_75 ~ "75th",
    soma_dcv_ct_50 ~ "50th",
    soma_dcv_ct_25 ~ "25th",
    soma_dcv_ct_05 ~ "5th",
    soma_dcv_ct_01 ~ "1st",
    TRUE ~ "<1st"
  )) %>%
  dplyr::mutate(
    dcv_ct_99 = dcv_density_ct_mean >= quantile(dcv_density_ct_mean, 0.99, na.rm = TRUE),
    dcv_ct_95 = dcv_density_ct_mean >= quantile(dcv_density_ct_mean, 0.95, na.rm = TRUE),
    dcv_ct_75 = dcv_density_ct_mean >= quantile(dcv_density_ct_mean, 0.75, na.rm = TRUE),
    dcv_ct_50 = dcv_density_ct_mean >= quantile(dcv_density_ct_mean, 0.50, na.rm = TRUE),
    dcv_ct_25 = dcv_density_ct_mean >= quantile(dcv_density_ct_mean, 0.25, na.rm = TRUE),
    dcv_ct_05 = dcv_density_ct_mean >= quantile(dcv_density_ct_mean, 0.05, na.rm = TRUE),
    dcv_ct_01 = dcv_density_ct_mean >= quantile(dcv_density_ct_mean, 0.01, na.rm = TRUE)
  ) %>%
  dplyr::mutate(dcv_ct_bracket = dplyr::case_when(
    is.na(dcv_density_ct_mean) ~ NA_character_,   # unmeasured is not "lowest"
    dcv_ct_99 ~ "99th",
    dcv_ct_95 ~ "95th",
    dcv_ct_75 ~ "75th",
    dcv_ct_50 ~ "50th",
    dcv_ct_25 ~ "25th",
    dcv_ct_05 ~ "5th",
    dcv_ct_01 ~ "1st",
    TRUE ~ "<1st"
  ))

# A comma in a cell type name means several candidate types: flag it as uncertain
if ("cell_type" %in% names(fafb.meta))
  fafb.meta$cell_type_uncertain <- grepl(",", fafb.meta$cell_type)
fafb.meta <- as.data.frame(fafb.meta)
message("FAFB fafb.meta ready: ", nrow(fafb.meta), " neurons, ", ncol(fafb.meta), " columns",
        if ("cell_type_uncertain" %in% names(fafb.meta)) sprintf(" (%d uncertain comma-name)", sum(fafb.meta$cell_type_uncertain, na.rm=TRUE)) else "")

# ---- 10. Build fafb.ct.meta (cell-type peptide summary) ----
# Backfill absent annotation columns so summarise() does not error
for (.cl in c("neuropeptide_verified", "neurotransmitter_verified",
              "neurotransmitter_verified_source"))
  if (!.cl %in% names(fafb.meta)) fafb.meta[[.cl]] <- NA_character_

fafb.ct.meta <- fafb.meta %>%
  dplyr::filter(!is.na(known_peptides)) %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(
    known_peptides = dplyr::first(known_peptides),
    known_peptides_evidence = dplyr::first(known_peptides_evidence),
    neuropeptide_verified = dplyr::first(neuropeptide_verified),
    neurotransmitter_verified = dplyr::first(neurotransmitter_verified),
    neurotransmitter_verified_source = dplyr::first(neurotransmitter_verified_source),
    .groups = "drop"
  ) %>%
  as.data.frame()
message("FAFB fafb.ct.meta: ", nrow(fafb.ct.meta), " cell types with known peptides")

# ---- 11. FAFB Connectivity ----

# Simple edgelist: local cache, else stream from GCS and cache (NULL if both fail)
fafb.edgelist.path <- file.path(local_data_root, "fafb", "fafb_783_simple_edgelist.feather")
if (file.exists(fafb.edgelist.path)) {
  fafb.edgelist <- arrow::read_feather(fafb.edgelist.path)
  message("FAFB edgelist loaded from local cache (n = ", nrow(fafb.edgelist), " connections)")
} else {
  tryCatch({
    gcs_fs <- setup_gcs_filesystem()
    fafb.edgelist <- read_feather_smart(
      construct_path(gcs_data_path, "fafb_783", "edgelist_simple"),
      gcs_filesystem = gcs_fs
    )
    dir.create(dirname(fafb.edgelist.path), showWarnings = FALSE, recursive = TRUE)
    arrow::write_feather(fafb.edgelist, fafb.edgelist.path)
    message("FAFB edgelist streamed from GCS and cached locally (n = ", nrow(fafb.edgelist), " connections)")
  }, error = function(e) {
    message("Note: Could not load FAFB edgelist: ", e$message)
    message("To download manually: gsutil -m cp ",
            construct_path(gcs_data_path, "fafb_783", "edgelist_simple"), " ", fafb.edgelist.path)
    fafb.edgelist <<- NULL
  })
}
