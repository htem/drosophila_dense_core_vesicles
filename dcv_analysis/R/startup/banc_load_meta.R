# BANC metadata loader (sourced by R/startup/load_meta.R). Builds:
#   banc.dcv      -- annotated, DCV-scored BANC neurons, keyed `banc_id` (= nucleus_id), with
#                    soma DCV density/count, annotations, positions (nm) and known peptides;
#   banc.dcv.all  -- every DCV-scored neuron incl. unannotated ones (maps, percentiles);
#   banc.meta / banc.meta.all -- annotations with a nucleus / all annotations (incl. afferents).
# Inputs: KMD's v2 soma DCV export (GCS dcv/), the banc_888 meta feather (GCS), and the peptide
# maps data/banc/banc_888_peptide_map.csv and data/derived/known_peptides/manc_cell_type_peptide_map.csv.

###############
## BANC DCV ###
###############

# Soma DCV export, v2 (joint soma + whole-cell model; ASB approved 2026-10-23).
# `dcv_density_score` = DCV volume / cytoplasm volume (nucleus removed); `soma_vol_nm3` is in nm^3.
# The metric differs from older exports, so the DCV-rich threshold is refit for it
# (R/process/compute_threshold.R), never carried over.
banc.dcv.name <- "banc_888_soma_dcv_density_scores_v2.parquet"
banc.dcv.gcs <- paste0("gs://brain-and-nerve-cord_exports/dcv/", banc.dcv.name)
banc.dcv.cache <- file.path(local_data_root, "banc", banc.dcv.name)
# cast in arrow, never in R: a uint64 id that reaches R as a double has lost its last digits
.read_banc_dcv <- function(f)
  arrow::read_parquet(f, as_data_frame = FALSE) %>%
    dplyr::mutate(nucleus_id = cast(cast(nucleus_id, arrow::int64()), arrow::utf8()),
                  banc_888_id = cast(cast(banc_888_id, arrow::int64()), arrow::utf8())) %>%
    dplyr::collect()
if (file.exists(banc.dcv.cache)) {
  banc.dcv <- .read_banc_dcv(banc.dcv.cache)
  message("BANC DCV data loaded from cache: ", banc.dcv.cache, " (n = ", nrow(banc.dcv), ")")
} else {
  tryCatch({
    gcs_fs <- setup_gcs_filesystem()
    gcs_path_clean <- sub("^gs://", "", banc.dcv.gcs)
    tmp <- tempfile(fileext = ".parquet")
    gcs_file <- gcs_fs$open(gcs_path_clean, "rb")
    py_bytes <- gcs_file$read()
    gcs_file$close()
    builtins <- reticulate::import_builtins()
    out_file <- builtins$open(tmp, "wb")
    out_file$write(py_bytes)
    out_file$close()
    dir.create(dirname(banc.dcv.cache), showWarnings = FALSE, recursive = TRUE)
    file.copy(tmp, banc.dcv.cache, overwrite = TRUE)
    banc.dcv <- .read_banc_dcv(banc.dcv.cache)
    unlink(tmp)
    message("BANC DCV data downloaded from GCS and cached (n = ", nrow(banc.dcv), ")")
  }, error = function(e) {
    stop("BANC DCV: could not read the v2 soma export from the local cache (", banc.dcv.cache,
         ") or from GCS (", banc.dcv.gcs, "): ", conditionMessage(e), ". Only the v2 export is ",
         "supported; run `gcloud auth application-default login` or copy the file into the cache.",
         call. = FALSE)
  })
}

# Rename to the project's column names. `banc_soma_dcv_count` is the 3D vesicle count (as in
# FAFB); the z-slice count (`dcv_2d_count`, ~1.2-1.4x higher) is kept as `banc_soma_dcv_count_2d`.
.banc_dcv_need <- c("nucleus_id", "banc_888_id", "soma_vol_nm3", "dcv_2d_count", "dcv_3d_count",
                    "dcv_density_score")
.banc_dcv_miss <- setdiff(.banc_dcv_need, names(banc.dcv))
if (length(.banc_dcv_miss))
  stop("BANC DCV: ", banc.dcv.cache, " lacks column(s) ", paste(.banc_dcv_miss, collapse = ", "),
       ", so it is not the v2 soma export. Delete the cache and re-fetch ", banc.dcv.gcs, ".",
       call. = FALSE)
rm(.banc_dcv_need, .banc_dcv_miss)
banc.dcv <- banc.dcv %>%
  dplyr::mutate(nucleus_id = as.character(nucleus_id),
                banc_888_id = as.character(banc_888_id),
                banc_soma_volume = soma_vol_nm3 / 1e9,
                banc_soma_dcv_count_2d = dcv_2d_count) %>%
  dplyr::rename(banc_id = nucleus_id,
                banc_soma_dcv_count = dcv_3d_count,
                banc_soma_dcv_density = dcv_density_score)
message("BANC DCV data ready: ", nrow(banc.dcv), " neurons")

# De-duplicate: keep the highest DCV density per nucleus (a safety net; not expected).
n.dup <- sum(duplicated(banc.dcv$banc_id))
if (n.dup > 0) {
  banc.dcv <- banc.dcv %>%
    dplyr::group_by(banc_id) %>%
    dplyr::slice_max(banc_soma_dcv_density, n = 1, with_ties = FALSE) %>%
    dplyr::ungroup()
  message("De-duplicated ", n.dup, " rows with duplicate nucleus_ids")
}
# NP kind carve-out: OFF by default -- banc_soma_dcv_density uses ALL detections; this call only copies
# it to *_all. DCV_NP_CARVEOUT=1 re-applies the `bancsoma` NP shares for comparison, with a warning. See R/startup/np_carveout.R.
if (!exists("np_carveout")) source("R/startup/np_carveout.R")
banc.dcv <- np_carveout(banc.dcv, "bancsoma", by = "banc_id", key = "nucleus_id",
                        dens = "banc_soma_dcv_density", count = "banc_soma_dcv_count")
# BANC version: banc_888 is canonical (connectome-agents datasets.py). Never banc_746.
banc.version <- "banc_888"

# Annotation cache. Must be version-scoped, or a version bump silently serves the old vintage.
banc.cache.path <- file.path(local_data_root, "banc", paste0(banc.version, "_annotations_cache.feather"))
if (!file.exists(banc.cache.path) &&
    file.exists(file.path("data/banc", paste0(banc.version, "_annotations_cache.feather")))) {
  banc.cache.path <- file.path("data/banc", paste0(banc.version, "_annotations_cache.feather"))
}

# BANC meta: the Harvard Dataverse copy plus the spiracle labels only the GCS copy has
# (ASB 2026-11-02). python/process/merge_banc_meta.py builds it; data/sources/data_sources.csv lists the sources.
banc.meta.file <- paste0(banc.version, "_meta.feather")

# Annotation columns to keep (root_id is handled separately; nucleus_id is the DCV join key).
# banc_888 notes: the v888 id is `banc_888_id` (`root_888` differs on a few rows -- not
# interchangeable); its `root_id` is the LIVE root (set aside by normalise_root_id());
# `neurotransmitter_predicted` stands in for `top_nt`. Add columns here rather than re-reading
# the raw feather.
annot.cols <- c("root_id_live",
                "cell_type", "super_class", "cell_class", "cell_sub_class",
                "flow", "side", "hemilineage",
                "region", "nerve", "nucleus_id",
                "root_position_nm", "position",
                "neuropeptide_verified", "neurotransmitter_predicted",
                "fafb_cell_type", "manc_cell_type",
                "volume_nm3",
                # --- cross-dataset correspondence (fafb_match: per-neuron FAFB match)
                "fafb_match", "fafb_nblast_match", "manc_match", "hemibrain_match",
                # --- VNC anatomy / targets
                "neuromere", "body_part_sensory", "body_part_effector", "peripheral_target_type",
                "cell_function", "cell_function_detailed",
                # --- connectivity clustering (AN/DN super_cluster labels in circuit diagrams)
                "super_cluster",
                # --- morphology + connectivity summaries (avoid re-deriving from the edgelist)
                "l2_cable_length_um", "segregation_index", "input_connections", "output_connections",
                "mitochondria", "mitochondria_volume",
                # --- provenance / QC
                "proofread", "status", "neurotransmitter_verified", "neurotransmitter_score")

# Rename the data frame's root id column to `root_id`. If both `banc_888_id` and `root_id` exist,
# `banc_888_id` wins and the other is kept as `root_id_live`: banc_888's `root_id` is the LIVE root,
# which differs for every neuron edited since v888, and every v888 product (edgelist, influence
# operators, skeletons) is keyed on `banc_888_id`. Joining on the live id silently drops them.
normalise_root_id <- function(df) {
  cns <- colnames(df)
  vid <- paste0(banc.version, "_id")
  if (vid %in% cns && "root_id" %in% cns) {
    n.diff <- sum(as.character(df[[vid]]) != as.character(df[["root_id"]]), na.rm = TRUE)
    if (n.diff > 0)
      message("  normalise_root_id: `root_id` differs from `", vid, "` for ",
              format(n.diff, big.mark = ","), " of ", format(nrow(df), big.mark = ","),
              " rows (a live root); keying on `", vid, "` and keeping the other as `root_id_live`")
    df <- dplyr::rename(df, root_id_live = root_id)
    df <- dplyr::rename(df, root_id = !!rlang::sym(vid))
    return(df)
  }
  if ("root_id" %in% cns) return(df)
  id.candidates <- c(vid, "pt_root_id", "root_888", "segment_id")
  for (cand in id.candidates) {
    if (cand %in% cns) {
      df <- dplyr::rename(df, root_id = !!rlang::sym(cand))
      return(df)
    }
  }
  return(df)
}

# Load BANC annotations, trying in order: (1) versioned GCS meta; (2) live banctable_query, opt-in
# via options(dcv.banc.live = TRUE) and interactive only (it blocks on SeaTable auth, and it is
# unversioned, so figures would not reproduce); (3) a retry of the GCS read; (4) the local cache;
# (5) bancr::banc_codex_annotations().
banc.annotations.loaded <- FALSE
# TRUE once annotations come from a LIVE source (step 2 or 5): those are never written to the versioned cache.
banc.annotations.live <- FALSE

# 1: versioned meta (primary)
if (!banc.annotations.loaded) {
  tryCatch({
    banc.meta <- arrow::read_feather(dcv_source_file(banc.meta.file))
    banc.meta <- normalise_root_id(banc.meta)
    if ("root_id" %in% colnames(banc.meta)) {
      banc.meta <- banc.meta %>% dplyr::select(root_id, dplyr::any_of(annot.cols))
      dir.create(dirname(banc.cache.path), showWarnings = FALSE, recursive = TRUE)
      arrow::write_feather(banc.meta, banc.cache.path)
      message("BANC annotations from merged ", banc.version, " meta (n = ", nrow(banc.meta), ") and cached.")
      banc.annotations.loaded <- TRUE
    } else {
      message("Note: ", banc.version, " meta has no recognisable root ID column.")
    }
  }, error = function(e) {
    warning("BANC annotations: the versioned ", banc.version, " meta (", banc.meta.file, ") could not be read (",
            conditionMessage(e), "); falling back to a retry, then the local cache ", banc.cache.path,
            ", then live sources.", call. = FALSE)
  })
}

# 2: banctable_query -- opt-in, interactive only; live ids, so not cached.
if (!banc.annotations.loaded && isTRUE(getOption("dcv.banc.live", FALSE)) &&
    interactive() && requireNamespace("bancr", quietly = TRUE)) {
  tryCatch({
    banc.meta <- bancr::banctable_query()
    banc.meta <- normalise_root_id(banc.meta)
    if ("root_id" %in% colnames(banc.meta)) {
      banc.meta <- banc.meta %>% dplyr::select(root_id, dplyr::any_of(annot.cols))
      tryCatch({
        banc.meta <- bancr::banc_updateids(banc.meta)
      }, error = function(e) {
        message("Note: banc_updateids() failed (", e$message, "); using IDs as-is.")
      })
      warning("BANC annotations loaded via banctable_query (n = ", nrow(banc.meta),
              "): LIVE and unversioned, not the ", banc.version, " meta, so figures will not reproduce. ",
              "Not cached, to avoid poisoning the ", banc.version, " cache.", call. = FALSE)
      banc.annotations.loaded <- TRUE
      banc.annotations.live <- TRUE
    }
  }, error = function(e) {
    message("Note: banctable_query() failed: ", e$message)
  })
}

# 3: retry the read after re-sourcing gcs_functions.R
if (!banc.annotations.loaded) {
  tryCatch({
    source("R/startup/gcs_functions.R")
    banc.meta <- arrow::read_feather(dcv_source_file(banc.meta.file))
    banc.meta <- normalise_root_id(banc.meta)
    if ("root_id" %in% colnames(banc.meta)) {
      banc.meta <- banc.meta %>%
        dplyr::select(root_id, dplyr::any_of(annot.cols))
      arrow::write_feather(banc.meta, banc.cache.path)
      message("BANC annotations loaded on retry (n = ", nrow(banc.meta), ") and cached.")
      banc.annotations.loaded <- TRUE
    } else {
      message("Note: GCS metadata had no recognisable root ID column.")
    }
  }, error = function(e) {
    warning("BANC annotations: the retry of the versioned ", banc.version, " meta (", banc.meta.file,
            ") also failed (", conditionMessage(e), "); falling back to the local cache ", banc.cache.path,
            " if present, else live bancr::banc_codex_annotations().", call. = FALSE)
  })
}

# 4: local cache -- accepted only if it has root_id and nucleus_id
if (!banc.annotations.loaded && file.exists(banc.cache.path)) {
  tryCatch({
    banc.meta <- arrow::read_feather(banc.cache.path)
    if ("root_id" %in% colnames(banc.meta) && "nucleus_id" %in% colnames(banc.meta)) {
      warning("BANC annotations fell back from the versioned ", banc.version, " meta (", banc.meta.file,
              ") to the local cache ", banc.cache.path, " (written ", format(file.mtime(banc.cache.path)),
              "), which may be stale.", call. = FALSE)
      banc.annotations.loaded <- TRUE
    } else {
      missing <- setdiff(c("root_id", "nucleus_id"), colnames(banc.meta))
      message("Note: Cached BANC annotations missing ", paste(missing, collapse = ", "), "; skipping cache.")
    }
  }, error = function(e) {
    message("Note: Could not load cached BANC annotations: ", e$message)
  })
}

# 5: banc_codex_annotations (last resort)
if (!banc.annotations.loaded && requireNamespace("bancr", quietly = TRUE)) {
  tryCatch({
    banc.meta <- bancr::banc_codex_annotations()
    banc.meta <- normalise_root_id(banc.meta)
    if ("root_id" %in% colnames(banc.meta)) {
      banc.meta <- banc.meta %>%
        dplyr::select(root_id, dplyr::any_of(annot.cols))
      # LIVE annotations: never written to the versioned cache (a later run would read them as the snapshot).
      warning("BANC annotations fell back from the versioned ", banc.version, " meta to LIVE ",
              "bancr::banc_codex_annotations() (n = ", nrow(banc.meta), "): unversioned, so figures will not ",
              "reproduce; NOT cached. Fix the versioned meta (data/sources/data_sources.csv) instead.", call. = FALSE)
      banc.annotations.loaded <- TRUE
      banc.annotations.live <- TRUE
    } else {
      message("Note: banc_codex_annotations() returned no recognisable root ID column.")
    }
  }, error = function(e) {
    message("Note: banc_codex_annotations() failed: ", e$message)
  })
}

# Join annotations to DCV data if available
if (banc.annotations.loaded) {
  # Ensure root_id column exists (banc_updateids may rename it)
  banc.meta <- normalise_root_id(banc.meta)
  if (!"root_id" %in% colnames(banc.meta)) {
    warning("BANC annotations loaded but root_id column missing after processing; skipping join.")
    banc.annotations.loaded <- FALSE
  }
}
# If annotations loaded but nucleus_id missing, try to recover it via banc_nuclei()
if (banc.annotations.loaded && !"nucleus_id" %in% colnames(banc.meta)) {
  message("Note: annotations lack nucleus_id; attempting recovery via banc_nuclei()...")
  tryCatch({
    nuc.map <- bancr::banc_nuclei(rootids = as.character(banc.meta$root_id))
    nuc.map <- nuc.map %>%
      dplyr::select(root_id = pt_root_id, nucleus_id = id) %>%
      dplyr::mutate(root_id = as.character(root_id), nucleus_id = as.character(nucleus_id)) %>%
      dplyr::distinct(root_id, .keep_all = TRUE)
    banc.meta <- banc.meta %>%
      dplyr::mutate(root_id = as.character(root_id)) %>%
      dplyr::left_join(nuc.map, by = "root_id")
    message("Recovered nucleus_id for ", sum(!is.na(banc.meta$nucleus_id)), " / ", nrow(banc.meta), " annotations")
    # Re-cache with nucleus_id -- never from a LIVE source (a later run would read it as the versioned snapshot)
    if (!isTRUE(banc.annotations.live)) {
      arrow::write_feather(banc.meta, banc.cache.path)
      message("Updated cache with nucleus_id")
    } else {
      warning("BANC annotations are LIVE (banctable_query/codex), so the nucleus_id-recovered table is NOT written ",
              "to the versioned cache ", banc.cache.path, ".", call. = FALSE)
    }
  }, error = function(e) {
    warning("Could not recover nucleus_id: ", e$message, "; BANC annotations are not used.")
    banc.annotations.loaded <<- FALSE   # <<-: a plain <- here would only set the handler's own copy
  })
}
if (banc.annotations.loaded) {
  # Ensure join columns are the same type
  banc.dcv$banc_id <- as.character(banc.dcv$banc_id)
  banc.meta$nucleus_id <- as.character(banc.meta$nucleus_id)

  # Keep the full table as banc.meta.all BEFORE the nucleus filter below: that filter drops
  # neurons with out-of-volume somata, i.e. nearly all sensory/afferent neurons. Use
  # banc.meta.all for anything that must see afferents.
  banc.meta.all <- banc.meta

  # banc.meta: annotations with a nucleus, one row per nucleus_id (first kept).
  banc.meta <- banc.meta %>%
    dplyr::filter(!is.na(nucleus_id), nucleus_id != "") %>%
    dplyr::distinct(nucleus_id, .keep_all = TRUE)
  message(sprintf("banc.meta: %s rows with a nucleus (for DCV joins); banc.meta.all keeps all %s annotations incl. %s sensory/afferent with no in-volume soma",
                  format(nrow(banc.meta), big.mark = ","), format(nrow(banc.meta.all), big.mark = ","),
                  format(sum(grepl("sensory", banc.meta.all$super_class) |
                             banc.meta.all$flow %in% "afferent", na.rm = TRUE), big.mark = ",")))

  # banc_888 has no `top_nt`; downstream code (violins, cotransmission bias) expects it.
  if (!"top_nt" %in% colnames(banc.meta) && "neurotransmitter_predicted" %in% colnames(banc.meta)) {
    banc.meta$top_nt <- banc.meta$neurotransmitter_predicted
    message("  mapped neurotransmitter_predicted -> top_nt (banc_888 has no top_nt)")
  }

  # Both tables carry `banc_888_id`. Check they agree on every shared nucleus (stop if not --
  # that is an upstream data problem), then drop the DCV copy so the join does not collide.
  if ("banc_888_id" %in% colnames(banc.meta) && "banc_888_id" %in% colnames(banc.dcv)) {
    .chk <- dplyr::inner_join(
      dplyr::transmute(banc.dcv, nucleus_id = as.character(banc_id),
                       .dcv_id = as.character(banc_888_id)),
      dplyr::transmute(banc.meta, nucleus_id = as.character(nucleus_id),
                       .meta_id = as.character(banc_888_id)),
      by = "nucleus_id")
    .chk <- .chk[!is.na(.chk$.dcv_id) & !is.na(.chk$.meta_id) &
                 nzchar(.chk$.dcv_id) & nzchar(.chk$.meta_id), ]
    .bad <- sum(.chk$.dcv_id != .chk$.meta_id)
    if (.bad > 0)
      stop("banc_888_id DISAGREES between the DCV export and the annotations for ", .bad,
           " of ", nrow(.chk), " shared nuclei. These are meant to be the same root id, so a ",
           "disagreement is a data problem upstream -- not something to resolve by dropping ",
           "one copy. Compare the v2 DCV export (", banc.dcv.cache, ") against the ",
           "annotation cache before going further.", call. = FALSE)
    banc.dcv <- dplyr::select(banc.dcv, -banc_888_id)
    message("  banc_888_id: identical in the DCV export and the annotations over ",
            format(nrow(.chk), big.mark = ","),
            " shared nuclei; kept the annotations' copy for the join")
    rm(.chk, .bad)
  }

  # Stop on any other shared column: .x/.y suffixes would silently disable the
  # `if ("super_class" %in% colnames(...))` guards below (glia filter, afferent NA-out).
  .clash <- intersect(setdiff(colnames(banc.meta), "nucleus_id"),
                      setdiff(colnames(banc.dcv), "banc_id"))
  if (length(.clash) > 0) {
    stop("BANC annotation join would collide on: ", paste(.clash, collapse = ", "),
         ". dplyr would create .x/.y suffixes and silently disable the downstream ",
         "column guards. Resolve the duplicate columns before joining.")
  }

  banc.dcv <- banc.dcv %>%
    dplyr::left_join(banc.meta, by = c("banc_id" = "nucleus_id"))

  # Carry root_id from annotations into banc.dcv for downstream compatibility
  if ("root_id" %in% colnames(banc.dcv)) {
    banc.dcv$banc_root_id <- as.character(banc.dcv$root_id)
  }
  # `banc_root_id` must be the v888 id: compare with the export's `banc_888_id` and stop on
  # mismatch (e.g. a stale cache holding live roots -- delete it and reload).
  if (all(c("banc_root_id", "banc_888_id") %in% colnames(banc.dcv))) {
    .both <- !is.na(banc.dcv$banc_root_id) & !is.na(banc.dcv$banc_888_id) &
             nzchar(banc.dcv$banc_root_id) & nzchar(as.character(banc.dcv$banc_888_id))
    .bad <- sum(banc.dcv$banc_root_id[.both] != as.character(banc.dcv$banc_888_id[.both]))
    # A few nuclei (62 in v2) are claimed by two v888 roots and the export keeps the other one.
    # That is not the live-root failure (thousands of rows), so keep the annotation's root and warn.
    if (.bad > 0 && .bad <= 200) {
      .sw <- which(.both)[banc.dcv$banc_root_id[.both] != as.character(banc.dcv$banc_888_id[.both])]
      warning("BANC DCV: ", .bad, " nuclei carry a different banc_888_id in the DCV export than in ",
              "the annotations (nuclei shared by two v888 roots; v1 listed both). The annotation's ",
              "root is kept for them.", call. = FALSE)
      banc.dcv$banc_888_id[.sw] <- banc.dcv$banc_root_id[.sw]
      .bad <- 0; rm(.sw)
    }
    if (.bad > 0)
      stop("banc_root_id is NOT the ", banc.version, " id for ", format(.bad, big.mark = ","),
           " of ", format(sum(.both), big.mark = ","), " DCV-scored neurons: the annotations' ",
           "root id is a live one. Every join to the v888 edgelist would drop them. If the ",
           "annotations came from a cache, delete ", banc.cache.path, " and reload.",
           call. = FALSE)
    message("  banc_root_id is the ", banc.version, " id for all ",
            format(sum(.both), big.mark = ","), " DCV-scored neurons with both ids")
    rm(.both, .bad)
  }

  # Derive banc_region from annotation region column
  if ("region" %in% colnames(banc.dcv)) {
    banc.dcv$banc_region <- banc.dcv$region
  }

  # ---------------------------------------------------------------------------
  # banc.dcv.all -- every DCV-scored neuron, annotated or not.
  # Dropping rows with no super_class would discard many scored neurons, biased to the
  # reconstructed-but-unannotated LEFT optic lobe, and put a false hole in maps. So unannotated
  # rows are kept if they look like neurons: a predicted transmitter AND >= 1 synapse. Calibrated
  # on BANC's labelled cells, this rejects ~90% of glia and keeps ~96% of neurons; ~10% of
  # unannotated glia still pass (they slightly thicken the low-density tail). Use banc.dcv.all for
  # maps and dataset-wide percentiles only, never for named cell types.
  .num <- function(x) suppressWarnings(as.numeric(x))
  .syn <- if (all(c("input_connections", "output_connections") %in% colnames(banc.dcv))) {
    .num(banc.dcv$input_connections) + .num(banc.dcv$output_connections)
  } else rep(NA_real_, nrow(banc.dcv))
  .has_nt <- if ("neurotransmitter_predicted" %in% colnames(banc.dcv)) {
    !is.na(banc.dcv$neurotransmitter_predicted) & banc.dcv$neurotransmitter_predicted != ""
  } else rep(FALSE, nrow(banc.dcv))
  # Only flag here; the tables are split at the end so both get the NA-out and parsed positions.
  if ("super_class" %in% colnames(banc.dcv)) {
    banc.dcv$annotated <- !is.na(banc.dcv$super_class) &
      !banc.dcv$super_class %in% c("trachea", "glia", "not_a_neuron") &
      (if ("cell_type" %in% colnames(banc.dcv))
         !is.na(banc.dcv$cell_type) & banc.dcv$cell_type != "unknown" else TRUE)
    # Also recover neurons with a neuronal super_class but a missing/"unknown" cell_type: they
    # fail `annotated` but need no glia screen.
    .neuronal_sc <- !is.na(banc.dcv$super_class) &
      !banc.dcv$super_class %in% c("trachea", "glia", "not_a_neuron")
    banc.dcv$neuron_recovered <-
      (is.na(banc.dcv$super_class) & .has_nt & !is.na(.syn) & .syn >= 1) |
      (.neuronal_sc & !banc.dcv$annotated)
    banc.dcv <- banc.dcv %>% dplyr::filter(annotated | neuron_recovered)
  } else {
    banc.dcv$annotated <- TRUE; banc.dcv$neuron_recovered <- FALSE
  }
  # Neurons whose somata are outside the volume cannot carry a real soma DCV score, so NA-out
  # their somatic fields: flow == "afferent" (the neuron enters the volume; soma is peripheral).
  # NOT super_class "sensory" (ASB 2026-10-19): sensory neurons with in-volume somata -- AC
  # (aDT4) thermosensors, SNpp54 -- are `flow = intrinsic` and have a real soma score.
  # BANC annotates SLP444's one neuron sensory/afferent; it is a central-brain neuron with an in-volume soma (ASB, 2026-11-06).
  .slp444 <- banc.dcv$cell_type %in% "SLP444" & banc.dcv$flow %in% "afferent"
  if (any(.slp444)) {
    message("banc_load_meta: relabelled ", sum(.slp444), " SLP444 neuron(s) afferent -> intrinsic (BANC annotation error)")
    banc.dcv$flow[.slp444] <- "intrinsic"
    if ("super_class" %in% colnames(banc.dcv)) banc.dcv$super_class[.slp444] <- "central_brain_intrinsic"
  }
  .slp444_all <- banc.meta.all$cell_type %in% "SLP444" & banc.meta.all$flow %in% "afferent"
  banc.meta.all$flow[.slp444_all] <- "intrinsic"
  banc.meta.all$super_class[.slp444_all] <- "central_brain_intrinsic"
  if ("flow" %in% colnames(banc.dcv)) {
    no_soma <- banc.dcv$flow %in% "afferent"
    banc.dcv <- banc.dcv %>%
      dplyr::mutate(
        banc_soma_dcv_density = dplyr::if_else(no_soma, NA_real_, banc_soma_dcv_density),
        banc_soma_dcv_count = dplyr::if_else(no_soma, NA_real_, banc_soma_dcv_count),
        banc_soma_volume = dplyr::if_else(no_soma, NA_real_, banc_soma_volume)
      )
  } else {
    warning("banc_load_meta: no `flow` column, so the afferent soma-DCV NA-out was SKIPPED -- ",
            "afferent neurons keep soma scores they cannot have.", call. = FALSE)
  }
  # Parse "x, y, z" position strings into an n x 3 numeric matrix (NA row where the string is
  # missing, empty or not three fields). Vectorised: a per-row sapply cost ~8 s per load.
  .parse_pos_mat <- function(pos_str) {
    pos_str <- as.character(pos_str)
    parts <- strsplit(gsub(" ", "", pos_str), ",")
    ok <- !is.na(pos_str) & pos_str != "" & lengths(parts) == 3
    m <- matrix(NA_real_, nrow = length(pos_str), ncol = 3)
    if (any(ok)) m[ok, ] <- matrix(as.numeric(unlist(parts[ok], use.names = FALSE)), ncol = 3, byrow = TRUE)
    m
  }
  # banc_888's nucleus position is `position`, in VOXELS of (4, 4, 45) nm (measured from the
  # median root_position_nm / root_position ratio).
  BANC_VOXEL_NM <- c(4, 4, 45)

  for (v in c("nucleus_x_nm","nucleus_y_nm","nucleus_z_nm","root_x_nm","root_y_nm","root_z_nm")) {
    banc.dcv[[v]] <- NA_real_
  }
  if ("nucleus_position_nm" %in% colnames(banc.dcv)) {          # legacy layouts
    pos.mat <- .parse_pos_mat(banc.dcv$nucleus_position_nm)
    banc.dcv$nucleus_x_nm <- pos.mat[, 1]
    banc.dcv$nucleus_y_nm <- pos.mat[, 2]
    banc.dcv$nucleus_z_nm <- pos.mat[, 3]
  } else if ("position" %in% colnames(banc.dcv)) {              # banc_888: voxels -> nm
    pos.mat <- .parse_pos_mat(banc.dcv$position)
    banc.dcv$nucleus_x_nm <- pos.mat[, 1] * BANC_VOXEL_NM[1]
    banc.dcv$nucleus_y_nm <- pos.mat[, 2] * BANC_VOXEL_NM[2]
    banc.dcv$nucleus_z_nm <- pos.mat[, 3] * BANC_VOXEL_NM[3]
    message("  parsed nucleus position from `position` (voxels x ",
            paste(BANC_VOXEL_NM, collapse = "/"), " nm)")
  }
  if ("root_position_nm" %in% colnames(banc.dcv)) {
    pos.mat <- .parse_pos_mat(banc.dcv$root_position_nm)
    banc.dcv$root_x_nm <- pos.mat[, 1]
    banc.dcv$root_y_nm <- pos.mat[, 2]
    banc.dcv$root_z_nm <- pos.mat[, 3]
  }
  # Best-available position: prefer nucleus, fall back to root
  banc.dcv <- banc.dcv %>%
    dplyr::mutate(
      pos_x_nm = dplyr::coalesce(nucleus_x_nm, root_x_nm),
      pos_y_nm = dplyr::coalesce(nucleus_y_nm, root_y_nm),
      pos_z_nm = dplyr::coalesce(nucleus_z_nm, root_z_nm)
    )
  message("  positions resolved for ", sum(!is.na(banc.dcv$pos_x_nm)), " neurons")
  # Flag uncertain cell types (comma in the name = multiple candidate types, per cns_meta; #13).
  if ("cell_type" %in% names(banc.dcv)) banc.dcv$cell_type_uncertain <- grepl(",", banc.dcv$cell_type)
  if ("fafb_cell_type" %in% names(banc.dcv)) banc.dcv$fafb_cell_type_uncertain <- grepl(",", banc.dcv$fafb_cell_type)
  # ---- split: banc.dcv.all = annotated + recovered; banc.dcv = annotated only -------
  banc.dcv.all <<- banc.dcv
  banc.dcv <- banc.dcv %>% dplyr::filter(annotated)
  message("BANC DCV data joined with annotations (n = ", nrow(banc.dcv), " annotated neurons; ",
          nrow(banc.dcv.all), " in banc.dcv.all incl. ",
          sum(banc.dcv.all$neuron_recovered), " unannotated but DCV-scored)")
} else {
  message("BANC DCV data loaded without cell type annotations.")
}

# ---- NP-DCV soma density (ASB 2026-11-28): the metric the DCV-rich threshold is fitted on ----
# banc_soma_np_dcv_density = banc_soma_dcv_density x NP share (R/startup/np_dcv_density.R), joined on banc_root_id (the v888 id
# the triage scores carry); after the afferent NA-out, so the exclusions carry. Both banc.dcv and banc.dcv.all get it.
if (!exists("attach_np_dcv_density")) source("R/startup/np_dcv_density.R")
banc.dcv <- attach_np_dcv_density(banc.dcv, "banc", id_col = "banc_root_id", dens_col = "banc_soma_dcv_density",
                                  out_col = "banc_soma_np_dcv_density", share_col = "banc_soma_np_share")
if (exists("banc.dcv.all"))
  banc.dcv.all <<- attach_np_dcv_density(banc.dcv.all, "banc", id_col = "banc_root_id", dens_col = "banc_soma_dcv_density",
                                         out_col = "banc_soma_np_dcv_density", share_col = "banc_soma_np_share")

# Global flag for downstream code
banc.has.annotations <- all(c("cell_type", "super_class") %in% colnames(banc.dcv))
message("BANC annotations available: ", banc.has.annotations)

####################################
## Port peptide annotations to BANC ##
####################################

# Add known_peptides from the ground-truth map (built by R/process/build_np_labels.R, keyed on FAFB
# cell-type names). Brain types join on fafb_cell_type; nerve-cord types (which FAFB cannot name)
# join on BANC's own cell_type / manc_cell_type; then the MANC map fills remaining VNC neurons.
banc.peptide.map.path <- "data/banc/banc_888_peptide_map.csv"
if (banc.has.annotations && file.exists(banc.peptide.map.path)) {
  ct.pep.raw <- readr::read_csv(banc.peptide.map.path, col_types = readr::cols(.default = "c"))
  pep.join.cols <- c("known_peptides", "known_peptides_evidence",
                     "neuropeptide_verified", "neuropeptide_verified_source",
                     "neuropeptide_verified_evidence", "neuropeptide_verified_confidence",
                     "neuropeptide_verified_evidence_type", "protein_peptides")
  # One row per cell_type (prefer protein_expression), so the join cannot duplicate neurons.
  ct.pep.raw <- ct.pep.raw %>%
    dplyr::select(cell_type, dplyr::any_of(c("region", pep.join.cols))) %>%
    dplyr::arrange(cell_type, known_peptides_evidence != "protein_expression") %>%
    dplyr::distinct(cell_type, .keep_all = TRUE)
  ct.pep <- ct.pep.raw %>% dplyr::select(cell_type, dplyr::any_of(pep.join.cols))

  # Remove existing peptide columns if any (avoid duplicates)
  banc.dcv <- banc.dcv %>%
    dplyr::select(-dplyr::any_of(pep.join.cols))

  # Join on fafb_cell_type, NOT cell_type: BANC's cell_type disagrees with FAFB names on ~35% of
  # rows (mostly optic lobe, with string collisions such as "Pm05"), which admits false-positive
  # peptidergic neurons and lowers the threshold and its AUC.
  if (!"fafb_cell_type" %in% colnames(banc.dcv)) {
    stop("banc.dcv lacks fafb_cell_type -- cannot port FAFB peptide labels correctly. ",
         "Refusing to fall back to cell_type, which mislabels ~35% of neurons.")
  }
  banc.dcv <- banc.dcv %>%
    dplyr::left_join(ct.pep, by = c("fafb_cell_type" = "cell_type"))

  n.pep.fafb <- sum(!is.na(banc.dcv$known_peptides))
  message("BANC peptide annotations ported via fafb_cell_type (n = ", n.pep.fafb, " neurons with known_peptides)")

  # --- Second route: nerve-cord ground truth, keyed on BANC's own cell_type --------------------
  # Nerve-cord types (MNad*, EN*, EA*) have no fafb_cell_type, so the join above misses them and
  # the threshold's positive set would be brain-only. They use MANC names, which BANC's
  # cell_type/manc_cell_type share. Safe because only truth rows with region ventral_nerve_cord are
  # used, disjoint from the optic-lobe name collisions.
  if ("region" %in% colnames(ct.pep.raw)) {
    vnc.pep <- ct.pep.raw %>%
      dplyr::filter(region %in% "ventral_nerve_cord") %>%
      dplyr::select(cell_type, dplyr::any_of(pep.join.cols))
    # Try cell_type, then manc_cell_type. Fill blanks, and also let a protein_expression nerve-cord
    # row UPGRADE a row the FAFB route filled with weaker evidence (e.g. MtAHN = AN27X004, Dh44 by
    # immunostaining); filling blanks alone would discard that evidence.
    ev.col <- "known_peptides_evidence"
    for (key in intersect(c("cell_type", "manc_cell_type"), colnames(banc.dcv))) {
      is.protein <- banc.dcv[[ev.col]] %in% "protein_expression"      # NA-safe: NA -> FALSE
      needs <- (is.na(banc.dcv$known_peptides) | !is.protein) & !is.na(banc.dcv[[key]])
      if (!any(needs)) next
      filled <- banc.dcv[needs, key, drop = FALSE] %>%
        dplyr::left_join(vnc.pep, by = stats::setNames("cell_type", key))
      # Rows where the incoming nerve-cord row is protein-level and the current one is not.
      upgrade <- if (ev.col %in% colnames(filled))
        filled[[ev.col]] %in% "protein_expression" & !is.protein[needs] &
          !is.na(banc.dcv$known_peptides[needs]) else rep(FALSE, sum(needs))
      for (col in intersect(pep.join.cols, colnames(filled))) {
        v <- dplyr::coalesce(banc.dcv[[col]][needs], filled[[col]])   # fill blanks
        v[upgrade] <- filled[[col]][upgrade]                           # protein beats gene
        banc.dcv[[col]][needs] <- v
      }
      if (any(upgrade))
        message("BANC peptide evidence upgraded to protein_expression from the nerve-cord ",
                "ground truth on ", key, " (n = ", sum(upgrade), " neurons)")
    }
    n.pep.vnc <- sum(!is.na(banc.dcv$known_peptides)) - n.pep.fafb
    message("BANC peptide annotations ported via nerve-cord ground truth on cell_type/manc_cell_type (n = ",
            n.pep.vnc, " additional neurons, ",
            dplyr::n_distinct(banc.dcv$cell_type[banc.dcv$cell_type %in% vnc.pep$cell_type |
                                                 banc.dcv$manc_cell_type %in% vnc.pep$cell_type]),
            " cell types)")
  } else {
    warning("Peptide map has no `region` column -- nerve-cord ground truth cannot be ported. ",
            "Re-run Rscript R/process/build_np_labels.R.")
  }

  # Third route: MANC peptide map via manc_cell_type, for VNC neurons still unlabelled.
  manc.peptide.map.path <- "data/derived/known_peptides/manc_cell_type_peptide_map.csv"
  if ("manc_cell_type" %in% colnames(banc.dcv) && file.exists(manc.peptide.map.path)) {
    manc.pep <- readr::read_csv(manc.peptide.map.path, col_types = readr::cols(.default = "c"))
    manc.pep <- manc.pep %>%
      dplyr::select(cell_type, dplyr::any_of(pep.join.cols)) %>%
      dplyr::rename(manc_cell_type = cell_type)

    # Only fill in neurons that don't already have peptide annotations from FAFB
    needs.manc <- is.na(banc.dcv$known_peptides) & !is.na(banc.dcv$manc_cell_type)
    if (any(needs.manc)) {
      manc.join <- banc.dcv[needs.manc, "manc_cell_type", drop = FALSE] %>%
        dplyr::left_join(manc.pep, by = "manc_cell_type")
      for (col in intersect(pep.join.cols, colnames(manc.join))) {
        banc.dcv[[col]][needs.manc] <- dplyr::coalesce(banc.dcv[[col]][needs.manc], manc.join[[col]])
      }
      n.pep.manc <- sum(!is.na(banc.dcv$known_peptides[needs.manc]))
      message("BANC peptide annotations ported via manc_cell_type (n = ", n.pep.manc, " additional neurons)")
    }
  } else {
    if (!"manc_cell_type" %in% colnames(banc.dcv)) {
      message("Note: banc.dcv lacks manc_cell_type column; MANC peptide porting skipped")
    } else if (!file.exists(manc.peptide.map.path)) {
      message("Note: ", manc.peptide.map.path, " not found; run R/process/refresh_known_peptides.R first")
    }
  }

  n.pep.total <- sum(!is.na(banc.dcv$known_peptides))
  message("BANC total neurons with known_peptides: ", n.pep.total)
} else {
  if (!file.exists(banc.peptide.map.path)) {
    message("Note: ", banc.peptide.map.path, " not found; run R/process/refresh_known_peptides.R first")
  }
}
