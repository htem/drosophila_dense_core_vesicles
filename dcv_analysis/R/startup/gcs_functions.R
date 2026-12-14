# gcs_functions.R -- data-access helpers: per-user path resolution (dcv_path, dcv_ext), the local
# data cache (local_data_root), a session-only mesh cache, and GCS/local feather reading via
# gcsfs + arrow. Adapted from the sjcabs fly_connectome_data_tutorial.

source("R/startup/pinned_input.R")   # pinned_input(): size and md5 check of the large inputs

# GCS data path (brain-and-nerve-cord exports)
gcs_data_path <- "gs://brain-and-nerve-cord_exports/processed_data"

# Per-user paths. Every out-of-repo location resolves, first hit wins:
#   1. environment variable DCV_<KEY>   2. data/private/paths.csv (gitignored; columns key,path)
#   3. the default (the author's machine)   4. a repo-local fallback, with a warning
.dcv_paths_file <- file.path("data", "private", "paths.csv")
.dcv_user_paths <- local({
  if (!file.exists(.dcv_paths_file)) return(NULL)
  p <- tryCatch(utils::read.csv(.dcv_paths_file, stringsAsFactors = FALSE), error = function(e) { warning("gcs_functions.R: ", conditionMessage(e), " -- using NULL", call. = FALSE); NULL })
  if (is.null(p) || !all(c("key", "path") %in% names(p))) {
    warning(".dcv paths: ", .dcv_paths_file, " exists but lacks key,path columns -- IGNORED.",
            call. = FALSE); return(NULL)
  }
  stats::setNames(p$path, p$key)
})

#' Session-local mesh cache directory (under tempdir(); never inside the repo). Meshes stream from
#' GCS; this only avoids re-fetching within one build. DCV_MESH_CACHE overrides it
#' with a persistent path and warns once: for transient fetch failures use the retries in
#' cluster_meshes_fetch() instead.
dcv_mesh_cache <- function(dataset = NULL, create = TRUE) {
  root <- Sys.getenv("DCV_MESH_CACHE", "")
  if (nzchar(root) && !isTRUE(getOption("dcv.mesh_cache.warned"))) {
    options(dcv.mesh_cache.warned = TRUE)
    warning("DCV_MESH_CACHE is set to '", root, "', so meshes will PERSIST there between ",
            "sessions. ASB has ruled twice that meshes stream from GCS and are not cached ",
            "(see the note above this function). If you set this to work around fetch ",
            "failures, retry is the intended fix -- see cluster_meshes_fetch(). Unset it unless ",
            "you meant this.", call. = FALSE, immediate. = TRUE)
  }
  if (!nzchar(root)) root <- file.path(tempdir(), "dcv_meshes")
  p <- if (is.null(dataset)) root else file.path(root, dataset)
  if (isTRUE(create)) dir.create(p, showWarnings = FALSE, recursive = TRUE)
  p
}

#' Resolve an out-of-repo location for this user (order above); warns if nothing exists.
#' @param key      short name, e.g. "data_root", "singlecell_root", "connectome_agents"
#' @param default  the author's path, used when nothing else is set
#' @param fallback optional repo-local path used when `default` does not exist either
dcv_path <- function(key, default = NULL, fallback = NULL) {
  env <- Sys.getenv(paste0("DCV_", toupper(key)), unset = "")
  if (nzchar(env)) return(env)
  if (!is.null(.dcv_user_paths) && key %in% names(.dcv_user_paths))
    return(unname(.dcv_user_paths[[key]]))
  if (!is.null(default) && dir.exists(default)) return(default)
  if (!is.null(fallback)) {
    if (!is.null(default))
      warning(sprintf("dcv_path('%s'): '%s' does not exist on this machine, falling back to '%s'. ",
                      key, default, fallback),
              "Set DCV_", toupper(key), " or add a row to ", .dcv_paths_file,
              " to point at your own copy.", call. = FALSE)
    return(fallback)
  }
  warning(sprintf("dcv_path('%s'): no environment variable, no row in %s, and the default '%s' ",
                  key, .dcv_paths_file, default %||% "(none)"),
          "does not exist. Scripts needing it will fail.", call. = FALSE)
  default
}
if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a

#' Path to a file in an external dataset directory (published atlases too large to commit).
#'   dcv_ext("cachero_et_al_2026", "cachero_hemilineage_metrics.csv")
#' The key is the dataset name minus any `_et_al_<year>` suffix, so this reads `cachero_root`
#' via dcv_path(); the in-repo default is data/<dataset>.
dcv_ext <- function(dataset, ...) {
  key  <- sub("_et_al_[0-9]{4}$", "", dataset)
  root <- dcv_path(paste0(key, "_root"), default = file.path("data", "single_cell", dataset))
  file.path(root, ...)
}

#' Local path of a file listed in data/sources/data_sources.csv, fetched and md5-checked if absent.
#'   arrow::read_feather(dcv_source_file("banc_888_meta.feather"))
#' python/fetch/fetch_data.py holds the source of each file and the order routes are tried (a local copy,
#' GCS when the credentials work, this paper's Dataverse deposit, the BANC deposit, a public bucket),
#' so a move to a new host edits one table row. Its warnings are re-raised here. A file deposited in
#' parts comes back as a folder: read it with arrow::open_dataset(), or as a zarr store.
dcv_source_file <- function(file) {
  py  <- Sys.getenv("DCV_PYTHON", unname(Sys.which("python3")))
  out <- suppressWarnings(system2(py, c("python/fetch/fetch_data.py", "--path", shQuote(file)), stdout = TRUE))
  for (w in sub("^WARN ", "", grep("^WARN ", out, value = TRUE))) warning(w, call. = FALSE, immediate. = TRUE)
  path <- tail(grep("^WARN ", out, value = TRUE, invert = TRUE), 1)
  if (!is.null(attr(out, "status")) || length(path) == 0L || !file.exists(path))
    stop("dcv_source_file: could not fetch '", file, "' (see data/sources/data_sources.csv).", call. = FALSE)
  path
}

#' Local path of a file from the drosophila_neuropeptides repo (neuropeptide ground truth).
#'   readr::read_csv(np_truth_file("gt_np_data.csv"))
#' A local clone wins, so edits made there reach the paper: $DROSOPHILA_NEUROPEPTIDES, then the
#' np_ground_truth key (DCV_NP_GROUND_TRUTH or data/private/paths.csv). With no clone, a file with a
#' data/sources/data_sources.csv row is fetched at the commit the paper used (dcv_source_file()); any
#' other file needs the clone and stops. python/fetch/fetch_data.py np_truth_file() is the python twin.
np_truth_file <- function(file) {
  key_root <- Sys.getenv("DCV_NP_GROUND_TRUTH", unset = "")
  if (!nzchar(key_root) && !is.null(.dcv_user_paths) && "np_ground_truth" %in% names(.dcv_user_paths))
    key_root <- unname(.dcv_user_paths[["np_ground_truth"]])
  clones <- c(DROSOPHILA_NEUROPEPTIDES = Sys.getenv("DROSOPHILA_NEUROPEPTIDES", unset = ""),
              np_ground_truth = key_root)
  clones <- clones[nzchar(clones)]
  for (setting in names(clones)) {
    path <- file.path(clones[[setting]], file)
    if (file.exists(path)) {
      message("np_truth_file: ", file, " from the LOCAL drosophila_neuropeptides clone (", setting, "): ", path)
      return(path)
    }
    warning("np_truth_file: ", setting, " points at '", clones[[setting]], "', which has no ", file,
            "; trying the next source.", call. = FALSE, immediate. = TRUE)
  }
  listed <- file %in% utils::read.csv("data/sources/data_sources.csv", stringsAsFactors = FALSE)$file
  if (!listed)
    stop("np_truth_file: ", file, " is read from a local drosophila_neuropeptides clone only (no row in ",
         "data/sources/data_sources.csv). Clone github.com/flyconnectome/drosophila_neuropeptides and set ",
         "DROSOPHILA_NEUROPEPTIDES or the np_ground_truth key in data/private/paths.csv.", call. = FALSE)
  warning("np_truth_file: no local drosophila_neuropeptides clone (set DROSOPHILA_NEUROPEPTIDES or the ",
          "np_ground_truth key to use one); FETCHING ", file, " at the commit recorded in ",
          "data/sources/data_sources.csv.", call. = FALSE, immediate. = TRUE)
  path <- dcv_source_file(file)
  message("np_truth_file: ", file, " FETCHED via python/fetch/fetch_data.py: ", path)
  path
}

#' List, and with get = TRUE fetch, the data_sources and single-cell rows a script names:
#'   dcv_fetch_for("R/analysis/cns_network_dcv_richness.R", get = TRUE)
dcv_fetch_for <- function(script, get = FALSE) {
  py <- Sys.getenv("DCV_PYTHON", unname(Sys.which("python3")))
  if (system2(py, c("python/fetch/fetch_data.py", "--for", shQuote(script), if (get) "--get")) != 0L)
    stop("dcv_fetch_for: not every input of '", script, "' could be fetched (see the messages above).", call. = FALSE)
  invisible(TRUE)
}

#' Path to a single-cell atlas file that data/sources/single_cell_sources.csv lists. A file that is absent
#' stops with the table's note when the file is not public, else with the command that fetches it.
#'   readRDS(dcv_single_cell_file("allen_et_al_2026", "GSE296540_typeII.rds"))
dcv_single_cell_file <- function(dataset, file) {
  path <- dcv_ext(dataset, file)
  if (file.exists(path)) return(path)
  atlases <- utils::read.csv("data/sources/single_cell_sources.csv", stringsAsFactors = FALSE)
  row <- atlases[atlases$file == file, ]
  if (nrow(row) == 0L)
    stop(path, " is absent and is not in data/sources/single_cell_sources.csv.", call. = FALSE)
  if (row$unpack[1] == "not_public")
    stop(file, " (", row$dataset[1], ") is absent: ", row$note[1], call. = FALSE)
  stop(path, " is absent. Fetch it: python3 python/fetch/fetch_single_cell_atlases.py --accession ",
       row$accession[1], " --execute", call. = FALSE)
}

# Local data cache: external drive (mirrors GCS processed_data/), else repo-local data/
local_data_root <- dcv_path("data_root",
                            default  = "/path/to/connectomes/processed_data",
                            fallback = file.path(getwd(), "data"))
message("Local data root: ", local_data_root)

#' Authenticated gcsfs filesystem (needs `gcloud auth application-default login`).
#' @param token Authentication method (default: "google_default")
#' @return A Python gcsfs.GCSFileSystem object
setup_gcs_filesystem <- function(token = "google_default") {
  if (!requireNamespace("reticulate", quietly = TRUE)) {
    stop("Package 'reticulate' is required for GCS access. Install with: install.packages('reticulate')")
  }
  gcsfs <- reticulate::import("gcsfs")
  message("Authenticating with Google Cloud Storage...")
  fs <- gcsfs$GCSFileSystem(token = token)
  return(fs)
}

#' Read a feather file from a gs:// or local path (GCS files go via a temp file).
#' @param path Full path to feather file (gs:// for GCS or local path)
#' @param gcs_filesystem GCS filesystem object (required for GCS paths)
#' @param show_progress Show progress messages (default: TRUE)
#' @return A tibble
read_feather_smart <- function(path, gcs_filesystem = NULL, show_progress = TRUE) {
  is_gcs <- grepl("^gs://", path)
  if (is_gcs) {
    if (is.null(gcs_filesystem)) {
      stop("gcs_filesystem argument required for GCS paths. Create with setup_gcs_filesystem()")
    }
    if (show_progress) message("Reading from GCS: ", path)
    builtins <- reticulate::import_builtins()
    tmp <- tempfile(fileext = ".feather")
    on.exit(unlink(tmp), add = TRUE)
    if (show_progress) message("Downloading from GCS...")
    gcs_path_clean <- sub("^gs://", "", path)
    gcs_file <- gcs_filesystem$open(gcs_path_clean, "rb")
    py_bytes <- gcs_file$read()
    gcs_file$close()
    if (show_progress) message("Downloaded ", round(length(py_bytes) / 1024^2, 2), " MB")
    out_file <- builtins$open(tmp, "wb")
    out_file$write(py_bytes)
    out_file$close()
    result <- arrow::read_feather(tmp)
    if (show_progress) message("Loaded ", nrow(result), " rows")
    return(result)
  } else {
    if (show_progress) message("Reading from local path: ", path)
    result <- arrow::read_feather(path)
    if (show_progress) message("Loaded ", nrow(result), " rows")
    return(result)
  }
}

#' Path to a connectome data file: <data_root>/<dataset name>/<dataset>_<file_type>.<ext>.
#' @param data_root Root data directory (gs:// or local)
#' @param dataset Dataset name with version (e.g., "fafb_783", "banc_888")
#' @param file_type Type: "meta", "synapses", "edgelist_simple", "split_edgelist"
#' @return Full path to the requested file
construct_path <- function(data_root, dataset, file_type = "meta") {
  dataset_name <- strsplit(dataset, "_")[[1]][1]
  extension <- switch(file_type,
    "meta" = ".feather",
    "synapses" = ".parquet",
    "edgelist_simple" = ".feather",
    "split_edgelist" = ".feather",
    stop("Unknown file_type. Choose: meta, synapses, edgelist_simple, split_edgelist. The v1 DCV ",
         "detection feathers are retired; DCV inputs are the v2 exports in gs://brain-and-nerve-cord_exports/dcv/")
  )
  filename <- switch(file_type,
    "edgelist_simple" = paste0(dataset, "_simple_edgelist", extension),
    "split_edgelist"  = paste0(dataset, "_split_edgelist", extension),
    paste0(dataset, "_", file_type, extension)
  )
  file.path(data_root, dataset_name, filename)
}
