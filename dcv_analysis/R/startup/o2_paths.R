# o2_paths.R -- paths of the inputs that the heavy steps read on O2, pointing at the public copy elsewhere.
#   source("R/startup/o2_paths.R")
#   arrow::open_dataset(np_dcv_flags("fafb"))      # the NP-DCV call (settings/np_dcv_source.csv)
# On O2 a file is read where it is: $DCV_SSL_DATA1 (set it on the cluster) for the DCV
# working folder, $DCV_CONNECTOMES (set it on the cluster) for the connectome mirror.
# Elsewhere a file listed in data/sources/data_sources.csv resolves to its local copy, with a warning giving the
# command that fetches it from the Dataverse deposit (or GCS, with access); nothing is downloaded here, because
# these steps name tables of up to 110 GB when they start. Any other file is an O2 working file: its O2 path
# comes back with a warning that the step runs on O2 only. Python twin: python/fetch/fetch_data.py o2_path().
# Base R only, so the O2 steps can source it without the project startup.

dcv_o2_root <- function() Sys.getenv("DCV_SSL_DATA1", "/path/to/dcv_ssl")
dcv_connectomes_root <- function() Sys.getenv("DCV_CONNECTOMES", "/path/to/connectomes")

#' Path of a file (or folder) below the O2 DCV working folder; see the header.
dcv_o2_path <- function(...) .dcv_o2_resolve("o2", file.path(...))

#' Path of a file (or folder) below the O2 connectome mirror; see the header.
dcv_connectome_path <- function(...) .dcv_o2_resolve("connectome", file.path(...))

.dcv_o2_resolve <- function(kind, rel) {
  here <- file.path(if (kind == "o2") dcv_o2_root() else dcv_connectomes_root(), rel)
  if (file.exists(here)) return(here)
  tab <- utils::read.csv("data/sources/data_sources.csv", colClasses = "character")
  tab <- tab[tab$source != "stream", ]
  hit <- if (kind == "o2") tab[sub("^\\$\\{?DCV_SSL_DATA1\\}?/", "", tab$location) == rel, ] else tab[tab$file == basename(rel), ]
  if (nrow(hit) != 1 || !nzchar(hit$local_path)) {
    warning(here, " is not on this machine and has no public copy in data/sources/data_sources.csv: this step runs on ",
            "O2 only (set DCV_SSL_DATA1 / DCV_CONNECTOMES if your copy lives elsewhere). The tables it writes are in ",
            "the repository or the Dataverse deposit; see data/PROVENANCE.tsv.", call. = FALSE, immediate. = TRUE)
    return(here)
  }
  if (!file.exists(hit$local_path))
    warning(here, " is not on this machine; reading the public copy of ", hit$file, " at ", hit$local_path,
            ". Fetch it first: python3 python/fetch/fetch_data.py ", hit$file, call. = FALSE, immediate. = TRUE)
  hit$local_path
}

# ---- THE NP-DCV SOURCE (one NP-DCV definition, the triage network's per-DCV call) -------------
# settings/np_dcv_source.csv names, per source and dataset, the per-DCV flag table (root_id, group_id uint64, call,
# p_np, is_np; a DCV absent from it is NOT NP) and the run folder holding the NP-only tables cut from it (np/) and the
# caches built on them (a5_cache.parquet). The row with active TRUE is used; env DCV_NP_SOURCE picks another source
# (e.g. DCV_NP_SOURCE=triage once tier 2 is merged); env DCV_NP_ROOT (pilots) moves flags and run folder elsewhere. Every consumer of an NP call reads these, never a path.
# Python twin: python/common/np_dcv_source.py.
np_dcv_source_table <- function() {
  f <- "settings/np_dcv_source.csv"
  if (!file.exists(f)) stop(f, " not found: run from the repository root")
  utils::read.csv(f, colClasses = "character")
}
np_dcv_source <- function() {
  tab <- np_dcv_source_table()
  s <- Sys.getenv("DCV_NP_SOURCE", "")
  if (!nzchar(s)) s <- unique(tab$source[toupper(tab$active) == "TRUE"])
  if (length(s) != 1 || !s %in% tab$source) stop("np_dcv_source: need exactly one active source in settings/np_dcv_source.csv ",
                                                 "(or DCV_NP_SOURCE), got: ", paste(s, collapse = ", "))
  s
}
.np_dcv_row <- function(dataset) {
  tab <- np_dcv_source_table(); s <- np_dcv_source()
  r <- tab[tab$source == s & tab$dataset == dataset, ]
  if (nrow(r) != 1) stop("np_dcv_source: no row for source ", s, ", dataset ", dataset)
  r
}
#' Per-DCV NP flag table of the active source (absolute path on O2).
np_dcv_flags <- function(dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset); p <- .np_dcv_path(.np_dcv_row(dataset)$flags)
  if (!file.exists(p)) warning("np_dcv_flags: ", p, " does not exist yet (source ", np_dcv_source(), ")", call. = FALSE)
  p
}
#' Run folder of the active source: np/<NP-only table>, a5_cache.parquet.
#' Off O2 it is the run O2 script npdcv/laptop_fetch.py fetched (data/derived/npdcv_run/fetch.json): the csv's run_dir below the
#' default root is another run when the O2 half ran under DCV_NP_ROOT. Stops when nothing was fetched.
np_dcv_run_dir <- function(dataset = c("fafb", "banc")) {
  r <- .np_dcv_row(match.arg(dataset))
  if (dir.exists(dcv_o2_root())) return(.np_dcv_path(r$run_dir))
  f <- "data/derived/npdcv_run/fetch.json"
  if (!file.exists(f)) stop(dcv_o2_root(), " is not on this machine and ", f, " is absent: the run folder of the NP-DCV tables ",
                            "here is unknown. Fetch a run first: python3 O2 script npdcv/laptop_fetch.py RUN")
  run <- sub('^.*"run": *"([^"]+)".*$', "\\1", paste(readLines(f, warn = FALSE), collapse = " "))
  rs <- file.path(dirname(f), "run_settings.txt")
  if (file.exists(rs)) {
    src <- sub("^DCV_NP_SOURCE=", "", grep("^DCV_NP_SOURCE=", readLines(rs, warn = FALSE), value = TRUE))
    if (length(src) && src[1] != np_dcv_source()) stop("the fetched run ", run, " was made on source ", src[1], ", the active source is ", np_dcv_source())
  }
  run
}
# env DCV_NP_ROOT moves the flags and run folder under another root (pilots), never the inputs
.np_dcv_path <- function(rel) { r <- Sys.getenv("DCV_NP_ROOT", ""); if (nzchar(r)) file.path(r, rel) else dcv_o2_path(rel) }
#' a5 cache of NP-DCVs (FAFB) built on the active source's NP table.
np_dcv_a5_cache <- function() file.path(np_dcv_run_dir("fafb"), "a5_cache.parquet")
#' NP-only whole-cell table of the active source, as fig3_np_detections.py cut it from the flags (same schema as before):
#' FAFB one row per detection, BANC one row per 2D section (count detections on is_rep_subpixel).
np_dcv_table <- function(dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset)
  file.path(np_dcv_run_dir(dataset), "np", c(fafb = "fafb_783_cell_dcv_v2_detections.parquet",
                                             banc = "banc_888_cell_dcv_v2.parquet")[[dataset]])
}
#' TRUE if the active source calls only a sample of some neurons' DCVs (column `partial`, TRUE / FALSE).
np_dcv_partial <- function(dataset = c("fafb", "banc")) {
  v <- toupper(trimws(.np_dcv_row(match.arg(dataset))$partial))
  if (length(v) != 1 || !v %in% c("TRUE", "FALSE"))
    stop("np_dcv_source: settings/np_dcv_source.csv partial must be TRUE or FALSE (source ", np_dcv_source(), ")")
  v == "TRUE"
}
#' Per-neuron coverage table of a partial source (root_id, n_dcv, n_called, n_np, complete), NULL for a full source. Under a
#' partial source a neuron with complete FALSE has only its capped sample (<= 256 DCVs) called: per-DCV consumers keep
#' complete neurons only; per-neuron counts may use n_dcv * n_np / n_called (an estimate: say so).
np_dcv_coverage <- function(dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset)
  if (!np_dcv_partial(dataset)) return(NULL)
  sub("\\.parquet$", "_coverage.parquet", np_dcv_flags(dataset))
}
#' Root ids (character) whose every DCV carries a call; NULL = every neuron (full source).
np_dcv_complete_roots <- function(dataset = c("fafb", "banc")) {
  p <- np_dcv_coverage(dataset); if (is.null(p)) return(NULL)
  x <- arrow::read_parquet(p, col_select = c("root_id", "complete"), as_data_frame = FALSE)
  x <- x$Filter(x$complete)
  as.character(x$root_id$cast(arrow::utf8()))
}
#' Short label of the call, for sidecars and parity tables.
np_dcv_vintage <- function() paste0("np_dcv_source=", np_dcv_source())
#' Guard for readers of an NP-only table: STOP unless it was cut from the active source's flag file as it is now (same
#' resolved path, same row count and, where the counts json records them, same modification time and size).
np_dcv_check_table <- function(dataset = c("fafb", "banc"), table = np_dcv_table(dataset)) {
  dataset <- match.arg(dataset); js <- paste0(table, ".counts.json")
  if (!file.exists(js)) stop("STOP: ", js, " absent; rebuild the NP tables (O2 script npdcv/np_tables.sh)")
  txt <- paste(readLines(js, warn = FALSE), collapse = " ")
  field <- function(k) { m <- regmatches(txt, regexec(paste0('"', k, '"\\s*:\\s*"?([^",}]*)"?'), txt))[[1]]; if (length(m) == 2) trimws(m[2]) else NA_character_ }
  fl <- field("flags"); now <- suppressWarnings(np_dcv_flags(dataset))
  halt <- function(why) stop("STOP: ", table, " was cut from ", fl, ", not the active NP-DCV call ", now, " as it is now (", why,
                             "); rebuild the NP tables (O2 script npdcv/np_tables.sh)", call. = FALSE)
  if (is.na(fl)) halt("no flags entry in the counts json")
  if (normalizePath(fl, mustWork = FALSE) != normalizePath(now, mustWork = FALSE)) {
    if (file.exists(fl) || file.exists(now) || basename(fl) != basename(now)) halt("another file")
    warning("neither flag file is on this machine (", fl, "; ", now, "): ", table, " checked by flag file NAME only", call. = FALSE, immediate. = TRUE)
    return(invisible(js))
  }
  if (!file.exists(now)) halt("flag file absent")
  n_then <- suppressWarnings(as.numeric(field("flag_rows")))
  n_now <- as.numeric(arrow::ParquetFileReader$create(now)$num_rows)
  if (is.na(n_then) || n_then != n_now) halt(paste0("flag rows ", n_then, " then, ", n_now, " now"))
  m_then <- suppressWarnings(as.numeric(field("flags_mtime"))); s_then <- suppressWarnings(as.numeric(field("flags_size")))
  fi <- file.info(now)
  if (!is.na(m_then) && (abs(m_then - as.numeric(fi$mtime)) > 1 || is.na(s_then) || s_then != fi$size))
    halt(paste0("flag file modified since: mtime ", round(m_then), " then, ", round(as.numeric(fi$mtime)), " now"))
  invisible(js)
}
