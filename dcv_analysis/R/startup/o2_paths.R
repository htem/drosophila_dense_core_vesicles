# o2_paths.R -- paths of the inputs that the heavy steps read on O2, pointing at the public copy elsewhere.
#   source("R/startup/o2_paths.R")
#   arrow::open_dataset(dcv_o2_path("fig2_step1", "flags", "detection_np_flag_fig3final_fafbcellcore3.parquet"))
# On O2 a file is read where it is: $DCV_SSL_DATA1 (default /n/data1/hms/neurobio/wilson/dcv_ssl) for the DCV
# working folder, $DCV_CONNECTOMES (default /n/data1/hms/neurobio/wilson/connectomes) for the connectome mirror.
# Elsewhere a file listed in data/sources/data_sources.csv resolves to its local copy, with a warning giving the
# command that fetches it from the Dataverse deposit (or GCS, with access); nothing is downloaded here, because
# these steps name tables of up to 110 GB when they start. Any other file is an O2 working file: its O2 path
# comes back with a warning that the step runs on O2 only. Python twin: python/fetch/fetch_data.py o2_path().
# Base R only, so the O2 steps can source it without the project startup.

dcv_o2_root <- function() Sys.getenv("DCV_SSL_DATA1", "/n/data1/hms/neurobio/wilson/dcv_ssl")
dcv_connectomes_root <- function() Sys.getenv("DCV_CONNECTOMES", "/n/data1/hms/neurobio/wilson/connectomes")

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
