# pinned_input.R -- check a large input against the size and md5 in data/sources/data_sources.csv before reading it.
#   el <- arrow::read_feather(pinned_input("data/banc/banc_888_edgelist_simple_v3.feather"))
# Stops when the file on disk is not the one the paper read, naming the expected and the found bytes.
# DCV_PINNED_INPUTS=warn turns the stop into a warning (e.g. to run an analysis on another build on purpose).
# python/common/pinned_input.py is the python twin; python/checks/check_pinned_inputs.py checks every file at once.

.pinned_checked <- new.env(parent = emptyenv())   # files already checked in this session, by path, size and mtime

#' Return `path` unchanged once its bytes are known to match the table.
#' @param path a file whose name is the local_path file name of a data_sources.csv row. An absent file is
#'   returned as it is, so the caller's own handling of a missing input still applies.
pinned_input <- function(path) {
  if (!file.exists(path)) return(path)
  table <- utils::read.csv("data/sources/data_sources.csv", colClasses = "character")
  row <- table[nzchar(table$local_path) & basename(table$local_path) == basename(path), ]
  if (nrow(row) != 1L)
    stop("pinned_input: ", basename(path), " has ", nrow(row), " rows in data/sources/data_sources.csv.", call. = FALSE)
  size <- file.size(path)
  key <- paste(normalizePath(path), size, as.numeric(file.mtime(path)))
  if (exists(key, envir = .pinned_checked, inherits = FALSE)) return(path)
  # equivalent_md5 lists other builds whose columns in common were compared and are identical
  accepted <- c(row$md5, strsplit(row$equivalent_md5, ";", fixed = TRUE)[[1]])
  accepted <- accepted[nzchar(accepted)]
  found <- if (length(accepted) > 0L) unname(tools::md5sum(path)) else ""
  ok <- if (length(accepted) > 0L) found %in% accepted else format(size, scientific = FALSE) == row$size_bytes
  if (!ok) {
    text <- paste0("pinned_input: ", path, " is not the file the paper read.\n  expected ", row$size_bytes,
                   " bytes, md5 ", row$md5, "\n  found    ", format(size, scientific = FALSE), " bytes, md5 ", found,
                   "\n  Move it aside and run: python3 python/fetch/fetch_data.py ", row$file,
                   "\n  (DCV_PINNED_INPUTS=warn reads it anyway.)")
    if (Sys.getenv("DCV_PINNED_INPUTS") == "warn") warning(text, call. = FALSE, immediate. = TRUE)
    else stop(text, call. = FALSE)
  }
  assign(key, TRUE, envir = .pinned_checked)
  path
}
