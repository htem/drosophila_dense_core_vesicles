# held_inputs.R -- the tables the Figure 3 / S10-S12 rebuild reads and the O2 run did NOT make (data/derived/npdcv_run/held_inputs.tsv: path, md5,
# made, reason; python/checks/check_held_inputs.py compares them with the copies the O2 run read).
# held_input_line(paths, what): one sidecar line naming the files, their md5 and why they are held. STOPS when a path is not in
# the manifest, is absent, or (for a pinned row) is not the pinned file: a sidecar never names a held input it did not check.
held_inputs <- function() utils::read.delim("data/derived/npdcv_run/held_inputs.tsv", stringsAsFactors = FALSE, quote = "")
held_input_line <- function(paths, what) {
  h <- held_inputs(); k <- match(paths, h$path)
  if (anyNA(k)) stop("held_input_line: not in data/derived/npdcv_run/held_inputs.tsv: ", paste(paths[is.na(k)], collapse = ", "))
  if (!all(file.exists(paths))) stop("held_input_line: ABSENT: ", paste(paths[!file.exists(paths)], collapse = ", "))
  md5 <- unname(tools::md5sum(paths)); pin <- h$md5[k]; bad <- !is.na(pin) & nzchar(pin) & pin != md5
  if (any(bad)) stop("held_input_line: ", paste(paths[bad], collapse = ", "), " is NOT the pinned file of data/derived/npdcv_run/held_inputs.tsv (md5 ",
                     paste(md5[bad], collapse = ", "), ")")
  sprintf("Held input, read and not remade by this run: %s (%s; md5 %s; made %s). %s.", what, paste(basename(paths), collapse = ", "),
          paste(substr(md5, 1, 8), collapse = ", "), h$made[k[1]], sub("\\.$", "", h$reason[k[1]]))
}
