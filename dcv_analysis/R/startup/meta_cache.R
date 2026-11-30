# meta_cache.R -- cache of the globals the two meta loaders build (fafb.meta, banc.dcv, banc.dcv.all,
# banc.meta(.all), fafb.edgelist, fafb.ct.meta and every other object fafb_load_meta.R and
# banc_load_meta.R leave in the global environment), so load_light.R takes ~2 s, not ~20 s.
#   source("R/startup/meta_cache.R"); dcv_load_meta_cached()      # called by load_light.R
# Opt out: DCV_NO_META_CACHE=1 (sources the loaders exactly as before, writes nothing).
#
# The cache lives in data/cache/meta_cache_<code key>/ (gitignored). It is used only when ALL match:
#   1. the code key: md5 of the loader files, of every file they source(), of every helper file
#      load_light.R sources that defines a function the loaders call, of this file and of the files
#      dcv_source_file() resolves paths through; plus every DCV_* environment variable those files
#      read, the dcv.banc.live option, interactive(), local_data_root, the working directory, the R
#      version and the versions of the packages that build the tables;
#   2. every INPUT file the loaders read on the build that wrote the cache. The list is not typed by
#      hand: the build traces readr::read_csv, utils::read.csv, arrow::read_feather and
#      arrow::read_parquet and records each file they opened (size, mtime, ctime, md5; a changed
#      stat triggers an md5 comparison, so a touched-but-identical file still hits);
#   3. every file a loader checked with file.exists() and found ABSENT is still absent (an optional
#      input appearing changes the result);
#   3b. the fixed list .mc_extra_inputs (NP-share tables, NP-DCV threshold rds/json), fingerprinted as in 2 / 3;
#   4. every file the loaders WROTE (arrow::write_feather, e.g. data/banc/banc_888_annotations_cache.feather,
#      which python scripts read) is still present with the md5 it had.
# On any mismatch the loaders run uncached, the reason is message()d, and a fresh cache is written.
# Never cached (warns): annotations from a LIVE source (banc.annotations.live), a banc_nuclei()
# nucleus_id recovery, a GCS fetch (a gcs_fs object), a NULL fafb.edgelist, or any global that cannot
# be serialised (environment, external pointer, python object).
# Loader warnings and messages are recorded at build time and replayed on every hit (rule 37: a
# fallback warning must not go quiet because its result was cached).
# Large data frames are stored as feather (arrow, memory-mapped; readRDS of their character columns
# alone cost ~9 s) and checked identical() to the original before the cache is accepted; the rest are
# one uncompressed RDS.

.mc_dir_root <- file.path("data", "cache")
.mc_loaders <- c("R/startup/fafb_load_meta.R", "R/startup/banc_load_meta.R")
# Inputs fingerprinted whether or not the trace sees them open: the NP-share tables the loaders multiply
# into soma NP-DCV density (np_dcv_density.R once read them through a gzfile() connection, which the read.csv trace cannot
# record, so a rebuilt share file left the cache serving stale densities), and the NP-DCV threshold files every DCV-rich
# call pairs with that density. A changed md5 misses; one appearing or vanishing misses.
.mc_extra_inputs <- c("data/derived/dcv_calls/np_dcv_soma_density_fafb.csv.gz", "data/derived/dcv_calls/np_dcv_soma_density_banc.csv.gz",
                      "data/thresholds/peptidergic_threshold.rds", "data/thresholds/peptidergic_threshold.json")

#' Files whose text decides what the loaders build (see the header, item 1).
.mc_code_files <- function() {
  sourced_in <- function(f) {               # string literals passed to source() in file f
    ex <- tryCatch(parse(f, keep.source = FALSE), error = function(e) NULL)
    out <- character()
    walk <- function(e) {
      if (is.call(e)) {
        if (identical(e[[1]], as.name("source")) && length(e) >= 2 && is.character(e[[2]]))
          out <<- c(out, e[[2]])
        for (a in as.list(e)[-1]) if (!missing(a)) walk(a)
      }
    }
    for (e in ex) walk(e)
    unique(out)
  }
  files <- c(.mc_loaders, "R/startup/meta_cache.R", "R/startup/load_light.R")
  repeat {                                   # close over source() calls inside the loaders (np_carveout.R, ...)
    more <- setdiff(unlist(lapply(setdiff(files, "R/startup/load_light.R"), sourced_in)), files)
    more <- more[file.exists(more)]
    if (!length(more)) break
    files <- c(files, more)
  }
  # helper files load_light.R sources that define a function the loaders reference by name
  used <- unique(unlist(lapply(files[files != "R/startup/load_light.R"], function(f)
    all.names(parse(f, keep.source = FALSE)))))
  for (h in setdiff(sourced_in("R/startup/load_light.R"), files)) {
    if (!file.exists(h)) next
    defs <- vapply(parse(h, keep.source = FALSE), function(e)
      if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) && is.name(e[[2]]) &&
          is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))) as.character(e[[2]]) else NA_character_,
      character(1))
    if (any(defs[!is.na(defs)] %in% used)) files <- c(files, h)
  }
  # dcv_source_file() resolves a file name through python/fetch/fetch_data.py, data/sources/data_sources.csv and
  # the per-user path table, so the path a loader reads can change without any R file changing
  if ("dcv_source_file" %in% used)
    files <- c(files, "python/fetch/fetch_data.py", "data/sources/data_sources.csv", file.path("data", "private", "paths.csv"))
  sort(unique(files[file.exists(files)]))
}

#' The code key and what went into it (named list, compared field by field to explain a miss).
.mc_code_state <- function() {
  files <- .mc_code_files()
  txt <- unlist(lapply(files, readLines, warn = FALSE))
  envs <- sort(unique(unlist(regmatches(txt, gregexpr('(?<=Sys\\.getenv\\(")DCV_[A-Z0-9_]+', txt, perl = TRUE)))))
  envs <- setdiff(envs, "DCV_NO_META_CACHE")
  pkgs <- c("dplyr", "readr", "vroom", "arrow", "tibble", "tidyselect", "vctrs", "rlang", "tidyr")
  list(
    code = stats::setNames(unname(tools::md5sum(files)), files),
    env = stats::setNames(vapply(envs, Sys.getenv, "", unset = "<unset>"), envs),
    session = c(dcv.banc.live = as.character(isTRUE(getOption("dcv.banc.live", FALSE))),
                interactive = as.character(interactive()),
                local_data_root = if (exists("local_data_root")) local_data_root else "<unset>",
                wd = getwd(), R = R.version.string),
    packages = vapply(pkgs, function(p) tryCatch(as.character(utils::packageVersion(p)),
                                                  error = function(e) "<absent>"), ""))
}
.mc_key <- function(state) substr(.mc_md5_string(paste(unlist(lapply(state, function(x)
  paste(names(x), x, sep = "=", collapse = "\n"))), collapse = "\n")), 1, 16)
.mc_md5_string <- function(s) { f <- tempfile(); on.exit(unlink(f)); writeLines(s, f, useBytes = TRUE); unname(tools::md5sum(f)) }

.mc_stat <- function(paths) {
  fi <- file.info(paths, extra_cols = FALSE)
  data.frame(path = paths, size = fi$size, mtime = as.numeric(fi$mtime), ctime = as.numeric(fi$ctime),
             stringsAsFactors = FALSE)
}

#' Why a stored input table no longer matches the disk ("" when it matches).
.mc_input_changes <- function(inputs) {
  if (!nrow(inputs)) return(character())
  now <- .mc_stat(inputs$path)
  why <- character()
  for (i in seq_len(nrow(inputs))) {
    p <- inputs$path[i]
    if (is.na(now$size[i])) { why <- c(why, paste0(p, " is gone")); next }
    if (now$size[i] == inputs$size[i] && now$mtime[i] == inputs$mtime[i] && now$ctime[i] == inputs$ctime[i]) next
    if (unname(tools::md5sum(p)) != inputs$md5[i]) why <- c(why, paste0(p, " changed (md5)"))
  }
  why
}

#' Explain a miss on the code key against the newest other cache in data/cache (or say there is none).
.mc_explain_code_miss <- function(state) {
  others <- Sys.glob(file.path(.mc_dir_root, "meta_cache_*", "manifest.rds"))
  if (!length(others)) return("no meta cache yet")
  m <- tryCatch(readRDS(others[which.max(file.mtime(others))]), error = function(e) NULL)
  if (is.null(m)) return("the newest meta cache manifest is unreadable")
  why <- character()
  for (field in names(state)) {
    a <- state[[field]]; b <- m$state[[field]]
    for (n in union(names(a), names(b)))
      if (!identical(unname(a[n]), unname(b[n]))) why <- c(why, sprintf("%s %s: %s -> %s", field, n,
                                                                        b[n] %||% "<none>", a[n] %||% "<none>"))
  }
  if (!length(why)) "an unknown key difference" else why
}

#' Run the two loaders with input tracing; returns what changed in globalenv() plus the trace.
.mc_build <- function() {
  ge <- globalenv()
  before_names <- ls(ge, all.names = TRUE)
  before <- mget(before_names, envir = ge)
  rec <- new.env()
  rec$read <- character(); rec$exists <- character(); rec$absent <- character(); rec$wrote <- character()
  rec$log <- list()
  readers <- list(readr = "read_csv", utils = "read.csv", arrow = c("read_feather", "read_parquet"))
  tr_read <- bquote(if (is.character(file) && length(file) == 1L) assign("read", c(get("read", envir = .(rec)), file), envir = .(rec)))
  tr_write <- bquote(if ((is.character(sink) && length(sink) == 1L)) assign("wrote", c(get("wrote", envir = .(rec)), sink), envir = .(rec)))
  tr_exists <- bquote({
    .rv <- returnValue(); .p <- c(...)
    if (is.logical(.rv) && length(.rv) == length(.p) && any(!.rv)) assign("absent", c(get("absent", envir = .(rec)), .p[!.rv]), envir = .(rec))
  })
  traced <- list()
  on.exit({
    for (t in traced) suppressMessages(if (is.null(t$ns)) untrace(t$fn) else untrace(t$fn, where = asNamespace(t$ns)))
  }, add = TRUE)
  for (ns in names(readers)) for (fn in readers[[ns]]) {
    suppressMessages(trace(fn, tracer = tr_read, where = asNamespace(ns), print = FALSE))
    traced[[length(traced) + 1]] <- list(ns = ns, fn = fn)
  }
  suppressMessages(trace("write_feather", tracer = tr_write, where = asNamespace("arrow"), print = FALSE))
  traced[[length(traced) + 1]] <- list(ns = "arrow", fn = "write_feather")
  suppressMessages(trace("file.exists", exit = tr_exists, print = FALSE))
  traced[[length(traced) + 1]] <- list(ns = NULL, fn = "file.exists")

  withCallingHandlers({
    for (f in .mc_loaders) .mc_source(f)
  }, warning = function(w) rec$log[[length(rec$log) + 1]] <- list(type = "warning", text = conditionMessage(w)),
     message = function(m) rec$log[[length(rec$log) + 1]] <- list(type = "message", text = conditionMessage(m)))

  after_names <- ls(ge, all.names = TRUE)
  changed <- vapply(intersect(after_names, before_names), function(n) !identical(get(n, envir = ge), before[[n]]), TRUE)
  list(names = sort(c(setdiff(after_names, before_names), names(changed)[changed])),
       removed = setdiff(before_names, after_names), rec = rec)
}
.mc_source <- function(f) source(f, local = globalenv())

#' Inside the repo or the local data root, and not a temp file: the paths worth fingerprinting.
.mc_keep_path <- function(p) {
  p <- unique(p[nzchar(p)])
  ab <- normalizePath(p, mustWork = FALSE)
  roots <- unique(normalizePath(c(getwd(), if (exists("local_data_root")) local_data_root), mustWork = FALSE))
  inside <- Reduce(`|`, lapply(roots, function(r) startsWith(ab, paste0(r, "/"))), FALSE) | !grepl("^/", p)
  p[inside & !startsWith(ab, normalizePath(tempdir(), mustWork = FALSE)) &
    !grepl("^data/cache/meta_cache_", p)]
}

#' Store the built globals; returns TRUE when written. Refuses (warning) for live / unserialisable state.
.mc_write <- function(dir, state, built) {
  ge <- globalenv()
  refuse <- character()
  if (isTRUE(get0("banc.annotations.live", envir = ge))) refuse <- c(refuse, "BANC annotations came from a LIVE source")
  if (exists("nuc.map", envir = ge, inherits = FALSE)) refuse <- c(refuse, "nucleus_id was recovered live via banc_nuclei()")
  if (exists("gcs_fs", envir = ge, inherits = FALSE)) refuse <- c(refuse, "a loader fetched from GCS this session")
  if (exists("fafb.edgelist", envir = ge, inherits = FALSE) && is.null(get("fafb.edgelist", envir = ge)))
    refuse <- c(refuse, "fafb.edgelist is NULL (fetch failed)")
  bad <- built$names[vapply(built$names, function(n) {
    v <- get(n, envir = ge)
    is.environment(v) || typeof(v) %in% c("externalptr", "environment") || inherits(v, "python.builtin.object")
  }, TRUE)]
  if (length(bad)) refuse <- c(refuse, paste0("unserialisable global(s): ", paste(bad, collapse = ", ")))
  if (length(refuse)) {
    warning("meta cache NOT written: ", paste(refuse, collapse = "; "), ". The next load_light.R will run ",
            "the loaders again.", call. = FALSE)
    return(FALSE)
  }
  rec <- built$rec
  inputs <- .mc_keep_path(c(rec$read, .mc_extra_inputs))
  inputs <- inputs[file.exists(inputs)]
  st <- .mc_stat(inputs); st$md5 <- unname(tools::md5sum(inputs))
  absent <- setdiff(.mc_keep_path(c(rec$absent, .mc_extra_inputs)), c(inputs, .mc_keep_path(rec$wrote)))
  absent <- absent[!file.exists(absent)]
  outputs <- .mc_keep_path(rec$wrote); outputs <- outputs[file.exists(outputs)]
  out_md5 <- stats::setNames(unname(tools::md5sum(outputs)), outputs)

  tmp <- paste0(dir, ".tmp", Sys.getpid())
  unlink(tmp, recursive = TRUE); dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  ok <- FALSE
  on.exit(if (!ok) unlink(tmp, recursive = TRUE), add = TRUE)
  objs <- mget(built$names, envir = ge)
  frames <- list()
  for (n in names(objs)) {
    v <- objs[[n]]
    if (!is.data.frame(v) || nrow(v) < 5000 ||
        !all(vapply(v, function(col) is.atomic(col) && is.null(dim(col)), TRUE))) next
    f <- sprintf("frame_%03d.feather", length(frames) + 1L)
    arrow::write_feather(v, file.path(tmp, f))
    at <- attributes(v); at$names <- NULL; at$row.names <- NULL
    back <- .mc_read_frame(file.path(tmp, f), at)
    if (identical(back, v)) {
      frames[[n]] <- list(file = f, attrs = at); objs[[n]] <- NULL
    } else unlink(file.path(tmp, f))       # not round-trip exact: it goes into the RDS instead
  }
  saveRDS(objs, file.path(tmp, "objects.rds"), compress = FALSE)
  manifest <- list(state = state, key = basename(dir), inputs = st, absent = absent, outputs = out_md5,
                   frames = frames, removed = built$removed, log = rec$log, written = Sys.time(),
                   pid = Sys.getpid())
  saveRDS(manifest, file.path(tmp, "manifest.rds"))
  old <- paste0(dir, ".old", Sys.getpid())
  if (dir.exists(dir)) file.rename(dir, old)
  if (!file.rename(tmp, dir)) {
    message("meta cache: another process wrote ", dir, " first; keeping theirs")
    unlink(old, recursive = TRUE)
    return(FALSE)
  }
  ok <- TRUE
  unlink(old, recursive = TRUE)
  # keep the disk small (each cache is ~0.5 GB): drop OTHER meta caches older than 10 minutes (a sibling
  # process may be writing or reading a newer one right now, so very recent ones stay)
  for (d in setdiff(Sys.glob(file.path(.mc_dir_root, "meta_cache_*")), dir))
    if (difftime(Sys.time(), file.mtime(d), units = "mins") > 10) unlink(d, recursive = TRUE)
  message("meta cache written: ", dir, " (", length(built$names), " globals; ", nrow(st), " input files, ",
          length(absent), " checked-absent, ", length(out_md5), " loader output(s))")
  TRUE
}

.mc_read_frame <- function(path, attrs) {
  y <- arrow::read_feather(path)
  for (a in names(attrs)) attr(y, a) <- attrs[[a]]
  y
}

#' Restore globals from a cache dir; returns NULL on success, else the reason it could not.
.mc_restore <- function(dir) {
  m <- tryCatch(readRDS(file.path(dir, "manifest.rds")), error = function(e) NULL)
  if (is.null(m)) return("its manifest is unreadable")
  why <- .mc_input_changes(m$inputs)
  appeared <- m$absent[file.exists(m$absent)]
  if (length(appeared)) why <- c(why, paste0(appeared, " now exists (was absent)"))
  for (p in names(m$outputs)) {
    if (!file.exists(p)) why <- c(why, paste0("loader output ", p, " is gone"))
    else if (unname(tools::md5sum(p)) != m$outputs[[p]]) why <- c(why, paste0("loader output ", p, " changed"))
  }
  if (length(why)) return(why)
  vals <- tryCatch({
    objs <- readRDS(file.path(dir, "objects.rds"))
    for (n in names(m$frames)) objs[[n]] <- .mc_read_frame(file.path(dir, m$frames[[n]]$file), m$frames[[n]]$attrs)
    objs
  }, error = function(e) e)
  if (inherits(vals, "error")) return(paste0("it could not be read (", conditionMessage(vals), ")"))
  for (entry in m$log) if (entry$type == "message") message(entry$text, appendLF = FALSE) else
    warning(entry$text, call. = FALSE)
  ge <- globalenv()
  if (length(m$removed)) rm(list = intersect(m$removed, ls(ge, all.names = TRUE)), envir = ge)
  list2env(vals, envir = ge)
  message("meta cache HIT: ", dir, " (built ", format(m$written, "%Y-%m-%d %H:%M"), "; ", length(vals),
          " globals; ", nrow(m$inputs), " inputs unchanged; ",
          sum(vapply(m$log, function(e) e$type == "warning", TRUE)), " loader warning(s) replayed above)")
  NULL
}

#' load_light.R's entry point: restore the loaders' globals from the cache, or run the loaders and
#' write the cache. Returns invisibly "hit", "built" or "off".
dcv_load_meta_cached <- function() {
  if (identical(Sys.getenv("DCV_NO_META_CACHE"), "1")) {
    message("meta cache: OFF (DCV_NO_META_CACHE=1); running the loaders")
    for (f in .mc_loaders) .mc_source(f)
    return(invisible("off"))
  }
  state <- .mc_code_state()
  dir <- file.path(.mc_dir_root, paste0("meta_cache_", .mc_key(state)))
  why <- if (dir.exists(dir)) .mc_restore(dir) else .mc_explain_code_miss(state)
  if (is.null(why)) return(invisible("hit"))
  message("meta cache: rebuilding because ", paste(utils::head(why, 10), collapse = "; "),
          if (length(why) > 10) sprintf(" (+%d more)", length(why) - 10) else "")
  built <- .mc_build()
  dir.create(.mc_dir_root, showWarnings = FALSE, recursive = TRUE)
  tryCatch(.mc_write(dir, state, built), error = function(e)
    warning("meta cache NOT written (", conditionMessage(e), "); the loaded globals are fine, the next ",
            "load will rebuild.", call. = FALSE))
  invisible("built")
}
