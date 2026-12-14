# skeleton_source.R -- which skeleton each BANC neuron's split comes from: data/banc/banc_888_skeleton_source.csv.gz (id, source, reason).
# skeletor = the skeletor skeleton of the mesh; published_l2 / published_mesh / published_unknown = the published split skeleton, kept
# where skeletor failed or was not run; none = no split skeleton. skeleton_source_line(x): one sidecar line with the counts by source;
# x = BANC ids, or a csv holding id (or pre) and, when both datasets are in it, dataset.
# banc_volume_line() / banc_label_line(): one sidecar line each on the BANC radius volumes and the BANC connection labels, built from
# what the run recorded -- RUN_SETTINGS_FILE (O2 script npdcv/run_all.sh; placed by laptop_fetch.py), SPLIT_MARK_FILE
# (O2 script npdcv/laptop_split_decisions.py) and the radius_split column of compartment_volume.csv. NULL when there is nothing to state,
# and NULL with a warning when the record is absent.
SKELETON_SOURCE_FILE <- "data/banc/banc_888_skeleton_source.csv.gz"
skeleton_source_line <- function(x, what = "BANC neurons") {
  if (!file.exists(SKELETON_SOURCE_FILE)) { warning("skeleton_source_line: ", SKELETON_SOURCE_FILE, " ABSENT -- counts by source not stated"); return(NULL) }
  if (length(x) == 1 && grepl("\\.csv(\\.gz)?$", x)) {
    if (!file.exists(x)) { warning("skeleton_source_line: ", x, " ABSENT -- counts by source not stated for ", what); return(NULL) }
    d <- as.data.frame(data.table::fread(x, colClasses = list(character = intersect(c("id", "pre"), names(data.table::fread(x, nrows = 0))))))
    if ("dataset" %in% names(d)) d <- d[tolower(d$dataset) == "banc", , drop = FALSE]
    x <- d[[intersect(c("id", "pre"), names(d))[1]]]
  }
  x <- unique(as.character(x)); s <- data.table::fread(SKELETON_SOURCE_FILE, colClasses = "character")
  v <- s$source[match(x, s$id)]; v[is.na(v)] <- "not listed"
  n <- sort(table(v), decreasing = TRUE)
  sprintf("Skeleton source, %s (n = %s): %s.", what, format(length(x), big.mark = ","),
          paste(names(n), format(as.integer(n), big.mark = ",", trim = TRUE), collapse = ", "))
}
# USE FLAGS of the skeleton table (O2 script skeletor_only/final_tree.py): `use` = "whole-cell and cell-body measures only" marks a
# skeleton that fills the cell body (rescued l_NSC_ITP pair); `cable_gt5x_l2` = skeleton cable more than 5x the L2 cable (comb
# fill in thick efferent fibres). skeleton_use_drop(d, scope) drops BANC rows (FAFB rows untouched):
#   scope "per_cable"   -- per-cable and skeleton-geometry measures (pools, T-bar bands, near-presynapse window, packets,
#                          compartment shares by skeleton label, kinds): neurons whose `use` is cell-body / whole-cell only
#   scope "whole_cable" -- whole-cable measures (primary-neurite turnover, whole-cell NP-DCVs per um): those AND cable_gt5x_l2
# Why a BANC segment has no usable skeleton: unannotated fragment, non-neuronal, failed validation, no split, no synapses, no mesh.
# Counts and cell-body densities keep every neuron. The dropped count rides along as attr "skeleton_excluded";
# skeleton_use_line(x) is the sidecar line. A missing table or column STOPS (the rule cannot be applied silently).
SKELETON_USE_LIMITED <- "whole-cell and cell-body measures only"
skeleton_use_ids <- local({
  cache <- NULL
  function(scope = c("per_cable", "whole_cable")) {
    scope <- match.arg(scope)
    if (is.null(cache)) {
      if (!file.exists(SKELETON_SOURCE_FILE)) stop("skeleton_use_ids: ", SKELETON_SOURCE_FILE, " ABSENT -- the skeleton use rule cannot be applied")
      s <- data.table::fread(SKELETON_SOURCE_FILE, colClasses = "character")
      miss <- setdiff(c("id", "use", "cable_gt5x_l2"), names(s))
      if (length(miss)) stop("skeleton_use_ids: ", SKELETON_SOURCE_FILE, " has no column(s) ", paste(miss, collapse = ", "),
                             " -- not the final skeleton table (O2 script skeletor_only/final_tree.py)")
      lim <- s$id[startsWith(s$use, "whole-cell") | grepl("cell-body measures only", s$use, fixed = TRUE)]
      if (length(lim) == 0) warning("skeleton_use_ids: no neuron in ", SKELETON_SOURCE_FILE, " has use '", SKELETON_USE_LIMITED, "'")
      cache <<- list(per_cable = unique(lim), whole_cable = unique(c(lim, s$id[toupper(s$cable_gt5x_l2) == "TRUE"])))
    }
    cache[[scope]]
  }
})
skeleton_use_drop <- function(d, scope = c("per_cable", "whole_cable"), id_col = "id", dataset_col = "dataset", dataset = NULL,
                              type_col = "cell_type", what = "") {
  scope <- match.arg(scope); dt <- data.table::is.data.table(d)
  ds <- tolower(rep_len(if (!is.null(dataset)) dataset else d[[dataset_col]], nrow(d)))
  hit <- ds == "banc" & as.character(d[[id_col]]) %in% skeleton_use_ids(scope)
  ids <- unique(as.character(d[[id_col]][hit]))
  ty <- if (type_col %in% names(d)) sort(unique(stats::na.omit(as.character(d[[type_col]][hit])))) else character(0)
  out <- if (dt) d[!hit] else d[!hit, , drop = FALSE]
  # `types`: the named cell types that lose at least one neuron.
  attr(out, "skeleton_excluded") <- list(scope = scope, n_neurons = length(ids), types = ty, what = what)
  if (nzchar(what)) message(sprintf("skeleton use rule [%s, %s]: dropped %d BANC neurons%s", what, scope, length(ids),
                                    if (length(ty)) paste0(" (", paste(head(ty, 12), collapse = ", "), if (length(ty) > 12) ", ..." else "", ")") else ""))
  out
}
skeleton_use_line <- function(x, max_types = 20) {
  ex <- if (!is.null(attr(x, "skeleton_excluded"))) attr(x, "skeleton_excluded") else x
  rule <- if (ex$scope == "per_cable") sprintf("skeleton table use = '%s'", SKELETON_USE_LIMITED) else
    sprintf("skeleton table use = '%s', or cable more than 5x the L2 cable (cable_gt5x_l2)", SKELETON_USE_LIMITED)
  ty <- ex$types
  sprintf("Skeleton use rule (%s measure; R/startup/skeleton_source.R, %s): %d BANC neurons dropped%s; counts and cell-body densities keep them.",
          sub("_", "-", ex$scope), rule, ex$n_neurons,
          if (length(ty)) sprintf(" (%s%s)", paste(head(ty, max_types), collapse = ", "),
                                  if (length(ty) > max_types) sprintf(", +%d more types", length(ty) - max_types) else "") else "")
}
# The datasets whose Figure 3g compartment volumes use the published split skeletons: env DCV_VOLUME_PUBLISHED_SPLIT when it is
# set (empty = none), else the default of data/derived/npdcv_run/run_settings.sh, the one place the decision is written.
volume_published_split <- function() {
  v <- Sys.getenv("DCV_VOLUME_PUBLISHED_SPLIT", unset = NA)
  if (is.na(v)) {
    v <- system2("bash", c("-c", shQuote("source data/derived/npdcv_run/run_settings.sh && printf %s \"$DCV_VOLUME_PUBLISHED_SPLIT\"")), stdout = TRUE)
    if (!is.null(attr(v, "status"))) stop("volume_published_split: data/derived/npdcv_run/run_settings.sh could not be read")
    v <- paste(v, collapse = "")
  }
  v <- strsplit(v, ",")[[1]]; v[nzchar(v)]
}
# stop_if_stale(out, inputs, what): an analysis table must be newer than every input it is made from, and than the fetch stamp
# (data/derived/npdcv_run/fetch.json) when a run was fetched: a table left by an analysis that failed, or did not run, is not drawn.
stop_if_stale <- function(out, inputs, what, fetch = "data/derived/npdcv_run/fetch.json") {
  if (!file.exists(out)) stop(what, ": ", out, " ABSENT")
  inputs <- c(inputs, if (file.exists(fetch)) fetch)
  miss <- inputs[!file.exists(inputs)]; if (length(miss)) stop(what, ": input(s) ABSENT: ", paste(miss, collapse = ", "))
  newer <- inputs[file.mtime(inputs) > file.mtime(out)]
  if (length(newer)) stop(what, ": ", out, " (", format(file.mtime(out), "%d %b %H:%M"), ") is OLDER than ", paste(newer, collapse = ", "),
                          " -- its analysis did not run, or failed, after these were written; rerun it (the panel is NOT drawn from the stale table)")
  invisible(TRUE)
}
RUN_SETTINGS_FILE <- "data/derived/npdcv_run/run_settings.txt"
SPLIT_MARK_FILE <- "data/derived/split_rerun/applied.json"
SKELETOR_RADIUS <- "skeletor radius = mean distance to the 5 nearest mesh vertices, doubled from the stored value"
run_setting <- function(key) {
  if (!file.exists(RUN_SETTINGS_FILE)) {
    warning("run_setting: ", RUN_SETTINGS_FILE, " ABSENT -- ", key, " of the O2 run NOT KNOWN, the sidecar line built from it is left out")
    return(NA_character_)
  }
  l <- readLines(RUN_SETTINGS_FILE, warn = FALSE); v <- sub("^[^=]*=", "", l[startsWith(l, paste0(key, "="))])
  if (length(v) != 1) { warning("run_setting: ", key, " NOT RECORDED in ", RUN_SETTINGS_FILE, " -- the sidecar line built from it is left out"); return(NA_character_) }
  v
}
.twig_phrase <- function() {
  um <- suppressWarnings(as.numeric(run_setting("DCV_TWIG_PRUNE_UM")))
  if (is.finite(um) && um > 0) sprintf("twigs shorter than %s um pruned", format(um)) else NULL
}
# on only when the run labelled BANC connections from the split skeletons (DCV_SYN_LABEL = swc; R/startup/syn_label_swc.R)
banc_label_line <- function() {
  v <- run_setting("DCV_SYN_LABEL"); if (is.na(v) || v != "swc") return(NULL)
  tw <- .twig_phrase()
  paste0("Compartments of BANC connections are the label of the nearest node of the neuron's split skeleton, the skeleton its DCV labels use",
         if (!is.null(tw)) paste0(" (", tw, ")"), ".")
}
# which: "radius_tables" = the T-bar band, T-bar distance, caliber and dendritic-volume tables (published or rerun: SPLIT_MARK_FILE, rerun
# when laptop_split_decisions.py was not run); "compartment_volume" = Figure 3g's table (its radius_split column)
banc_volume_line <- function(which = c("radius_tables", "compartment_volume")) {
  which <- match.arg(which)
  root <- run_setting("DCV_CONNECTOMES"); if (is.na(root) || !nzchar(root)) return(NULL)   # empty = the published splits throughout
  src <- if (which == "radius_tables") {
    if (file.exists(SPLIT_MARK_FILE)) jsonlite::fromJSON(SPLIT_MARK_FILE)$settings$radius_tables else "rerun"
  } else {
    vt <- data.table::fread("data/derived/compartment/compartment_volume.csv")
    if (!"radius_split" %in% names(vt)) {
      warning("banc_volume_line: compartment_volume.csv has NO radius_split column (rerun R/analysis/compartment_volume.R) -- line left out")
      return(NULL)
    }
    vt$radius_split[vt$dataset == "banc"][1]
  }
  if (identical(src, "published") && which == "compartment_volume")
    return(paste("BANC compartment volumes use the published split skeletons (held tables compartment_volume_inputs_banc.csv.gz and",
                 "compartment_cone_volume_banc.csv.gz; DCV_VOLUME_PUBLISHED_SPLIT, data/derived/npdcv_run/run_settings.sh); the other BANC panels use the split skeletons of the run."))
  if (identical(src, "published")) return("BANC radius volumes use the published split skeletons; the other BANC panels use the split skeletons of the run.")
  if (!identical(src, "rerun")) stop("banc_volume_line: radius split '", src, "' is neither published nor rerun")
  paste0("BANC radius volumes use the same split skeletons as the other BANC panels (", paste(c(SKELETOR_RADIUS, .twig_phrase()), collapse = "; "), ").")
}
