# Re-key a SeaTable-derived BANC table from LIVE root ids to frozen v888 ids.
# Sourced by SeaTable producers. `banctable_query()` returns the live `root_id`, which changes on
# every proofread; the edgelist, influence calculator and banc.meta/banc.dcv use `banc_888_id`, so
# an un-re-keyed table silently misses joins for neurons edited since v888.
# Lookup: the annotation cache, which holds both ids (`root_id` = v888, `root_id_live`) from one
# snapshot. Returns `d` with `id_col` = v888 id and the original kept as `root_id_live`; always
# warns with how many ids were remapped and how many matched neither column (kept, unmapped).
suppressMessages({ library(arrow) })

BANC_ID_CACHE <- "data/banc/banc_888_annotations_cache.feather"

#' Map a live-root-keyed table onto the v888 id through the annotation cache.
#' @param d      data frame holding live root ids in `id_col`
#' @param id_col the id column to re-key (default "root_id")
#' @param who    the calling producer's name, for the warning
banc_live_to_v888 <- function(d, id_col = "root_id", who = "banc_live_to_v888",
                              cache = BANC_ID_CACHE) {
  if (!id_col %in% names(d)) stop(who, ": no `", id_col, "` column to re-key.")
  if ("root_id_live" %in% names(d))
    stop(who, ": the table already carries `root_id_live`, so it has been re-keyed once. ",
         "Mapping it again would look every v888 id up as if it were live.")
  if (!file.exists(cache)) stop(who, ": ", cache, " absent -- it is the only live -> v888 lookup.")
  key <- as.data.frame(arrow::read_feather(cache, col_select = c("root_id", "root_id_live")))
  if (!"root_id_live" %in% names(key))
    stop(who, ": ", cache, " has no `root_id_live` column, so it predates the loader that records live ids ",
         "and its `root_id` is itself live. Reload the BANC meta to rewrite the cache first.")
  key$root_id <- as.character(key$root_id); key$root_id_live <- as.character(key$root_id_live)

  live <- as.character(d[[id_col]])
  # A live root shared by two v888 rows is a post-v888 merge with no single answer: refuse.
  amb <- unique(key$root_id_live[duplicated(key$root_id_live)])
  hit <- intersect(live, amb)
  if (length(hit))
    stop(who, ": ", length(hit), " id(s) map to more than one v888 neuron (e.g. ",
         paste(head(hit, 3), collapse = ", "), "). Resolve these by hand; no rule picks one.")

  v888    <- key$root_id[match(live, key$root_id_live)]
  is_v888 <- is.na(v888) & live %in% key$root_id     # not a known live root, but already a v888 id
  neither <- is.na(v888) & !is_v888
  n_moved <- sum(!is.na(v888) & v888 != live)
  out <- d
  out[[id_col]] <- ifelse(is.na(v888), live, v888)
  out$root_id_live <- live
  warning(who, ": re-keyed live -> v888 through ", basename(cache), ". ", n_moved, " of ",
          nrow(d), " id(s) REMAPPED (the neuron was edited after v888); ", sum(is_v888),
          " were already v888 ids; ", sum(neither), " matched NEITHER column and keep their ",
          "original id", if (any(neither)) " -- these miss every v888 join downstream" else "",
          ".", call. = FALSE, immediate. = TRUE)
  if (anyDuplicated(out[[id_col]]))
    warning(who, ": ", sum(duplicated(out[[id_col]])), " duplicated `", id_col, "` after the ",
            "re-key -- two SeaTable rows now name one v888 neuron.", call. = FALSE, immediate. = TRUE)
  out
}
