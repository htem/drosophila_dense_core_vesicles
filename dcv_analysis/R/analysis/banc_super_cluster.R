########################################################################
#### The BANC `super_cluster` typology, pulled from the SeaTable    ####
########################################################################
# `super_cluster` (e.g. "visceral control", the AN/DN group) exists ONLY in the full SeaTable
# (`banctable_query("SELECT * FROM banc_meta")`); banc.meta.all, the annotations cache and
# bancr::banc_meta() do not carry it. Cached here so panels avoid a slow authenticated query.
# Not the same as the connectivity-UMAP clusters in data/derived/clusters/cluster_names.csv.
#
#   Rscript R/analysis/banc_super_cluster.R          # refresh the cache
# Output: data/derived/clusters/banc_super_cluster.csv (root_id [v888], super_cluster, cluster, cell_type,
#         super_class, root_id_live). Needs BANCTABLE_TOKEN; stops rather than write a partial file.
OUT <- "data/derived/clusters/banc_super_cluster.csv"

main <- function() {
  if (!nzchar(Sys.getenv("BANCTABLE_TOKEN")))
    stop("banc_super_cluster: BANCTABLE_TOKEN is not set. The super_cluster column exists ONLY ",
         "in the SeaTable -- see this file's header for the four routes that do not have it.")
  r <- bancr::banctable_query("SELECT * FROM banc_meta")
  need <- c("root_id", "super_cluster", "cluster", "cell_type", "super_class")
  miss <- setdiff(need, names(r))
  if (length(miss))
    stop("banc_super_cluster: the SeaTable is missing ", paste(miss, collapse = ", "),
         " -- the schema has changed and this cache would be silently wrong.")
  d <- r[, need]
  d <- d[!is.na(d$super_cluster) & nzchar(d$super_cluster), , drop = FALSE]
  # The SeaTable's `root_id` is the LIVE root; everything this cache is joined to uses the v888 id.
  # Re-key here, keeping the SeaTable's id as `root_id_live`.
  d$root_id <- as.character(d$root_id)
  source("R/process/banc_live_to_v888.R")
  d <- banc_live_to_v888(d, who = "banc_super_cluster")
  dir.create(dirname(OUT), showWarnings = FALSE, recursive = TRUE)
  readr::write_csv(d, OUT)
  message("wrote ", OUT, ": ", nrow(d), " neurons in ",
          dplyr::n_distinct(d$super_cluster), " super clusters")
  invisible(d)
}

if (sys.nframe() == 0) main()
