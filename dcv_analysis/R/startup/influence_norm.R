# influence_norm.R -- seed-normalised adjusted influence (BANC-project's `influence_norm_log`).
# The influence calculator drives a whole seed group at once, so a large sensory sub-class gives
# more total drive purely because of its size; dividing by seed count removes that (without it,
# column means tracked seed count at r = +0.68 on the sensory-influence matrix).
# Tables hold adjusted influence = log(raw) + 24, so dividing raw by n is subtracting log(n).
# Do not exponentiate back to raw first: raw values reach e^-24 and the round trip loses them.

#' Seed counts per sensory group, from the BANC annotation cache the influence producer seeds from.
#' Named integer vector keyed by both the raw label and its underscores-to-spaces form (panels
#' rename columns for display before normalising).
sensory_seed_counts <- function(axis = "cell_sub_class",
                                ann = "data/banc/banc_888_annotations_cache.feather") {
  if (!file.exists(ann)) stop("sensory_seed_counts: missing ", ann)
  a <- arrow::read_feather(ann)
  s <- a[grepl("sensory", a$super_class) & !is.na(a[[axis]]) &
           a[[axis]] != "" & a[[axis]] != "unknown", , drop = FALSE]
  n <- table(s[[axis]])
  out <- stats::setNames(as.integer(n), names(n))
  alias <- stats::setNames(as.integer(n), gsub("_", " ", names(n)))
  c(out, alias[!names(alias) %in% names(out)])
}

#' Convert a matrix of ADJUSTED influence to BANC-project's `influence_norm_log`.
#'
#' @param M      targets (rows) x sensory groups (columns); values are log(raw) + 24.
#' @param seed_n named counts; defaults to `sensory_seed_counts()`.
#' @return M with log(seed count) subtracted from each column.
#' Stops on any column without a seed count, so no column is left on a different scale.
influence_norm_log <- function(M, seed_n = sensory_seed_counts()) {
  if (!is.matrix(M)) stop("influence_norm_log: M must be a matrix")
  cn <- colnames(M)
  if (is.null(cn)) stop("influence_norm_log: M needs sensory group names as colnames")
  n <- seed_n[cn]
  miss <- cn[is.na(n)]
  if (length(miss))
    stop("influence_norm_log: no seed count for ", length(miss), " of ", length(cn),
         " sensory column(s): ", paste(utils::head(miss, 5), collapse = ", "),
         ". REFUSING to normalise part of a matrix -- the unmatched columns would stay on a ",
         "different scale from the rest and the panel would look finished.")
  if (any(n < 1)) stop("influence_norm_log: seed count below 1")
  sweep(M, 2, log(as.numeric(n)), "-")
}

#' Stop if `m` looks like the RAW unsigned influence score rather than adjusted influence
#' (log(raw) + 24, max about 23). Shared by the efferent influence panels; `path` names the source.
.assert_adjusted_influence <- function(m, path) {
  mx <- suppressWarnings(max(as.matrix(m), na.rm = TRUE))
  if (!is.finite(mx)) return(invisible(NULL))
  if (mx <= 1.5)
    stop("This looks like the RAW UNSIGNED influence score (max ", signif(mx, 3), "), not ",
         "adjusted influence, which runs to about 23. Source: ", path, ". ASB ruled every ",
         "influence analysis onto adjusted influence; do NOT log1p the raw score to imitate it, ",
         "and do not point this panel at the unsigned table.")
  invisible(NULL)
}
