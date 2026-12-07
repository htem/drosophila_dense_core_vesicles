# Twig pruning for SWC tables, one rule for every reader (Python twin: python/common/swc_prune.py, same algorithm).
# DCV_TWIG_PRUNE_UM (um; default 0 = the table is returned unchanged): one pass over the tree as read, every terminal twig
# (tip to the first branch point) SHORTER than this is dropped, the branch point itself is kept. A path from a tip to the
# root without a branch point is never a twig. Labels, radii, coordinates and the root are untouched, and readers map DCVs
# and synapses to the nearest surviving node because the prune happens at the read.
swc_prune_um <- function() {
  v <- Sys.getenv("DCV_TWIG_PRUNE_UM", "")
  um <- if (nzchar(trimws(v))) suppressWarnings(as.numeric(v)) else 0
  if (!is.finite(um) || um < 0) stop("DCV_TWIG_PRUNE_UM = '", v, "' is not a length >= 0")
  um
}

#' Drop short terminal twigs. `w`: SWC table (data.frame / data.table); `cols` names its node, x, y, z (nm) and parent columns.
swc_prune_table <- function(w, cols = c("node", "x", "y", "z", "par")) {
  um <- swc_prune_um()
  if (um == 0 || nrow(w) < 3) return(w)
  d <- as.data.frame(w)[, cols]
  pi_ <- match(d[[5]], d[[1]]); n <- nrow(d)
  nc <- tabulate(pi_[!is.na(pi_)], nbins = n)
  ch <- which(!is.na(pi_)); seg <- numeric(n); X <- as.matrix(d[, 2:4])
  seg[ch] <- sqrt(rowSums((X[ch, , drop = FALSE] - X[pi_[ch], , drop = FALSE])^2))
  keep <- rep(TRUE, n)
  for (tip in which(nc == 0 & !is.na(pi_))) {
    path <- integer(0); u <- tip; len <- 0
    while (!is.na(pi_[u]) && nc[u] < 2) { path <- c(path, u); len <- len + seg[u]; u <- pi_[u]; if (len >= um * 1000) break }
    if (len < um * 1000 && nc[u] >= 2) keep[path] <- FALSE
  }
  w[which(keep), ]
}
