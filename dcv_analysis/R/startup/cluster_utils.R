# Clustering and partition-comparison helpers shared by the clustering robustness scripts
# (R/analysis/cluster_robustness_connectivity.R, cluster_robustness_repertoire.R). One definition,
# so two robustness results cannot differ because of the helper.
# threshold_propagation_clusters.R keeps its own ari(): it lacks the degenerate-case guard below,
# and switching it would turn a NaN into NA in a published table.

# number of unordered pairs in each count
ch2 <- function(x) sum(x * (x - 1) / 2)

# adjusted Rand index between two partitions; NA when the expected and maximum index coincide
ari <- function(a, b) {
  t <- table(a, b); n <- sum(t)
  i <- ch2(t); ra <- ch2(rowSums(t)); cb <- ch2(colSums(t)); e <- ra * cb / ch2(n); m <- (ra + cb) / 2
  if (isTRUE(all.equal(m, e))) return(NA_real_)
  (i - e) / (m - e)
}

# share of the reference partition's same-cluster pairs that the alternative keeps together
pair_keep <- function(ref, alt) { t <- table(ref, alt); ch2(t) / ch2(table(ref)) }

# Undirected k-nearest-neighbour graph on the rows of M (both robustness scripts use k = 15).
knn_graph <- function(M, k = 15L, cosine = TRUE) {
  if (cosine) M <- M / pmax(sqrt(rowSums(M^2)), 1e-12)        # cosine kNN == Euclidean kNN on unit rows
  nn <- RANN::nn2(M, k = k + 1L)$nn.idx[, -1, drop = FALSE]
  el <- cbind(rep(seq_len(nrow(M)), k), as.vector(nn))
  igraph::simplify(igraph::graph_from_edgelist(el, directed = FALSE))
}

# Leiden (modularity) membership, seeded so a partition is reproducible
leiden <- function(g, res, seed = 42L) {
  set.seed(seed)
  igraph::membership(igraph::cluster_leiden(g, objective_function = "modularity", resolution = res,
                                            n_iterations = -1L))
}

# most common non-empty value, NA when there is none
modal <- function(x) {
  x <- x[!is.na(x) & x != ""]
  if (!length(x)) return(NA_character_)
  names(sort(table(x), decreasing = TRUE))[1]
}
