# --- Numbers for the 2026-10-19 clustering review: are the clusters / communities / kinds a 2-D-UMAP artefact?
# Sourced by R/text/numbers.R (local = TRUE; appends rows to `df`). A missing table skips its rows with a warning.
# Tables:
#   data/derived/connectivity/clust_robust_connectivity.csv            R/analysis/cluster_robustness_connectivity.R   (28 connectivity clusters)
#   data/derived/connectivity/clust_robust_connectivity_percluster.csv same
#   data/derived/connectivity/clust_robust_repertoire_proxy.csv        R/analysis/cluster_robustness_repertoire.R     (the Figure 2k communities;
#                                                   ONLY the rows that use the published layout are read here -- the
#                                                   proxy-vector rows are provisional and are not quoted)
#   data/derived/dcv_calls/kind_vocabulary_benchmark.csv            O2's O10 (15 appearance kinds against PC-space vocabularies)

local({
  put <- function(name, val, desc) df <<- add_row(df, name, val, "auto", desc)
  csv <- function(p) { if (!file.exists(p)) { warning("numbers_cluster_robustness: missing ", p, " -- rows skipped"); return(NULL) }
                       utils::read.csv(p, stringsAsFactors = FALSE, check.names = FALSE) }
  f2 <- function(x) sprintf("%.2f", x)
  rng <- function(x) if (f2(min(x)) == f2(max(x))) f2(min(x)) else sprintf("%s-%s", f2(min(x)), f2(max(x)))

  # ---- the 28 joint connectivity clusters (Figure 4b; Methods "Joint connectivity embedding and clustering") ------
  tab <- csv("data/derived/connectivity/clust_robust_connectivity.csv")
  if (!is.null(tab)) {
    rr <- tab[tab$family == "rerun", ]; stopifnot(nrow(rr) == 3L)
    pc <- tab[tab$family == "pca_leiden", ]; stopifnot(nrow(pc) >= 6L)
    pcm <- pc[pc$n_clusters >= 18 & pc$n_clusters <= 40, ]; stopifnot(nrow(pcm) >= 3L)
    sw <- tab[tab$family == "umap_sweep" & tab$method == "ward_dynamictreecut", ]; stopifnot(nrow(sw) == 6L)
  }
  P <- csv("data/derived/connectivity/clust_robust_connectivity_percluster.csv")
  if (!is.null(P)) {
    n_pub <- length(unique(P$cluster))   # published clusters (28 until the 2026-10-24 rebuild; read, never typed)
    pcj <- P$best_jaccard[P$family == "pca_leiden" & P$setting == "res1"]; stopifnot(length(pcj) == n_pub)
    rr <- stats::aggregate(best_jaccard ~ cluster, P[P$family == "rerun", ], stats::median); stopifnot(nrow(rr) == n_pub)
  }

  # ---- the repertoire communities (Figure 2k): Leiden on the published 2-D layout ---------------------------------
  # Every count below is read from the table's own `published` row (2,667 types / 11 communities until the
  # 2026-10-27 re-cut, 2,148 / 8 after it). The two COARSE layout resolutions (Leiden res 0.25 and 0.5) are the
  # comparable ones; until the re-cut this was written `n_clusters <= 13`, which selected exactly those two rows
  # (K 8 and 13) and would keep only one of them (K 9; res 0.5 gives 14) on the 8-community partition.
  R <- csv("data/derived/connectivity/clust_robust_repertoire_proxy.csv")
  if (!is.null(R)) {
    P <- R[R$family == "published", ]; stopifnot(nrow(P) == 1L)
    L <- R[R$family == "layout2d_published" & R$setting %in% c("leiden_res0.25", "leiden_res0.5"), ]
    stopifnot(nrow(L) >= 2L, all(L$n_types == P$n_types))
  }

  # ---- the 15 appearance kinds (Figure 2d): O10's PC-space vocabularies ------------------------------------------
  V <- csv("data/derived/dcv_calls/kind_vocabulary_benchmark.csv")
  if (!is.null(V)) {
    b <- V[V$vocab %in% c("B_raw6_r0.2", "B_raw6_r0.4"), ]; stopifnot(nrow(b) == 2L)
  }
})
