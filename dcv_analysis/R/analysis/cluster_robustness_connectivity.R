#### Are the 28 joint connectivity clusters (Figure 4b) a 2-D-UMAP artefact? (review 2026-10-19) ####
#
# The 28 clusters of the joint FAFB+BANC connectivity embedding (Figure 4b; Methods "Joint connectivity
# embedding and clustering") are cut from the TWO-DIMENSIONAL UMAP coordinates (Ward.D2 + dynamicTreeCut).
# This script asks how much of that partition survives when the clustering
#   (A) is repeated on the same pipeline with other UMAP seeds (the floor: run-to-run noise),
#   (B) skips the UMAP entirely: Leiden on a 15-NN cosine graph in the 100-PC space the UMAP was fed,
#       over a resolution sweep, and
#   (C) keeps the UMAP but sweeps n_neighbors / min_dist, then clusters the 2-D map both by the
#       published cut and by Leiden on a 15-NN graph of the 2-D coordinates.
# Every alternative is scored against the PUBLISHED labels (data/banc/banc_dcv_connectivity_umap_joint.rds,
# read, never rewritten) by adjusted Rand index (ARI) and by pair retention: of the type pairs the 28 put
# together, the share still together. Per published cluster: best-match Jaccard in each alternative.
# The feature matrix is rebuilt with the PRODUCER's own function (.dcv_umap_features_joint, union
# vocabulary) and the PCA with its own call (irlba, 100 PCs, centred, seed 42); the row set is asserted
# identical to the published one.
#
# Out: data/derived/connectivity/clust_robust_connectivity.csv          one row per alternative partition
#      data/derived/connectivity/clust_robust_connectivity_percluster.csv per published cluster x alternative: best Jaccard
#      data/derived/clust_robust_connectivity_pca100.rds     checkpoint: the 100-PC matrix (rows = published rows)
#      data/derived/clust_robust_connectivity_stats.txt      sidecar
# Run:  Rscript R/analysis/cluster_robustness_connectivity.R      (~10-15 min; reads both edgelists)

suppressMessages({
  source("R/startup/load_light.R")
  source("R/figures/panels_dcv_connectivity_umap.R")
  library(igraph)
})
stopifnot(requireNamespace("dynamicTreeCut", quietly = TRUE), requireNamespace("RANN", quietly = TRUE))

PUB   <- "data/banc/banc_dcv_connectivity_umap_joint.rds"
OUT   <- "data/derived/connectivity/clust_robust_connectivity"
CKPT  <- paste0(OUT, "_pca100.rds")
K_NN  <- 15L

# ---- partition comparison -----------------------------------------------------------------------------
source("R/startup/cluster_utils.R")   # ch2(), ari(), pair_keep()
# per reference cluster: best Jaccard overlap with any alternative cluster
best_jacc <- function(ref, alt) {
  vapply(sort(unique(ref)), function(r) {
    a <- ref == r
    max(vapply(unique(alt[a]), function(k) { b <- alt == k; sum(a & b) / sum(a | b) }, 0))
  }, 0)
}

# ---- the published partition and the feature matrix ---------------------------------------------------
pub <- readRDS(PUB)
pdf_ <- pub$df
# Size read from the embedding (it asserted 4,050 rows and 28 clusters, the 2026-10-13 build; the 2026-10-24
# rebuild on v2 and the plateau-start list has 3,531 and 35).
stopifnot(nrow(pdf_) > 0, pub$n_clusters == length(setdiff(unique(as.character(pdf_$cluster)), "other")), !anyDuplicated(pdf_$row))
ref <- as.character(pdf_$cluster)
message(sprintf("published: %d rows, %d clusters, %d unassigned", nrow(pdf_), pub$n_clusters, sum(ref == "other")))

if (file.exists(CKPT)) {
  ck <- readRDS(CKPT); X <- ck$X; extra <- ck$extra_rows_dropped; stopifnot(identical(rownames(X), pdf_$row))
  message("using checkpoint ", CKPT)
} else {
  f <- .dcv_umap_features_joint(vocab = "union")
  stopifnot(!is.null(f))
  # The DCV-rich threshold may have moved since the published run, so the rebuild can carry EXTRA types:
  # every published row must be present and the vocabulary the same size; extras are dropped and counted.
  extra <- setdiff(rownames(f$feat), pdf_$row); lost <- setdiff(pdf_$row, rownames(f$feat))
  if (length(lost) || ncol(f$feat) != pub$feat_dim[2])
    stop(sprintf("rebuilt matrix (%d x %d) does not contain the published one (%d x %d; %d published rows missing) -- ",
                 nrow(f$feat), ncol(f$feat), pub$feat_dim[1], pub$feat_dim[2], length(lost)),
         "refusing to score alternatives against labels made from different data.")
  if (length(extra)) warning(sprintf("rebuild carries %d row(s) the published run did not (%s) -- dropped", length(extra),
                                     paste(extra, collapse = ", ")), call. = FALSE)
  feat <- f$feat[pdf_$row, , drop = FALSE]
  set.seed(UMAP_SEED)
  pca <- irlba::prcomp_irlba(feat, n = 100L, center = TRUE, scale. = FALSE)
  X <- pca$x; rownames(X) <- pdf_$row
  saveRDS(list(X = X, extra_rows_dropped = extra,
               note = "100-PC scores of the joint connectivity matrix, rows in published order (cluster_robustness_connectivity.R)"), CKPT)
  rm(feat, f); gc()
}
stopifnot(ncol(X) == pub$n_pcs)

# ---- the type annotations for the headline groupings --------------------------------------------------
ann <- dplyr::bind_rows(
  banc.dcv %>% dplyr::transmute(dataset = "BANC", ct = dplyr::coalesce(as.character(fafb_cell_type), as.character(cell_type)),
                                sc = as.character(super_class)),
  fafb.meta %>% dplyr::transmute(dataset = "FAFB", ct = as.character(cell_type), sc = as.character(super_class))) %>%
  dplyr::filter(!is.na(ct), ct != "") %>% dplyr::group_by(dataset, ct) %>% dplyr::summarise(sc = modal(sc), .groups = "drop")
sc <- ann$sc[match(paste(pdf_$dataset, pdf_$cell_type), paste(ann$dataset, ann$ct))]
is_motor <- sc %in% "motor"
is_ne    <- grepl("visceral_circulatory", sc)
message(sprintf("headline groups: %d motor rows, %d neuroendocrine rows (super_class NA for %d rows)",
                sum(is_motor), sum(is_ne), sum(is.na(sc))))
max_share <- function(lab, flag) if (!any(flag)) NA_real_ else max(table(lab[flag])) / sum(flag)

# ---- clustering helpers -------------------------------------------------------------------------------
# knn_graph(), leiden() and modal() are in R/startup/cluster_utils.R (sourced above).
pub_cut <- function(um) {                                       # the published cut on a 2-D map
  d <- stats::dist(um); hc <- stats::hclust(d, method = "ward.D2")
  as.integer(dynamicTreeCut::cutreeDynamic(hc, distM = as.matrix(d), deepSplit = 4, minClusterSize = 2, verbose = 0))
}
run_umap_robust <- function(nn, md, seed) {   # this script's settings; not panels_spectral_umap_dcv.R's run_umap()
  set.seed(seed)
  uwot::umap(X, metric = "cosine", n_epochs = 500, n_neighbors = nn, min_dist = md, n_trees = 100, n_components = 2)
}

rows <- list(); per <- list()
# Append one scored partition (and its per-cluster best Jaccard) and print a summary line.
score <- function(family, space, method, setting, lab, ...) {
  lab <- as.character(lab)
  rows[[length(rows) + 1L]] <<- data.frame(
    family = family, space = space, method = method, setting = setting, n_clusters = length(unique(lab)), ...,
    ari = ari(ref, lab), pair_kept = pair_keep(ref, lab), pair_precision = pair_keep(lab, ref),
    motor_max_share = max_share(lab, is_motor), ne_max_share = max_share(lab, is_ne),
    stringsAsFactors = FALSE)
  bj <- best_jacc(ref, lab)
  per[[length(per) + 1L]] <<- data.frame(family = family, method = method, setting = setting,
                                         cluster = sort(unique(ref)), best_jaccard = bj, stringsAsFactors = FALSE)
  message(sprintf("  %-10s %-26s %-22s K=%3d  ARI %.3f  pairs kept %.2f", family, method, setting,
                  length(unique(lab)), tail(rows, 1)[[1]]$ari, tail(rows, 1)[[1]]$pair_kept))
}

# the published partition against itself: the reference values of the headline shares
score("published", "umap2d", "ward_dynamictreecut", "nn15_md0.1_seed42", ref)

# (A) the published pipeline, rerun: seed 42 (reproduction) and two other seeds (run-to-run floor)
for (s in c(42L, 43L, 44L)) {
  um <- run_umap_robust(15L, 0.1, s)
  score("rerun", "umap2d", "ward_dynamictreecut", sprintf("nn15_md0.1_seed%d", s), pub_cut(um))
}

# (B) no UMAP: Leiden on the 15-NN cosine graph in 100-PC space
g_pc <- knn_graph(X, cosine = TRUE)
for (r in c(0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4)) score("pca_leiden", "pc100", "leiden_15nn_cosine", sprintf("res%g", r), leiden(g_pc, r), resolution = r)

# (C) UMAP parameter sweep, then the published cut and Leiden on the 2-D 15-NN graph
grid <- data.frame(nn = c(15L, 10L, 30L, 50L, 15L, 15L), md = c(0.1, 0.1, 0.1, 0.1, 0.01, 0.5))
for (i in seq_len(nrow(grid))) {
  um <- run_umap_robust(grid$nn[i], grid$md[i], 42L)
  tag <- sprintf("nn%d_md%g", grid$nn[i], grid$md[i])
  score("umap_sweep", "umap2d", "ward_dynamictreecut", tag, pub_cut(um), n_neighbors = grid$nn[i], min_dist = grid$md[i])
  g2 <- knn_graph(um, cosine = FALSE)
  for (r in c(0.5, 1, 2)) score("umap_sweep", "umap2d", "leiden_15nn_2d", sprintf("%s_res%g", tag, r), leiden(g2, r),
                                n_neighbors = grid$nn[i], min_dist = grid$md[i], resolution = r)
}

tab <- dplyr::bind_rows(rows)
P <- dplyr::bind_rows(per)
utils::write.csv(tab, paste0(OUT, ".csv"), row.names = FALSE)
utils::write.csv(P, paste0(OUT, "_percluster.csv"), row.names = FALSE)

# ---- sidecar ------------------------------------------------------------------------------------------
fx <- function(x) sprintf("%.2f", x)
pcl <- tab[tab$family == "pca_leiden", ]; kbest <- pcl[which.min(abs(pcl$n_clusters - 28)), ]
sw  <- tab[tab$family == "umap_sweep" & tab$method == "ward_dynamictreecut", ]
rr  <- tab[tab$family == "rerun", ]
lines <- c(
  "Robustness of the 28 joint connectivity clusters to the clustering method (review 2026-10-19, Q.E.D. 5.1)",
  paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  sprintf("rows: %d cell types (BANC + FAFB); features %d; PCs %d (variance retained %.3f)", nrow(X), pub$feat_dim[2], ncol(X), pub$var_retained),
  sprintf("rebuild at today's annotations carried %d extra row(s), dropped: %s", length(extra), paste(extra, collapse = ", ")),
  sprintf("published: %d clusters; motor rows %d (max share %s), neuroendocrine rows %d (max share %s)",
          pub$n_clusters, sum(is_motor), fx(tab$motor_max_share[1]), sum(is_ne), fx(tab$ne_max_share[1])),
  sprintf("published resampling ARI (feature bootstrap, from the rds): median %s", fx(stats::median(pub$stability))),
  sprintf("rerun, same pipeline: ARI %s", paste(sprintf("%s=%s", rr$setting, fx(rr$ari)), collapse = "; ")),
  sprintf("PCA Leiden: ARI range %s-%s over K = %d-%d; K closest to 28: %s (K = %d, ARI %s, pairs kept %s, motor %s, NE %s)",
          fx(min(pcl$ari)), fx(max(pcl$ari)), min(pcl$n_clusters), max(pcl$n_clusters), kbest$setting, kbest$n_clusters,
          fx(kbest$ari), fx(kbest$pair_kept), fx(kbest$motor_max_share), fx(kbest$ne_max_share)),
  sprintf("UMAP sweep, published cut: ARI %s", paste(sprintf("%s=%s (K=%d)", sw$setting, fx(sw$ari), sw$n_clusters), collapse = "; ")),
  "ari: adjusted Rand index vs the published labels; pair_kept: share of published same-cluster type pairs still together;",
  "pair_precision: share of the alternative's same-cluster pairs that the published labels also put together.",
  "source: R/analysis/cluster_robustness_connectivity.R")
writeLines(lines, paste0(OUT, "_stats.txt"))
message(paste(lines, collapse = "\n"))
