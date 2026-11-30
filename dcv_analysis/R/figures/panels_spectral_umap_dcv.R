##############################################################################
### panels_spectral_umap_dcv.R
###
### The connectome embedded in connectivity space: spectral embeddings, their clusters and 2D
### UMAP coordinates, written as DATA for downstream analyses (PROVENANCE rows; the spectral
### communities feed python/connectivity/peptide_sharing_connectivity.py and so numbers.R):
###   per-neuron     data/{banc,fafb}/{banc,fafb}_spectral_umap_soma_dcv.csv
###   per cell type  data/derived/clusters/{banc,fafb}_spectral_umap_celltype_soma_dcv.csv
###   joint BANC+FAFB (cocoa/coconatfly: each cell type described by its IN+OUT connectivity to
###   the cell types SHARED across both datasets, PCA(30)): data/combined_spectral_umap_soma_dcv.csv
### The 30 soma_dcv_spectral_umap_* panels this script used to draw were on no page and were
### retired on 2026-10-24; it now writes data only. It was deleted once as an orphan panel
### script (0bd9de87) and RESTORED (ASB, 2026-09-02) because of these data writes.
###
### UMAP: cosine metric, min_dist 0, n_neighbors 30 (per-neuron) / 20 (cell-type, combined);
### PCA(30) before the combined UMAP.
### CLUSTERING is done in FEATURE space, not on the 2D UMAP:
###   - cell-type & combined: dynamicTreeCut (Ward.D2 + cutreeHybrid), as in the
###     graph-cosine-clustering skill / influence_fingerprint_clusters.py.
###   - per-neuron (75k / 43k nodes): a full NxN distance matrix for cutreeHybrid
###     is infeasible (~45 GB / 15 GB), so kmeans on the spectral eigenvectors is
###     retained (the standard final step of spectral clustering).
###
### The spectral eigenvector embedding is the expensive step and is cached to RDS
### (data/banc, data/fafb).
###
### Run from the DCV repo root:
###   Rscript R/figures/panels_spectral_umap_dcv.R
##############################################################################

suppressMessages({
  source("R/startup/load_light.R")   # fafb.meta, fafb.edgelist, banc.dcv, paper.cols, theme_paper
  library(Matrix); library(RSpectra); library(uwot); library(viridisLite)
  library(dynamicTreeCut)
})

set.seed(1)
t0 <- Sys.time()

dir.create("data/banc", showWarnings = FALSE, recursive = TRUE)
dir.create("data/fafb", showWarnings = FALSE, recursive = TRUE)

## Same input-normalised edge cutoff for BOTH datasets (fraction of the post
## node's inputs). Small enough that MOST neurons are retained.
NORM_CUTOFF    <- 0.005   # per-neuron graph
NORM_CUTOFF_CT <- 0.005   # cell-type graph

## --- tuned UMAP / clustering parameters -------------------------------------
UMAP_NN_NEURON <- 30
UMAP_NN_CT     <- 20
UMAP_NN_COMB   <- 20
UMAP_MIN_DIST  <- 0.0
DYN_MIN_SIZE_CT   <- 30   # cutreeHybrid minimum cluster size, cell-type graphs
DYN_MIN_SIZE_COMB <- 150  # cutreeHybrid minimum cluster size, combined graph (coarser)
DYN_DEEP_SPLIT    <- 2
DYN_DEEP_SPLIT_COMB <- 1  # combined: shallower split -> fewer, cleaner clusters
DYN_MAX_N         <- 20000  # above this a full distance matrix is infeasible
KM_K              <- 13   # kmeans cluster count for the per-neuron embeddings
COMB_PCA          <- 30   # PCA components before the combined UMAP

banc_el_file <- "data/banc/banc_888_edgelist_simple_v3.feather"

##############################################################################
### Core spectral embedding (algorithm of spectral_cluster_banc): returns the
### row-normalised bottom-k eigenvectors of the normalised Laplacian, rows named
### by node id. Clustering + UMAP are applied downstream so the (expensive)
### eigendecomposition can be cached and reused across colourings / tunings.
##############################################################################
spectral_embedding_matrix <- function(edgelist, node_ids, cluster_count = 13) {

  el <- edgelist %>%
    dplyr::filter(pre != post, pre %in% node_ids, post %in% node_ids)

  # Iteratively prune to the strongly-connected core (both pre & post present)
  prev_n <- -1
  repeat {
    both <- intersect(unique(el$pre), unique(el$post))
    if (length(both) == prev_n) break
    prev_n <- length(both)
    el <- el %>% dplyr::filter(pre %in% both, post %in% both)
  }
  neuron_ids <- sort(both)
  n <- length(neuron_ids)
  message(sprintf("  spectral_embed: %d nodes, %d edges in connected core", n, nrow(el)))

  id_map <- setNames(seq_along(neuron_ids), neuron_ids)
  el_agg <- el %>%
    dplyr::group_by(pre, post) %>%
    dplyr::summarise(weight = sum(count), .groups = "drop")

  adj <- Matrix::sparseMatrix(
    i = id_map[el_agg$pre], j = id_map[el_agg$post], x = el_agg$weight,
    dims = c(n, n), dimnames = list(neuron_ids, neuron_ids))

  # Column-normalise (post-node inputs), then symmetrise 0.5 (A + A^T)
  col_sums <- Matrix::colSums(adj); col_sums[col_sums == 0] <- 1
  adj_norm <- adj %*% Matrix::Diagonal(n, 1 / col_sums)
  adj_sym  <- 0.5 * (adj_norm + Matrix::t(adj_norm))

  # Normalised Laplacian  L = I - D^-1/2 A D^-1/2
  deg <- Matrix::rowSums(adj_sym); deg[deg == 0] <- 1
  D_inv_sqrt <- Matrix::Diagonal(n, 1 / sqrt(deg))
  laplacian <- Matrix::Diagonal(n) - D_inv_sqrt %*% adj_sym %*% D_inv_sqrt

  # Bottom-k eigenvectors (smallest eigenvalues), row-normalised
  eig <- RSpectra::eigs_sym(laplacian, k = cluster_count, which = "SM")
  row_norms <- sqrt(rowSums(eig$vectors^2)); row_norms[row_norms == 0] <- 1
  embedding <- eig$vectors / row_norms
  rownames(embedding) <- neuron_ids
  embedding
}

## kmeans on the spectral eigenvectors (per-neuron clustering)
kmeans_clusters <- function(mat, k = KM_K, seed = 10) {
  set.seed(seed)
  kmeans(mat, centers = k, nstart = 25, iter.max = 100)$cluster
}

## dynamicTreeCut (Ward.D2 + cutreeHybrid) in feature space -> integer labels.
## Falls back to kmeans when the node count makes a full distance matrix
## infeasible (guarded by DYN_MAX_N).
dynamic_clusters <- function(X, min_size, deep_split = DYN_DEEP_SPLIT, k_fallback = 15) {
  n <- nrow(X)
  if (n > DYN_MAX_N) {
    message(sprintf("  dynamic_clusters: %d nodes > %d, using kmeans fallback (k=%d)",
                    n, DYN_MAX_N, k_fallback))
    return(kmeans_clusters(X, k = k_fallback))
  }
  d  <- dist(X)                      # euclidean in feature space
  hc <- if (requireNamespace("fastcluster", quietly = TRUE))
          fastcluster::hclust(d, method = "ward.D2")
        else hclust(d, method = "ward.D2")
  cut <- dynamicTreeCut::cutreeHybrid(
    dendro = hc, distM = as.matrix(d),
    minClusterSize = min_size, deepSplit = deep_split, verbose = 0)
  lab <- cut$labels
  if (any(lab == 0)) lab[lab == 0] <- max(lab) + 1   # fold unassigned singletons
  lab
}

## UMAP with tuned params
run_umap <- function(X, n_neighbors, min_dist = UMAP_MIN_DIST, seed = 3) {
  set.seed(seed)                    # uwot 0.1.14 has no `seed` arg; seed the RNG
  uwot::umap(as.matrix(X), n_neighbors = n_neighbors, metric = "cosine",
             min_dist = min_dist, n_components = 2, n_threads = 1)
}


source("R/startup/cluster_utils.R")   # modal()
region_grp <- function(x) dplyr::case_when(
  is.na(x)                    ~ NA_character_,
  x == "ventral_nerve_cord"   ~ "VNC",
  x == "neck_connective"      ~ "neck",
  x == ""                     ~ NA_character_,
  TRUE                        ~ "brain")


##############################################################################
### 1. Per-neuron spectral UMAPs (BANC + FAFB), norm-thresholded
##############################################################################
run_neuron_umap <- function(dataset, node_ids, edgelist, meta_lookup, emb_rds, csv_file,
                            title, dcv_stub, region = FALSE) {
  message(sprintf("=== %s per-neuron spectral UMAP ===", dataset))
  if (file.exists(emb_rds)) {
    message("  loading cached spectral embedding")
    mat <- readRDS(emb_rds)
  } else {
    message(sprintf("  eligible nodes: %d", length(node_ids)))
    el <- edgelist %>%
      dplyr::mutate(pre = as.character(pre), post = as.character(post)) %>%
      dplyr::filter(norm >= NORM_CUTOFF)     # SAME input-normalised cutoff both datasets
    mat <- spectral_embedding_matrix(el, node_ids)
    saveRDS(mat, emb_rds)
  }
  cl <- kmeans_clusters(mat, k = KM_K)
  um <- run_umap(mat, UMAP_NN_NEURON)
  df <- data.frame(root_id = rownames(mat), cluster = cl,
                   umap_x = um[, 1], umap_y = um[, 2], stringsAsFactors = FALSE) %>%
    dplyr::left_join(meta_lookup, by = c("root_id" = "key"))
  readr::write_csv(df %>% dplyr::select(root_id, cluster, umap_x, umap_y), csv_file)
  message(sprintf("  %s: %d nodes retained; %d clusters (kmeans)",
                  dataset, nrow(df), length(unique(cl))))
  invisible(df)
}

## BANC nodes: interneuron-like super_classes with a valid root id.
banc_excl <- c("sensory", "motor", "visceral_circulatory", "ascending_visceral_circulatory")
banc_nodes <- banc.dcv %>%
  dplyr::filter(!super_class %in% banc_excl, !is.na(banc_root_id), banc_root_id != "") %>%
  dplyr::pull(banc_root_id) %>% unique()
banc_meta_lookup <- banc.dcv %>%
  dplyr::transmute(key = as.character(banc_root_id), dcv_density = banc_soma_dcv_density,
                   super_class, cell_class, cell_type,
                   region_grp = region_grp(banc_region)) %>%
  dplyr::filter(!is.na(key), key != "") %>% dplyr::distinct(key, .keep_all = TRUE)
banc_el <- arrow::read_feather(banc_el_file)

banc_neuron_df <- run_neuron_umap("BANC", banc_nodes, banc_el, banc_meta_lookup,
                "data/banc/banc_spectral_embedding.rds",
                "data/banc/banc_spectral_umap_soma_dcv.csv",
                "BANC connectome — spectral UMAP",
                "soma_dcv_spectral_umap_banc", region = TRUE)


## FAFB nodes: interneurons (exclude sensory / motor / visceral / optic intrinsic).
fafb_excl <- c("sensory", "sensory_ascending", "sensory_descending",
               "motor", "visceral_circulatory", "optic_lobe_intrinsic")
fafb_nodes <- fafb.meta %>%
  dplyr::filter(!is.na(super_class), !super_class %in% fafb_excl) %>%
  dplyr::pull(root_783) %>% as.character() %>% unique()
fafb_meta_lookup <- fafb.meta %>%
  dplyr::transmute(key = as.character(root_783), dcv_density = soma_dcv_density,
                   super_class, cell_class, cell_type) %>%
  dplyr::filter(!is.na(key), key != "") %>% dplyr::distinct(key, .keep_all = TRUE)

fafb_neuron_df <- run_neuron_umap("FAFB", fafb_nodes, fafb.edgelist, fafb_meta_lookup,
                "data/fafb/fafb_spectral_embedding.rds",
                "data/fafb/fafb_spectral_umap_soma_dcv.csv",
                "FAFB connectome — spectral UMAP",
                "soma_dcv_spectral_umap_fafb", region = FALSE)   # FAFB brain-only


##############################################################################
### 2. Cell-type-level spectral UMAPs
##############################################################################
celltype_edgelist <- function(edgelist, id2ct) {
  edgelist %>%
    dplyr::mutate(pre = as.character(pre), post = as.character(post),
                  pre_ct = id2ct[pre], post_ct = id2ct[post]) %>%
    dplyr::filter(!is.na(pre_ct), !is.na(post_ct), pre_ct != post_ct) %>%
    dplyr::group_by(pre = pre_ct, post = post_ct) %>%
    dplyr::summarise(count = sum(count), .groups = "drop") %>%
    dplyr::group_by(post) %>%
    dplyr::mutate(norm = count / sum(count)) %>%   # inputs to each post type sum to 1
    dplyr::ungroup()
}

run_celltype_umap <- function(dataset, id2ct, ct_meta, edgelist, emb_rds, csv_file,
                              title, dcv_stub, region = FALSE) {
  message(sprintf("=== %s cell-type spectral UMAP ===", dataset))
  if (file.exists(emb_rds)) {
    message("  loading cached cell-type embedding")
    mat <- readRDS(emb_rds)
  } else {
    ct_el <- celltype_edgelist(edgelist, id2ct) %>%
      dplyr::filter(norm >= NORM_CUTOFF_CT)
    ct_nodes <- unique(c(ct_el$pre, ct_el$post))
    message(sprintf("  cell types: %d, edges: %d", length(ct_nodes), nrow(ct_el)))
    mat <- spectral_embedding_matrix(ct_el, ct_nodes)
    saveRDS(mat, emb_rds)
  }
  cl <- dynamic_clusters(mat, min_size = DYN_MIN_SIZE_CT)
  um <- run_umap(mat, UMAP_NN_CT)
  df <- data.frame(root_id = rownames(mat), cluster = cl,
                   umap_x = um[, 1], umap_y = um[, 2], stringsAsFactors = FALSE) %>%
    dplyr::left_join(ct_meta, by = c("root_id" = "cell_type"))
  readr::write_csv(df %>% dplyr::select(root_id, cluster, umap_x, umap_y), csv_file)
  message(sprintf("  %s: %d cell types; %d dynamicTreeCut clusters",
                  dataset, nrow(df), length(unique(cl))))
  invisible(df)
}

## per-cell-type metadata (mean DCV + modal super_class / cell_class / region)
banc_ct_meta <- banc.dcv %>%
  dplyr::filter(!is.na(cell_type), !super_class %in% banc_excl) %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(dcv_density = mean(banc_soma_dcv_density, na.rm = TRUE),
                   super_class = modal(super_class), cell_class = modal(cell_class),
                   region_grp  = modal(region_grp(banc_region)), .groups = "drop")
banc_id2ct <- setNames(banc.dcv$cell_type, as.character(banc.dcv$banc_root_id))
run_celltype_umap("BANC", banc_id2ct, banc_ct_meta, banc_el,
                  "data/banc/banc_spectral_embedding_celltype.rds",
                  "data/derived/clusters/banc_spectral_umap_celltype_soma_dcv.csv",
                  "BANC connectome — cell-type spectral UMAP",
                  "soma_dcv_spectral_umap_celltype_banc", region = TRUE)

fafb_ct_meta <- fafb.meta %>%
  dplyr::filter(!is.na(cell_type), !super_class %in% fafb_excl) %>%
  dplyr::group_by(cell_type) %>%
  dplyr::summarise(dcv_density = mean(soma_dcv_density, na.rm = TRUE),
                   super_class = modal(super_class), cell_class = modal(cell_class),
                   .groups = "drop")
fafb_id2ct <- setNames(fafb.meta$cell_type, as.character(fafb.meta$root_783))
run_celltype_umap("FAFB", fafb_id2ct, fafb_ct_meta, fafb.edgelist,
                  "data/fafb/fafb_spectral_embedding_celltype.rds",
                  "data/derived/clusters/fafb_spectral_umap_celltype_soma_dcv.csv",
                  "FAFB connectome — cell-type spectral UMAP",
                  "soma_dcv_spectral_umap_celltype_fafb", region = FALSE)

##############################################################################
### 3. Combined BANC + FAFB UMAP (cocoa / coconatfly cross-dataset comparison)
### Each cell type (per dataset) is described by its connectivity — outputs AND
### inputs — to the cell types SHARED across both datasets. PCA(30) the stacked
### feature matrix, then UMAP (cosine) so conserved types land together while
### BANC-only (e.g. VNC) types keep their own territory.
##############################################################################
message("=== combined BANC+FAFB connectivity UMAP (cocoa) ===")
combined_feat_rds <- "data/combined_spectral_features.rds"

if (file.exists(combined_feat_rds)) {
  message("  loading cached combined feature matrix")
  cf <- readRDS(combined_feat_rds)
  X <- cf$X; meta_rows <- cf$meta_rows
} else {
  banc_cts <- unique(banc.dcv$cell_type[!is.na(banc.dcv$cell_type) &
                                        !banc.dcv$super_class %in% banc_excl])
  fafb_cts <- unique(fafb.meta$cell_type[!is.na(fafb.meta$cell_type) &
                                       !fafb.meta$super_class %in% fafb_excl])
  shared <- sort(intersect(banc_cts, fafb_cts))
  message(sprintf("  shared partner cell types: %d (BANC %d, FAFB %d)",
                  length(shared), length(banc_cts), length(fafb_cts)))
  shared_idx <- setNames(seq_along(shared), shared)

  feature_block <- function(ct_el, source_types, dir = c("out", "in")) {
    dir <- match.arg(dir)
    if (dir == "out") {
      df <- ct_el %>% dplyr::filter(post %in% shared) %>%
        dplyr::transmute(src = pre, partner = post, count)
    } else {
      df <- ct_el %>% dplyr::filter(pre %in% shared) %>%
        dplyr::transmute(src = post, partner = pre, count)
    }
    df <- df %>% dplyr::filter(src %in% source_types)
    src_idx <- setNames(seq_along(source_types), source_types)
    m <- Matrix::sparseMatrix(
      i = src_idx[df$src], j = shared_idx[df$partner], x = df$count,
      dims = c(length(source_types), length(shared)),
      dimnames = list(source_types, shared))
    rs <- Matrix::rowSums(m); rs[rs == 0] <- 1
    Matrix::Diagonal(nrow(m), 1 / rs) %*% m
  }
  banc_ct_el <- celltype_edgelist(banc_el, banc_id2ct)
  fafb_ct_el <- celltype_edgelist(fafb.edgelist, fafb_id2ct)
  feat <- function(ct_el, source_types)
    cbind(feature_block(ct_el, source_types, "out"),
          feature_block(ct_el, source_types, "in"))
  banc_feat <- feat(banc_ct_el, banc_cts)
  fafb_feat <- feat(fafb_ct_el, fafb_cts)
  X <- rbind(banc_feat, fafb_feat)
  keep <- Matrix::rowSums(X) > 0
  X <- X[keep, , drop = FALSE]
  meta_rows <- data.frame(
    dataset   = c(rep("BANC", nrow(banc_feat)), rep("FAFB", nrow(fafb_feat)))[keep],
    cell_type = c(banc_cts, fafb_cts)[keep], stringsAsFactors = FALSE)
  saveRDS(list(X = X, meta_rows = meta_rows), combined_feat_rds)
}
message(sprintf("  feature matrix: %d cell types x %d features (%d BANC, %d FAFB)",
                nrow(X), ncol(X), sum(meta_rows$dataset == "BANC"),
                sum(meta_rows$dataset == "FAFB")))

## L2-normalise rows -> truncated PCA (RSpectra svds) -> UMAP + dynamicTreeCut
rn <- sqrt(Matrix::rowSums(X^2)); rn[rn == 0] <- 1
Xl2 <- Matrix::Diagonal(nrow(X), 1 / rn) %*% X
sv  <- RSpectra::svds(Xl2, k = COMB_PCA)
Xpca <- sv$u %*% diag(sv$d)                # PCA scores (rows = cell types)
rownames(Xpca) <- paste(meta_rows$dataset, meta_rows$cell_type, sep = "::")

comb_cl <- dynamic_clusters(Xpca, min_size = DYN_MIN_SIZE_COMB, deep_split = DYN_DEEP_SPLIT_COMB)
um <- run_umap(Xpca, UMAP_NN_COMB)
comb <- data.frame(root_id = rownames(Xpca), dataset = meta_rows$dataset,
                   cell_type = meta_rows$cell_type, cluster = comb_cl,
                   umap_x = um[, 1], umap_y = um[, 2], stringsAsFactors = FALSE)
readr::write_csv(comb, "data/combined_spectral_umap_soma_dcv.csv")
message(sprintf("  combined: %d cell types (%d BANC, %d FAFB); %d dynamicTreeCut clusters",
                nrow(comb), sum(comb$dataset == "BANC"), sum(comb$dataset == "FAFB"),
                length(unique(comb_cl))))


message(sprintf("=== done in %.1f min ===", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
