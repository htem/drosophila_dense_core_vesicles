########################################################################
#### Figure 5 -- DCV-rich cell types in cosine-connectivity space     ####
########################################################################
#
# ASB, 2026-08-05, after seeing the BANC-Project cell-type spectral UMAP: "Let's get those
# planned umaps analyses into figure 6. BANC-Project approach: cosine connectivity to build
# UMAP, cluster in that space, interpret using influence."
#
# This is approach (B) of the two ASB asked to try. Approach (A) -- clustering DCV-rich neurons
# directly in influence space (sensory influence in / effector influence out) -- is BLOCKED, and
# not for want of trying: the cached influence model was only ever run on DCV-rich targets, so
# all 14,056 of its rows are DCV-rich and there is no contrast to cluster against. See
# panels_influence_umap.R. ASB anticipated this ("Might be in the end better to go with the
# latter approach, and use influence to interpret"), and that is what happens here: connectivity
# builds the space, influence is used to READ it.
#
# THE RECIPE, following BANC-Project/R/figures/panels_efferent_umap.R so the two papers'
# embeddings are comparable rather than merely similar:
#   1. features  -- for each DCV-rich cell type, its INPUT and OUTPUT connectivity vectors over
#      all partner cell types, row-normalised and concatenated. Normalising first matters: raw
#      counts would embed "how many synapses does this type make", which is size, and figure 4
#      already shows size is what DCV density tracks.
#   2. UMAP      -- uwot::umap(metric = "cosine", n_neighbors = 100, min_dist = 0.1,
#      n_epochs = 500, n_trees = 100). Same parameters as BANC-Project.
#   3. clusters  -- ward.D2 on the euclidean distance of the 2D embedding, cut with
#      dynamicTreeCut::cutreeDynamic(deepSplit = 4), then relabelled in centroid-dendrogram
#      order so C1..Cn run along the map instead of arbitrarily.
#   4. interpret -- clusters are annotated by peptidergic class, region and neurotransmitter,
#      and (where the cache allows) by the sensory influence they receive.
#
# CLUSTERING IS NOT A RESULT UNTIL IT REPRODUCES. A UMAP will always produce blobs, and
# dynamicTreeCut will always cut them into clusters -- neither is evidence that structure
# exists. `.cluster_stability()` therefore re-embeds and re-clusters on bootstrap resamples of
# the FEATURES and reports the adjusted Rand index against the full-data labels. A low ARI is
# reported, not hidden; it means the clusters are an artefact of the embedding and must not be
# carried into other analyses (which is exactly what ASB wanted them for: "use these groupings
# in other analyses if they cluster well").
#
#   source("R/startup/load_light.R"); source("R/figures/panels_dcv_connectivity_umap.R")
#   build_dcv_connectivity_umap_panels()

suppressMessages({
  library(dplyr); library(ggplot2); library(Matrix); library(tidyr); library(patchwork)
})

UMAP_CACHE   <- "data/banc/banc_dcv_connectivity_umap.rds"
UMAP_EL      <- "data/banc/banc_888_edgelist_simple_v3.feather"
UMAP_MIN_SYN <- 5      # a connection counts if it carries at least this many synapses
UMAP_MIN_N   <- 2      # a cell type needs at least this many neurons to be embedded
UMAP_SEED    <- 42

#' Cell-type x partner-cell-type input/output feature matrix for the DCV-rich types.
.dcv_umap_features <- function() {
  if (!file.exists(UMAP_EL)) {
    warning("panels_dcv_connectivity_umap: ", UMAP_EL, " ABSENT -- no embedding is possible ",
            "and the panel is SKIPPED rather than drawn from a different graph.")
    return(NULL)
  }
  if (!exists("banc.dcv")) stop("needs banc.dcv: source R/startup/load_meta.R")
  src <- "R/process/peptidergic_classes.R"
  if (!file.exists(src)) stop("needs ", src)
  sys.source(src, envir = environment())

  # NP-DCV rule: the BANC cut is fitted on the column the RDS names (density_col_banc, soma NP-DCV density);
  # dcv_rich_cut() stops if the RDS predates that field, and a missing loader column stops here.
  rc <- dcv_rich_cut("banc"); thr <- rc$cut
  if (!rc$col %in% names(banc.dcv))
    stop("panels_dcv_connectivity_umap: banc.dcv has no `", rc$col, "` column (R/startup/np_dcv_density.R) -- ",
         "refusing to compare the NP-DCV cut with another density.", call. = FALSE)
  meta <- banc.dcv %>%
    dplyr::mutate(id = as.character(banc_root_id), ct = as.character(cell_type),
                  .rich_den = suppressWarnings(as.numeric(.data[[rc$col]]))) %>%
    dplyr::filter(!is.na(id), id != "", !is.na(ct), ct != "")

  # DCV-rich at CELL-TYPE level (median) -- never per neuron.
  rich <- meta %>%
    dplyr::filter(!is.na(.rich_den), .rich_den > 0) %>%
    dplyr::group_by(ct) %>%
    dplyr::summarise(md = stats::median(.rich_den), n = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(md > thr, n >= UMAP_MIN_N)
  message(sprintf("%s DCV-rich cell types (>= %d neurons) to embed", nrow(rich), UMAP_MIN_N))
  if (nrow(rich) < 20) { warning("only ", nrow(rich), " DCV-rich types -- too few to embed."); return(NULL) }

  el <- arrow::open_dataset(UMAP_EL, format = "feather") %>%
    dplyr::filter(count >= UMAP_MIN_SYN) %>%
    dplyr::select(pre, post, count) %>% dplyr::collect() %>%
    dplyr::mutate(pre = as.character(pre), post = as.character(post))

  id2ct <- stats::setNames(meta$ct, meta$id)
  el$pre_ct  <- id2ct[el$pre]
  el$post_ct <- id2ct[el$post]
  el <- el[!is.na(el$pre_ct) & !is.na(el$post_ct), ]
  if (!nrow(el)) { warning("no edges survived the cell-type mapping -- check the id key."); return(NULL) }

  # Aggregate to type x type, then build one row per DCV-rich type.
  agg <- el %>% dplyr::group_by(pre_ct, post_ct) %>%
    dplyr::summarise(w = sum(count), .groups = "drop")
  types <- sort(rich$ct)
  partners <- sort(unique(c(agg$pre_ct, agg$post_ct)))

  mk <- function(rows, rowkey, colkey) {
    r <- match(rows[[rowkey]], types); c_ <- match(rows[[colkey]], partners)
    ok <- !is.na(r) & !is.na(c_)
    Matrix::sparseMatrix(i = r[ok], j = c_[ok], x = rows$w[ok],
                         dims = c(length(types), length(partners)))
  }
  out_m <- mk(agg, "pre_ct",  "post_ct")   # what each type TARGETS
  in_m  <- mk(agg, "post_ct", "pre_ct")    # what each type RECEIVES FROM

  # Row-normalise each half separately, so a type with many outputs and few inputs is not
  # represented almost entirely by its outputs.
  rn <- function(m) { s <- Matrix::rowSums(m); s[s == 0] <- 1; m / s }
  feat <- cbind(rn(out_m), rn(in_m))
  rownames(feat) <- types

  keep <- Matrix::rowSums(feat) > 0
  if (any(!keep)) message(sprintf("  dropping %d types with no strong connections", sum(!keep)))
  feat <- feat[keep, , drop = FALSE]

  list(feat = as.matrix(feat), types = rownames(feat), rich = rich, meta = meta)
}

#' JOINT FAFB + BANC features in one shared space (ASB: "If FAFB and BANC cell types can be
#' shown in the same space, all the better").
#'
#' Two things make this a real joint embedding rather than two embeddings side by side.
#'
#' 1. ONE NOMENCLATURE. BANC types are relabelled through `fafb_cell_type`, which agrees with
#'    the per-neuron `fafb_match` ground truth 100% of the time
#'    (n = 57,029) -- BANC's own `cell_type` agrees only 91.3%, so joining on it would scatter
#'    matched types. VNC types have no FAFB counterpart by construction (FAFB is a brain
#'    volume); they keep their MANC name, enter the map as BANC-only, and are counted as such.
#'
#' 2. SHARED FEATURE COLUMNS ONLY. This is the part that decides whether the result means
#'    anything. If each dataset keeps its own partner vocabulary, every FAFB type has non-zero
#'    values exactly where every BANC type has zeros, and the UMAP separates the two datasets
#'    perfectly -- for bookkeeping reasons, with no biology in it at all. Restricting the
#'    columns to partner types seen in BOTH connectomes removes that, and makes "the same type
#'    from the two datasets lands in the same place" a testable statement instead of a
#'    foregone one. The cost is real and is reported: partner types unique to one dataset are
#'    dropped from the feature space.
.dcv_umap_features_joint <- function(vocab = c("union", "shared")) {
  vocab <- match.arg(vocab)
  need <- c(banc = UMAP_EL, fafb = "data/fafb/fafb_783_simple_edgelist.feather")
  miss <- need[!file.exists(need)]
  if (length(miss)) {
    warning("panels_dcv_connectivity_umap: missing edgelist(s) ", paste(names(miss), collapse = ", "),
            " -- the JOINT embedding is SKIPPED. It is not silently replaced by a single-dataset ",
            "one, which would look identical on the page.")
    return(NULL)
  }
  if (!exists("banc.dcv") || !exists("fafb.meta")) stop("needs banc.dcv and fafb.meta")
  th <- readRDS("data/thresholds/peptidergic_threshold.rds")

  # --- per dataset: id -> type (FAFB nomenclature), and the DCV-rich type set -------------
  banc_key <- if ("fafb_cell_type" %in% names(banc.dcv)) "fafb_cell_type" else "cell_type"
  if (banc_key != "fafb_cell_type")
    warning("banc.dcv has no `fafb_cell_type`; falling back to `cell_type`, which agrees with ",
            "the FAFB ground truth only 91.3% of the time -- matched types WILL be scattered.")
  # THE DCV-RICH CALL READS THE DENSITY THE THRESHOLD WAS FITTED ON (ASB 2026-11-28: soma NP-DCV density,
  # named in the threshold file as density_col_banc / density_col_fafb). `dens` stays the soma DCV density, which the
  # annotation columns below report; only the call (`dens_call`) moved.
  if (is.null(th$density_col_banc) || is.null(th$density_col_fafb))
    stop("panels_dcv_connectivity_umap: the threshold object names no density_col_banc / density_col_fafb -- refusing to ",
         "guess which density the cut applies to (an override must carry them, as data/thresholds/peptidergic_threshold.rds does)")
  call_col <- c(banc = th$density_col_banc, fafb = th$density_col_fafb)
  if (!call_col[["banc"]] %in% names(banc.dcv) || !call_col[["fafb"]] %in% names(fafb.meta))
    stop("panels_dcv_connectivity_umap: the threshold is fitted on `", call_col[["banc"]], "` / `", call_col[["fafb"]],
         "`, which the loaders do not both provide -- the DCV-rich call cannot be made on the threshold's own metric")
  message(sprintf("DCV-rich call on %s (BANC) / %s (FAFB)", call_col[["banc"]], call_col[["fafb"]]))
  bm <- banc.dcv %>% dplyr::mutate(
      id = as.character(banc_root_id),
      ct = dplyr::coalesce(as.character(.data[[banc_key]]), as.character(cell_type)),
      dens = banc_soma_dcv_density, dens_call = as.numeric(.data[[call_col[["banc"]]]])) %>%
    dplyr::filter(!is.na(id), id != "", !is.na(ct), ct != "")
  fm <- fafb.meta %>% dplyr::mutate(
      id = as.character(root_783), ct = as.character(cell_type), dens = soma_dcv_density,
      dens_call = as.numeric(.data[[call_col[["fafb"]]]])) %>%
    dplyr::filter(!is.na(id), id != "", !is.na(ct), ct != "")

  rich_of <- function(d, thr) d %>% dplyr::filter(!is.na(dens_call), dens_call > 0) %>%
    dplyr::group_by(ct) %>%
    dplyr::summarise(md = stats::median(dens_call), n = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(md > thr, n >= UMAP_MIN_N)
  rb <- rich_of(bm, th$banc_threshold); rf <- rich_of(fm, th$threshold)
  message(sprintf("DCV-rich types: BANC %d, FAFB %d, shared %d",
                  nrow(rb), nrow(rf), length(intersect(rb$ct, rf$ct))))

  # --- per dataset: type x partner-type weights ------------------------------------------
  tt <- function(path, id2ct) {
    el <- arrow::open_dataset(path, format = "feather") %>%
      dplyr::filter(count >= UMAP_MIN_SYN) %>% dplyr::select(pre, post, count) %>%
      dplyr::collect() %>% dplyr::mutate(pre = as.character(pre), post = as.character(post))
    el$pre_ct <- id2ct[el$pre]; el$post_ct <- id2ct[el$post]
    el <- el[!is.na(el$pre_ct) & !is.na(el$post_ct), ]
    dplyr::summarise(dplyr::group_by(el, pre_ct, post_ct), w = sum(count), .groups = "drop")
  }
  ab <- tt(need[["banc"]], stats::setNames(bm$ct, bm$id))
  af <- tt(need[["fafb"]], stats::setNames(fm$ct, fm$id))

  # VOCABULARY. The shared-only version starves the nerve cord. ASB: "the UMAP space should
  # retain BANC cell types from the ventral nerve cord, these do not have a FAFB cell type match
  # and that's fine" -- and they were retained, but in name only: restricting the columns to
  # partner types both connectomes annotate removes almost every VNC partner (FAFB is a brain
  # volume), so VNC rows carried a median of 7 non-zero features against 43 for central brain,
  # and 61 of them fewer than five. A row embedded on five numbers is placed by noise.
  #
  # So the vocabulary is the UNION, and the dataset-separation risk it reintroduces is MEASURED
  # rather than assumed away: if FAFB and BANC were separating on bookkeeping, matched types
  # could not land on top of each other, and that statistic is computed on every run. Flip to
  # "shared" to reproduce the restricted version.
  vb <- unique(c(ab$pre_ct, ab$post_ct)); vf <- unique(c(af$pre_ct, af$post_ct))
  partners <- if (identical(vocab, "shared")) sort(intersect(vb, vf)) else sort(union(vb, vf))
  message(sprintf("partner vocabulary (%s): %d columns; %d BANC-only, %d FAFB-only, %d shared",
                  vocab, length(partners), length(setdiff(vb, vf)), length(setdiff(vf, vb)),
                  length(intersect(vb, vf))))
  if (length(partners) < 50) { warning("only ", length(partners), " partner types -- too few."); return(NULL) }

  rn <- function(m) { s <- Matrix::rowSums(m); s[s == 0] <- 1; m / s }
  block <- function(agg, types) {
    mk <- function(rowkey, colkey) {
      r <- match(agg[[rowkey]], types); c_ <- match(agg[[colkey]], partners)
      ok <- !is.na(r) & !is.na(c_)
      Matrix::sparseMatrix(i = r[ok], j = c_[ok], x = agg$w[ok],
                           dims = c(length(types), length(partners)))
    }
    m <- cbind(rn(mk("pre_ct", "post_ct")), rn(mk("post_ct", "pre_ct")))
    rownames(m) <- types; m
  }
  Mb <- block(ab, sort(rb$ct)); Mf <- block(af, sort(rf$ct))
  rownames(Mb) <- paste0("BANC|", rownames(Mb)); rownames(Mf) <- paste0("FAFB|", rownames(Mf))
  feat <- rbind(Mb, Mf)
  feat <- feat[Matrix::rowSums(feat) > 0, , drop = FALSE]

  key <- strsplit(rownames(feat), "|", fixed = TRUE)
  info <- data.frame(row = rownames(feat),
                     dataset = vapply(key, `[`, character(1), 1),
                     cell_type = vapply(key, `[`, character(1), 2),
                     stringsAsFactors = FALSE)
  info$matched <- info$cell_type %in% intersect(rb$ct, rf$ct)
  message(sprintf("joint matrix: %d rows (%d BANC, %d FAFB; %d types present in both) x %d features",
                  nrow(info), sum(info$dataset == "BANC"), sum(info$dataset == "FAFB"),
                  length(unique(info$cell_type[info$matched])), ncol(feat)))
  list(feat = as.matrix(feat), info = info, bm = bm, fm = fm)
}

#' Embed, cluster, and relabel clusters in centroid order.
.dcv_umap_embed <- function(feat, seed = UMAP_SEED, n_neighbors = NULL) {
  set.seed(seed)
  # PCA FIRST. BANC-Project's recipe reduces to the number of components explaining 95% of
  # variance before embedding, and skipping it was a real omission: run straight on the raw
  # 15,464-column sparse matrix, cosine UMAP returns ONE DIFFUSE CLOUD with no islands, and the
  # bootstrap ARI sits at 0.36. Almost all of those columns are near-empty, so the cosine
  # distances are dominated by sampling noise in the tail rather than by connectivity. PCA
  # denoises it and is what makes the map comparable to the BANC-Project one.
  # TRUNCATED PCA, not full prcomp. stats::prcomp on a 2,182 x 24,174 matrix computes every
  # component when at most 100 are used, and `.cluster_stability()` repeats the whole embedding
  # 12 times -- the bootstrap ran for 50 minutes and had not finished. irlba computes only the
  # components asked for, which is the same answer for our purposes at a fraction of the cost.
  # The 95%-variance rule is kept but evaluated against the TOTAL variance of the centred matrix,
  # since a truncated decomposition does not know the tail it did not compute.
  npc_max <- min(100L, nrow(feat) - 2L, ncol(feat) - 2L)
  pca <- irlba::prcomp_irlba(feat, n = npc_max, center = TRUE, scale. = FALSE)
  tot <- sum(apply(feat, 2, stats::var))
  cum <- cumsum(pca$sdev^2) / tot
  npc <- if (any(cum >= 0.95)) max(10L, which(cum >= 0.95)[1]) else npc_max
  # THE 95% RULE DOES NOT FIRE ON THIS MATRIX: on the 3,874 x 24,584 joint matrix the first 100
  # components hold 22.65% of the variance, so the branch falls through to npc_max. The retained
  # fraction is MEASURED here, returned as `var_retained`, and the caption prints it. The
  # fall-through warns: a silent substitution that reads as the intended branch is worse than
  # an error.
  var_retained <- cum[npc]
  if (!any(cum >= 0.95))
    warning(sprintf("connectivity UMAP: the 95%%-variance rule did not fire within %d ",
                    npc_max),
            sprintf("components (%.1f%% retained at %d) -- using all %d; the caption states ",
                    100 * var_retained, npc, npc),
            "the measured fraction, not 95%.", call. = FALSE)
  X <- pca$x[, seq_len(npc), drop = FALSE]

  # Smaller neighbourhood than the raw-matrix default: k = 100 on 2,166 rows asks UMAP to
  # preserve global structure and it duly returns a blob. 15 keeps local structure, which is
  # what a cluster map is for.
  nn <- if (!is.null(n_neighbors)) n_neighbors else max(5, min(15, floor(nrow(X) / 10)))
  um <- uwot::umap(X, metric = "cosine", n_epochs = 500, n_neighbors = nn,
                   min_dist = 0.1, n_trees = 100, n_components = 2)
  d  <- stats::dist(um, method = "euclidean")
  hc <- stats::hclust(d, method = "ward.D2")
  cl <- dynamicTreeCut::cutreeDynamic(hc, distM = as.matrix(d), deepSplit = 4,
                                      minClusterSize = 2, verbose = 0)
  df <- data.frame(cell_type = rownames(feat), UMAP1 = um[, 1], UMAP2 = um[, 2],
                   raw_cluster = as.integer(cl), stringsAsFactors = FALSE)

  # Relabel so C1..Cn follow the centroid dendrogram rather than cutreeDynamic's arbitrary
  # numbering -- otherwise neighbouring clusters get distant names and the legend fights the map.
  cen <- df %>% dplyr::filter(raw_cluster > 0) %>% dplyr::group_by(raw_cluster) %>%
    dplyr::summarise(x = mean(UMAP1), y = mean(UMAP2), .groups = "drop")
  if (nrow(cen) > 2) {
    ord <- stats::hclust(stats::dist(cen[, c("x", "y")]), method = "ward.D2")$order
    lut <- stats::setNames(seq_along(ord), cen$raw_cluster[ord])
  } else lut <- stats::setNames(seq_len(nrow(cen)), cen$raw_cluster)
  df$cluster <- ifelse(df$raw_cluster == 0, "other", paste0("C", lut[as.character(df$raw_cluster)]))
  lv <- c(paste0("C", seq_len(length(lut))), "other")
  df$cluster <- factor(df$cluster, levels = lv[lv %in% df$cluster])
  list(df = df, umap = um, n_clusters = length(lut), n_neighbors = nn, n_pcs = npc,
       var_retained = var_retained)
}

#' Bootstrap stability of the clustering, as adjusted Rand index against the full-data labels.
#'
#' Reported on the panel whatever it says. A UMAP always makes blobs and dynamicTreeCut always
#' cuts them; without this number the reader cannot tell a structure from a Rorschach.
.cluster_stability <- function(feat, ref, B = 6) {
  ari <- function(a, b) {
    t <- table(a, b); n <- sum(t)
    ch2 <- function(x) sum(x * (x - 1) / 2)
    i <- ch2(t); e <- ch2(rowSums(t)) * ch2(colSums(t)) / ch2(n)
    m <- (ch2(rowSums(t)) + ch2(colSums(t))) / 2
    if (isTRUE(all.equal(m, e))) return(NA_real_)
    (i - e) / (m - e)
  }
  vapply(seq_len(B), function(b) {
    set.seed(1000 + b)
    j <- sample.int(ncol(feat), ncol(feat), replace = TRUE)   # resample FEATURES, not types
    e <- tryCatch(.dcv_umap_embed(feat[, j, drop = FALSE], seed = 1000 + b), error = function(z) NULL)
    if (is.null(e)) return(NA_real_)
    suppressWarnings(ari(ref$cluster, e$df$cluster[match(ref$cell_type, e$df$cell_type)]))
  }, numeric(1))
}

#' Cross-connectome reproducibility in the ORIGINAL feature space (external review C7,
#' 2026-09-10).
#'
#' The statistic figure 6(b) used to quote -- the UMAP distance between a type's FAFB and BANC
#' points against randomly paired types, P = 0.005 -- was the 1/201 permutation floor, and it
#' measures the embedding rather than the data. This asks the data directly: for each cell type
#' present in both connectomes, how close is its OTHER-connectome copy among ALL rows of that
#' connectome, by cosine distance over the full partner-type feature vector? Unit: cell type.
#' Statistic: the rank of the true partner (1 = nearest). Null: under no reproducibility the
#' rank is uniform, median ~ n/2. Computed in BOTH directions; the reverse is the check that the
#' headline direction is not the lucky one.
.cross_connectome_rank <- function(feat, info, from = "BANC", to = "FAFB") {
  a <- info$dataset == from; b <- info$dataset == to
  A <- feat[a, , drop = FALSE]; B <- feat[b, , drop = FALSE]
  nrm <- function(M) { n <- sqrt(rowSums(M^2)); n[n == 0] <- 1; M / n }
  cs <- nrm(A) %*% t(nrm(B))                     # cosine similarity, from-rows x to-rows
  ct_a <- info$cell_type[a]; ct_b <- info$cell_type[b]
  j <- match(ct_a, ct_b)                          # the true partner's column, NA if unmatched
  keep <- !is.na(j)
  if (sum(keep) < 10) return(NULL)
  cs <- cs[keep, , drop = FALSE]; j <- j[keep]
  true_sim <- cs[cbind(seq_along(j), j)]
  # rank of the true partner among all `to` rows; ties count against us (min rank on similarity
  # means: how many rows are at least as similar, so a tie ranks BELOW, not above)
  rk <- vapply(seq_along(j), function(i) sum(cs[i, ] >= true_sim[i]), numeric(1))
  set.seed(11); rnd <- cs[cbind(seq_along(j), sample.int(ncol(cs), length(j), replace = TRUE))]
  list(from = from, to = to, n_matched = length(j), n_candidates = ncol(cs),
       median_rank = stats::median(rk), frac_rank1 = mean(rk == 1),
       frac_top10 = mean(rk <= 10), frac_top1pct = mean(rk <= ceiling(0.01 * ncol(cs))),
       med_cos_dist_true = stats::median(1 - true_sim),
       med_cos_dist_random = stats::median(1 - rnd),
       ranks = stats::setNames(rk, ct_a[keep]))
}

#' Put the embedding's LONG axis on X, so a panel drawn from it is wider than tall.
#'
#' With the long axis as width, the UMAPs can be drawn a bit larger while keeping one row.
#'
#' WHY IT IS A SEPARATE STEP AND NOT A CHANGE TO THE EMBEDDING. `.dcv_umap_embed()` CACHES its
#' result (`:355` returns `readRDS(cache)` before any computation), and re-running UMAP would
#' produce a DIFFERENT MAP -- different point positions, different cluster shapes, a figure whose
#' content had changed when all that was asked for was its orientation. So this is applied to the
#' cached object on the way out, and never near the `uwot` call.
#'
#' IT IS CLAIM-NEUTRAL. A UMAP's axes carry no meaning and no units; swapping them is a rigid
#' motion. Everything computed from these coordinates in this file is a DISTANCE
#' (`sqrt((UMAP1_FAFB - UMAP1_BANC)^2 + ...)` at `:393-399`) or a centroid mean, and both are
#' invariant under the swap. Cluster identity is assigned before this and is untouched.
#'
#' IDEMPOTENT by construction: it swaps only when the y-extent exceeds the x-extent, so applying
#' it to an already-oriented embedding does nothing. That is what makes it safe to put on both
#' the cached and the freshly-computed path.
.umap_orient <- function(u) {
  if (is.null(u) || is.null(u$df)) return(u)
  gx <- if (!is.null(u$df$UMAP1)) "UMAP1" else "x"
  gy <- if (!is.null(u$df$UMAP2)) "UMAP2" else "y"
  if (is.null(u$df[[gx]]) || is.null(u$df[[gy]])) return(u)
  if (diff(range(u$df[[gy]], na.rm = TRUE)) <= diff(range(u$df[[gx]], na.rm = TRUE))) return(u)
  .sw <- function(d) {
    for (p in list(c("UMAP1", "UMAP2"), c("x", "y"))) {
      if (!is.null(d[[p[1]]]) && !is.null(d[[p[2]]])) {
        t <- d[[p[1]]]; d[[p[1]]] <- d[[p[2]]]; d[[p[2]]] <- t
      }
    }
    d
  }
  u$df <- .sw(u$df)
  if (!is.null(u$umap) && is.matrix(u$umap) && ncol(u$umap) >= 2)
    u$umap <- u$umap[, c(2, 1, seq_len(ncol(u$umap))[-(1:2)]), drop = FALSE]
  message("  UMAP re-oriented: long axis on x")
  u
}

#' Compute (and cache) the whole embedding.
#'
#' @param joint TRUE embeds FAFB and BANC together in one shared space (ASB's preference);
#'   FALSE does BANC alone.
dcv_connectivity_umap <- function(force = FALSE, joint = TRUE, vocab = "union") {
  cache <- if (joint) sub("\\.rds$", "_joint.rds", UMAP_CACHE) else UMAP_CACHE
  if (!force && file.exists(cache)) {
    message("Using cached ", cache)
    return(.umap_orient(readRDS(cache)))
  }

  f <- if (joint) .dcv_umap_features_joint(vocab = vocab) else .dcv_umap_features()
  if (is.null(f)) {
    if (joint) warning("joint embedding unavailable -- NOT falling back to the BANC-only one, ",
                       "which would render as a finished panel with a different meaning.")
    return(NULL)
  }
  message("Embedding ", nrow(f$feat), " rows over ", ncol(f$feat), " connectivity features ...")
  e <- .dcv_umap_embed(f$feat)
  message(sprintf("  %d clusters (+%d unassigned)", e$n_clusters, sum(e$df$cluster == "other")))
  message("Bootstrapping cluster stability ...")
  st <- .cluster_stability(f$feat, e$df)
  message(sprintf("  adjusted Rand index vs full data: median %.2f (n=%d)",
                  stats::median(st, na.rm = TRUE), sum(!is.na(st))))

  df <- e$df
  matched_stat <- NULL
  rank_stat <- NULL
  if (joint) {
    # THE ORIGINAL-SPACE STATISTIC (review C7) -- computed on the feature matrix, before any
    # embedding, and in both directions.
    rank_stat <- list(banc_to_fafb = .cross_connectome_rank(f$feat, f$info, "BANC", "FAFB"),
                      fafb_to_banc = .cross_connectome_rank(f$feat, f$info, "FAFB", "BANC"))
    for (r in rank_stat) if (!is.null(r))
      message(sprintf("  %s -> %s: true partner is nearest of %d for %.1f%% of %d matched types (top 10: %.1f%%; median rank %g; cosine distance to the true partner %.3f vs %.3f random)",
                      r$from, r$to, r$n_candidates, 100 * r$frac_rank1, r$n_matched,
                      100 * r$frac_top10, r$median_rank, r$med_cos_dist_true, r$med_cos_dist_random))
    df <- df %>% dplyr::rename(row = cell_type) %>%
      dplyr::left_join(f$info, by = "row")
    # DOES THE SAME TYPE FROM THE TWO CONNECTOMES LAND IN THE SAME PLACE? This is the whole
    # point of a joint space, so it is measured, not eyeballed: the embedded distance between
    # a type's FAFB and BANC points, against a null of randomly paired FAFB/BANC types.
    w <- df %>% dplyr::filter(matched) %>%
      dplyr::select(cell_type, dataset, UMAP1, UMAP2) %>%
      tidyr::pivot_wider(names_from = dataset, values_from = c(UMAP1, UMAP2)) %>%
      dplyr::filter(!is.na(UMAP1_FAFB), !is.na(UMAP1_BANC))
    if (nrow(w) >= 10) {
      obs <- sqrt((w$UMAP1_FAFB - w$UMAP1_BANC)^2 + (w$UMAP2_FAFB - w$UMAP2_BANC)^2)
      set.seed(7)
      nul <- replicate(200, { j <- sample.int(nrow(w))
        stats::median(sqrt((w$UMAP1_FAFB - w$UMAP1_BANC[j])^2 + (w$UMAP2_FAFB - w$UMAP2_BANC[j])^2)) })
      # keep the RAW distances, not just the medians -- the panel draws the distributions.
      set.seed(8); j2 <- sample.int(nrow(w))
      null_d <- sqrt((w$UMAP1_FAFB - w$UMAP1_BANC[j2])^2 + (w$UMAP2_FAFB - w$UMAP2_BANC[j2])^2)
      matched_stat <- list(n = nrow(w), med_obs = stats::median(obs), med_null = stats::median(nul),
                           p = (1 + sum(nul <= stats::median(obs))) / (length(nul) + 1),
                           obs = obs, null_d = null_d)
      message(sprintf("  matched types: median FAFB-BANC distance %.2f vs null %.2f (P = %.3g, n = %d)",
                      matched_stat$med_obs, matched_stat$med_null, matched_stat$p, matched_stat$n))
    } else {
      warning("only ", nrow(w), " types present in BOTH datasets -- the co-location test is ",
              "SKIPPED rather than run on a sample too small to mean anything.")
    }
    # Select the five columns needed BEFORE binding. Binding the whole frames fails on any
    # column whose type differs between the loaders -- it fell over on `neurotransmitter_score`,
    # <double> in one and <character> in the other, which this panel never uses.
    cols <- function(d, lab) d %>%
      dplyr::transmute(dataset = lab, ct = as.character(ct), dens = as.numeric(dens),
                       top_nt = if ("top_nt" %in% names(d)) as.character(top_nt) else NA_character_,
                       flow   = if ("flow"   %in% names(d)) as.character(flow)   else NA_character_)
    ann <- dplyr::bind_rows(cols(f$bm, "BANC"), cols(f$fm, "FAFB")) %>%
      dplyr::group_by(dataset, cell_type = ct) %>%
      dplyr::summarise(n = dplyr::n(), dcv = stats::median(dens, na.rm = TRUE),
                       nt = ifelse(all(is.na(top_nt)), NA_character_,
                                   names(sort(table(top_nt[!is.na(top_nt)]), decreasing = TRUE))[1]),
                       flw = ifelse(all(is.na(flow)), NA_character_,
                                    names(sort(table(flow[!is.na(flow)]), decreasing = TRUE))[1]),
                       .groups = "drop")
    df <- dplyr::left_join(df, ann, by = c("dataset", "cell_type"))
  } else {
    ann <- f$meta %>% dplyr::group_by(cell_type = ct) %>%
      dplyr::summarise(n = dplyr::n(),
        region = names(sort(table(banc_region[!is.na(banc_region)]), decreasing = TRUE))[1],
        nt = ifelse(all(is.na(top_nt)), NA_character_,
                    names(sort(table(top_nt[!is.na(top_nt)]), decreasing = TRUE))[1]),
        flw = ifelse(all(is.na(flow)), NA_character_,
                     names(sort(table(flow[!is.na(flow)]), decreasing = TRUE))[1]),
        dcv = stats::median(banc_soma_dcv_density, na.rm = TRUE), .groups = "drop")
    df <- dplyr::left_join(df, ann, by = "cell_type")
    df$dataset <- "BANC"
  }

  out <- list(df = df, feat_dim = dim(f$feat), stability = st, joint = joint,
              matched = matched_stat, n_clusters = e$n_clusters, n_neighbors = e$n_neighbors,
              n_pcs = e$n_pcs, var_retained = e$var_retained, rank_stat = rank_stat)
  dir.create(dirname(cache), showWarnings = FALSE, recursive = TRUE)
  # CACHE THE RAW EMBEDDING, ORIENT ON THE WAY OUT. The cache keeps whatever `uwot` produced, so
  # the stored object never depends on a display decision and an existing cache stays valid;
  # `.umap_orient()` is applied here and on the cached path at `:355`, and is idempotent.
  saveRDS(out, cache); message("wrote ", cache)
  .umap_orient(out)
}

# ---------------------------------------------------------------------------------------
# Panels
# ---------------------------------------------------------------------------------------


# UMAP AXES: NONE AT ALL. UMAP units carry no meaning: there is nothing for a reader to read off
# an axis line, and with several panels sharing one row the lines and titles are pure cost.
# `coord_fixed` stays: it is what makes the panels overlayable.
#
# Every UMAP on the page goes through this one helper, so they cannot drift apart.
# THE MAP SQUARE, IDENTICAL IN EVERY PANEL OF FIGURE 6's TOP ROW: the UMAP portion of the plot is
# the same size between panels. `coord_fixed` and a shared `.umap_frame()` give the panels the
# same SHAPE and the same limits, but not the same SIZE: the panel box is whatever is left once
# the legend has taken what it needs, so a panel with a stacked legend would draw a smaller map
# than one without. ggplot2 4.0's
# `panel.widths`/`panel.heights` set it absolutely, which is the instrument for "the same size on
# the page" -- the same fix figure 1's bottom row needed (theme.R, FIG1_SCATTER_PANEL_IN).
# WIDE, NOT SQUARE, AND SIZED FROM THE EMBEDDING: the long axis is drawn as width.
# The joint embedding measures 22.27 x 28.66 in UMAP units, so its long axis is 1.287 times its
# short one. A SQUARE map region would pad the short axis out to the long one and spend 22% of the
# panel's width on empty space. With the long axis rotated onto x (`.umap_orient`) and the window
# not squared (`.umap_frame`), the map region takes the embedding's own aspect: 2.43 / 1.89 = 1.286.
# The two are kept as separate constants so the relationship is visible and a future change to
# one cannot silently un-square the other.
FIG6_UMAP_PANEL_W <- 2.43
FIG6_UMAP_PANEL_H <- 1.89

# The S21 maps (super class, datasets, ground truth) share one embedding and window, so the arrow pair
# is placed once, where it covers no points or labels, and only (a) draws it. 6(b) keeps its own placement.
S21_ARROWS_AT <- c(0.66, 0.10)   # bottom right since the quarter-page slot (2026-11-09): at (0.81, 0.76) "UMAP 1" clipped at the edge, and higher up the pair sat on the lone BANC point
S21_ARROWS_LEN <- 0.06

# THE THREE EMBEDDING MAPS OF FIGURE S20. One map box, one window, one background mark across (a), (b), (c):
# shape 16 (19 stacks stroke on fill under alpha and draws a dark rim), size S18_MAP_PT. (b)'s highlights stay 1.7.
# a | b | c | d sit in one row at a quarter page each, ~1.2 in drawn. The map box keeps the page's drawn map size
# near 0.9 in; keys go to two or three rows below it.
S18_W      <- (6 / 24 * PAGE_W - 8 / 72) / 0.625   # (slot - 8 pt tag gutter) / PANEL_SCALE
S18_H      <- 1.95                                 # map asset height: map box + up to three key rows (one height for a-d)
S18_D_H    <- 1.95                                 # (d) soma_dcv_matched_pair_distance_combined: the row's height
S18_MAP_W  <- S18_W - 0.04
S18_MAP_H  <- 1.40                                 # the embedding is square, so its drawn size is set by this height
S18_MAP_PT <- 0.6
# THE MAP INK (aesthetic review, 2026-11-04). The data are 21.5 x 20.3 UMAP units in a 5.26 x 3.24 in box, so the
# height caps the map and the spare width is about 1.2 in drawn. The box took the page's 0.14 in of headroom. The spare
# width is split 38% left, 62% right: the left needs only (b)'s s-LNv and NPFL1-I, the right holds (a)'s arrows and
# "nerve cord" and most of (b)'s names. One window across (a), (b), (c).
# REJECTED (same review): "let the maps use a non-equal aspect". These maps are captioned as the embedding of figure
# 6(b), which is coord_fixed, and (d) reads distance in this space; stretching x would redraw that shape and that distance.
S18_SPARE_LEFT <- 0.38
.s20_map_frame <- function(u) .umap_frame(u, aspect = S18_MAP_W / S18_MAP_H, spare_left = S18_SPARE_LEFT)
.s20_map_theme <- function() .umap_axes_theme() +
  theme(panel.widths = grid::unit(S18_MAP_W, "in"), panel.heights = grid::unit(S18_MAP_H, "in"))
#' HOUSE STYLE: embeddings carry no ticks; a corner arrow pair names the axes. Positions are npc (AsIs), so the pair sits in the same corner of
#' every map whatever its window; `asp` = panel width / height keeps the two arrows equal in length.
#' LOCAL helper, listed as a library request (house_umap_arrows).
.hx_umap_arrows <- function(asp = FIG6_UMAP_PANEL_W / FIG6_UMAP_PANEL_H, len = 0.09, at = c(0.01, 0.06)) {
  ar <- grid::arrow(length = grid::unit(.pu(2), "pt"), type = "closed")
  list(
    ggplot2::annotate("segment", x = I(at[1]), xend = I(at[1] + len), y = I(at[2]), yend = I(at[2]),
                      linewidth = 0.3, colour = house_col("ink"), arrow = ar),
    ggplot2::annotate("segment", x = I(at[1]), xend = I(at[1]), y = I(at[2]), yend = I(at[2] + len * asp),
                      linewidth = 0.3, colour = house_col("ink"), arrow = ar),
    ggplot2::annotate("text", x = I(at[1] + len + 0.01), y = I(at[2]), label = "UMAP 1", hjust = 0, vjust = 0.5,
                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink")),
    ggplot2::annotate("text", x = I(at[1]), y = I(at[2] + len * asp + 0.015), label = "UMAP 2", hjust = 0, vjust = 0,
                      size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = house_col("ink")))
}

.umap_axes_theme <- function(...) {
  theme(panel.widths = grid::unit(FIG6_UMAP_PANEL_W, "in"),
        panel.heights = grid::unit(FIG6_UMAP_PANEL_H, "in"),
        panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
        axis.text.x = element_blank(), axis.text.y = element_blank(),
        axis.ticks = element_blank(),
        axis.line = element_blank(),
        axis.title.x = element_blank(), axis.title.y = element_blank(),
        # DEAD SPACE RECLAIMED. With the axes gone, everything between the map and the panel edge
        # is margin -- and each panel is coord_fixed with a legend stacked underneath, so the map
        # leaves strips above and below. Taken from the FURNITURE, not from the maps.
        plot.margin = ggplot2::margin(1, 1, 1, 1),
        legend.box.spacing = grid::unit(1, "pt"),
        legend.box.margin = ggplot2::margin(0, 0, 0, 0),
        ...)
}

# ---------------------------------------------------------------------------------------
# TWO MORE VIEWS OF THE SAME EMBEDDING
# ---------------------------------------------------------------------------------------
# Both join what they need at BUILD time rather than adding columns to `dcv_connectivity_umap()`,
# which is cached: changing that function's output would invalidate a cache the embedding takes
# real time to rebuild, for two annotations that are a left_join away.
#
# They share `.umap_frame(u)` with (a)-(c), so all four panels land on the same square and a
# reader can overlay them -- which is the whole reason those panels are worth putting in one row.

#' The embedding coloured by SUPER CLASS.
panel_dcv_umap_superclass <- function(u = dcv_connectivity_umap()) {
  df <- u$df
  sc <- dplyr::bind_rows(
    tryCatch(fafb.meta %>% dplyr::transmute(dataset = "FAFB", cell_type = as.character(cell_type),
                                            super_class = as.character(super_class)),
             error = function(e) NULL),
    tryCatch(banc.dcv %>% dplyr::transmute(dataset = "BANC",
                                           cell_type = as.character(dplyr::coalesce(
                                             as.character(fafb_cell_type), as.character(cell_type))),
                                           super_class = as.character(super_class)),
             error = function(e) NULL)) %>%
    dplyr::filter(!is.na(cell_type), nzchar(cell_type), !is.na(super_class), nzchar(super_class)) %>%
    # ascending_visceral_circulatory folds into visceral_circulatory (house convention)
    dplyr::mutate(super_class = sub("^ascending_visceral_circulatory$", "visceral_circulatory",
                                    super_class)) %>%
    dplyr::group_by(dataset, cell_type) %>%
    dplyr::summarise(super_class = names(sort(table(super_class), decreasing = TRUE))[1],
                     .groups = "drop")
  df <- dplyr::left_join(df, sc, by = c("dataset", "cell_type"))
  if (all(is.na(df$super_class))) {
    warning("panel_dcv_umap_superclass: no super_class resolved for ANY embedded type -- panel ",
            "SKIPPED rather than drawn all-gray.", call. = FALSE)
    return(NULL)
  }
  df$super_class[is.na(df$super_class)] <- "unannotated"
  # ONLY THE CLASSES BIG ENOUGH TO NAME. Eleven entries cannot be drawn in two rows under a
  # 1.37 in panel at a legible size (5 pt type would draw at 3.1 pt, under the 5 pt floor). The
  # six largest classes keep their colour and their name; the rest go grey as "other", the same
  # trade the super-class KDE makes. The count is in the subtitle, not hidden.
  # FIVE plus "other" = six keys, which is what two rows hold at this width: the canvas is
  # 2.19 in and an 8 pt key plus label needs ~0.7 in, so three per row is the honest capacity.
  N_KEEP <- 5
  big <- names(sort(table(df$super_class), decreasing = TRUE))[seq_len(min(N_KEEP, dplyr::n_distinct(df$super_class)))]
  n_folded <- sum(!df$super_class %in% big)
  df$super_class[!df$super_class %in% big] <- "other"
  lev  <- c(sort(setdiff(unique(df$super_class), "other")), "other")
  # A class with no CSV entry goes grey rather than inventing a hex (same rule as figure 2).
  cols <- vapply(lev, function(x) if (!is.na(paper.cols[x])) unname(paper.cols[x]) else unname(paper.cols[["mid_grey"]]),
                 character(1))
  cols[["other"]] <- unname(paper.cols[["structural_grey"]])
  # SUPER-CLASS HUES FROM THE PALETTE, ALL OF THEM (ASB, 2026-10-16: "we do want to use color to
  # denote things in the settings/ color specs, inc. region, super_class"). The morning's house
  # pass greyed the two bulk classes; that was reverted the same day as too much colour removed.
  cols[["other"]] <- house_col("context")
  df$super_class <- factor(df$super_class, levels = lev)
  # DRAW ORDER (aesthetic review, 2026-11-04): "other" first, then named classes largest to smallest, so the
  # thin classes ("ascending", "motor") are not buried under central brain. Motor's pale palette hue fades on
  # white at any alpha below 1, so it takes alpha 1 on its own top layer; the key colour is unchanged.
  .sc_n <- sort(table(df$super_class[df$super_class != "other"]), decreasing = TRUE)
  df <- df[order(match(as.character(df$super_class), c("other", names(.sc_n)))), , drop = FALSE]
  .is_motor <- df$super_class %in% "motor"
  ggplot(df, aes(UMAP1, UMAP2)) +
    # The shared S20 background mark (S20_MAP_PT, shape 16), for ASB's 2026-09-01 "needs to decrease by ~50%".
    geom_point(data = df[!.is_motor, , drop = FALSE], aes(colour = super_class), size = S18_MAP_PT, alpha = 0.7, shape = 16) +
    geom_point(data = df[.is_motor, , drop = FALSE], aes(colour = super_class), size = S18_MAP_PT, alpha = 1, shape = 16) +
    scale_colour_manual(values = cols, name = NULL, limits = lev,   # limits: two layers would otherwise put motor after "other"
                        # WRITTEN OUT since the half-page slot (2026-11-04): ggplot pads every key column to the
                        # widest label, which is why this panel once needed "asc." / "desc." / "cen. brain" at
                        # 3/12; the paper's vocabulary is "central brain" and a 5.3 in canvas holds it on one row.
                        labels = function(x) {
                          y <- gsub("_", " ", x)
                          y <- sub("^central brain intrinsic$", "central brain", y)
                          y <- sub("^ventral nerve cord intrinsic$", "nerve cord", y)
                          y <- sub("^ventral nerve cord$", "nerve cord", y)
                          y <- sub("^visceral circulatory$", "visceral / circulatory", y)   # never "visceral" alone (ASB 2026-10-30)
                          y <- sub("^unannotated$", "unann.", y)
                          # A LOUD FLOOR, because this failed silently for weeks: the panel drew,
                          # the legend was cut, and nothing said so. If a future super-class value
                          # is too long for the two-row key, the build says which one.
                          if (any(nchar(y) > 22))
                            warning("panel_dcv_umap_superclass: legend label(s) longer than 22 ",
                                    "characters will be CLIPPED at this panel width: ",
                                    paste(unique(y[nchar(y) > 16]), collapse = ", "),
                                    " -- add a substitution above.", call. = FALSE)
                          y
                        }) +
    .s20_map_frame(u) +
    labs(title = "The connectivity embedding, by super class",
         subtitle = sprintf("The %d largest super classes are named; %d types in the remaining classes are gray.",
                            length(big), n_folded)) +
    # LEGEND BELOW, not beside: a right-hand key would take map width.
    # HOUSE STYLE (2026-10-21): theme_house() sets the ladder (6 pt key) and the one-line key geometry.
    theme_house(legend = "bottom") + .s20_map_theme() +
    # three rows of two at the quarter-page slot (2026-11-09; one row at the half page)
    guides(colour = guide_house_keys(nrow = 3, override.aes = list(size = 1.6, alpha = 1)))
}


#' The map itself, coloured by cluster, labelled at cluster centroids.
# ONE FIXED COORDINATE FRAME for every panel drawn on this embedding (ASB, 2026-08-19:
# "figure_6 b and a should be the same coordinate frame (fixed), obviously"). (a) and (b) draw
# the SAME points -- (b) is (a) greyed except the ground-truth types -- so letting each panel
# auto-scale to its own drawn subset produced two maps a reader cannot overlay. The limits come
# from the FULL embedding, once, so any panel built from `u` lands on the same square.
.umap_frame <- function(u, pad = 0.04, aspect = NULL, spare_left = 0.5) {
  # RESOLVE THE COLUMN NAMES. The cached frame's coordinate columns are UMAP1/UMAP2, not x/y. A
  # missing column gives `range(NULL)` = c(Inf, -Inf), `half` comes out NaN, and ggplot DISCARDS
  # the limits without warning, so every panel would auto-scale to its own drawn subset and the
  # ONE FIXED COORDINATE FRAME this function provides would silently not be in force. Hence the
  # stop() below rather than a silent NaN.
  gx <- if (!is.null(u$df$UMAP1)) "UMAP1" else "x"
  gy <- if (!is.null(u$df$UMAP2)) "UMAP2" else "y"
  if (is.null(u$df[[gx]]) || is.null(u$df[[gy]]))
    stop(".umap_frame: no coordinate columns in u$df (looked for UMAP1/UMAP2 and x/y). ",
         "Returning an un-framed panel would silently drop the shared window again.")
  xr <- range(u$df[[gx]], na.rm = TRUE); yr <- range(u$df[[gy]], na.rm = TRUE)
  if (!all(is.finite(c(xr, yr))))
    stop(".umap_frame: coordinate range is not finite (", paste(signif(c(xr, yr), 3),
         collapse = ", "), ") -- refusing to build a NaN window.")
  # THE WINDOW IS NOT SQUARED. The frame is computed ONCE from the full embedding, so every
  # panel drawn from `u` lands on the SAME window and two maps overlay exactly (what ASB asked
  # for, and what the comment above protects). Squaring would pad the short axis out to the long
  # one, and with the long axis on x (`.umap_orient`) that padding is empty space on a panel ASB
  # wants bigger. Each axis is padded on its own extent instead, so the panel is as wide as the
  # embedding is long and no taller than it needs to be.
  cx <- mean(xr); cy <- mean(yr)
  hx <- diff(xr) / 2 * (1 + pad); hy <- diff(yr) / 2 * (1 + pad)
  # `aspect` (width / height) WIDENS the window on x only, centred, so a panel can carry labels in
  # side margins without shrinking the map -- figure 4(b), whose known-peptide labels did not fit
  # inside the embedding's own extent at 1.65 in tall. Never narrower than the embedding.
  # `spare_left` is the share of that added width put on the left; 0.5 is centred.
  if (!is.null(aspect)) {
    hx_data <- hx
    hx <- max(hx, hy * aspect)
    cx <- cx + (hx - hx_data) * (1 - 2 * spare_left)
  }
  ggplot2::coord_fixed(xlim = c(cx - hx, cx + hx), ylim = c(cy - hy, cy + hy))
}

#' One sentence stating the original-space cross-connectome rank (review C7), or a visible
#' placeholder with a warning when the cache predates it -- never a silent omission.
.rank_sentence <- function(rs) {
  r <- rs$banc_to_fafb; r2 <- rs$fafb_to_banc
  if (is.null(r)) {
    warning("connectivity UMAP cache carries no `rank_stat`; the caption cannot state the ",
            "original-space reproducibility -- rebuild the embedding.", call. = FALSE)
    return("[original-space reproducibility not recorded in this cache]")
  }
  sprintf(paste("Reproducibility is measured in the ORIGINAL feature space, before embedding: for the %d",
                "types present in both connectomes, a BANC type's true FAFB copy is the nearest of all %s",
                "FAFB types by cosine distance in %.1f%% of cases (top ten in %.1f%%; median rank %g),",
                "and the reverse direction agrees (%.1f%% of %s BANC types)."),
          r$n_matched, format(r$n_candidates, big.mark = ","), 100 * r$frac_rank1,
          100 * r$frac_top10, r$median_rank,
          if (is.null(r2)) NA_real_ else 100 * r2$frac_rank1,
          if (is.null(r2)) "?" else format(r2$n_candidates, big.mark = ","))
}

#' Known-peptide cell types with EVERY peptide each carries (protein-level evidence, KCs out),
#' one row per (cell type, peptide), peptide in FlyBase case. Same evidence filter as
#' .umap_gt_celltypes(), so the two cannot disagree about which types are "known".
.umap_gt_peptides <- function() {
  rows <- list()
  if (exists("fafb.meta"))
    rows$f <- fafb.meta %>% dplyr::filter(known_peptides_evidence %in% "protein_expression") %>%
      dplyr::transmute(cell_type = as.character(cell_type), kp = as.character(known_peptides))
  if (exists("banc.dcv"))
    rows$b <- banc.dcv %>% dplyr::filter(known_peptides_evidence %in% "protein_expression") %>%
      dplyr::transmute(cell_type = dplyr::coalesce(as.character(fafb_cell_type), as.character(cell_type)),
                       kp = as.character(known_peptides))
  x <- dplyr::bind_rows(rows) %>%
    dplyr::filter(!is.na(cell_type), nzchar(cell_type), !grepl("^KC", cell_type), !is.na(kp)) %>%
    tidyr::separate_rows(kp, sep = "[;,]") %>% dplyr::mutate(kp = trimws(kp)) %>%
    dplyr::filter(nzchar(kp)) %>% dplyr::distinct(cell_type, kp)
  x$pep <- suppressWarnings(np_symbol(x$kp))
  x %>% dplyr::select(cell_type, pep)
}

#' Greedy label placement for figure 4(b): cluster ids first, then one label per peptide.
#'
#' Each label is a box sized from its text at the drawn size (5 pt drawn = 8 pt authored, in the
#' panel's inches, converted to data units). Candidates lie on rings round the anchor (the cluster
#' centroid, or the centroid of the peptide's types); the chosen one overlaps no box already placed
#' and minimises (points under the box, x 15 for a peptide and x 4 for a cluster id, + distance). Returns the label table and every leader
#' segment, peptide labels to EACH member type, cluster ids to their centroid when moved off it.
.umap_place_labels <- function(df, cen, pep, u, panel_in, xin = NULL) {
  fr <- .umap_frame(u, aspect = if (is.null(panel_in)) NULL else panel_in[1] / panel_in[2])
  xl <- fr$limits$x; yl <- fr$limits$y
  xb <- if (is.null(xin)) xl else xin                         # x range labels may occupy (inside the tube columns)
  pin <- if (is.null(panel_in)) c(FIG6_UMAP_PANEL_W, FIG6_UMAP_PANEL_H) else panel_in
  ux <- diff(xl) / pin[1]; uy <- diff(yl) / pin[2]          # data units per inch
  fs_in <- HOUSE_PT$dense / 0.625 / 72                      # dense-ladder text (5 pt printed), authored inches
  # HOUSE STYLE (2026-10-21, aesthetic review: "FMRFa runs into AstA", "Proc abuts ITP"): each box carries
  # a clear margin of about one character, so neighbouring labels never touch.
  box <- function(lbl, bold) cbind(w = (nchar(lbl) * 0.58 * (if (bold) 1.08 else 1) * fs_in + 0.06) * ux,
                                   h = (fs_in * 1.10 + 0.035) * uy)
  peps <- pep %>% dplyr::group_by(pep) %>%
    dplyr::summarise(ax = mean(UMAP1), ay = mean(UMAP2), n = dplyr::n(), .groups = "drop") %>%
    dplyr::arrange(dplyr::desc(n))
  L <- dplyr::bind_rows(
    # cluster ids PLAIN (aesthetic review 2026-11-04): bold is for panel letters and DCV-rich cell types only;
    # position and leader already tie each id to its cluster
    # `kind`, not `face`, says which is a cluster id: the 2026-11-04 switch to plain ids made every id take the
    # peptide weights below and no leader, so ids drifted from their points unmarked (found 2026-11-09).
    cen %>% dplyr::transmute(label = as.character(cluster), ax = x, ay = y, face = "plain", kind = "cluster", n = Inf),
    peps %>% dplyr::transmute(label = pep, ax, ay, face = "plain", kind = "peptide", n))
  px <- df$UMAP1; py <- df$UMAP2
  ang <- seq(0, 2 * pi, length.out = 25)[-25]
  step <- 0.5 * fs_in * uy
  # ONE GREEDY PASS IN A GIVEN ORDER; the cost is the sum of the chosen scores (a dropped label costs 1e6). Greedy
  # placement in cluster-number order let early ids take the spots late ids needed (C30's leader ran the length of
  # C29, 2026-11-09), so several orders are tried below and the cheapest kept.
  place_pass <- function(ord) {
  placed <- matrix(numeric(0), ncol = 4)                     # xmin xmax ymin ymax
  out <- vector("list", nrow(L)); cost <- 0
  for (k in ord) {
    bd <- L$face[k] == "bold"; isc <- L$kind[k] == "cluster"; b <- box(L$label[k], bd)
    r <- seq(0, 0.45 * diff(yl), by = step)
    cx <- c(L$ax[k], as.vector(outer(r[-1], cos(ang)) + L$ax[k]))
    cy <- c(L$ay[k], as.vector(outer(r[-1], sin(ang)) + L$ay[k]))
    keep <- cx - b[1] / 2 > xb[1] & cx + b[1] / 2 < xb[2] & cy - b[2] / 2 > yl[1] & cy + b[2] / 2 < yl[2]
    cx <- cx[keep]; cy <- cy[keep]
    ok <- rep(TRUE, length(cx))
    if (nrow(placed)) for (q in seq_len(nrow(placed)))
      ok <- ok & !(cx - b[1] / 2 < placed[q, 2] & cx + b[1] / 2 > placed[q, 1] &
                   cy - b[2] / 2 < placed[q, 4] & cy + b[2] / 2 > placed[q, 3])
    cx <- cx[ok]; cy <- cy[ok]
    if (!length(cx)) { cost <- cost + 1e6; next }
    if (isc) {
      # A CLUSTER ID SITS BESIDE ITS OWN POINTS, NOT ITS CENTROID (review 2026-11-09: C15's leader ran through C13,
      # C16's passed behind C11's text, C12's and C29's were long). A scattered cluster's centroid can lie off its
      # points or inside a neighbour, so the score is the distance from the box to the NEAREST OWN POINT, points of
      # OTHER clusters under the box weigh 3x own points, and the best candidates also pay for every other-cluster
      # point their leader would cross. The leader then runs to that nearest own point.
      own <- as.character(df$cluster) == L$label[k]
      ox <- px[own]; oy <- py[own]; qx <- px[!own]; qy <- py[!own]
      near <- lapply(seq_along(cx), function(i) {
        ddx <- pmax(0, abs(ox - cx[i]) - b[1] / 2) / ux; ddy <- pmax(0, abs(oy - cy[i]) - b[2] / 2) / uy
        dd <- sqrt(ddx^2 + ddy^2); j <- which.min(dd); c(dd[j], ox[j], oy[j])
      })
      d <- vapply(near, `[`, 0, 1)
      n_own <- vapply(seq_along(cx), function(i) sum(abs(ox - cx[i]) < b[1] / 2 & abs(oy - cy[i]) < b[2] / 2), 0)
      n_oth <- vapply(seq_along(cx), function(i) sum(abs(qx - cx[i]) < b[1] / 2 & abs(qy - cy[i]) < b[2] / 2), 0)
      sc <- n_oth * 6 + n_own * 2 + d * 80
      top <- order(sc)[seq_len(min(60, length(sc)))]
      cross <- vapply(top, function(i) {
        ex <- pmin(pmax(near[[i]][2], cx[i] - b[1] / 2), cx[i] + b[1] / 2)
        ey <- pmin(pmax(near[[i]][3], cy[i] - b[2] / 2), cy[i] + b[2] / 2)
        tt <- seq(0, 1, length.out = 12)
        sx <- ex + tt * (near[[i]][2] - ex); sy <- ey + tt * (near[[i]][3] - ey)
        sum(vapply(seq_along(tt), function(s) any(abs(qx - sx[s]) / ux < 0.025 & abs(qy - sy[s]) / uy < 0.025), TRUE))
      }, 0)
      tot <- sc[top] + cross * 6
      best <- top[which.min(tot)]; cost <- cost + min(tot)
      ax_k <- near[[best]][2]; ay_k <- near[[best]][3]
    } else {
      npt <- vapply(seq_along(cx), function(i) sum(abs(px - cx[i]) < b[1] / 2 & abs(py - cy[i]) < b[2] / 2), 0)
      d <- sqrt(((cx - L$ax[k]) / ux)^2 + ((cy - L$ay[k]) / uy)^2)   # inches from anchor
      tot <- npt * 15 + d * 20
      best <- which.min(tot); cost <- cost + min(tot)
      ax_k <- L$ax[k]; ay_k <- L$ay[k]
    }
    placed <- rbind(placed, c(cx[best] - b[1] / 2, cx[best] + b[1] / 2, cy[best] - b[2] / 2, cy[best] + b[2] / 2))
    out[[k]] <- data.frame(label = L$label[k], face = L$face[k], kind = L$kind[k], x = cx[best], y = cy[best],
                           w = b[1], h = b[2], ax = ax_k, ay = ay_k)
  }
  list(out = out, cost = cost)
  }
  # cluster ids are placed before peptides in every order; the first order is the old cluster-number order
  ic <- which(L$kind == "cluster"); ip <- which(L$kind != "cluster")
  set.seed(1)
  orders <- c(list(seq_len(nrow(L))), lapply(1:15, function(i) c(ic[sample.int(length(ic))], ip)))
  passes <- lapply(orders, place_pass)
  costs <- vapply(passes, `[[`, 0, "cost")
  pass <- passes[[which.min(costs)]]
  message(sprintf("  4(b) labels: %d placement orders, cost %.0f (cluster-number order %.0f)", length(orders), min(costs), costs[1]))
  out <- pass$out
  gone <- L$label[vapply(out, is.null, TRUE)]
  if (length(gone)) warning("4(b) label placement: no free spot for ", paste(gone, collapse = ", "),
                            " -- DROPPED from the panel.", call. = FALSE)
  lab <- dplyr::bind_rows(out)
  # a segment starts at the nearest point of the label's box, so it never crosses its own text
  edge <- function(l, tx, ty) cbind(pmin(pmax(tx, l$x - l$w / 2), l$x + l$w / 2),
                                    pmin(pmax(ty, l$y - l$h / 2), l$y + l$h / 2))
  segs <- list()
  for (k in seq_len(nrow(lab))) {
    l <- lab[k, ]
    tg <- if (l$kind == "cluster") data.frame(UMAP1 = l$ax, UMAP2 = l$ay) else
      pep[pep$pep == l$label, c("UMAP1", "UMAP2")]
    e <- edge(l, tg$UMAP1, tg$UMAP2)
    far <- sqrt(((e[, 1] - tg$UMAP1) / ux)^2 + ((e[, 2] - tg$UMAP2) / uy)^2) > 0.03
    if (any(far)) segs[[k]] <- data.frame(x = e[far, 1], y = e[far, 2],
                                          xend = tg$UMAP1[far], yend = tg$UMAP2[far])
  }
  list(lab = lab, seg = dplyr::bind_rows(segs))
}

#' Which known neuropeptides each connectivity cluster holds, by the rule figure 6b used for its markers until
#' 2026-11-09 (the gallery now writes them out under each cluster's name): a
#' protein-level known type (KCs out, connectivity-type suffix pooled) is placed ONCE, at its copy (FAFB or BANC)
#' nearest the pooled type's centroid in the joint embedding, and its peptides belong to that copy's cluster.
#' Returns cluster, ct_pool, pep (one row per cluster x type x peptide).
umap_cluster_peptides <- function(u = dcv_connectivity_umap()) {
  if (is.null(u)) stop("umap_cluster_peptides: no connectivity embedding.")
  gt_pts <- u$df %>% dplyr::filter(cell_type %in% .umap_gt_celltypes()) %>%
    dplyr::mutate(ct_pool = sub("_[a-z]$", "", cell_type)) %>%
    dplyr::group_by(ct_pool) %>%
    dplyr::mutate(dist2 = (UMAP1 - mean(UMAP1))^2 + (UMAP2 - mean(UMAP2))^2) %>%
    dplyr::slice_min(dist2, n = 1, with_ties = FALSE) %>% dplyr::ungroup()
  pep <- .umap_gt_peptides() %>% dplyr::mutate(ct_pool = sub("_[a-z]$", "", cell_type)) %>%
    dplyr::distinct(ct_pool, pep) %>%
    dplyr::inner_join(gt_pts %>% dplyr::transmute(ct_pool, cluster = as.character(cluster)), by = "ct_pool")
  pep %>% dplyr::select(cluster, ct_pool, pep)
}

#' Far islands as an INSET (ASB, 2026-10-24: "Draw it as an inset"). A cluster separated from the rest of the map
#' by an empty gap wider than `gap_frac` of the x range (C18, the leg neuromere interneurons, in the 2026-10-24
#' embedding) stretches the window and leaves the map in half the panel. Its points are moved, at TRUE scale, into
#' the emptiest box-sized spot inside the remaining map's window, and the box is drawn and labelled so the reader
#' knows it was moved. Returns the edited table, the box (or NULL) and the clusters moved.
.umap_inset_islands <- function(df, gap_frac = 0.15, pad = 0.04, avoid_bl = c(0.35, 0.30)) {
  x <- sort(df$UMAP1); g <- diff(x); i <- which.max(g)
  if (!length(g) || g[i] < gap_frac * diff(range(x))) return(list(df = df, box = NULL, moved = character(0)))
  cut <- (x[i] + x[i + 1]) / 2
  out <- if (sum(df$UMAP1 > cut) <= sum(df$UMAP1 < cut)) df$UMAP1 > cut else df$UMAP1 < cut
  moved <- unique(as.character(df$cluster[out]))
  cl <- as.character(df$cluster)
  if (any(vapply(moved, function(m) any(cl == m & !out), TRUE)))
    warning("4(b) inset: the gap splits a cluster -- only part of it is moved.", call. = FALSE)
  b <- df[!out, ]; o <- df[out, ]
  xr <- range(b$UMAP1); yr <- range(b$UMAP2)
  w <- diff(range(o$UMAP1)) * (1 + 2 * pad) + 0.06 * diff(xr); h <- diff(range(o$UMAP2)) * (1 + 2 * pad) + 0.10 * diff(yr)
  gx <- seq(xr[1] + w / 2, xr[2] - w / 2, length.out = 40); gy <- seq(yr[1] + h / 2, yr[2] - h / 2, length.out = 30)
  cand <- expand.grid(cx = gx, cy = gy)
  # emptiest spot: no point of the map inside the box, then the farthest from any point
  inside <- vapply(seq_len(nrow(cand)), function(k) sum(abs(b$UMAP1 - cand$cx[k]) < w / 2 & abs(b$UMAP2 - cand$cy[k]) < h / 2), 0)
  dmin <- vapply(seq_len(nrow(cand)), function(k) min((b$UMAP1 - cand$cx[k])^2 / diff(xr)^2 + (b$UMAP2 - cand$cy[k])^2 / diff(yr)^2), 0)
  # KEEP OFF THE AXIS ARROWS (review 2026-11-09: "UMAP 1" ran into the box): no box centre in the bottom-left
  # `avoid_bl` fraction (x, y) of the window, where .hx_umap_arrows() draws.
  corner <- cand$cx < xr[1] + avoid_bl[1] * diff(xr) & cand$cy < yr[1] + avoid_bl[2] * diff(yr)
  k <- which.min(inside * 1e3 - dmin + corner * 1e6)
  if (inside[k] > 0) warning("4(b) inset: no empty spot for the moved island; its box covers ", inside[k], " points.", call. = FALSE)
  dx <- cand$cx[k] - mean(range(o$UMAP1)); dy <- cand$cy[k] - mean(range(o$UMAP2))
  df$UMAP1[out] <- df$UMAP1[out] + dx; df$UMAP2[out] <- df$UMAP2[out] + dy
  message(sprintf("  4(b) inset: %s moved into the map (gap %.0f%% of the x range)", paste(moved, collapse = ", "),
                  100 * g[i] / diff(range(x))))
  list(df = df, box = data.frame(xmin = cand$cx[k] - w / 2, xmax = cand$cx[k] + w / 2,
                                 ymin = cand$cy[k] - h / 2, ymax = cand$cy[k] + h / 2), moved = moved)
}

panel_dcv_umap_clusters <- function(u = dcv_connectivity_umap(), panel_in = NULL) {
  if (is.null(u)) return(NULL)
  isl <- .umap_inset_islands(u$df)
  u$df <- isl$df                      # this panel only: every later step (frame, routes, labels) sees the moved island
  df <- u$df
  cen <- df %>% dplyr::filter(cluster != "other") %>% dplyr::group_by(cluster) %>%
    dplyr::summarise(x = mean(UMAP1), y = mean(UMAP2), .groups = "drop")
  med_ari <- stats::median(u$stability, na.rm = TRUE)
  # NO KNOWN-NEUROPEPTIDE MARKERS (ASB 2026-11-09: "In Figure 6 b, drop the known peptide markers, but add to c"):
  # they are drawn per cluster in the gallery (panels_cluster_influence_gallery.R, from umap_cluster_peptides()).
  pin <- if (is.null(panel_in)) c(FIG6_UMAP_PANEL_W, FIG6_UMAP_PANEL_H) else panel_in
  fr <- .umap_frame(u, aspect = pin[1] / pin[2])
  lab <- .umap_place_labels(df, cen, data.frame(pep = character(0), UMAP1 = numeric(0), UMAP2 = numeric(0)), u, panel_in)

  ggplot(df, aes(UMAP1, UMAP2)) +
    geom_point(aes(colour = cluster), size = 1.2, alpha = 0.75) +
    { if (!is.null(isl$box)) geom_rect(data = isl$box, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                                       inherit.aes = FALSE, fill = NA, colour = house_col("ref"), linewidth = 0.3,
                                       linetype = "22") else NULL } +   # grey reference line weight (review 2026-11-09)
    # NO NOTE BESIDE THE BOX (aesthetic review 2026-11-04): "moved, true scale" was grey prose on the map. The dashed
    # box marks the move; the legend says "C18 is moved into the frame at true scale".

    # REPELLED, not placed at the raw centroid. Thirty cluster centroids in one embedding put
    # several within a label's width of each other (C12/C13, C14/C26/C27), so at the raw centroid
    # the crowded clusters are the ones a reader could not name. Thinning would drop labels from
    # exactly the dense region that needs them, and a table breaks the link between a name and a
    # position, which is the whole job of this panel. ggrepel is already this file's practice for the ground-truth labels below.
    # A white halo keeps the text legible where it is pushed over the points, and
    # min.segment.length = 0 draws the leader so a moved label still names its own cluster.
    # ONE label layer for the cluster ids AND the known-neuropeptide types, with small black dot
    # markers. Two layers would repel only within themselves and put type names on top of
    # cluster ids. Known = protein-level evidence, KCs out (.umap_gt_celltypes), named by
    # CELL type with any connectivity-type `_[a-z]` suffix pooled. A type has a FAFB
    # and a BANC copy in the joint space; it is marked ONCE, at the copy nearest the pooled type's
    # centroid, so each name has one dot. Cluster ids bold, type names plain; grey leaders.
    # Labels are PLACED, not repelled by ggrepel: one label must own several leader lines, and
    # ggrepel neither returns its positions nor draws more than one segment per label. The greedy
    # placer (.umap_place_labels) puts cluster ids first, then peptides, each at the free spot
    # nearest its anchor that overlaps no placed label and as few points as possible.
    { if (nrow(lab$seg)) geom_segment(data = lab$seg, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE,
                 colour = house_col("mark"), linewidth = 0.12) else NULL } +
    # ggrepel with no force is used only for its white halo (bg.color): the positions are the
    # placer's, so nothing may move them -- force, pull and iterations are all zero.
    ggrepel::geom_text_repel(data = lab$lab, aes(x, y, label = label, fontface = face),
                             inherit.aes = FALSE, size = pt_size(HOUSE_PT$dense), family = "Helvetica", colour = "black",
                             bg.color = "white", bg.r = 0.1, force = 0, force_pull = 0,
                             max.iter = 0, max.overlaps = Inf, box.padding = 0, point.padding = 0,
                             segment.colour = NA, seed = 1) +
    scale_colour_manual(values = .umap_cluster_cols(levels(df$cluster)), guide = "none") +
    labs(title = sprintf("DCV-rich cell types cluster by connectivity (%d clusters)", u$n_clusters),
         subtitle = paste(
           sprintf("%s. %s DCV-rich cell types embedded on input and output connectivity over %s partner-type features, PCA-reduced to %s components (%s of variance) then cosine UMAP, k = %d.",
                   if (isTRUE(u$joint)) "FAFB and BANC in one shared space" else "BANC",
                   format(nrow(df), big.mark = ","), format(u$feat_dim[2], big.mark = ","),
                   if (is.null(u$n_pcs)) "?" else u$n_pcs,
                   # The MEASURED fraction (review C6): 100 PCs hold ~23%, not the 95% this
                   # caption asserted as a literal. An embedding cache built before
                   # `var_retained` existed prints a visible placeholder rather than a number.
                   if (is.null(u$var_retained)) {
                     warning("connectivity UMAP cache predates `var_retained`; the caption ",
                             "cannot state the variance retained -- rebuild the embedding.",
                             call. = FALSE); "an unrecorded fraction"
                   } else sprintf("%.0f%%", 100 * u$var_retained),
                   u$n_neighbors),
           # THE REPRODUCIBILITY STATISTIC THAT IS ACTUALLY STRONG (review C7). Measured in the
           # ORIGINAL feature space, not the embedding, so it does not depend on UMAP at all.
           .rank_sentence(u$rank_stat),
           sprintf("Clusters are ward.D2 + dynamic tree cut on the embedding, relabeled in centroid order. Bootstrap stability: median adjusted Rand index %.2f%s",
                   med_ari,
                   if (is.na(med_ari)) " (not estimable)."
                   else if (med_ari >= 0.5) " -- reproducible, so these groupings can be carried into other analyses."
                   else " -- LOW, so the cluster BOUNDARIES are largely an artefact of the embedding and should not be treated as a fixed parcellation."),
           sep = " "),
         x = "UMAP 1", y = "UMAP 2") +
    # UMAP convention (ASB, 2026-08-11): distances in the embedding are the datum, so the
    # aspect ratio is FIXED and the grid (meaningless in UMAP units) is dropped. The LIMITS
    # come from .umap_frame(), shared with every other panel on this embedding.
    ggplot2::coord_fixed(xlim = fr$limits$x, ylim = fr$limits$y, expand = FALSE) +
    .hx_umap_arrows(asp = if (is.null(panel_in)) FIG6_UMAP_PANEL_W / FIG6_UMAP_PANEL_H else panel_in[1] / panel_in[2],
                    len = 0.06) +
    theme_house(legend = "none") +
    # No axis labels, gridlines or axis numbers. theme_paper() sets axis.text.x and axis.text.y
    # explicitly, so blanking the parent `axis.text` silently does nothing: blank the LEAVES, and
    # drop the titles too — "UMAP 1" names an axis with no units.
    .umap_axes_theme()
}

#' The cross-dataset test: do FAFB and BANC copies of a type land together?
#'
#' This is the panel that earns the joint embedding. Colour is dataset, and matched types are
#' joined by a segment, so agreement is visible; the statistic underneath makes it checkable.
panel_dcv_umap_datasets <- function(u = dcv_connectivity_umap()) {
  if (is.null(u)) return(NULL)
  if (!isTRUE(u$joint)) { warning("panel_dcv_umap_datasets needs the JOINT embedding -- SKIPPED."); return(NULL) }
  df <- u$df; ms <- u$matched
  # SEEDED RANDOM DRAW ORDER (aesthetic review, 2026-11-04). In data order FAFB buried every BANC copy in the
  # brain, so the map read as a FAFB territory plus a BANC arm -- the opposite of what it shows. No row moves.
  set.seed(UMAP_SEED)
  df <- df[sample(nrow(df)), , drop = FALSE]

  # NO SPAGHETTI. Joining each matched pair with a segment was actively misleading: the median
  # separation is 0.12, so almost every segment is shorter than a point and invisible, and the
  # only ones the reader SEES are the long tail -- the picture argued against its own statistic.
  # The honest visual of "matched types land together" is the distance DISTRIBUTION against the
  # null, so that is what is drawn, as an inset.
  main <- ggplot(df, aes(UMAP1, UMAP2)) +
    geom_point(aes(colour = dataset), size = S18_MAP_PT, alpha = 0.65, shape = 16) +
    # FAFB has no nerve cord, so the lower-right arm is BANC's alone by construction. The map said so in words until
    # 2026-11-09; the S20 legend says it now (no explanatory text on panels; the quarter-page slot has no room).
    scale_colour_manual(values = c(FAFB = paper_col("fafb"), BANC = paper_col("banc")), name = NULL,
                        guide = guide_house_keys(nrow = 1, override.aes = list(size = 1.6, alpha = 1, shape = 16))) +
    labs(title = "The two connectomes agree on where a peptidergic type sits",
         subtitle = if (is.null(ms)) "Too few types are present in both connectomes to test co-location." else
           paste(sprintf("FAFB and BANC types intermix throughout the shared space rather than occupying separate territories. %s", .rank_sentence(u$rank_stat)),
                 # The embedding-internal statistic is kept as the description of panel (d), with
                 # its P read for what it is: 1/(200 + 1) is the permutation FLOOR, not a measured
                 # tail, so it says "none of 200 shuffles matched" and no more (review C7).
                 sprintf("Within the embedding itself (panel d), the median distance between a type's two copies is %.2f against %.2f for randomly paired types (permutation P = %.3g, the floor of 200 shuffles).",
                         ms$med_obs, ms$med_null, ms$p)),
         x = "UMAP 1", y = "UMAP 2") +
    .s20_map_frame(u) + .hx_umap_arrows(asp = S18_MAP_W / S18_MAP_H, len = S21_ARROWS_LEN, at = S21_ARROWS_AT) +
    theme_house(legend = "bottom") +
    # Every UMAP on the page is displayed the SAME way -- no grid, no axis lines, no
    # axis labels -- matching panel_dcv_umap_clusters and panel_dcv_umap_groundtruth. Blank
    # the LEAF elements, not `axis.text`: theme_paper() sets the leaves explicitly, so
    # blanking the parent silently does nothing.
    .s20_map_theme()

  # THE INSET IS NOW ITS OWN PANEL (ASB, 2026-08-25: "the inset in c should be its own panel,
  # as 'd'"). A distribution that carries a permutation P value was being drawn at ~1.6 in wide
  # inside a panel already at PANEL_SCALE, i.e. double-shrunk; as a panel it is legible and it
  # can say what it shows. `panel_dcv_matched_pair_distance()` below draws it, and this function
  # returns the map alone.
  main
}

#' The matched-pair distance distribution, as a panel in its own right (was (c)'s inset).
panel_dcv_matched_pair_distance <- function(u = dcv_connectivity_umap()) {
  if (is.null(u)) return(NULL)
  ms <- u$matched
  if (is.null(ms) || is.null(ms$obs)) {
    warning("panel_dcv_matched_pair_distance: no matched-pair distances in the embedding -- ",
            "panel SKIPPED rather than drawn empty.", call. = FALSE)
    return(NULL)
  }
  # HOUSE STYLE (2026-10-21): house_density() -- two curves, each named at its peak (no key), the
  # ladder from theme_house(). The distance is floored at 0.01 exactly as before, and the density is
  # of log10 distance, as geom_density() on the log scale always was.
  pd <- data.frame(d = pmax(c(ms$obs, ms$null_d), 1e-2),
                   k = rep(c("matched", "random"), c(length(ms$obs), length(ms$null_d))))
  ins <- house_density(pd, d, group = k, log_x = TRUE,
                       # two greys: a red would read as FAFB
                       colours = c(matched = house_col("mark_dark"), random = house_col("mark"))) +
    # DECADE TICKS, all of them (aesthetic review 2026-10-21: "only 0.01 and 1" was too sparse);
    # the distributions are orders of magnitude apart, which is the whole point.
    scale_x_log10(breaks = c(0.01, 0.1, 1, 10), labels = log_labels_house) +
    annotation_logticks(sides = "b", outside = FALSE, colour = house_col("ref"), linewidth = 0.3,
                        short = unit(.pu(1), "pt"), mid = unit(.pu(1.5), "pt"), long = unit(.pu(2), "pt")) +
    # NO STATISTICS ON THE PANEL (ASB 2026-11-09): the medians and the permutation P ("P <= 1/201", the permutation
    # floor) are in the subtitle, which the .labs.tsv carries to the legend and numbers.R.
    labs(x = "distance in UMAP space (a.u.)", y = NULL)
  ins +
    labs(title = "Matched types land together in the shared space",
         subtitle = sprintf(paste("Distance in the joint embedding between the FAFB and BANC copies of the same cell",
                                  "type (%d types present in both), against the same statistic for randomly paired",
                                  "types. Median %.2f versus %.2f, permutation P = %.3g. %s"),
                            ms$n, ms$med_obs, ms$med_null, ms$p,
                            if (ms$p < 0.05) "The agreement is far stronger than chance, so the joint space is reproducible."
                            else "The agreement is no better than chance, so this space must NOT be read as reproducible."),
         y = "density of pairs") +
    theme(legend.position = "none", axis.text.y = element_blank(), axis.ticks.y = element_blank())
}

#' Where to write each curve's name in the matched-pair panel: above its density peak, on the
#' log10 scale geom_density() itself uses (a density of log10 distance, floored at 0.01).
.pair_peaks <- function(ms) {
  pk <- function(v, k) {
    d <- stats::density(log10(pmax(v, 1e-2)))
    data.frame(x = 10^d$x[which.max(d$y)], y = max(d$y), k = k)
  }
  rbind(pk(ms$obs, "matched"), pk(ms$null_d, "random"))
}

# The per-cluster flow composition is a facet of the cluster characterisation panel (ASB):
# panels_cluster_characterisation.R computes it from this file's cached joint embedding.

# Colours: the palette CSV is the only source. Clusters have no semantic colour, so
# they take the lacroix ramp; NTs use their existing keys where they exist.
.umap_cluster_cols <- function(lv) {
  # `lacroix` missing means startup was not sourced; drawing hcl.colors instead silently
  # bypasses the palette CSV, so the fallback warns loudly
  if (!exists("lacroix"))
    warning("panels_dcv_connectivity_umap: `lacroix` MISSING -- falling back FROM the house ",
            "palette TO hcl.colors('Dark 3'), so cluster colors will NOT match other panels. ",
            "Source R/startup/startup.R first.", call. = FALSE)
  base <- if (exists("lacroix")) unname(lacroix) else grDevices::hcl.colors(24, "Dark 3")
  cols <- rep(base, length.out = length(lv))
  cols[lv == "other"] <- unname(paper.cols[["peptidergic_other"]])
  stats::setNames(cols, lv)
}

build_dcv_connectivity_umap_panels <- function(force = FALSE, joint = TRUE) {
  u <- dcv_connectivity_umap(force = force, joint = joint)
  if (is.null(u)) { message("connectivity UMAP skipped."); return(invisible(NULL)) }
  # SAVED WIDTH MATCHES THE SLOT: the page places these at `3 / 12 * PAGE_W`, and a panel saved
  # wider or narrower than its slot draws its type proportionally smaller or larger.
  UMAP_W <- (3 / 12 * PAGE_W - 8 / 72) / 0.625   # (slot - 8 pt tag gutter) / PANEL_SCALE
  # UMAP_W now only sets 6(b)'s scale below; the S18 maps are saved at S18_W x S18_H (top of this file).

  # Figure 5 slots: 6 of 12 columns = 3.75 in -> save at 3.75 / 0.625 = 6.0 in.
  p1 <- NULL   # built below, once (b)'s panel size is known: its labels are placed in inches
  # All four UMAPs are written at ONE size, above -- figure 6's top row is (a) plus four maps
  # across the page, and the row only reads as four views of one embedding if the maps are the
  # same size as well as the same frame.
  # FIGURE 4(b) IS SAVED BIGGER THAN ITS THREE ANNOTATION VARIANTS (ASB, 2026-10-16: "a and b can
  # be made larger"; (c) and (d) moved to S14 as one row of variants). It takes half the page,
  # 6/12, and has no legend -- the cluster ids are drawn on the map -- so its height is the map
  # alone, scaled from the variants' map height by the width ratio.
  # 4/12, height cap 2.90 in authored (ASB 2026-11-09): row 1 is (a) the whole-CNS heatmap, (b) the
  # same-neuropeptide cosine panel and (c) this map, at 4/12 each; the figure also carries a row of
  # three circuit vignettes, so the map is height-limited. The peptide markers are on the gallery.
  B_W <- (4 / 12 * PAGE_W - 8 / 72) / 0.625   # (slot - 8 pt tag gutter) / PANEL_SCALE (lead, 2026-10-21)
  B_K <- min(B_W / UMAP_W, 2.90 / FIG6_UMAP_PANEL_H)
  B_H <- FIG6_UMAP_PANEL_H * B_K + 0.15
  # The map box is FIXED in inches by .umap_axes_theme() (FIG6_UMAP_PANEL_W x _H), so a wider save
  # alone only adds white margin round the same small map -- the first 6/12 build did exactly that.
  # Scale the box with the slot; text and points stay at house size.
  # The map keeps its scale; the PANEL widens to the slot, with the window widened on x to match,
  # so the repelled labels can use the side margins (they overprinted inside the map at this size).
  B_PW <- B_W - 0.1
  B_PH <- FIG6_UMAP_PANEL_H * B_K
  p1 <- panel_dcv_umap_clusters(u, panel_in = c(B_PW, B_PH))
  # the panel sets its own window (.umap_frame at the panel's aspect), so no frame override here
  if (!is.null(p1)) p1 <- p1 + theme(panel.widths = grid::unit(B_PW, "in"), panel.heights = grid::unit(B_PH, "in"))
  if (!is.null(p1))
    save_panel(p1, "soma_dcv_connectivity_umap_combined", B_W,
               B_H + label_block_height(plot_label_text(p1), B_W),
               fig = "figure_6", h_main = B_H)
  # The super-class view, at the shared size.
  p5 <- panel_dcv_umap_superclass(u)
  if (!is.null(p5))
    save_panel(p5, "soma_dcv_connectivity_umap_superclass_combined", S18_W,
               S18_H + label_block_height(plot_label_text(p5), S18_W),
               fig = "figure_6", h_main = S18_H)

  # FIGURE S20's maps: all at one slot, one size.
  # A panel saved wider than the slot it is placed in draws its type proportionally smaller, invisibly,
  # so the slot here and in figure_6_supplement() must agree. COMPUTED draft height: the subtitles are long.
  p2 <- panel_dcv_umap_datasets(u)
  if (!is.null(p2)) save_panel(p2, "soma_dcv_connectivity_umap_datasets_combined", S18_W,
                               S18_H + label_block_height(plot_label_text(p2), S18_W),
                               fig = "figure_6", h_main = S18_H)
  p7 <- panel_dcv_matched_pair_distance(u)
  if (!is.null(p7)) save_panel(p7, "soma_dcv_matched_pair_distance_combined", S18_W,
                               S18_D_H + label_block_height(plot_label_text(p7), S18_W),
                               fig = "figure_6", h_main = S18_D_H)
  p4 <- panel_dcv_umap_groundtruth(u)
  if (!is.null(p4)) save_panel(p4, "soma_dcv_connectivity_umap_groundtruth_combined", S18_W,
                               S18_H + label_block_height(plot_label_text(p4), S18_W),
                               fig = "figure_6", h_main = S18_H)
  # The flow composition is drawn by the cluster characterisation panel (panels_cluster_characterisation.R).
  invisible(u)
}

#' The same embedding, GREY except the ground truth -- a reader's guide.
#'
#' ASB (2026-08-12, batch 17): "A UMAP with grey points except our GT would be useful guide
#' also." The cluster-coloured map (figure 6a) shows structure but gives the reader nothing to
#' anchor it to; this one answers "where do the types we already KNOW are peptidergic sit?".
#'
#' GROUND TRUTH HERE MEANS PROTEIN-LEVEL EVIDENCE, not `known_peptides` at large. Item 72
#' measured what that distinction costs: 76% of known-peptide neurons are RNA-level
#' `gene_expression` that the DCV threshold was never fitted to, and pooling them is exactly
#' what made supplement-6's threshold look broken. The same filter the threshold uses is
#' applied here, so the panel and the threshold are anchored to one set.
#' Cell types with PROTEIN-LEVEL neuropeptide evidence, KCs excluded -- the paper's "known
#' peptidergic" filter. One definition for the ground-truth view (S14) and the labels
#' on figure 4(b), so the two cannot disagree about which types are "known".
.umap_gt_celltypes <- function() {
  gt_ct <- character(0)
  # A missing loader table SHRINKS the ground-truth set silently -- the panel then renders
  # with fewer (or no) GT rings, which reads as "few known-neuropeptidergic types", not as a
  # half-loaded environment. Same class as S14's vanished efferent tile (dcv-3b, 2026-08-31).
  for (.tb in c("fafb.meta", "banc.dcv")) if (!exists(.tb))
    warning("panel_dcv_umap_groundtruth: `", .tb, "` MISSING -- its ground-truth cell types ",
            "are DROPPED from the overlay. Source R/startup/load_meta.R for the full set.",
            call. = FALSE)
  if (exists("fafb.meta"))
    gt_ct <- c(gt_ct, unique(fafb.meta$cell_type[
      fafb.meta$known_peptides_evidence %in% "protein_expression" &
      !is.na(fafb.meta$cell_type) & !grepl("^KC", fafb.meta$cell_type)]))
  if (exists("banc.dcv"))
    gt_ct <- c(gt_ct, unique(dplyr::coalesce(as.character(banc.dcv$fafb_cell_type),
                                             as.character(banc.dcv$cell_type))[
      banc.dcv$known_peptides_evidence %in% "protein_expression"]))
  # KCs out on BOTH datasets: the BANC branch above had no KC filter (only FAFB's did).
  gt_ct <- unique(gt_ct[!is.na(gt_ct) & gt_ct != "" & !grepl("^KC", gt_ct)])
  gt_ct
}

panel_dcv_umap_groundtruth <- function(u = dcv_connectivity_umap()) {
  if (is.null(u)) return(NULL)
  df <- u$df
  gt_ct <- .umap_gt_celltypes()
  df$gt <- df$cell_type %in% gt_ct
  n_gt <- sum(df$gt)
  if (!n_gt) {
    warning("panel_dcv_umap_groundtruth: NO embedded type carries protein-level neuropeptide ",
            "evidence -- panel SKIPPED rather than drawn all-gray with nothing to guide by.")
    return(NULL)
  }
  message(sprintf("  GT UMAP: %d of %d embedded types carry protein-level evidence", n_gt, nrow(df)))

  # Peptide identity per ground-truth type: FIRST listed peptide, lower-cased, from whichever
  # loader names it. `clean_peptides()` is not in scope on the light path, so the split is done
  # here and kept deliberately simple -- this is a colour key, not an analysis.
  .first_pep <- function(x) {
    x <- as.character(x); x[is.na(x)] <- ""
    trimws(tolower(sub("[;,].*$", "", x)))
  }
  pmap <- dplyr::bind_rows(
    tryCatch(fafb.meta %>% dplyr::filter(known_peptides_evidence %in% "protein_expression") %>%
               dplyr::transmute(cell_type = as.character(cell_type), pep = .first_pep(known_peptides)),
             error = function(e) NULL),
    tryCatch(banc.dcv %>% dplyr::filter(known_peptides_evidence %in% "protein_expression") %>%
               dplyr::transmute(cell_type = as.character(dplyr::coalesce(
                                  as.character(fafb_cell_type), as.character(cell_type))),
                                pep = .first_pep(known_peptides)),
             error = function(e) NULL)) %>%
    dplyr::filter(nzchar(cell_type), nzchar(pep)) %>%
    dplyr::distinct(cell_type, .keep_all = TRUE)
  df <- dplyr::left_join(df, pmap, by = "cell_type")
  # Colours from the CSV where the peptide has one, grey where it does not -- never an invented
  # hex (standing instruction).
  # TOP N PEPTIDES ONLY, everything else pooled as "other". There are ~20 distinct first-peptides
  # among the ground-truth types, and a 20-key legend beside a 1.37 in panel is taller than the
  # panel -- the first build clipped it mid-list. Eight named peptides carry most of the types and
  # leave a legend that fits; the rest are still DRAWN, just not individually named.
  PEP_TOP_N <- 8
  cnt  <- sort(table(df$pep[df$gt & !is.na(df$pep) & nzchar(df$pep)]), decreasing = TRUE)
  keep <- names(cnt)[seq_len(min(PEP_TOP_N, length(cnt)))]
  df$pep[df$gt & (!df$pep %in% keep | is.na(df$pep))] <- "other"
  peps <- c(keep, "other")
  pep_cols <- vapply(peps, function(x) if (!is.na(paper.cols[x])) unname(paper.cols[x]) else unname(paper.cols[["mid_grey"]]),
                     character(1))
  # HOUSE STYLE: the non-ground-truth mass is pale CONTEXT grey, not black, so the
  # coloured types are the ink; the pooled "other neuropeptide" class is dark grey to stay visible
  # against it.
  pep_cols[["other"]] <- house_col("mark_dark")
  # DISPLAY NAMES ONLY: legend text uses the Naessel & Zandawala nomenclature (the Symbol
  # column of drosophila_neuropeptides/gt_sources/zandawala_2024/neuropeptide_meta.csv,
  # e.g. "asta" -> "AstA"), while the DATA values stay the loader's lowercase gene symbols
  # so the paper.cols keys and every join are untouched.
  # ONE DEFINITION: no hand-written name map here (a second definition drifts, like a call-site
  # hex beside the palette). It calls `np_display()` (R/startup/get_gene_panels.R), which reads all 49 published symbols
  # from settings/peptide_display_names.csv. NB the lookup was deliberately put in
  # get_gene_panels.R rather than functions.R because THIS panel runs on the light path, which
  # does not source functions.R -- see the note above about clean_peptides().
  .np_show <- function(x) {
    out <- np_display(x)
    # Warn where nothing was substituted and the value is not a deliberate non-peptide label.
    unmapped <- setdiff(x[out == x], c("other", "none", NA_character_))
    if (length(unmapped))
      warning("panel_dcv_umap_groundtruth: no Naessel & Zandawala display name for ",
              paste(unmapped, collapse = ", "), " -- drawn with the raw label instead")
    out
  }

  # ONE LABEL PER CELL TYPE. A matched type is embedded TWICE -- once per connectome -- and
  # labelling every row would print most names twice, doubling ggrepel's load for no information
  # (the copies land a median 0.10 apart). The
  # label anchors at the mean of the type's copies; both POINTS are still drawn.
  # LABELS NAME CELL TYPES, NOT CONNECTIVITY TYPES (house rule, ASB 2026-09-28). FAFB embeds
  # s-LNv_a and s-LNv_b as separate points; the label pools them to "s-LNv" at their mean position,
  # so the points stay as embedded and only the name changes (2026-10-26, S20(d) read "s-LNv_b").
  gt_lab <- df[df$gt, , drop = FALSE] %>%
    dplyr::mutate(cell_type = sub("_[a-z]$", "", cell_type)) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(UMAP1 = mean(UMAP1), UMAP2 = mean(UMAP2), .groups = "drop")
  # THIN THE LABELS TO WHAT THE SLOT CAN HOLD. This panel moved to a third-page slot when
  # ASB put (a), (b) and (c) on one row, and every ground-truth type labelled at that width
  # piled into an unreadable block -- the labels then hid the very points they name. The
  # panel's message is that the known types are SCATTERED, which survives labelling a
  # readable subset; the ones kept are the most peripheral (largest distance from the
  # embedding's centre), so the labels trace the spread rather than crowd the middle, and
  # the full list is in the panel's legend and sidecar.
  # 6 at the quarter-page slot: with more, "m_NSC_DH44" and "EFFabg49" overprint at the foot of the map.
  # The claim is that the known types are SCATTERED, which does not need every one named.
  .n_lab <- 6L
  if (nrow(gt_lab) > .n_lab) {
    # PERIPHERAL *AND* SPREAD. Taking the N most peripheral types alone picked neighbours out of
    # the same corner -- l_NSC_CRZ beside SMP540, l_NSC_DH31 beside SOL and DH44 -- and ggrepel
    # cannot separate labels whose anchors are on top of each other. Greedy selection with a
    # minimum anchor separation (14% of the embedding's diagonal -- 8% still let SMP540 and
    # m_NSC_DMS overlap, because the names are long) fixes the cause rather than
    # asking repel to solve it.
    .cx <- mean(df$UMAP1); .cy <- mean(df$UMAP2)
    .diag <- sqrt(diff(range(df$UMAP1))^2 + diff(range(df$UMAP2))^2)
    cand <- gt_lab %>%
      dplyr::mutate(.r = sqrt((UMAP1 - .cx)^2 + (UMAP2 - .cy)^2)) %>%
      dplyr::arrange(dplyr::desc(.r))
    keep <- integer(0)
    for (i in seq_len(nrow(cand))) {
      if (!length(keep)) { keep <- i; next }
      d2 <- sqrt((cand$UMAP1[i] - cand$UMAP1[keep])^2 + (cand$UMAP2[i] - cand$UMAP2[keep])^2)
      if (min(d2) > 0.27 * .diag) keep <- c(keep, i)   # 0.27 at the quarter-page slot
      if (length(keep) == .n_lab) break
    }
    gt_lab <- cand[keep, , drop = FALSE] %>% dplyr::select(-.r)
  }
  # Bold black names a DCV-rich type: every row of this embedding should be one in at least one connectome. Say so
  # if a label is not, rather than bold it silently.
  .not_rich <- setdiff(gt_lab$cell_type, c(dcv_rich_types("banc"), dcv_rich_types("fafb")))
  if (length(.not_rich))
    warning("panel_dcv_umap_groundtruth: drawn bold but DCV-rich in neither connectome: ",
            paste(.not_rich, collapse = ", "), call. = FALSE)
  # the labelled types, then every embedded row with an empty label, so that repel avoids every dot
  .rep_df <- dplyr::bind_rows(
    data.frame(UMAP1 = gt_lab$UMAP1, UMAP2 = gt_lab$UMAP2, lab = gt_lab$cell_type, psize = 1.7),
    data.frame(UMAP1 = df$UMAP1, UMAP2 = df$UMAP2, lab = "", psize = ifelse(df$gt, 1.7, S18_MAP_PT)))  # the drawn point sizes

  ggplot() +
    ggrastr::rasterise(
      geom_point(data = df[!df$gt, , drop = FALSE], aes(UMAP1, UMAP2),
                 colour = house_col("context"), size = S18_MAP_PT, alpha = 0.8, shape = 16), dpi = 300) +
    # NOT `highlight` (2026-08-21). This panel is figure 6(c); supplement S11(c) draws THE
    # SAME UMAP with FAFB points in `fafb` #FC1707, and `highlight` #EE4244 is visually the
    # same red. A reader turning between main figure and supplement would read 6(c)'s
    # ground-truth types as "the FAFB ones". `known_peptidergic` is the semantically exact
    # key -- this panel's own title is "where the known peptidergic types sit" -- and it is
    # deliberately far from both dataset colours.
    # COLOURED BY WHICH PEPTIDE, not by a single "is ground truth" flag. A binary flag answers
    # "where are the known types"; naming the peptide answers "is the embedding
    # organised by WHICH peptide a type carries", which is the question worth asking of a
    # connectivity space. Types are coloured by their FIRST listed peptide -- `known_peptides` is
    # a multi-peptide list for co-transmitting types, and one colour cannot carry a set.
    geom_point(data = df[df$gt, , drop = FALSE], aes(UMAP1, UMAP2, colour = pep),
               size = 1.7, alpha = 0.9, shape = 16) +
    # The pooled "other" class keeps its dark grey but leaves the KEY (the caption names it): nine
    # entries do not fit two lines of a 3/12 slot at 6 pt, eight do (house style: legends one
    # line, two at most).
    # REJECTED (aesthetic review, 2026-11-04): "use np_symbol() so the key reads DH44". np_symbol() and np_display() both give Dh44 and Eh, the FlyBase forms ASB set on 2026-10-16; m_NSC_DH44 is a cell-type name, not a peptide spelling.
    scale_colour_manual(values = pep_cols, breaks = setdiff(peps, "other"), labels = .np_show, name = NULL,
                        na.value = "grey60") +
    # NAMES ARE KEPT OFF ALL DOTS (aesthetic review, 2026-11-04). Every embedded row is an empty-label repel point, so a
    # name cannot land on a dot, and no halo is drawn because halos erased the points they sat on. force_pull = 0 lets
    # the names leave for the central hollow and the side margins. `max.overlaps = Inf` is right: this is a short,
    # chosen set every one of which the reader is meant to find. Bold black = DCV-rich (house rule), checked below.
    ggrepel::geom_text_repel(data = .rep_df,
                             aes(UMAP1, UMAP2, label = lab, point.size = psize), size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = "black",
                             fontface = "bold",
                             box.padding = 0.3, point.padding = 0.15, force = 2, force_pull = 0,
                             min.segment.length = 0, segment.colour = "black",
                             segment.size = 0.2, max.overlaps = Inf, max.iter = 200000, max.time = 5, seed = 1) +
    labs(title = "Where the known peptidergic types sit in the connectivity space",
         subtitle = sprintf(paste(
           # SAYS WHAT IS DRAWN: types without evidence are pale gray, and dark grey is the pooled
           # "other neuropeptide" class.
           "The same joint embedding as (a). Types without protein-level neuropeptide evidence are",
           "pale gray; the %d embedded cell types with PROTEIN-LEVEL evidence (immuno / protein",
           "expression; RNA-level assignments are excluded, because they are 76%% of the",
           "known-neuropeptide set and the DCV threshold was never fitted to them) are colored by",
           sprintf("their first listed neuropeptide, the %d commonest named and the rest dark gray (other).", PEP_TOP_N),
           sprintf("The %d most peripheral of them are labeled, each once at the midpoint of its FAFB and BANC copies; the full list is in the sidecar.", min(.n_lab, n_gt)),
           "This is an orientation guide, not a claim: ground-truth types are scattered rather than",
           "confined to one region of the map, which is the honest picture and is why the clusters",
           "are read as a space rather than as neuropeptidergic-vs-not."), n_gt),
         x = "UMAP 1", y = "UMAP 2") +
    # SAME FIXED FRAME as (a): this panel greys out (a)'s points, so the two must overlay
    # exactly (ASB, 2026-08-19). Without the shared limits the greyed map auto-scaled to
    # its own drawn extent and the reader could not carry a position from one to the other.
    # The arrow pair is on (a) only (S21_ARROWS_AT).
    .s20_map_frame(u) +
    theme_house(legend = "bottom") +
    # Match every other UMAP -- no grid, no axis lines, no axis labels. "UMAP 1"
    # names an axis with no units and no reader ever needed it.
    # Legend BELOW and two-column, like the other coloured UMAPs on this row. Beside a 1.71 in panel a vertical key of eight peptides is taller than the map.
    .s20_map_theme() +
    # two rows of four at the quarter-page slot (2026-11-09; one row at the half page)
    guides(colour = guide_house_keys(nrow = 2, override.aes = list(size = 1.6, alpha = 1)))
}
