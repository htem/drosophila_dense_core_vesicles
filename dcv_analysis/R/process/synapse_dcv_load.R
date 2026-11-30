########################################################################
#### synapse_dcv_load.R -- "does a DCV load this synapse?"       ####
#### one definition, one code path, FAFB and BANC                    ####
########################################################################
# A LIBRARY, sourced by producers; it writes nothing itself.
#   source("R/process/synapse_dcv_load.R")
#
# THE DEFINITION (three positional bands):
#   d_j = 3D distance from the synapse's PRESYNAPTIC point (T-bar side; FAFB's single row point is that point,
#   synapse_load_coords.R) to the position of the presynaptic neuron's OWN NP-DCV j (its largest 2D section, the position
#   every DCV table in this repo uses).
#   BAND 1, "a DCV loads this synapse" (active zone): n_band1 = #{j : d_j <= 200 nm}; loaded_200 = n_band1 >= 1.
#   BAND 2, perisynaptic (outside the active zone): n_band2 = #{j : 200 < d_j <= 1000 nm}. Reported separately; never
#           pooled with band 1.
#   Contrasts between partner classes are RATIOS OF MEANS over synapses (mean n_band1 onto A / onto B): under a uniform
#   recall difference between datasets a mean count scales by the recall factor and the ratio does not move, whereas the
#   occupancy call (loaded_200) saturates as its base rate rises, so its fold drifts toward 1. Report both (occupancy and
#   mean amount, as Robinson et al. 2016 Biophys J 111:852 do). Also returned: d_nn_nm, load_<lambda> (sum exp(-d/lambda))
#   and n_within_<r> for r in F3R_COUNT_NM (100 and 300 nm: active-zone cut sensitivity).
#
# NP-DCVs: the call the figure-3 chain ACTUALLY uses (run_final_20261107, the run behind 3(j) and the packets),
#   flags vintage cut033_20261105:
#   $DCV_SSL_DATA1/fig2_step1/flags/detection_np_flag_fig3final_{fafbcellcore3,banccellcore3}.parquet
#   (group_id, is_np; a detection absent from the flags is NOT NP), applied to the per-section SUB-PIXEL exports
#   $DCV_SSL_DATA1/pinned_exports_v2_20261027/{fafb_783_cell_dcv_reannot_v2,banc_888_cell_dcv_v2}_subpixel.parquet
#   (same rows as the plain 10-27 exports; a file, a folder or the deposit's _partNN parts,
#   R/startup/cell_dcv_source.R). One row per DCV is the is_rep_subpixel section (largest sub-pixel area).
#   FAFB family: fafbcellcore3, NOT fafbcellv2 (150,785,873 NP): the run's NP table
#   $DCV_SSL_DATA1/fig3_np_rebuild/run_final_20261107/np/fafb_783_cell_dcv_v2_detections.parquet has 161,219,790 rows,
#   exactly n_is_np of the fafbcellcore3 flags (data/derived/dcv_appearance/detection_np_flag_fig3final_fafbcellcore3.json), and every
#   one of its AL-PN group_ids is a detection of this reduction with the same root and position
#   (R/analysis/synapse_load_fafb_np_check.R). With fafbcellcore3 the per-neuron counts here equal
#   data/derived/presynapse/np_dcv_count_cable_per_neuron.csv.gz, as they do for BANC.
#   These live on O2 only. On the laptop the only FAFB per-detection table is
#   data/fafb/fafb_783_cell_dcv_v2_detections.parquet, an OLDER NP carve-out (10-21; 149.7 M detections, 88-92% of the
#   figure-3 count per AL class, per-neuron rho >= 0.99; data/derived/synapse_load/synapse_load_local_np_vintage.csv);
#   f3r_read_detections(source = "local") reads it and WARNS.
#
# SYNAPSE POINTS:
#   BANC banc_888_synapses_v3_enriched.parquet: presyn_x/y/z (point = "pre"), postsyn_x/y/z ("post"), X/Y/Z
#        ("row"), all 16 x 16 x 45 nm voxels -> nm here.
#   FAFB fafb_783_synapses.parquet: ONE point per row, x/y/z in nm, FlyWire frame (the frame of the DCV table). It is
#        the PRESYNAPTIC point (F3R_FAFB_POINT); f3r_read_synapses("fafb", point = "pre")
#        returns it, labelled point = "row".
#
# FUNCTIONS (all ids are character; uint64 never passes through double):
#   f3r_paths(dataset)                              -> named list of input paths for this machine
#   f3r_read_detections(dataset, ids, np = TRUE, source = c("auto", "pin", "local"))
#        -> data.frame(root, group_id, x, y, z [, xc, yc, zc, n_sec]) one row per 3D detection (group_id);
#           root and x/y/z from the is_rep_subpixel section (largest sub-pixel area), xc/yc/zc the area-weighted centroid
#           over the sections found under `ids`, is_np. np = FALSE keeps every detection, flagged (sensitivity only).
#   f3r_read_synapses(dataset, pre_ids, point = c("pre", "post", "row"), neuropil = NULL)
#        -> data.frame(pre, post, x, y, z, neuropil, point) one row per pre-post pair, nm, dataset frame.
#   synapse_dcv_load(syn, det, lambda_nm = 250, radius_nm = 200, k = 256, det_xyz = c("x", "y", "z"), count_nm = c(100, 200, 300, 1000))
#        -> syn with d_nn_nm, load_<lambda>, loaded_<radius>, n_within_<r>, n_band1, n_band2, band_truncated, n_own_dcv.
#           Each synapse is scored against the detections whose `root` equals its `pre` (own DCVs only). The k (256)
#           nearest enter the sums; `trunc_nm` (distance of the k-th) is returned, and band_truncated flags a synapse
#           whose 1 um count is a floor because more than k DCVs lie within 1 um.
#   f3r_calibrate_radius(d_nn_nm, rate)              -> the radius whose base rate (share of synapses with
#           d_nn <= radius) equals `rate` (a quantile). For percentile-matched binary calls across datasets.
#   f3r_pooled_fold(score, is_a, is_b)              -> mean(score[is_a]) / mean(score[is_b]), pooled over rows.
source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
suppressMessages({ library(dplyr); library(arrow) })
source("R/startup/cell_dcv_source.R")   # cell_dcv_export_files(), cell_dcv_rep_column()

F3R_LAMBDA_NM <- 250
F3R_RADIUS_NM <- 200
# Positional bands relative to the neuron's own presynaptic (T-bar) points (ASB, binding, 2026-11-08):
#   band 1 AT THE ACTIVE ZONE  d <= 200 nm      -> "a DCV loads this synapse"
#   band 2 PERISYNAPTIC        200 < d <= 1000 nm -> outside the active zone, a separate measure
#   band 3 EXTRASYNAPTIC       d > 1000 nm (figure 3's off-synapse pool; a property of DCVs, not of synapses)
F3R_AZ_NM <- 200; F3R_PERI_NM <- 1000
F3R_COUNT_NM <- c(100, 200, 300, 1000)   # 100 and 300: active-zone cut sensitivity
F3R_FLAGS_VINTAGE <- "cut033_20261105"
# What FAFB's single synapse point is (set from the synapse_load_coords.R result).
# Resolved 2026-11-08 (R/analysis/synapse_load_coords.R, R/analysis/synapse_load_audit.R): it is the PRESYNAPTIC point. In radius
# units it lies nearer the pre skeleton for 73-75% of synapses (BANC presyn 67%, postsyn 45%), and its distance to the own
# NP-DCVs and its spacing among one PN's presynapses match BANC presyn_xyz, not postsyn_xyz.
F3R_FAFB_POINT <- "pre"

f3r_paths <- function(dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset)
  d1 <- dcv_o2_root()
  cn <- dcv_connectomes_root()
  .first <- function(...) { f <- c(...); f[file.exists(f)][1] }
  if (dataset == "fafb") list(
    pin   = dcv_o2_path("pinned_exports_v2_20261027", CELL_DCV_EXPORT[["fafb"]]),
    flags = file.path(d1, "fig2_step1/flags/detection_np_flag_fig3final_fafbcellcore3.parquet"),
    local = "data/fafb/fafb_783_cell_dcv_v2_detections.parquet",
    syn   = .first("data/fafb/fafb_783_synapses.parquet", file.path(cn, "fafb/fafb_783_synapses.parquet")),
    meta  = .first("data/fafb/fafb_783_meta.feather", file.path(cn, "fafb/fafb_783_meta.feather")),
    meta_id = "fafb_783_id")
  else list(
    pin   = dcv_o2_path("pinned_exports_v2_20261027", CELL_DCV_EXPORT[["banc"]]),
    flags = file.path(d1, "fig2_step1/flags/detection_np_flag_fig3final_banccellcore3.parquet"),
    local = NA_character_,
    syn   = file.path(cn, "banc/banc_888/banc_888_synapses_v3_enriched.parquet"),
    meta  = "data/banc/banc_888_annotations_cache.feather",
    meta_id = "root_id")
}

f3r_read_detections <- function(dataset = c("fafb", "banc"), ids, np = TRUE, source = c("auto", "pin", "local")) {
  dataset <- match.arg(dataset); source <- match.arg(source); p <- f3r_paths(dataset)
  ids <- unique(as.character(ids))
  pin_files <- tryCatch(cell_dcv_export_files(p$pin), error = function(e) character(0))
  if (source == "auto") {
    source <- if (length(pin_files)) "pin" else "local"
    if (source == "local") warning("f3r_read_detections: sub-pixel export absent (", p$pin, ") -- FALLING BACK to the local table",
                                   call. = FALSE)
  }
  if (source == "local") {
    if (dataset == "banc") stop("BANC per-detection DCVs exist only on O2 (", p$pin, "); run there.")
    if (!np) stop("the local FAFB table is NP-only (10-21 carve-out); all-detection reads need the O2 pin")
    warning("f3r_read_detections: reading the LOCAL FAFB table ", p$local, " -- the 10-21 NP carve-out ",
            "(fafbcellcore3 kinds), NOT the figure-3 cut033 call. Numbers from it are a sensitivity, not the ",
            "canonical NP population; run on O2 for that.", call. = FALSE)
    d <- arrow::open_dataset(p$local) %>% dplyr::filter(root_783 %in% ids) %>%
      dplyr::transmute(root = root_783, group_id = as.character(group_id), x = as.numeric(x), y = as.numeric(y),
                       z = as.numeric(z)) %>% dplyr::collect()
    return(as.data.frame(d))
  }
  if (!length(pin_files)) stop("sub-pixel whole-cell export absent: ", p$pin)
  pin <- arrow::open_dataset(pin_files)
  rep_col <- cell_dcv_rep_column(names(pin), p$pin)
  if (is.na(rep_col)) stop(p$pin, " has no is_rep_subpixel column")
  # area is the sub-pixel area (8 nm px) in this export; is_rep_subpixel marks the section of largest sub-pixel area
  s <- pin %>% dplyr::mutate(root = as.character(root_id)) %>% dplyr::filter(root %in% ids) %>%
    dplyr::transmute(root, group_id = as.character(group_id), area = as.numeric(area), is_rep = !!rlang::sym(rep_col),
                     x = as.numeric(global_x_nm), y = as.numeric(global_y_nm), z = as.numeric(global_z_nm)) %>%
    dplyr::collect()
  s <- as.data.frame(s)
  big <- s[s$is_rep %in% TRUE, c("group_id", "root", "x", "y", "z")]; big <- big[!duplicated(big$group_id), ]
  w <- rowsum(cbind(s$area, s$area * s$x, s$area * s$y, s$area * s$z, 1), s$group_id)
  w <- w[match(big$group_id, rownames(w)), , drop = FALSE]
  d <- data.frame(big[, c("group_id", "x", "y", "z")], xc = w[, 2] / w[, 1], yc = w[, 3] / w[, 1], zc = w[, 4] / w[, 1],
                  n_sec = w[, 5])
  d$root <- big$root
  d <- d[!is.na(d$root) & d$root %in% ids, ]
  n_all <- nrow(d)
  fl <- arrow::open_dataset(p$flags) %>% dplyr::mutate(group_id = as.character(group_id)) %>%
    dplyr::filter(group_id %in% d$group_id) %>% dplyr::select(group_id, is_np) %>% dplyr::collect()
  d$is_np <- d$group_id %in% fl$group_id[fl$is_np %in% TRUE]     # absent from the flags = not NP
  message(sprintf("f3r_read_detections(%s): %d of %d detections NP (flags %s)", dataset, sum(d$is_np), n_all, F3R_FLAGS_VINTAGE))
  if (np) d <- d[d$is_np, , drop = FALSE]
  as.data.frame(d)
}

f3r_read_synapses <- function(dataset = c("fafb", "banc"), pre_ids, point = c("pre", "post", "row"), neuropil = NULL,
                              post_ids = NULL) {
  dataset <- match.arg(dataset); point <- match.arg(point); p <- f3r_paths(dataset)
  pre_ids <- unique(as.character(pre_ids))
  if (dataset == "fafb") {
    if (point == "post") stop("FAFB stores one point per row; ask for point = 'pre' or 'row' (same point)")
    q <- arrow::open_dataset(p$syn) %>% dplyr::filter(pre %in% pre_ids) %>%
      dplyr::transmute(pre, post, x = as.numeric(x), y = as.numeric(y), z = as.numeric(z), neuropil)
  } else {
    xyz <- switch(point, pre = c("presyn_x", "presyn_y", "presyn_z"), post = c("postsyn_x", "postsyn_y", "postsyn_z"),
                  row = c("X", "Y", "Z"))
    q <- arrow::open_dataset(p$syn) %>% dplyr::mutate(pre = as.character(pre_root_id), post = as.character(post_root_id)) %>%
      dplyr::filter(pre %in% pre_ids) %>%
      dplyr::transmute(pre, post, x = as.numeric(.data[[xyz[1]]]) * 16, y = as.numeric(.data[[xyz[2]]]) * 16,
                       z = as.numeric(.data[[xyz[3]]]) * 45, neuropil)
  }
  if (!is.null(neuropil)) q <- q %>% dplyr::filter(neuropil %in% !!neuropil)
  if (!is.null(post_ids)) q <- q %>% dplyr::filter(post %in% !!as.character(post_ids))
  s <- as.data.frame(dplyr::collect(q))
  s <- s[s$pre != s$post, , drop = FALSE]
  s$point <- if (dataset == "fafb") "row" else point
  s
}

synapse_dcv_load <- function(syn, det, lambda_nm = F3R_LAMBDA_NM, radius_nm = F3R_RADIUS_NM, k = 256L,
                                 det_xyz = c("x", "y", "z"), syn_xyz = c("x", "y", "z"), count_nm = F3R_COUNT_NM) {
  stopifnot(all(c("pre", syn_xyz) %in% names(syn)), all(c("root", det_xyz) %in% names(det)))
  n <- nrow(syn); d_nn <- rep(Inf, n); ld <- matrix(0, n, length(lambda_nm)); tr <- rep(NA_real_, n); nown <- integer(n)
  cn <- matrix(0L, n, length(count_nm))
  ix_by <- split(seq_len(n), as.character(syn$pre))
  det_by <- split(seq_len(nrow(det)), as.character(det$root))
  for (id in names(ix_by)) {
    i <- ix_by[[id]]; j <- det_by[[id]]
    if (is.null(j) || !length(j)) next
    D <- as.matrix(det[j, det_xyz]); Q <- as.matrix(syn[i, syn_xyz]); kk <- min(as.integer(k), nrow(D))
    nn <- nabor::knn(D, Q, k = kk)
    d_nn[i] <- nn$nn.dists[, 1]; tr[i] <- nn$nn.dists[, kk]; nown[i] <- nrow(D)
    for (l in seq_along(lambda_nm)) ld[i, l] <- rowSums(exp(-nn$nn.dists / lambda_nm[l]))
    for (r in seq_along(count_nm)) cn[i, r] <- rowSums(nn$nn.dists <= count_nm[r])
  }
  syn$d_nn_nm <- d_nn; syn$n_own_dcv <- nown; syn$trunc_nm <- tr
  for (r in seq_along(count_nm)) syn[[paste0("n_within_", count_nm[r])]] <- cn[, r]
  # positional bands (ASB 2026-11-08): 1 active zone <= F3R_AZ_NM; 2 perisynaptic (F3R_AZ_NM, F3R_PERI_NM]
  if (all(c(F3R_AZ_NM, F3R_PERI_NM) %in% count_nm)) {
    syn$n_band1 <- syn[[paste0("n_within_", F3R_AZ_NM)]]
    syn$n_band2 <- syn[[paste0("n_within_", F3R_PERI_NM)]] - syn$n_band1
    syn$band_truncated <- is.finite(tr) & tr <= F3R_PERI_NM & nown > k   # k-th neighbour inside 1 um: count is a floor
  }
  for (l in seq_along(lambda_nm)) syn[[paste0("load_", lambda_nm[l])]] <- ld[, l]
  for (r in radius_nm) syn[[paste0("loaded_", r)]] <- d_nn <= r
  syn
}

f3r_calibrate_radius <- function(d_nn_nm, rate) as.numeric(stats::quantile(d_nn_nm[is.finite(d_nn_nm)], rate, names = FALSE))

f3r_pooled_fold <- function(score, is_a, is_b) mean(score[is_a]) / mean(score[is_b])

#' T-bar sites from pre-post rows. Both datasets store one presynaptic point PER PRE-POST PAIR, and the pair points of
#' one polyadic T-bar are not identical (nearest other pair point of the same PN in the AL: median 86 nm FAFB, 93 nm
#' BANC presyn; data/derived/synapse_load/synapse_load_tbar_spacing.csv). A site is a complete-linkage cluster of one neuron's
#' presynaptic points with every pair of members within `cut_nm` (default 200 nm, the active-zone band).
#' Returns syn with tbar_id ("<pre>:<k>"), tbar_n_rows (pre-post pairs at the site) and tbar_n_partners (distinct post
#' neurons at the site: the polyady), so per-site analyses do not count one T-bar once per partner.
al_tbar_sites <- function(syn, cut_nm = F3R_AZ_NM, syn_xyz = c("x", "y", "z"), max_block = 6000L) {
  id <- character(nrow(syn))
  for (ix in split(seq_len(nrow(syn)), as.character(syn$pre))) {
    X <- as.matrix(syn[ix, syn_xyz]); n <- nrow(X)
    if (n == 1) { id[ix] <- paste0(syn$pre[ix], ":1"); next }
    nn <- nabor::knn(X, X, k = min(32L, n), radius = cut_nm)        # single-linkage components at cut_nm
    e <- cbind(rep(seq_len(n), ncol(nn$nn.idx)), as.vector(nn$nn.idx)); e <- e[e[, 2] > 0, , drop = FALSE]
    comp <- igraph::components(igraph::graph_from_edgelist(e, directed = FALSE) |> igraph::add_vertices(0))$membership
    if (length(comp) < n) comp <- c(comp, max(comp) + seq_len(n - length(comp)))
    lab <- integer(n); nxt <- 0L
    for (cc in split(seq_len(n), comp)) {
      if (length(cc) == 1) { nxt <- nxt + 1L; lab[cc] <- nxt; next }
      blocks <- if (length(cc) > max_block) split(cc, stats::kmeans(X[cc, ], ceiling(length(cc) / max_block))$cluster) else list(cc)
      for (b in blocks) {
        k <- stats::cutree(stats::hclust(stats::dist(X[b, , drop = FALSE]), "complete"), h = cut_nm)
        lab[b] <- nxt + k; nxt <- nxt + max(k)
      }
    }
    id[ix] <- paste0(syn$pre[ix], ":", lab)
  }
  syn$tbar_id <- id
  syn$tbar_n_rows <- as.vector(table(id)[id])
  syn$tbar_n_partners <- as.vector(tapply(syn$post, id, function(v) length(unique(v)))[id])
  syn
}
