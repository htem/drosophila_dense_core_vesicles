#!/usr/bin/env Rscript
########################################################################
#### synapse_load_coords.R -- which point does a synapse row store?     ####
########################################################################
# Figure 3 synapse-load audit. Question: is x,y,z of
# data/fafb/fafb_783_synapses.parquet the PRESYNAPTIC (T-bar) point or the POSTSYNAPTIC point? The docs
# say "prepost 0 = pre", every row has prepost 0, but each pre-post pair carries its own point.
# The answer decides where "a DCV loads this synapse" is measured from.
#
# Two independent tests, each run on BANC as the CALIBRATION (BANC rows carry presyn_xyz AND postsyn_xyz):
#   A. SKELETON. For a sample of synapses whose pre and post neurons both have a skeleton, the distance from
#      the point to the nearest point of each skeleton (edges densified to <= 50 nm, radius interpolated),
#      and that distance over the local SWC radius. A point inside a neuron sits at d/r <= ~1 of its skeleton.
#      A T-bar point should sit nearer (in radius units) the PRE skeleton, a PSD point nearer the POST one.
#   B. POLYADY. A fly T-bar has several postsynaptic partners. If a row stores the T-bar point, rows of one
#      pre neuron that share a T-bar share (or nearly share) a point; if it stores the PSD point, partners of
#      one T-bar are spread around it. Per row: distance to the nearest OTHER row of the same pre neuron
#      (with a different post neuron).
#
#   Rscript R/analysis/synapse_load_coords.R --dataset fafb [--swc-dir data/fafb/swc_cache] [--out data/derived]
#   (on O2)  Rscript R/analysis/synapse_load_coords.R --dataset banc --swc-dir <connectomes>/banc/banc_888/banc_banc_space_split_swc
#            Rscript R/analysis/synapse_load_coords.R --dataset fafb --swc-dir <connectomes>/fafb/fafb_fafb_space_swc
# Writes <out>/synapse_load_coords_<dataset>_<swctag>_synapses.csv.gz (one row per sampled synapse x point kind)
#        <out>/synapse_load_coords_<dataset>_<swctag>_summary.csv
# Reads only; ids are text throughout.
source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
suppressMessages({ library(dplyr); library(arrow) })

args <- commandArgs(trailingOnly = TRUE)
.arg <- function(k, d = NULL) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
DS      <- .arg("dataset", "fafb")
SWC_DIR <- .arg("swc-dir", if (DS == "fafb") "data/fafb/swc_cache" else NA)
OUT     <- .arg("out", "data/derived")
N_PER_CLASS <- as.integer(.arg("n-per-class", "25"))   # pre neurons sampled per super_class
PER_PRE     <- as.integer(.arg("per-pre", "25"))       # synapses sampled per pre neuron (post must have a skeleton)
STEP_NM     <- 50
SEED        <- 20261108L
SWC_TAG <- basename(normalizePath(SWC_DIR, mustWork = TRUE))
set.seed(SEED)
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

CN <- dcv_connectomes_root()
CFG <- list(
  fafb = list(syn = if (file.exists("data/fafb/fafb_783_synapses.parquet")) "data/fafb/fafb_783_synapses.parquet" else file.path(CN, "fafb/fafb_783_synapses.parquet"),
              meta = if (file.exists("data/fafb/fafb_783_meta.feather")) "data/fafb/fafb_783_meta.feather" else file.path(CN, "fafb/fafb_783_meta.feather"), id = "fafb_783_id", pre = "pre", post = "post",
              pts = list(row = c("x", "y", "z")), vox = list(row = c(1, 1, 1))),
  banc = list(syn = file.path(CN, "banc/banc_888/banc_888_synapses_v3_enriched.parquet"),
              meta = "data/banc/banc_888_annotations_cache.feather", id = "root_id", pre = "pre_root_id", post = "post_root_id",
              # presyn/postsyn are 16 x 16 x 45 nm voxels (O2 script banc_cell_compartments.py:90); X,Y,Z checked below
              pts = list(pre = c("presyn_x", "presyn_y", "presyn_z"), post = c("postsyn_x", "postsyn_y", "postsyn_z"),
                         row = c("X", "Y", "Z")),
              vox = list(pre = c(16, 16, 45), post = c(16, 16, 45), row = c(16, 16, 45))))
cfg <- CFG[[DS]]

# ---- SWC: read, densify ----------------------------------------------------------------------------------
swc_file <- function(id) {
  f <- file.path(SWC_DIR, paste0(id, c(".swc", "_split.swc")))
  f[file.exists(f)][1]
}
read_swc <- function(f) {
  source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
  swc_prune_table(utils::read.table(f, comment.char = "#", col.names = c("n", "lab", "x", "y", "z", "r", "p")), cols = c("n", "x", "y", "z", "p"))
}
#' Densify SWC edges to <= step nm; returns xyz matrix and interpolated radius and label (child's).
densify_swc <- function(s, step = STEP_NM) {
  i <- which(s$p > 0); j <- match(s$p[i], s$n); ok <- !is.na(j); i <- i[ok]; j <- j[ok]
  A <- as.matrix(s[i, c("x", "y", "z")]); B <- as.matrix(s[j, c("x", "y", "z")])
  L <- sqrt(rowSums((B - A)^2)); k <- pmax(1L, as.integer(ceiling(L / step)))
  e <- rep(seq_along(i), k); t <- (sequence(k) - 1) / k[e]
  xyz <- A[e, , drop = FALSE] + t * (B[e, , drop = FALSE] - A[e, , drop = FALSE])
  r <- s$r[i][e] + t * (s$r[j][e] - s$r[i][e])
  roots <- which(s$p <= 0)
  list(xyz = rbind(xyz, as.matrix(s[roots, c("x", "y", "z")])), r = c(r, s$r[roots]), lab = c(s$lab[i][e], s$lab[roots]))
}

# ---- sample pre neurons --------------------------------------------------------------------------------------
meta <- arrow::read_feather(cfg$meta, as_data_frame = FALSE) %>%
  dplyr::transmute(id = as.character(.data[[cfg$id]]), super_class, cell_class, cell_type) %>% dplyr::collect() %>%
  dplyr::distinct(id, .keep_all = TRUE) %>% dplyr::filter(!is.na(super_class), !is.na(id))
if (DS == "fafb" && SWC_TAG == "swc_cache") {
  have <- sub("\\.swc$", "", list.files(SWC_DIR, pattern = "\\.swc$"))
  meta$has_swc <- meta$id %in% have
} else meta$has_swc <- NA
cand <- meta %>% dplyr::filter(is.na(has_swc) | has_swc) %>% dplyr::group_by(super_class) %>%
  dplyr::slice_sample(n = 4 * N_PER_CLASS) %>% dplyr::ungroup()
message(DS, ": ", nrow(cand), " candidate pre neurons over ", dplyr::n_distinct(cand$super_class), " super classes")

# ---- synapses of the candidates ------------------------------------------------------------------------------
cols <- unique(c(cfg$pre, cfg$post, unname(unlist(cfg$pts))))
syn <- arrow::open_dataset(cfg$syn) %>%
  dplyr::mutate(pre_id = as.character(.data[[cfg$pre]]), post_id = as.character(.data[[cfg$post]])) %>%
  dplyr::filter(pre_id %in% cand$id) %>% dplyr::select(dplyr::all_of(c("pre_id", "post_id", unname(unlist(cfg$pts))))) %>%
  dplyr::collect()
for (k in names(cfg$pts)) for (a in 1:3) syn[[cfg$pts[[k]][a]]] <- as.numeric(syn[[cfg$pts[[k]][a]]]) * cfg$vox[[k]][a]
syn <- syn %>% dplyr::filter(pre_id != post_id)
message(nrow(syn), " synapse rows of ", dplyr::n_distinct(syn$pre_id), " candidates")

# ---- test B: polyady (every row of every candidate with >= 20 rows) ---------------------------------------------
poly <- dplyr::bind_rows(lapply(split(syn, syn$pre_id), function(s) {
  if (nrow(s) < 20) return(NULL)
  dplyr::bind_rows(lapply(names(cfg$pts), function(k) {
    X <- as.matrix(s[, cfg$pts[[k]]]); nn <- nabor::knn(X, X, k = min(6, nrow(s)))
    # nearest other row with a different post neuron
    d <- vapply(seq_len(nrow(s)), function(q) {
      o <- nn$nn.idx[q, -1]; o <- o[s$post_id[o] != s$post_id[q]]
      if (length(o)) sqrt(sum((X[o[1], ] - X[q, ])^2)) else NA_real_ }, 0)
    data.frame(pre_id = s$pre_id[1], point = k, nn_other_post_nm = d)
  }))
}))

# ---- test A: skeleton --------------------------------------------------------------------------------------------
pre_ids <- cand %>% dplyr::filter(id %in% unique(syn$pre_id)) %>% dplyr::group_by(super_class) %>%
  dplyr::slice_head(n = N_PER_CLASS) %>% dplyr::pull(id)
samp <- syn %>% dplyr::filter(pre_id %in% pre_ids)
if (!all(is.na(meta$has_swc))) samp <- samp %>% dplyr::filter(post_id %in% meta$id[meta$has_swc])
samp <- samp %>% dplyr::group_by(pre_id) %>% dplyr::slice_sample(n = PER_PRE) %>% dplyr::ungroup()
need <- unique(c(samp$pre_id, samp$post_id))
message("skeleton test: ", nrow(samp), " synapses, ", length(need), " skeletons to read from ", SWC_DIR)
sk <- list(); t0 <- Sys.time()
for (id in need) { f <- swc_file(id); if (!is.na(f)) sk[[id]] <- tryCatch(densify_swc(read_swc(f)), error = function(e) NULL) }
message(length(sk), " skeletons read in ", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), " s")
samp <- samp %>% dplyr::filter(pre_id %in% names(sk), post_id %in% names(sk))
.near <- function(id, X) { s <- sk[[id]]; nn <- nabor::knn(s$xyz, X, k = 1)
  data.frame(d = nn$nn.dists[, 1], r = s$r[nn$nn.idx[, 1]], lab = s$lab[nn$nn.idx[, 1]]) }
skel <- dplyr::bind_rows(lapply(names(cfg$pts), function(k) {
  dplyr::bind_rows(lapply(split(seq_len(nrow(samp)), samp$pre_id), function(ix) {
    X <- as.matrix(samp[ix, cfg$pts[[k]]])
    a <- .near(samp$pre_id[ix[1]], X)
    b <- dplyr::bind_rows(lapply(seq_along(ix), function(q) .near(samp$post_id[ix[q]], X[q, , drop = FALSE])))
    data.frame(pre_id = samp$pre_id[ix], post_id = samp$post_id[ix], point = k,
               d_pre = a$d, r_pre = a$r, lab_pre = a$lab, d_post = b$d, r_post = b$r, lab_post = b$lab)
  }))
})) %>% dplyr::left_join(meta %>% dplyr::select(pre_id = id, super_class), by = "pre_id") %>%
  dplyr::mutate(dataset = DS, swc = SWC_TAG,
                q_pre = d_pre / pmax(r_pre, 1), q_post = d_post / pmax(r_post, 1),
                nearer = ifelse(q_pre < q_post, "pre", "post"))
if (DS == "banc") {   # BANC also: the pre-post vector itself, and where X,Y,Z sits on it
  v <- samp %>% dplyr::mutate(
    prepost_nm = sqrt((presyn_x - postsyn_x)^2 + (presyn_y - postsyn_y)^2 + (presyn_z - postsyn_z)^2),
    row_to_pre_nm = sqrt((X - presyn_x)^2 + (Y - presyn_y)^2 + (Z - presyn_z)^2),
    row_to_post_nm = sqrt((X - postsyn_x)^2 + (Y - postsyn_y)^2 + (Z - postsyn_z)^2))
  message(sprintf("BANC pre-post distance median %.0f nm (IQR %.0f-%.0f); X,Y,Z to pre %.0f, to post %.0f nm (medians)",
                  median(v$prepost_nm), quantile(v$prepost_nm, .25), quantile(v$prepost_nm, .75),
                  median(v$row_to_pre_nm), median(v$row_to_post_nm)))
}
readr::write_csv(skel, file.path(OUT, sprintf("synapse_load_coords_%s_%s_synapses.csv.gz", DS, SWC_TAG)))

sm <- skel %>% dplyr::group_by(dataset, swc, point) %>% dplyr::summarise(
  n_syn = dplyr::n(), n_pre_neurons = dplyr::n_distinct(pre_id), n_super_class = dplyr::n_distinct(super_class),
  med_d_pre_nm = median(d_pre), med_d_post_nm = median(d_post),
  med_q_pre = median(q_pre), med_q_post = median(q_post),
  inside_pre = mean(q_pre <= 1), inside_post = mean(q_post <= 1),
  share_nearer_pre = mean(nearer == "pre"),
  types_pre_nearer_majority = NA_real_, .groups = "drop")
bycls <- skel %>% dplyr::group_by(point, super_class) %>% dplyr::summarise(s = mean(nearer == "pre"), n = dplyr::n(), .groups = "drop") %>%
  dplyr::filter(n >= 20) %>% dplyr::group_by(point) %>% dplyr::summarise(f = mean(s > 0.5), .groups = "drop")
sm$types_pre_nearer_majority <- bycls$f[match(sm$point, bycls$point)]
pm <- poly %>% dplyr::group_by(point) %>% dplyr::summarise(
  poly_n_rows = dplyr::n(), poly_n_pre = dplyr::n_distinct(pre_id),
  poly_med_nn_other_post_nm = median(nn_other_post_nm, na.rm = TRUE),
  poly_share_lt_10nm = mean(nn_other_post_nm < 10, na.rm = TRUE), poly_share_lt_50nm = mean(nn_other_post_nm < 50, na.rm = TRUE),
  poly_share_identical = mean(nn_other_post_nm == 0, na.rm = TRUE), .groups = "drop")
sm <- sm %>% dplyr::left_join(pm, by = "point")
readr::write_csv(sm, file.path(OUT, sprintf("synapse_load_coords_%s_%s_summary.csv", DS, SWC_TAG)))
print(as.data.frame(sm))
