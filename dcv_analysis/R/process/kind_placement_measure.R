########################################################################
#### kind_placement_measure.R -- does DCV APPEARANCE change where a      ####
#### neuron places its NP-DCVs?                                      ####
########################################################################
# ONE CODE PATH, `dataset` a parameter. Geometry copied UNCHANGED from R/process/presyn_pools_measure.R (0.5 um pieces;
# soma excluded within 5 um geodesic / 10 um Euclidean of the SWC root; eligible cable > 1 um from every own presynapse;
# DCVs take their nearest kept piece, off-synapse DCVs their nearest eligible piece; within-neuron SWC-radius deciles),
# so ER here is presyn_pools_enhancement.R's calibre-matched Mantel-Haenszel ratio, computed per appearance half.
#
# APPEARANCE (per detection = its largest 2D section): size = log(equivalent diameter nm) (8 nm-equivalent px x 8);
#   dark = -mean_intensity; con = contrast_mean (ring minus interior); ecc = eccentricity (LOW RELIABILITY, declared).
# LOCAL-VOLUME (IMAGING) TERM: per DCV, the mean of each variable over OTHER neurons' NP-DCVs (every NP-DCV of the dataset)
#   in the same 6 um cube (used when >= 20 others) and the same 2 um cube (>= 5 others). *_res = value - 6 um term.
#
# STAGES (O2; source run_final_20261107/wt/o2/r_env.sh; env F3R_WORK, F3R_COHORT as presyn_pools_measure.R)
#   vox <ds>      stream the NP table once: cube sums (all NP-DCVs) and the cohort's DCVs with appearance and local
#                 terms -> $F3R_WORK/<ds>_kdet.parquet; presynapse rows -> <ds>_pre.parquet (as presyn_pools_measure prep)
#   measure <ds> <task> <ntask>  -> <ds>_q1_<task>.csv (neuron x compartment x variable: ER per half, band contrast,
#                 active-zone occupancy vs Poisson), <ds>_q2_<task>.csv (neuron: Moran's I vs stratified null, r_env,
#                 two-kind mixture call, co-location / band tests vs stratified null, imaging d_env),
#                 <ds>_tk_<task>.csv.gz (per-DCV rows of two-kind neurons, for exemplars)
#   merge <ds>    -> kind_placement_q1_<ds>.csv.gz, kind_placement_q2_<ds>.csv.gz, kind_placement_twokind_dcv_<ds>.csv.gz, status
#   pairs <ds>    (amendment A2) matched-distance own vs other-neuron neighbour similarity -> kind_placement_pairs_<ds>.csv.gz
#   ring (amendment A1) = -ring_mean_intensity, the DCV's surround annulus; size_radj = size with ring regressed out
# INPUTS  FAFB  np_dcv_table("fafb"): NP-only table of the triage NP-DCV call (settings/np_dcv_source.csv), one row per
#               detection (np_dcv_check_table)
#         BANC  np_dcv_table("banc"), is_rep_subpixel rows (one per detection; is_rep with a warning for a table cut from
#               the plain export)
#   PARTIAL NP SOURCE (triage_t1): cohort neurons (own DCVs) are restricted to neurons whose every DCV is called (warned).
#         The 6 / 2 um local terms average appearance over OTHER neurons' NP-DCVs in the table, which for neurons outside
#         tier 1 are the NP calls of their capped sample (<= 256 DCVs): a mean of appearance, so an unbiased sample of
#         the local volume, but on fewer DCVs (cubes reach MIN6 / MIN2 less often). Re-run on the full source.
#         FAFB ring: the sub-pixel whole-cell export (pinned_exports_v2_20261027/fafb_783_cell_dcv_reannot_v2_subpixel)
#         synapses / SWC as presyn_pools_measure.R
#   Rscript R/process/kind_placement_measure.R vox fafb ; ... measure fafb 0 24 ; ... merge fafb

source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1] else ""
suppressPackageStartupMessages({ library(data.table); library(arrow); library(nabor); library(igraph); library(mclust) })
source("R/startup/cell_dcv_source.R")   # cell_dcv_export_files(), cell_dcv_rep_column(): sub-pixel exports only

D1   <- dcv_o2_root()
RF   <- dcv_o2_path("fig3_np_rebuild", "run_final_20261107")   # wt/ only (synapses, SWC cache): not NP-dependent
WORK <- Sys.getenv("F3R_WORK", "f3r_work")
COHORT <- Sys.getenv("F3R_COHORT", "data/derived/presynapse/presyn_pools_cohort.csv")
CFG <- list(
  fafb = list(det = np_dcv_table("fafb"),
              syn = file.path(RF, "wt", "data", "fafb", "fafb_783_synapses.parquet"),
              swc = Sys.getenv("F3R_FAFB_SWC", file.path(RF, "wt", "data", "fafb", "swc_cache")), swc_name = "%s.swc"),
  banc = list(det = np_dcv_table("banc"),
              syn = dcv_connectome_path("banc/banc_888/banc_888_synapses_v3_enriched.parquet"),
              swc = dcv_connectome_path("banc/banc_888/banc_banc_space_split_swc"),
              swc_name = "%s_split.swc"))
PIECE_UM <- 0.5; PERI_UM <- 5; SOMA_EUC_UM <- 10; EXTRA_NM <- 1000; AZ_NM <- 200
COMPS <- list(pnl = c(4L, 7L), axon = 2L, dendrite = 3L, arbour = c(2L, 3L, 4L, 7L))
BANC_SYN_VOX <- c(16, 16, 45)
CUBE6 <- 6000; CUBE2 <- 2000; MIN6 <- 20L; MIN2 <- 5L
VARS <- c("size", "dark", "con", "ecc", "ring")
N_PERM_Q2 <- 500L; N_PERM_MORAN <- 100L; K_NN <- 8L; MAX_MORAN <- 20000L; MIN_TK <- 300L; MAX_FIT <- 5000L
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
cohort_ids <- function(ds) { co <- fread(COHORT, colClasses = c(id = "character")); co[dataset == ds]$id }
ckey <- function(x, y, z, s) floor(x / s) + floor(y / s) * 1e4 + floor(z / s) * 1e8

# ------------------------------------------------------------------------------------------------------------ vox
if (stage == "vox") {
  ds <- args[2]; cf <- CFG[[ds]]; ids <- cohort_ids(ds)
  np_dcv_check_table(ds, cf$det)
  cr <- np_dcv_complete_roots(ds)
  if (!is.null(cr)) {
    warning(sprintf("vox %s: NP-DCV source %s is partial: %d of %d cohort neurons DROPPED (sampled call only); local terms ",
                    ds, np_dcv_source(), sum(!ids %in% cr), length(ids)),
            "use other neurons' capped-sample NP-DCVs outside tier 1 (header)", call. = FALSE, immediate. = TRUE)
    ids <- ids[ids %in% cr]
  }
  pf <- arrow::ParquetFileReader$create(cf$det); nm <- names(pf$GetSchema())
  # ring (surround) intensity: BANC carries it in the NP table; FAFB's final NP table does not, so it is joined from the
  # sub-pixel whole-cell export by group_id (is_rep_subpixel row = the detection's largest sub-pixel section, the section
  # an NP table cut from the sub-pixel export describes). ring_mean_intensity is not a shape value, so
  # it is the same column as in the plain export.
  RING <- NULL
  if (ds == "fafb") {
    RL <- list()
    for (f in cell_dcv_export_files(dcv_o2_path("pinned_exports_v2_20261027", CELL_DCV_EXPORT[["fafb"]]))) {
      pp <- arrow::ParquetFileReader$create(f)
      pn <- names(pp$GetSchema()); pc_ <- c("group_id", "root_id", CELL_DCV_REP, "ring_mean_intensity")
      pix <- match(pc_, pn) - 1L; stopifnot(!anyNA(pix))
      for (i in seq_len(pp$num_row_groups) - 1L) {
        t <- pp$ReadRowGroup(i, column_indices = pix)
        t$root_id <- t$root_id$cast(arrow::utf8()); t$group_id <- t$group_id$cast(arrow::int64())
        d <- as.data.table(as.data.frame(t))
        RL[[length(RL) + 1L]] <- d[get(CELL_DCV_REP) == TRUE, .(group_id, ring = -ring_mean_intensity)]
      }
    }
    RING <- rbindlist(RL); rm(RL); setkey(RING, group_id)
    message(sprintf("vox fafb: ring intensity for %s detections (is_rep_subpixel rows) from the sub-pixel export",
                    format(nrow(RING), big.mark = ",")))
  }
  # BANC: one row per detection by the NP table's is_rep_subpixel (is_rep, with a warning, for a table cut from the
  # plain export -- whose equivalent_diameter_area / eccentricity are then the 16 nm values, not the sub-pixel ones)
  rep_col <- if (ds == "banc") cell_dcv_rep_column(nm, cf$det) else NA_character_
  cols <- if (ds == "fafb") c("group_id", "root_783", "x", "y", "z", "equiv_diam_px8", "mean_intensity", "contrast_mean", "eccentricity") else
    c("group_id", "root_id", rep_col, "global_x_nm", "global_y_nm", "global_z_nm", "equivalent_diameter_area", "mean_intensity",
      "contrast_mean", "eccentricity", "ring_mean_intensity")
  idx <- match(cols, nm) - 1L; stopifnot(!anyNA(idx))
  A6 <- list(); A2 <- list(); OWN <- list(); n_rows <- 0
  agg6 <- function(L) rbindlist(L)[, lapply(.SD, sum), by = k6]
  agg2 <- function(L) rbindlist(L)[, lapply(.SD, sum), by = k2]
  for (i in seq_len(pf$num_row_groups) - 1L) {
    t <- pf$ReadRowGroup(i, column_indices = idx)
    t[[cols[2]]] <- t[[cols[2]]]$cast(arrow::utf8()); t$group_id <- t$group_id$cast(arrow::int64())
    d <- as.data.table(as.data.frame(t))
    if (ds == "fafb") {
      setnames(d, cols, c("group_id", "root", "x", "y", "z", "diam", "mi", "con", "ecc"))
    } else {
      d <- d[get(rep_col) == TRUE][, (rep_col) := NULL]
      setnames(d, setdiff(cols, rep_col), c("group_id", "root", "x", "y", "z", "diam", "mi", "con", "ecc", "ring"))
      d[, ring := -as.numeric(ring)]
    }
    d[, `:=`(x = as.numeric(x), y = as.numeric(y), z = as.numeric(z), size = log(as.numeric(diam) * 8),
             dark = -as.numeric(mi), con = as.numeric(con), ecc = as.numeric(ecc))][, c("diam", "mi") := NULL]
    d <- d[is.finite(size) & is.finite(dark) & is.finite(con) & is.finite(ecc)]
    n_rows <- n_rows + nrow(d)
    d[, `:=`(k6 = ckey(x, y, z, CUBE6), k2 = ckey(x, y, z, CUBE2))]
    if (ds == "fafb") d <- RING[d, on = "group_id"]   # adds ring (NA where the pin has no is_rep row)
    A6[[length(A6) + 1L]] <- d[, .(n = .N, s_size = sum(size), s_dark = sum(dark), s_con = sum(con), s_ecc = sum(ecc),
                                    nr = sum(!is.na(ring)), s_ring = sum(ring, na.rm = TRUE)), by = k6]
    A2[[length(A2) + 1L]] <- d[, .(n = .N, s_size = sum(size), s_dark = sum(dark)), by = k2]
    OWN[[length(OWN) + 1L]] <- d[root %chin% ids]
    if (length(A6) >= 40) { A6 <- list(agg6(A6)); A2 <- list(agg2(A2)) }
    if ((i + 1L) %% 50 == 0) message(sprintf("  vox %s: row group %d / %d", ds, i + 1L, pf$num_row_groups))
  }
  A6 <- agg6(A6); A2 <- agg2(A2); det <- rbindlist(OWN); rm(OWN, RING); gc()
  message(sprintf("vox %s: ring present for %.2f%% of cohort DCVs", ds, 100 * mean(!is.na(det$ring))))
  o6 <- det[, .(on6 = .N, o_size6 = sum(size), o_dark6 = sum(dark), o_con6 = sum(con), o_ecc6 = sum(ecc),
                 onr6 = sum(!is.na(ring)), o_ring6 = sum(ring, na.rm = TRUE)), by = .(root, k6)]
  o2 <- det[, .(on2 = .N, o_size2 = sum(size), o_dark2 = sum(dark)), by = .(root, k2)]
  det <- merge(det, o6, by = c("root", "k6")); det <- merge(det, A6, by = "k6")
  det[, n6o := n - on6]
  for (v in setdiff(VARS, "ring")) det[, (paste0("loc6_", v)) := fifelse(n6o >= MIN6, (get(paste0("s_", v)) - get(paste0("o_", v, "6"))) / n6o, NA_real_)]
  det[, loc6_ring := fifelse(nr - onr6 >= MIN6, (s_ring - o_ring6) / (nr - onr6), NA_real_)]
  det[, c("n", "s_size", "s_dark", "s_con", "s_ecc", "on6", "o_size6", "o_dark6", "o_con6", "o_ecc6", "nr", "s_ring", "onr6", "o_ring6") := NULL]
  det <- merge(det, o2, by = c("root", "k2")); det <- merge(det, A2, by = "k2")
  det[, n2o := n - on2]
  for (v in c("size", "dark")) det[, (paste0("loc2_", v)) := fifelse(n2o >= MIN2, (get(paste0("s_", v)) - get(paste0("o_", v, "2"))) / n2o, NA_real_)]
  det[, c("n", "s_size", "s_dark", "on2", "o_size2", "o_dark2", "k2", "k6") := NULL]
  setkey(det, root)
  arrow::write_parquet(det, file.path(WORK, sprintf("%s_kdet.parquet", ds)))
  message(sprintf("vox %s: %s NP-DCVs streamed; cohort %s DCVs on %d neurons; 6 um term present %.1f%%, 2 um %.1f%%; %d 6-um cubes",
                  ds, format(n_rows, big.mark = ","), format(nrow(det), big.mark = ","), uniqueN(det$root),
                  100 * mean(!is.na(det$loc6_size)), 100 * mean(!is.na(det$loc2_size)), nrow(A6)))
  # presynapses, exactly as presyn_pools_measure.R prep
  stream_ids <- function(path, cols, id_col) {
    pf <- arrow::ParquetFileReader$create(path); nm <- names(pf$GetSchema()); ix <- match(cols, nm) - 1L
    out <- vector("list", pf$num_row_groups)
    for (i in seq_len(pf$num_row_groups) - 1L) {
      t <- pf$ReadRowGroup(i, column_indices = ix); t[[id_col]] <- t[[id_col]]$cast(arrow::utf8())
      d <- as.data.table(as.data.frame(t)); out[[i + 1L]] <- d[get(id_col) %chin% ids]
    }
    rbindlist(out)
  }
  if (ds == "fafb") {
    pre <- stream_ids(cf$syn, c("pre", "x", "y", "z"), "pre"); setnames(pre, "pre", "root")
  } else {
    pre <- stream_ids(cf$syn, c("pre_root_id", "presyn_x", "presyn_y", "presyn_z"), "pre_root_id")
    pre <- pre[, .(root = pre_root_id, x = presyn_x * BANC_SYN_VOX[1], y = presyn_y * BANC_SYN_VOX[2], z = presyn_z * BANC_SYN_VOX[3])]
  }
  pre[, `:=`(x = as.numeric(x), y = as.numeric(y), z = as.numeric(z))]; setkey(pre, root)
  arrow::write_parquet(pre, file.path(WORK, sprintf("%s_pre.parquet", ds)))
  message(sprintf("vox %s: %s presynapse rows on %d neurons", ds, format(nrow(pre), big.mark = ","), uniqueN(pre$root)))
  quit(save = "no")
}

# -------------------------------------------------------------------------------------------- geometry (pools copy)
read_swc <- function(path) {
  l <- readLines(path, warn = FALSE); l <- l[!grepl("^\\s*#", l) & nzchar(trimws(l))]
  w <- fread(text = l, header = FALSE); w <- w[, 1:7]; setnames(w, c("node", "lab", "x", "y", "z", "r", "par")); w <- swc_prune_table(w)
  pi <- match(w$par, w$node); root <- which(is.na(pi)); if (length(root) != 1) stop(length(root), " roots")
  list(lab = as.integer(w$lab), xyz = as.matrix(w[, .(x, y, z)]), rad = as.numeric(w$r), pi = pi, root = root)
}
pieces_of <- function(S) {
  ch <- which(!is.na(S$pi)); a <- S$xyz[ch, , drop = FALSE]; b <- S$xyz[S$pi[ch], , drop = FALSE]
  L <- sqrt(rowSums((a - b)^2)) / 1000
  g <- igraph::graph_from_edgelist(cbind(ch, S$pi[ch]), directed = FALSE)
  g <- igraph::add_vertices(g, max(0, nrow(S$xyz) - igraph::vcount(g)))
  geo <- as.numeric(igraph::distances(g, v = S$root, weights = pmax(L, 1e-9)))
  k <- pmax(1L, as.integer(ceiling(L / PIECE_UM))); e <- rep(seq_along(ch), k)
  j <- seq_along(e) - rep(cumsum(k) - k, k); t <- (j - 0.5) / k[e]
  P <- a[e, , drop = FALSE] + (b[e, , drop = FALSE] - a[e, , drop = FALSE]) * t
  r <- S$rad[ch][e] + (S$rad[S$pi[ch]][e] - S$rad[ch][e]) * t
  list(xyz = P, r = pmax(r, 10), len = L[e] / k[e], geo = geo[ch][e] + (geo[S$pi[ch]][e] - geo[ch][e]) * t,
       lab = S$lab[ch][e], node_geo = geo)
}
nn1 <- function(data, query) {
  if (!nrow(query)) return(list(idx = integer(0), d = numeric(0)))
  r <- nabor::knn(data, query, k = 1); list(idx = as.integer(r$nn.idx[, 1]), d = as.numeric(r$nn.dists[, 1]))
}
dec_of <- function(v, n = 10L) {
  brk <- unique(stats::quantile(v, probs = seq(0, 1, length.out = n + 1L), names = FALSE, na.rm = TRUE))
  if (length(brk) < 2) return(rep(1L, length(v)))
  findInterval(v, brk, rightmost.closed = TRUE, all.inside = TRUE)
}
er_mh <- function(nb, n3, ln, le) { L <- ln + le; k <- L > 0
  num <- sum(nb[k] * le[k] / L[k]); den <- sum(n3[k] * ln[k] / L[k]); if (den > 0) num / den else NA_real_ }
# stratified shuffle: returns a function giving a source index per position, labels permuted within strata g
shuffler <- function(g) { o <- order(g); function() { s <- order(g, stats::runif(length(g))); r <- integer(length(g)); r[o] <- s; r } }
moran <- function(z, nb) sum(z * rowMeans(matrix(z[nb], nrow = length(z)))) / sum(z^2)
mh_or <- function(isA, near, strat) {
  tab <- data.table(s = strat, a = isA & near, b = isA & !near, c = !isA & near, d = !isA & !near)[,
           .(a = sum(a), b = sum(b), c = sum(c), d = sum(d)), by = s][, n := a + b + c + d]
  num <- tab[, sum(a * d / n)]; den <- tab[, sum(b * c / n)]
  if (num > 0 && den > 0) log(num / den) else NA_real_
}

one_neuron <- function(rid, A, Sx, swc_path) {
  base <- data.table(id = rid)
  if (is.null(A) || !nrow(A)) return(list(stat = base[, status := "no dcv"]))
  if (is.null(Sx) || !nrow(Sx)) return(list(stat = base[, status := "no presynapses"]))
  if (!file.exists(swc_path)) return(list(stat = base[, status := "no swc"]))
  D <- as.matrix(A[, .(x, y, z)])
  S <- read_swc(swc_path); pc <- pieces_of(S)
  if (!any(pc$lab %in% c(2L, 3L))) return(list(stat = base[, status := "no split labels"]))
  rxyz <- S$xyz[S$root, ]
  keep <- pc$geo > PERI_UM & sqrt(colSums((t(pc$xyz) - rxyz)^2)) / 1000 > SOMA_EUC_UM
  kidx <- which(keep)
  if (length(kidx) < 4) return(list(stat = base[, status := "no cable outside soma"]))
  ni <- nn1(S$xyz, D)
  peri <- pc$node_geo[ni$idx] <= PERI_UM | sqrt(colSums((t(D) - rxyz)^2)) / 1000 <= SOMA_EUC_UM
  d2p <- nn1(Sx, D)$d; dpre_p <- nn1(Sx, pc$xyz)$d
  elig <- keep & dpre_p > EXTRA_NM
  near_k <- kidx[nn1(pc$xyz[kidx, , drop = FALSE], D)$idx]
  arb <- !peri; off <- arb & d2p > EXTRA_NM
  eidx <- which(elig); pool_off <- near_k
  if (length(eidx) && any(off & !elig[near_k])) {
    mv <- which(off & !elig[near_k]); pool_off[mv] <- eidx[nn1(pc$xyz[eidx, , drop = FALSE], D[mv, , drop = FALSE])$idx]
  }
  pre_piece <- kidx[nn1(pc$xyz[kidx, , drop = FALSE], Sx)$idx]
  rk <- pc$r[kidx]; dec <- rep(NA_integer_, length(pc$r)); dec[kidx] <- dec_of(rk)
  piece <- ifelse(off, pool_off, near_k)
  # ---- per-DCV frame (arbour = soma excluded; compartment and decile of its piece, as presyn_pools strata)
  W <- A[arb]; W[, `:=`(lab = pc$lab[piece[arb]], dec = dec[piece[arb]], geo = pc$node_geo[ni$idx[arb]], d2p = d2p[arb])]
  W <- W[lab %in% COMPS$arbour]
  if (nrow(W) < 20) return(list(stat = base[, status := "few arbour dcv"]))
  W[, band := fifelse(d2p <= AZ_NM, 1L, fifelse(d2p <= EXTRA_NM, 2L, 3L))]
  W[, gdec := dec_of(geo)]
  W[, comp := fifelse(lab == 2L, "axon", fifelse(lab == 3L, "dendrite", "pnl"))]
  W[, strat := as.integer(factor(paste(comp, dec, gdec)))]
  for (v in VARS) W[, (paste0(v, "_res")) := get(v) - get(paste0("loc6_", v))]
  # size_radj (amendment A1): size with the surround (ring) darkness regressed out, within the neuron
  W[, size_radj := NA_real_]
  okr_ <- is.finite(W$ring) & is.finite(W$size)
  if (sum(okr_) >= 20) W[okr_, size_radj := stats::residuals(stats::lm(size ~ ring))]
  allv <- c(VARS, paste0(VARS, "_res"), "size_radj")
  set.seed(as.integer(substr(rid, nchar(rid) - 7, nchar(rid))) %% 2147483647L)
  W[, rnd := stats::runif(.N) < 0.5]
  # ---- cable per compartment x decile, near (<= 1 um) and eligible
  cab <- lapply(COMPS[c("axon", "dendrite", "arbour")], function(L) {
    pk <- keep & pc$lab %in% L
    list(near = vapply(1:10, function(k) sum(pc$len[pk & !elig & dec == k], na.rm = TRUE), 0),
         elig = vapply(1:10, function(k) sum(pc$len[pk & elig & dec == k], na.rm = TRUE), 0))
  })
  sites <- unique(data.table(x = Sx[, 1], y = Sx[, 2], z = Sx[, 3], lp = pc$lab[pre_piece]))
  q1 <- list()
  for (cn in c("axon", "dendrite", "arbour")) {
    L <- COMPS[[cn]]; m <- W$lab %in% L; if (!any(m)) next
    cb <- cab[[cn]]
    ers <- function(mask) {
      cnt <- function(b) tabulate(W$dec[m & mask & W$band %in% b], 10L)
      n3 <- cnt(3L)
      c(er_near = er_mh(cnt(1:2), n3, cb$near, cb$elig), er_az = er_mh(cnt(1L), n3, cb$near, cb$elig),
        er_peri = er_mh(cnt(2L), n3, cb$near, cb$elig), n_near = sum(cnt(1:2)), n_far = sum(n3))
    }
    st <- sites[lp %in% L]
    occ <- function(mask) {
      if (!nrow(st)) return(c(NA, NA))
      Dm <- as.matrix(W[m & mask, .(x, y, z)])
      if (!nrow(Dm)) return(c(0, 0))
      kk <- nabor::knn(Dm, as.matrix(st[, .(x, y, z)]), k = min(50L, nrow(Dm)), radius = AZ_NM)
      cnt <- rowSums(kk$nn.idx > 0); c(mean(cnt >= 1), 1 - exp(-mean(cnt)))
    }
    rows <- lapply(c(allv, "random"), function(v) {
      if (v == "random") { hi <- W$rnd; ok <- rep(TRUE, nrow(W)) } else {
        x <- W[[v]]; ok <- is.finite(x); med <- stats::median(x[ok & W$lab %in% COMPS$arbour]); hi <- ok & x > med }
      lo <- ok & !hi
      eh <- ers(hi); el <- ers(lo)
      r <- data.table(id = rid, comp = cn, var = v, n_dcv = sum(m & ok), n_b1 = sum(m & ok & W$band == 1L),
                      n_b2 = sum(m & ok & W$band == 2L), n_b3 = sum(m & ok & W$band == 3L),
                      cable_near_um = sum(cb$near), cable_elig_um = sum(cb$elig),
                      er_near_hi = eh[["er_near"]], er_near_lo = el[["er_near"]], er_az_hi = eh[["er_az"]], er_az_lo = el[["er_az"]],
                      er_peri_hi = eh[["er_peri"]], er_peri_lo = el[["er_peri"]],
                      n_near_hi = eh[["n_near"]], n_far_hi = eh[["n_far"]], n_near_lo = el[["n_near"]], n_far_lo = el[["n_far"]])
      if (v != "random") {
        x <- W[[v]]; z <- (x - mean(x[ok])) / stats::sd(x[ok])
        Z <- data.table(z = z, s = W$strat, b = W$band)[ok & m]
        Z[, zc := z - mean(z), by = s]
        r[, `:=`(d_az = Z[b == 1L, mean(zc)] - Z[b == 3L, mean(zc)], d_peri = Z[b == 2L, mean(zc)] - Z[b == 3L, mean(zc)],
                 mean_b1 = Z[b == 1L, mean(z)], mean_b2 = Z[b == 2L, mean(z)], mean_b3 = Z[b == 3L, mean(z)])]
        if (v %in% c("size", "dark", "size_radj")) {
          oh <- occ(hi); ol <- occ(lo)
          r[, `:=`(n_sites = nrow(st), occ_obs_hi = oh[1], occ_pred_hi = oh[2], occ_obs_lo = ol[1], occ_pred_lo = ol[2])]
        }
      }
      r
    })
    q1[[cn]] <- rbindlist(rows, fill = TRUE)
  }
  q1 <- rbindlist(q1, fill = TRUE)
  # ---- Q2c continuous: Moran's I on own 8-NN graph vs stratified shuffles; r_env
  q2 <- data.table(id = rid, n_arb = nrow(W), n_axon = sum(W$comp == "axon"), n_dend = sum(W$comp == "dendrite"),
                   share_loc6 = mean(!is.na(W$loc6_size)), share_loc2 = mean(!is.na(W$loc2_size)),
                   n_pre_sites = nrow(sites))
  for (v in allv) { x <- W[[v]]; ok <- is.finite(x); q2[, (paste0("mu_", v)) := mean(x[ok])]; q2[, (paste0("sd_", v)) := stats::sd(x[ok])] }
  if (nrow(W) >= 100) {
    for (set in c("raw", "res")) {
      vv <- if (set == "raw") VARS else paste0(VARS, "_res")
      ok <- stats::complete.cases(W[, ..vv])
      ii <- which(ok); if (length(ii) < 100) next
      if (length(ii) > MAX_MORAN) ii <- sort(sample(ii, MAX_MORAN))
      q2[, (paste0("moran_n_", set)) := length(ii)]
      X <- as.matrix(W[ii, .(x, y, z)]); nb <- nabor::knn(X, X, k = K_NN + 1L)$nn.idx[, -1, drop = FALSE]
      sh <- shuffler(W$strat[ii]); P <- replicate(N_PERM_MORAN, sh())
      for (v in vv) {
        zv <- W[[v]][ii]; zv <- (zv - mean(zv)) / stats::sd(zv)
        if (!all(is.finite(zv))) next
        I0 <- moran(zv, nb); In <- apply(P, 2, function(p) moran(zv[p], nb))
        q2[, (paste0("I_", v)) := I0]; q2[, (paste0("Inull_", v)) := mean(In)]; q2[, (paste0("Isd_", v)) := stats::sd(In)]
      }
    }
    for (v in c("size", "dark")) {
      ok <- is.finite(W[[paste0("loc2_", v)]])
      if (sum(ok) >= 50) q2[, (paste0("r_env_", v)) := suppressWarnings(stats::cor(W[[v]][ok], W[[paste0("loc2_", v)]][ok], method = "spearman"))]
    }
  }
  # ---- Q2a/b two kinds (rule fixed before the run)
  tk_rows <- NULL
  fit_two <- function(cols, okrows) {
    X <- scale(as.matrix(W[okrows, ..cols]))
    fi <- if (nrow(X) > MAX_FIT) sample(nrow(X), MAX_FIT) else seq_len(nrow(X))
    b <- tryCatch(mclust::mclustBIC(X[fi, ], G = 1:2, modelNames = "VVV", verbose = FALSE), error = function(e) NULL)
    if (is.null(b) || any(!is.finite(b[, "VVV"]))) return(NULL)
    m2 <- tryCatch(mclust::Mclust(X[fi, ], G = 2, modelNames = "VVV", x = b, verbose = FALSE), error = function(e) NULL)
    if (is.null(m2)) return(NULL)
    mu <- m2$parameters$mean; Sg <- m2$parameters$variance$sigma; pro <- m2$parameters$pro
    w <- solve((Sg[, , 1] + Sg[, , 2]) / 2, mu[, 1] - mu[, 2])
    pm <- c(sum(w * mu[, 1]), sum(w * mu[, 2])); ps <- c(sqrt(t(w) %*% Sg[, , 1] %*% w), sqrt(t(w) %*% Sg[, , 2] %*% w))
    D <- abs(pm[1] - pm[2]) / sqrt((ps[1]^2 + ps[2]^2) / 2)
    post <- stats::predict(m2, newdata = X)$z
    bigA <- which.max(mu[1, ])                       # kind A = larger mean size (column 1 is size)
    list(dbic = b[2, "VVV"] - b[1, "VVV"], minw = min(pro), D = D, postA = post[, bigA],
         two = (b[2, "VVV"] - b[1, "VVV"]) >= 10 && min(pro) >= 0.15 && D >= 2,
         mA = mu[, bigA], mB = mu[, 3L - bigA], wA = pro[bigA])
  }
  coloc_tests <- function(rows, isA) {
    X <- as.matrix(W[rows, .(x, y, z)]); nb <- nabor::knn(X, X, k = K_NN + 1L)$nn.idx[, -1, drop = FALSE]
    same <- function(l) mean(matrix(l[nb], nrow = length(l)) == l)
    near <- W$band[rows] <= 2L; s_or <- as.integer(factor(paste(W$comp[rows], W$dec[rows])))
    sh <- shuffler(W$strat[rows])
    c0 <- same(isA); o0 <- mh_or(isA, near, s_or)
    nc <- numeric(N_PERM_Q2); no <- numeric(N_PERM_Q2)
    for (p in seq_len(N_PERM_Q2)) { l <- isA[sh()]; nc[p] <- same(l); no[p] <- mh_or(l, near, s_or) }
    c(coloc = c0, coloc_null = mean(nc), coloc_sd = stats::sd(nc), coloc_p = (1 + sum(nc >= c0)) / (N_PERM_Q2 + 1),
      bandor = o0, bandor_null = mean(no, na.rm = TRUE), bandor_sd = stats::sd(no, na.rm = TRUE),
      bandor_p = (1 + sum(abs(no - mean(no, na.rm = TRUE)) >= abs(o0 - mean(no, na.rm = TRUE)), na.rm = TRUE)) / (N_PERM_Q2 + 1))
  }
  for (set in c("res", "raw")) {
    cols <- if (set == "res") c("size_res", "dark_res") else c("size", "dark")
    okr <- which(stats::complete.cases(W[, ..cols]))
    if (length(okr) < MIN_TK) next
    f <- fit_two(cols, okr); if (is.null(f)) next
    q2[, (paste0("tk_", set, "_n")) := length(okr)]; q2[, (paste0("tk_", set, "_dbic")) := f$dbic]
    q2[, (paste0("tk_", set, "_minw")) := f$minw]; q2[, (paste0("tk_", set, "_D")) := f$D]
    q2[, (paste0("tk_", set, "_two")) := f$two]
    q2[, (paste0("tk_", set, "_mA_size")) := f$mA[1]]; q2[, (paste0("tk_", set, "_mA_dark")) := f$mA[2]]
    q2[, (paste0("tk_", set, "_mB_size")) := f$mB[1]]; q2[, (paste0("tk_", set, "_mB_dark")) := f$mB[2]]
    if (!f$two) next
    lab <- okr[f$postA >= 0.9 | f$postA <= 0.1]; isA <- f$postA[match(lab, okr)] >= 0.9
    q2[, (paste0("tk_", set, "_nlab")) := length(lab)]; q2[, (paste0("tk_", set, "_shareA")) := mean(isA)]
    if (sum(isA) < 20 || sum(!isA) < 20) next
    ct <- coloc_tests(lab, isA)
    for (k in names(ct)) q2[, (paste0("tk_", set, "_", k)) := ct[[k]]]
    for (v in c("size", "dark")) {
      sdv <- stats::sd(W[[v]][lab]); e <- W[[paste0("loc2_", v)]][lab]
      q2[, (paste0("tk_", set, "_down_", v)) := (mean(W[[v]][lab][isA]) - mean(W[[v]][lab][!isA])) / sdv]
      q2[, (paste0("tk_", set, "_denv_", v)) := (mean(e[isA], na.rm = TRUE) - mean(e[!isA], na.rm = TRUE)) / sdv]
    }
    for (cn in c("axon", "dendrite", "pnl")) {
      mm <- W$comp[lab] == cn
      q2[, (paste0("tk_", set, "_shareA_", cn)) := if (sum(mm) >= 20) mean(isA[mm]) else NA_real_]
      q2[, (paste0("tk_", set, "_n_", cn)) := sum(mm)]
    }
    if (set == "res") tk_rows <- W[okr, .(id = rid, x, y, z, comp, band, dec, gdec, size, dark, con, size_res, dark_res,
                                          loc2_size, loc2_dark, postA = round(f$postA, 3))]
  }
  stat <- base[, `:=`(status = "ok", n_det = nrow(D), n_arb = nrow(W))]
  list(stat = stat, q1 = q1, q2 = q2, tk = tk_rows)
}

if (stage == "measure") {
  ds <- args[2]; task <- as.integer(args[3]); ntask <- as.integer(args[4]); cf <- CFG[[ds]]
  lim <- as.integer(Sys.getenv("F3R_LIMIT", "0"))
  # F3R_IDS: an explicit id list (one per line) split modulo ntask instead of the sorted cohort (used to rerun FAFB
  # tasks whose 60-way share overran)
  idf <- Sys.getenv("F3R_IDS", "")
  ids <- if (nzchar(idf)) readLines(idf) else sort(cohort_ids(ds))
  ids <- ids[(seq_along(ids) - 1L) %% ntask == task]
  if (lim > 0) ids <- head(ids, lim)
  det <- as.data.table(dplyr::collect(dplyr::filter(arrow::open_dataset(file.path(WORK, sprintf("%s_kdet.parquet", ds))), root %in% ids)))
  pre <- as.data.table(arrow::read_parquet(file.path(WORK, sprintf("%s_pre.parquet", ds))))[root %chin% ids]
  Dl <- split(det, det$root); Pl <- split(pre[, .(x, y, z)], pre$root)
  t0 <- Sys.time(); st <- list(); a <- list(); b <- list(); tk <- list()
  for (k in seq_along(ids)) {
    rid <- ids[k]
    r <- tryCatch(one_neuron(rid, Dl[[rid]], if (!is.null(Pl[[rid]])) as.matrix(Pl[[rid]]), file.path(cf$swc, sprintf(cf$swc_name, rid))),
                  error = function(e) list(stat = data.table(id = rid, status = paste("error:", conditionMessage(e)))))
    st[[k]] <- r$stat; a[[k]] <- r$q1; b[[k]] <- r$q2; tk[[k]] <- r$tk
    if (k %% 25 == 0) message(sprintf("%d / %d (%.0f s)", k, length(ids), as.numeric(Sys.time() - t0, units = "secs")))
  }
  fwrite(rbindlist(st, fill = TRUE), file.path(WORK, sprintf("%s_kstatus_%03d.csv", ds, task)))
  fwrite(rbindlist(a, fill = TRUE), file.path(WORK, sprintf("%s_q1_%03d.csv", ds, task)))
  fwrite(rbindlist(b, fill = TRUE), file.path(WORK, sprintf("%s_q2_%03d.csv", ds, task)))
  fwrite(rbindlist(tk, fill = TRUE), file.path(WORK, sprintf("%s_tk_%03d.csv.gz", ds, task)))
  message(sprintf("task %d: %d neurons, %.0f s", task, length(ids), as.numeric(Sys.time() - t0, units = "secs")))
  quit(save = "no")
}

if (stage == "merge") {
  ds <- args[2]
  rd <- function(p) rbindlist(lapply(Sys.glob(file.path(WORK, p)), function(f) if (file.size(f) > 0) fread(f, colClasses = c(id = "character"))), fill = TRUE)
  st <- rd(sprintf("%s_kstatus_*.csv", ds)); q1 <- rd(sprintf("%s_q1_*.csv", ds)); q2 <- rd(sprintf("%s_q2_*.csv", ds))
  tk <- rd(sprintf("%s_tk_*.csv.gz", ds))
  num <- names(q1)[vapply(q1, is.double, TRUE)]; q1[, (num) := lapply(.SD, signif, 5), .SDcols = num]
  num <- names(q2)[vapply(q2, is.double, TRUE)]; q2[, (num) := lapply(.SD, signif, 5), .SDcols = num]
  q1[, dataset := ds]; q2 <- merge(q2, st, by = c("id", "n_arb"), all = TRUE); q2[, dataset := ds]
  fwrite(q1, file.path(WORK, sprintf("kind_placement_q1_%s.csv.gz", ds)))
  fwrite(q2, file.path(WORK, sprintf("kind_placement_q2_%s.csv.gz", ds)))
  fwrite(tk, file.path(WORK, sprintf("kind_placement_twokind_dcv_%s.csv.gz", ds)))
  message(sprintf("merge %s: %d neurons; status: %s; two-kind (res) %d", ds, nrow(st),
                  paste(names(table(sub(":.*", "", st$status))), table(sub(":.*", "", st$status)), collapse = "; "),
                  sum(q2$tk_res_two %in% TRUE)))
  quit(save = "no")
}

# ------------------------------------------------------------------------------------------------------------ pairs
# Amendment A2 (report): matched-distance imaging control. For each own arbour DCV (> 10 um Euclidean from the SWC root,
# presyn_pools' soma rule) of the selected neurons, the nearest OWN DCV and the nearest OTHER-neuron DCV (any cohort neuron,
# from <ds>_kdet.parquet); appearance z-scored within each DCV's own neuron; Pearson r of (focal, neighbour) per
# neighbour-distance bin, own pairs vs other-neuron pairs. Neurons: every two-kind neuron (res or raw call, from the merged
# q2 table in $F3R_Q2) + 500 random others with status ok (seed 20261109).
#   F3R_Q2=kind_placement_q2_<ds>.csv.gz Rscript R/process/kind_placement_measure.R pairs <ds>  -> $F3R_WORK/kind_placement_pairs_<ds>.csv.gz
if (stage == "pairs") {
  ds <- args[2]; cf <- CFG[[ds]]
  q2 <- fread(Sys.getenv("F3R_Q2"), colClasses = c(id = "character"))
  tk_ids <- q2[(tk_res_two %in% TRUE) | (tk_raw_two %in% TRUE), id]
  set.seed(20261109); pool <- setdiff(q2[status == "ok", id], tk_ids)
  ids <- c(tk_ids, sample(pool, min(500L, length(pool))))
  PV <- c("size", "dark", "con", "ring")
  det <- as.data.table(arrow::read_parquet(file.path(WORK, sprintf("%s_kdet.parquet", ds)), col_select = c("root", "x", "y", "z", PV)))
  # size and darkness with the surround (ring) regressed out within each neuron (amendment A1's size_radj, and dark_radj):
  # own neighbours share a neurite interior, so their surrounds are alike; these two ask whether the vesicles are alike
  # beyond that shared context
  for (v in c("size", "dark")) det[, (paste0(v, "_radj")) := {
    ok <- is.finite(get(v)) & is.finite(ring); y <- get(v); b <- stats::cov(y[ok], ring[ok]) / stats::var(ring[ok])
    y - mean(y[ok]) - b * (ring - mean(ring[ok])) }, by = root]
  PV <- c(PV, "size_radj", "dark_radj")
  for (v in PV) det[, (paste0("z_", v)) := (get(v) - mean(get(v), na.rm = TRUE)) / stats::sd(get(v), na.rm = TRUE), by = root]
  ri <- as.integer(factor(det$root)); X <- as.matrix(det[, .(x, y, z)])
  t0 <- Sys.time(); tree <- nabor::WKNNF(X); message(sprintf("pairs %s: tree on %s DCVs (%.0f s)", ds, format(nrow(X), big.mark = ","), as.numeric(Sys.time() - t0, units = "secs")))
  byr <- split(seq_len(nrow(det)), det$root)
  BR <- c(0, 500, 1000, 2000, 4000); K <- 48L
  out <- list()
  for (n in seq_along(ids)) {
    rid <- ids[n]; ii <- byr[[rid]]; f <- file.path(cf$swc, sprintf(cf$swc_name, rid))
    if (is.null(ii) || !file.exists(f)) next
    S <- read_swc(f); rx <- S$xyz[S$root, ]
    ii <- ii[sqrt(colSums((t(X[ii, , drop = FALSE]) - rx)^2)) > SOMA_EUC_UM * 1000]
    if (length(ii) < 50) next
    r <- tree$query(X[ii, , drop = FALSE], k = K, eps = 0, radius = 0)
    I <- r$nn.idx; Dd <- r$nn.dists
    own <- matrix(ri[I], nrow = length(ii)) == ri[ii]; self <- I == ii
    oo <- own & !self; ot <- !own
    jo <- max.col(oo, ties.method = "first"); jt <- max.col(ot, ties.method = "first")
    ho <- oo[cbind(seq_along(ii), jo)]; ht <- ot[cbind(seq_along(ii), jt)]
    no <- I[cbind(seq_along(ii), jo)]; nt <- I[cbind(seq_along(ii), jt)]
    do <- Dd[cbind(seq_along(ii), jo)]; dt <- Dd[cbind(seq_along(ii), jt)]
    for (v in PV) {
      zz <- det[[paste0("z_", v)]]
      for (ty in c("own", "other")) {
        h <- if (ty == "own") ho else ht; nb <- if (ty == "own") no else nt; dd <- if (ty == "own") do else dt
        b <- findInterval(dd, BR, left.open = TRUE); ok <- h & b >= 1 & b <= 4 & is.finite(zz[ii]) & is.finite(zz[nb])
        if (!any(ok)) next
        P <- data.table(b = b[ok], a = zz[ii][ok], c = zz[nb][ok])[, .(n = .N, r = if (.N >= 10) stats::cor(a, c) else NA_real_), by = b]
        out[[length(out) + 1L]] <- P[, `:=`(id = rid, var = v, pair = ty, two_kind = rid %in% tk_ids)]
      }
    }
    if (n %% 50 == 0) message(sprintf("  pairs %s: %d / %d neurons (%.0f s)", ds, n, length(ids), as.numeric(Sys.time() - t0, units = "secs")))
  }
  out <- rbindlist(out); out[, bin_um := c("0-0.5", "0.5-1", "1-2", "2-4")[b]]
  fwrite(out, file.path(WORK, sprintf("kind_placement_pairs_%s.csv.gz", ds)))
  message(sprintf("pairs %s: %d neurons (%d two-kind), %d rows", ds, uniqueN(out$id), uniqueN(out[two_kind == TRUE]$id), nrow(out)))
  quit(save = "no")
}

stop("usage: kind_placement_measure.R vox <ds> | measure <ds> <task> <ntask> | merge <ds> | pairs <ds>")
