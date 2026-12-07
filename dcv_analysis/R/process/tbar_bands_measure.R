########################################################################
#### tbar_bands_measure.R -- NP-DCV placement in three bands from the ####
#### neuron's own T-bars, against a uniform-VOLUME null inside its    ####
#### own cable (figure 3)                                           ####
########################################################################
#
# WHY. The presyn_pools enhancement ratios (R/analysis/presyn_pools_enhancement.R) put bands 1 and 2 on PRESYNAPTIC CABLE
# (<= 1 um) and band 3 on eligible cable, so ER_az + ER_peri = ER_near and the active-zone band is not on a density
# scale comparable with the other two. Cable cannot be cut at 0.2 um (presynaptic points sit ~0.35 um off the skeleton
# axis). This producer puts all three bands on ONE baseline: the share of the neuron's cytoplasm (SWC cable volume) that
# lies in each band.
#
# DEFINITIONS (per neuron x compartment)
#   sites     the neuron's own T-bar sites = al_tbar_sites() (complete linkage 200 nm over its presynapse rows,
#             R/process/synapse_dcv_load.R), each at its MEDOID row point (the connection_load / cns_partner_load rule). ALL of the
#             neuron's sites are used as targets, whatever their compartment. Sensitivity `row`: the nearest presynapse
#             ROW point instead (the presyn_pools rule).
#   bins      Euclidean distance d to the nearest site, edges 100, 200, 300, 1000 nm: b0 <= 0.1, b1 0.1-0.2, b2 0.2-0.3,
#             b3 0.3-1, b4 > 1 um. Band 1 ACTIVE ZONE = b0 + b1 (<= 0.2 um; 0.1 / 0.3 um sensitivities = b0, b0..b2),
#             band 2 PERISYNAPTIC = b2 + b3 (0.2-1 um), band 3 EXTRASYNAPTIC = b4 (> 1 um).
#   observed  the neuron's own NP-DCVs (the triage NP-DCV call, settings/np_dcv_source.csv), from the presyn_pools prep
#             stage, unchanged.
#   null vol      points uniform by VOLUME inside the cable: each SWC edge (child -> parent, child label 2/3/4/7) is a
#             truncated cone with its two node radii (volume pi L (r1^2 + r1 r2 + r2^2) / 3); an edge is drawn with
#             probability proportional to its volume, the axial position with density proportional to r(t)^2, the radial
#             position uniform over the disc of radius r(t). Branch-point overlaps are not removed.
#   null len_disk  RADIUS-FREE ALONG THE CABLE: edges by LENGTH, axial position uniform, radial position uniform over
#             the local disc (removes the r^2 weighting along the cable, keeps the lateral spread).
#   null len_axis  FULLY RADIUS-FREE: edges by length, points ON the skeleton axis (uniform per um of cable).
#   SAME RULES FOR OBSERVED AND NULL POINTS (so O/E compares like with like): soma excluded = nearest SWC node within
#   5 um geodesic of the root OR point within 10 um Euclidean of the root (presyn_pools / a5 rule); compartment = label of
#   the nearest KEPT 0.5-um piece (presyn_pools rule); compartments axon (2), dendrite (3), pnl (4, 7), arbour (2, 3, 4, 7).
#   SWC RADII: nodes with r <= 1 nm carry no radius (FAFB ~5-7% of nodes; BANC none seen) and take the radius of the
#   nearest node that has one; the imputed share of cable is reported per neuron.
#   SAMPLE SIZE (vol): draws continue until, in each scored compartment (axon, arbour) with >= 20 observed NP-DCVs,
#   the null holds >= 20 x the observed count AND each band's expected count k satisfies k >= 400 (1 - p) (relative SE
#   of the expected share < 5%), or N_MAX draws. The two length nulls take the same number of draws.
#
# STAGES (O2; run from a directory holding R/process/ and data/derived/presynapse/presyn_pools_cohort.csv)
#   measure  Rscript R/process/tbar_bands_measure.R measure <ds> <task> <ntask>
#            -> $F3R_WORK/<ds>_bands_{counts,meta,status}_<task>.csv.gz
#   merge    Rscript R/process/tbar_bands_measure.R merge <ds> -> $F3R_WORK/tbar_bands_{counts,meta,status}_<ds>.csv.gz
# INPUTS  $F3R_DET (default $F3R_WORK/<ds>_det.parquet; presyn_pools_measure.R prep: root, x, y, z nm, NP only)
#         $F3R_SYN (default $F3R_WORK/<ds>_syn.parquet; cns_partner_load_measure.R prep: pre, post, x, y, z nm, pre_label)
#         SWC: FAFB run_final_20261107/wt/data/fafb/swc_cache/<id>.swc (identical to connectomes/fafb/fafb_fafb_space_swc);
#              BANC banc_888/banc_banc_space_split_swc/<id>_split.swc (nm)
# COHORT  data/derived/presynapse/presyn_pools_cohort.csv rows with dcv_rich_type TRUE (as cns_partner_load / connection_load); >= F3R_MIN_ROWS (5)
#         presynapse rows. Not the connection_load floor of 20: FAFB neurosecretory cells have 5-19 rows in the brain and
#         presyn_pools scored them at >= 5; core types carry their own >= 20-row rule through the presyn_pools group.
# OUTPUTS counts: id, comp, ref (site | row), src (obs | vol | len_disk | len_axis), n, b0..b4
#         meta:   id, comp, cable_um, vol_um3, n_sites, r_med_nm, imp_frac (cable share with imputed radius)
#         status: id, status, n_det, n_rows, n_sites, swc_nodes, imp_frac_nodes, n_draw, sec

source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
args <- commandArgs(TRUE)
stage <- if (length(args)) args[1] else ""
D1   <- dcv_o2_root()
RF   <- dcv_o2_path("fig3_np_rebuild", "run_final_20261107")   # wt/ SWC cache only: not NP-dependent
WORK <- Sys.getenv("F3R_WORK", "f3r_work")
COHORT <- Sys.getenv("F3R_COHORT", "data/derived/presynapse/presyn_pools_cohort.csv")
HELPER <- Sys.getenv("F3R_HELPER", "R/process/synapse_dcv_load.R")
SWC <- list(fafb = list(dir = Sys.getenv("F3R_FAFB_SWC", file.path(RF, "wt", "data", "fafb", "swc_cache")), fmt = "%s.swc"),
            banc = list(dir = Sys.getenv("F3R_BANC_SWC",
                          dcv_connectome_path("banc/banc_888/banc_banc_space_split_swc")),
                        fmt = "%s_split.swc"))
PIECE_UM <- 0.5; PERI_UM <- 5; SOMA_EUC_UM <- 10
EDGES_NM <- c(100, 200, 300, 1000)
LABS <- c(2L, 3L, 4L, 7L)
COMPS <- list(axon = 2L, dendrite = 3L, pnl = c(4L, 7L), arbour = LABS)
CHECK <- c("axon", "arbour")            # the scored compartments; dendrite / pnl take the draws these need
NULLS <- c("vol", "len_disk", "len_axis")
MULT <- 20; MIN_K <- 400; MIN_OBS_CHECK <- 20L
MIN_ROWS <- as.integer(Sys.getenv("F3R_MIN_ROWS", "5"))
N_MIN <- 20000; N_MAX <- as.numeric(Sys.getenv("F3R_NMAX", "1e7")); BATCH <- 1e6
BANDS <- list(az = 1:2, peri = 3:4, extra = 5L)       # columns of the 5-bin vector (b0..b4)

suppressPackageStartupMessages({ library(data.table); library(arrow); library(nabor); library(igraph) })
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
cohort_ids <- function(ds) {
  co <- data.table::fread(COHORT, colClasses = c(id = "character"))
  sort(unique(co[dataset == ds & dcv_rich_type == TRUE]$id))
}

# ------------------------------------------------------------------------------------------------------------ geometry
read_swc <- function(path) {                       # as presyn_pools_measure.R, plus radius imputation
  l <- readLines(path, warn = FALSE)
  l <- l[!grepl("^\\s*#", l) & nzchar(trimws(l))]
  w <- data.table::fread(text = l, header = FALSE)
  w <- w[, 1:7]; data.table::setnames(w, c("node", "lab", "x", "y", "z", "r", "par")); w <- swc_prune_table(w)
  pi <- match(w$par, w$node)
  root <- which(is.na(pi))
  if (length(root) != 1) stop(length(root), " roots")
  xyz <- as.matrix(w[, .(x, y, z)]); rad <- as.numeric(w$r)
  miss <- !is.finite(rad) | rad <= 1
  if (all(miss)) stop("no SWC radius on any node")
  if (any(miss)) rad[miss] <- rad[!miss][nn1(xyz[!miss, , drop = FALSE], xyz[miss, , drop = FALSE])$idx]
  list(lab = as.integer(w$lab), xyz = xyz, rad = rad, miss = miss, pi = pi, root = root)
}

nn1 <- function(data, query) {
  if (!nrow(query)) return(list(idx = integer(0), d = numeric(0)))
  r <- nabor::knn(data, query, k = 1); list(idx = as.integer(r$nn.idx[, 1]), d = as.numeric(r$nn.dists[, 1]))
}

geometry <- function(S) {
  ch <- which(!is.na(S$pi))
  a <- S$xyz[ch, , drop = FALSE]; b <- S$xyz[S$pi[ch], , drop = FALSE]
  Lnm <- sqrt(rowSums((a - b)^2)); L <- Lnm / 1000
  g <- igraph::graph_from_edgelist(cbind(ch, S$pi[ch]), directed = FALSE)
  g <- igraph::add_vertices(g, max(0, nrow(S$xyz) - igraph::vcount(g)))
  geo <- as.numeric(igraph::distances(g, v = S$root, weights = pmax(L, 1e-9)))
  # 0.5-um pieces (presyn_pools pieces_of): compartment labels and the soma rule
  k <- pmax(1L, as.integer(ceiling(L / PIECE_UM)))
  e <- rep(seq_along(ch), k)
  j <- seq_along(e) - rep(cumsum(k) - k, k)
  t <- (j - 0.5) / k[e]
  P <- a[e, , drop = FALSE] + (b[e, , drop = FALSE] - a[e, , drop = FALSE]) * t
  r1 <- S$rad[ch]; r2 <- S$rad[S$pi[ch]]
  pr <- r1[e] + (r2[e] - r1[e]) * t
  imp <- (S$miss[ch] | S$miss[S$pi[ch]])
  pc <- list(xyz = P, r = pmax(pr, 10), len = L[e] / k[e], geo = geo[ch][e] + (geo[S$pi[ch]][e] - geo[ch][e]) * t,
             lab = S$lab[ch][e], imp = imp[e])
  # edges for the nulls: child label in LABS, non-zero length
  ok <- S$lab[ch] %in% LABS & Lnm > 0
  d <- (b - a)[ok, , drop = FALSE]; Lk <- Lnm[ok]
  u <- d / Lk
  ref <- matrix(c(1, 0, 0), nrow(u), 3, byrow = TRUE); ref[abs(u[, 1]) > 0.9, ] <- matrix(c(0, 1, 0), 1, 3)
  cr <- function(p, q) cbind(p[, 2] * q[, 3] - p[, 3] * q[, 2], p[, 3] * q[, 1] - p[, 1] * q[, 3], p[, 1] * q[, 2] - p[, 2] * q[, 1])
  v1 <- cr(u, ref); v1 <- v1 / sqrt(rowSums(v1^2)); v2 <- cr(u, v1)
  E <- list(a = a[ok, , drop = FALSE], d = d, v1 = v1, v2 = v2, r1 = r1[ok], r2 = r2[ok], L = Lk,
            vol = pi * Lk * (r1[ok]^2 + r1[ok] * r2[ok] + r2[ok]^2) / 3)
  list(pc = pc, node_geo = geo, E = E)
}

draw <- function(E, n, null) {
  w <- if (null == "vol") E$vol else E$L
  e <- sample.int(length(w), n, replace = TRUE, prob = w)
  r1 <- E$r1[e]; r2 <- E$r2[e]; u <- stats::runif(n)
  t <- if (null == "vol") {
    dr <- r2 - r1
    ifelse(abs(dr) > 1e-6 * pmax(r1, r2), ((r1^3 + u * (r2^3 - r1^3))^(1 / 3) - r1) / dr, u)
  } else u
  P <- E$a[e, , drop = FALSE] + E$d[e, , drop = FALSE] * t
  if (null != "len_axis") {
    rho <- (r1 + (r2 - r1) * t) * sqrt(stats::runif(n)); th <- 2 * pi * stats::runif(n)
    P <- P + E$v1[e, , drop = FALSE] * (rho * cos(th)) + E$v2[e, , drop = FALSE] * (rho * sin(th))
  }
  P
}

medoid_rows <- function(s) {                       # connection_load_measure.R medoid_rows(), unchanged
  s[, nr := .N, by = tbar_id]
  first <- s[nr <= 2, .(i = i[1]), by = tbar_id]
  m <- s[nr > 2, .(tbar_id, i, x, y, z)]
  if (nrow(m)) {
    cj <- m[m, on = "tbar_id", allow.cartesian = TRUE]
    cj[, d := sqrt((x - i.x)^2 + (y - i.y)^2 + (z - i.z)^2)]
    sm <- cj[, .(sd = sum(d)), by = .(tbar_id, i)]
    med <- sm[sm[, .I[which.min(sd)], by = tbar_id]$V1, .(tbar_id, i)]
    first <- rbind(first, med)
  }
  first
}

# classify points: returns a 4-label x 5-bin count matrix per reference (site, row) for the non-soma points
classify <- function(P, G, S, kidx, SITES, ROWS) {
  out <- list(site = matrix(0, length(LABS), 5), row = matrix(0, length(LABS), 5))
  if (!nrow(P)) return(out)
  rxyz <- S$xyz[S$root, ]
  ni <- nn1(S$xyz, P)$idx
  arb <- !(G$node_geo[ni] <= PERI_UM | sqrt(colSums((t(P) - rxyz)^2)) / 1000 <= SOMA_EUC_UM)
  P <- P[arb, , drop = FALSE]
  if (!nrow(P)) return(out)
  li <- match(G$pc$lab[kidx][nn1(G$pc$xyz[kidx, , drop = FALSE], P)$idx], LABS)
  keep <- !is.na(li)
  for (rf in c("site", "row")) {
    X <- if (rf == "site") SITES else ROWS
    bn <- findInterval(nn1(X, P[keep, , drop = FALSE])$d, EDGES_NM, left.open = TRUE)   # 0..4
    out[[rf]] <- matrix(tabulate((li[keep] - 1L) * 5L + bn + 1L, nbins = length(LABS) * 5L), length(LABS), 5, byrow = TRUE)
  }
  out
}
comp_counts <- function(M) t(vapply(COMPS, function(L) colSums(M[match(L, LABS), , drop = FALSE]), numeric(5)))

one_neuron <- function(rid, D, syn, swc_path) {
  st <- data.table::data.table(id = rid, status = "ok", n_det = if (is.null(D)) 0L else nrow(D),
                               n_rows = if (is.null(syn)) 0L else nrow(syn))
  if (is.null(syn) || nrow(syn) < MIN_ROWS) { st$status <- sprintf("lt%d presynapse rows", MIN_ROWS); return(list(stat = st)) }
  if (is.null(D) || !nrow(D)) { st$status <- "no dcv"; return(list(stat = st)) }
  if (!file.exists(swc_path)) { st$status <- "no swc"; return(list(stat = st)) }
  t0 <- Sys.time()
  set.seed(as.integer(substr(rid, nchar(rid) - 8L, nchar(rid))))
  S <- read_swc(swc_path)
  G <- geometry(S)
  if (!any(G$pc$lab %in% c(2L, 3L))) { st$status <- "no split labels"; return(list(stat = st)) }
  rxyz <- S$xyz[S$root, ]
  keep <- G$pc$geo > PERI_UM & sqrt(colSums((t(G$pc$xyz) - rxyz)^2)) / 1000 > SOMA_EUC_UM
  kidx <- which(keep)
  if (length(kidx) < 4 || !length(G$E$L)) { st$status <- "no cable outside soma"; return(list(stat = st)) }
  s <- al_tbar_sites(as.data.frame(syn), cut_nm = 200)
  s <- data.table::as.data.table(s)[, i := .I]
  med <- medoid_rows(s)
  SITES <- as.matrix(s[med$i, .(x, y, z)])
  ROWS <- unique(as.matrix(syn[, .(x, y, z)]))
  # observed
  ob <- classify(D, G, S, kidx, SITES, ROWS)
  nobs <- rowSums(comp_counts(ob$site))
  chk <- CHECK[nobs[CHECK] >= MIN_OBS_CHECK]
  # vol null, adaptive
  acc <- list(site = matrix(0, length(LABS), 5), row = matrix(0, length(LABS), 5)); ndraw <- 0
  need <- max(N_MIN, MULT * nobs[["arbour"]])
  repeat {
    nb <- min(BATCH, need)
    cl <- classify(draw(G$E, nb, "vol"), G, S, kidx, SITES, ROWS)
    acc$site <- acc$site + cl$site; acc$row <- acc$row + cl$row; ndraw <- ndraw + nb
    if (ndraw >= N_MAX) break
    cc <- comp_counts(acc$site)
    more <- 0
    for (cn in chk) {
      Nc <- sum(cc[cn, ]); rate <- Nc / ndraw
      if (rate <= 0) { more <- max(more, need); next }
      target <- MULT * nobs[[cn]]
      for (bd in BANDS) {
        k <- sum(cc[cn, bd]); p <- k / Nc
        if (k == 0) { if (ndraw < 1e6) target <- max(target, 2 * Nc); next }   # an empty band: try to 1e6 draws, then accept
        target <- max(target, MIN_K * (1 - p) / p)
      }
      more <- max(more, (target - Nc) / rate)
    }
    if (more <= 0) break
    need <- min(N_MAX - ndraw, ceiling(more * 1.05) + 1000)
  }
  ex <- list(vol = acc)
  for (nl in c("len_disk", "len_axis")) {
    a2 <- list(site = matrix(0, length(LABS), 5), row = matrix(0, length(LABS), 5)); left <- ndraw
    while (left > 0) { nb <- min(BATCH, left); cl <- classify(draw(G$E, nb, nl), G, S, kidx, SITES, ROWS)
      a2$site <- a2$site + cl$site; a2$row <- a2$row + cl$row; left <- left - nb }
    ex[[nl]] <- a2
  }
  rows <- data.table::rbindlist(lapply(c("site", "row"), function(rf) {
    srcs <- c(list(obs = ob[[rf]]), lapply(ex, `[[`, rf))
    data.table::rbindlist(lapply(names(srcs), function(sn) {
      M <- comp_counts(srcs[[sn]])
      data.table::data.table(id = rid, comp = names(COMPS), ref = rf, src = sn, n = rowSums(M),
                             b0 = M[, 1], b1 = M[, 2], b2 = M[, 3], b3 = M[, 4], b4 = M[, 5])
    }))
  }))
  # meta: kept cable, MC volume (vol null share x total edge volume), sites per compartment (medoid's nearest kept piece)
  vtot <- sum(G$E$vol) / 1e9
  vk <- rowSums(comp_counts(acc$site)) / ndraw * vtot
  sl <- G$pc$lab[kidx][nn1(G$pc$xyz[kidx, , drop = FALSE], SITES)$idx]
  meta <- data.table::rbindlist(lapply(names(COMPS), function(cn) {
    L <- COMPS[[cn]]; pk <- keep & G$pc$lab %in% L
    data.table::data.table(id = rid, comp = cn, cable_um = sum(G$pc$len[pk]), vol_um3 = vk[[cn]],
                           n_sites = sum(sl %in% L), r_med_nm = if (any(pk)) stats::median(G$pc$r[pk]) else NA_real_,
                           imp_frac = if (any(pk)) sum(G$pc$len[pk & G$pc$imp]) / sum(G$pc$len[pk]) else NA_real_)
  }))
  st[, `:=`(n_sites = nrow(SITES), swc_nodes = nrow(S$xyz), imp_frac_nodes = mean(S$miss), n_draw = ndraw,
            sec = as.numeric(Sys.time() - t0, units = "secs"))]
  list(stat = st, rows = rows, meta = meta)
}

if (stage == "measure") {
  source(HELPER)
  ds <- args[2]; task <- as.integer(args[3]); ntask <- as.integer(args[4])
  ids <- cohort_ids(ds); ids <- ids[(seq_along(ids) - 1L) %% ntask == task - 1L]
  lim <- as.integer(Sys.getenv("F3R_LIMIT", "0")); if (lim > 0) ids <- head(ids, lim)
  only <- Sys.getenv("F3R_IDS", ""); if (nzchar(only)) ids <- intersect(cohort_ids(ds), strsplit(only, ",")[[1]])
  fdet <- Sys.getenv("F3R_DET", file.path(WORK, sprintf("%s_det.parquet", ds)))
  fsyn <- Sys.getenv("F3R_SYN", file.path(WORK, sprintf("%s_syn.parquet", ds)))
  det <- arrow::open_dataset(fdet) |> dplyr::filter(root %in% ids) |> dplyr::select(root, x, y, z) |>
    dplyr::collect() |> data.table::as.data.table()
  det[, root := as.character(root)]
  syn <- arrow::open_dataset(fsyn) |> dplyr::filter(pre %in% ids) |> dplyr::select(pre, post, x, y, z) |>
    dplyr::collect() |> data.table::as.data.table()
  syn[, pre := as.character(pre)]
  message(sprintf("measure %s task %d/%d: %d neurons, %s NP-DCVs, %s presynapse rows", ds, task, ntask, length(ids),
                  format(nrow(det), big.mark = ","), format(nrow(syn), big.mark = ",")))
  dsplit <- split(seq_len(nrow(det)), det$root); ssplit <- split(seq_len(nrow(syn)), syn$pre)
  ST <- vector("list", length(ids)); RW <- ST; ME <- ST
  t0 <- Sys.time()
  for (ii in seq_along(ids)) {
    rid <- ids[ii]
    D <- if (!is.null(dsplit[[rid]])) as.matrix(det[dsplit[[rid]], .(x, y, z)])
    sy <- if (!is.null(ssplit[[rid]])) syn[ssplit[[rid]]]
    r <- tryCatch(one_neuron(rid, D, sy, file.path(SWC[[ds]]$dir, sprintf(SWC[[ds]]$fmt, rid))),
                  error = function(e) { warning("tbar_bands: ", rid, " FAILED: ", conditionMessage(e), call. = FALSE)
                    list(stat = data.table::data.table(id = rid, status = paste("error:", conditionMessage(e)))) })
    ST[[ii]] <- r$stat; RW[[ii]] <- r$rows; ME[[ii]] <- r$meta
    if (ii %% 25 == 0) message(sprintf("  %d / %d (%.0f s)", ii, length(ids), as.numeric(Sys.time() - t0, units = "secs")))
  }
  tag <- sprintf("%s_bands_%%s_%03d.csv.gz", ds, task)
  data.table::fwrite(data.table::rbindlist(ST, fill = TRUE), file.path(WORK, sprintf(tag, "status")))
  data.table::fwrite(data.table::rbindlist(RW, fill = TRUE), file.path(WORK, sprintf(tag, "counts")))
  data.table::fwrite(data.table::rbindlist(ME, fill = TRUE), file.path(WORK, sprintf(tag, "meta")))
  st <- data.table::rbindlist(ST, fill = TRUE)
  message(sprintf("task %d done in %.0f s: %d neurons, %d ok", task, as.numeric(Sys.time() - t0, units = "secs"),
                  nrow(st), sum(st$status == "ok")))
  quit(save = "no")
}

if (stage == "merge") {
  ds <- args[2]
  for (k in c("status", "counts", "meta")) {
    f <- Sys.glob(file.path(WORK, sprintf("%s_bands_%s_*.csv.gz", ds, k)))
    x <- data.table::rbindlist(lapply(f, data.table::fread, colClasses = c(id = "character")), fill = TRUE)
    x[, dataset := ds]
    data.table::fwrite(x, file.path(WORK, sprintf("tbar_bands_%s_%s.csv.gz", k, ds)))
    if (k == "status") message(sprintf("merge %s: %d neurons from %d tasks; status: %s", ds, nrow(x), length(f),
                                       paste(names(table(sub(":.*", "", x$status))), table(sub(":.*", "", x$status)),
                                             collapse = "; ")))
  }
  quit(save = "no")
}

stop("usage: tbar_bands_measure.R measure <ds> <task> <ntask> | merge <ds>")
