#!/usr/bin/env Rscript
########################################################################
#### al_pn_load_tbar_dcv_distance.R -- distance from AL PN T-bar points  ####
#### to their own DCVs at 25-nm resolution, FAFB vs BANC, against a  ####
#### uniform-in-cytoplasm null (O2; "active zone" wording check)     ####
########################################################################
# Checks the "active zone" wording: is the <= 0.2 um band comparable between connectomes?
# POINTS
#   site     the T-bar site medoid of R/process/al_tbar_load_load_measure.R (FAFB: the single synapse-row point, resolved as the
#            presynaptic point; BANC: presyn_xyz). Classes: AL dendritic sites with an identified partner, split RN (>= 1
#            receptor-neuron partner) / other; axon sites (<= 400 per PN, seeded).
#   rows     up to 300 AL synapse rows per PN with every point the table holds: FAFB x,y,z (+ prepost, connector_id tabulated);
#            BANC presyn_xyz, X,Y,Z (row point) and postsyn_xyz. BANC voxel -> nm: 16, 16, 45 (f3r_read_synapses).
#   DCVs     the PN's own detections (f3r_read_detections(np = FALSE): one point per 3D detection, its largest section); sets
#            np (triage NP-DCV call), non (not NP), all.
# NULL (uniform in the PN's own cytoplasm, compartment-matched). The PN's SWC is cut into <= 100 nm pieces with volume
#   pi r^2 len (r interpolated; r <= 1 nm imputed from the nearest node with a radius, as al_glom_lr_calibre.R). Each DCV takes
#   the label of its nearest node (axon 2, dendrite 3, other); per label, M x n DCVs points are drawn uniformly in that label's
#   cable volume (piece by volume, uniform along it, uniform in its disc). The null histogram per simulated point x n_set gives
#   the expected count of a set at each distance if its DCVs were spread uniformly through the same compartment's cytoplasm.
# OUTPUT (per PN, so CIs can be taken over PNs downstream; bins 25 nm to 1.5 um)
#   DIR/al_tbar_distance_hist_<ds>.csv.gz   dataset, pre, cls, point, set (np/non/all/null), bin (lower edge, nm), count, n_q
#                                  (null counts are per simulated point; multiply by n_set_<set>)
#   DIR/al_tbar_distance_pn_<ds>.csv        per PN: status, n DCVs per set and label, n_sim, capped queries
#   DIR/al_tbar_distance_points_<ds>.csv    BANC point separations per row (presyn-postsyn, presyn-X, X-postsyn; nm) summary; FAFB prepost table
#   Rscript al_pn_load_tbar_dcv_distance.R --sites tdd_sites.csv.gz --dataset fafb|banc --out DIR
source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
suppressMessages({ library(dplyr); library(arrow); library(data.table); library(nabor) })
source(Sys.getenv("F3R_HELPER", "R/process/synapse_dcv_load.R"))
args <- commandArgs(TRUE); .arg <- function(k, d = NULL) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
DS <- .arg("dataset"); OUT <- .arg("out", "."); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
D1 <- dcv_o2_root()
SWC_DIR <- list(fafb = Sys.getenv("F3R_FAFB_SWC", file.path(D1, "fig3_np_rebuild", "run_final_20261107", "wt", "data", "fafb", "swc_cache")),
                banc = dcv_connectome_path("banc/banc_888/banc_banc_space_split_swc"))
SWC_FMT <- c(fafb = "%s.swc", banc = "%s_split.swc")
BIN <- 25; RMAX <- 1500; KCAP <- 2048L; M <- 10L; PIECE_NM <- 100; NROW <- 300L; set.seed(7)
t0 <- Sys.time(); .t <- function() round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
s <- fread(.arg("sites"), colClasses = list(character = c("pre", "tbar_id")))[dataset == DS]; stopifnot(nrow(s) > 0)
ids <- unique(s$pre)
det <- as.data.table(f3r_read_detections(DS, ids, np = FALSE)); setkey(det, root)
message(.t(), " min: ", nrow(det), " detections (", sum(det$is_np), " NP) on ", uniqueN(det$root), " of ", length(ids), " PNs")
# synapse rows with every point the table holds (AL rows only)
p <- f3r_paths(DS)
if (DS == "fafb") {
  rw <- arrow::open_dataset(p$syn) %>% dplyr::filter(pre %in% ids) %>%
    dplyr::transmute(pre, post, connector_id, prepost, neuropil, x = as.numeric(x), y = as.numeric(y), z = as.numeric(z)) %>% dplyr::collect() %>% as.data.table()
  ptab <- rw[, .N, by = .(prepost)][, .(what = paste0("prepost=", prepost), value = N)]
  ptab <- rbind(ptab, data.table(what = c("rows", "dup_connector_id"), value = c(nrow(rw), sum(duplicated(rw$connector_id)))))
  rw <- rw[pre != post & grepl("^AL", neuropil)]
  rw <- rw[, .SD[sample.int(.N, min(.N, NROW))], by = pre]
  RP <- list(row = rw[, .(pre, x, y, z)])
} else {
  rw <- arrow::open_dataset(p$syn) %>% dplyr::mutate(pre = as.character(pre_root_id), post = as.character(post_root_id)) %>%
    dplyr::filter(pre %in% ids) %>% dplyr::select(pre, post, neuropil, presyn_x, presyn_y, presyn_z, X, Y, Z, postsyn_x, postsyn_y, postsyn_z) %>%
    dplyr::collect() %>% as.data.table()
  rw <- rw[pre != post & grepl("^AL", neuropil)]
  rw <- rw[, .SD[sample.int(.N, min(.N, NROW))], by = pre]
  sc <- c(16, 16, 45); mk <- function(a) data.table(pre = rw$pre, x = rw[[a[1]]] * sc[1], y = rw[[a[2]]] * sc[2], z = rw[[a[3]]] * sc[3])
  RP <- list(presyn = mk(c("presyn_x", "presyn_y", "presyn_z")), row = mk(c("X", "Y", "Z")), postsyn = mk(c("postsyn_x", "postsyn_y", "postsyn_z")))
  dd <- function(a, b) sqrt(rowSums((as.matrix(RP[[a]][, .(x, y, z)]) - as.matrix(RP[[b]][, .(x, y, z)]))^2))
  sep <- list(presyn_postsyn = dd("presyn", "postsyn"), presyn_row = dd("presyn", "row"), row_postsyn = dd("row", "postsyn"))
  ptab <- rbindlist(lapply(names(sep), function(n) data.table(what = paste0(n, "_q", c(10, 25, 50, 75, 90)), value = stats::quantile(sep[[n]], c(.1, .25, .5, .75, .9), names = FALSE))))
  ptab <- rbind(ptab, data.table(what = "rows", value = nrow(rw)))
}
message(.t(), " min: ", nrow(rw), " AL rows sampled")
read_swc <- function(path) {
  l <- readLines(path, warn = FALSE); l <- l[!grepl("^\\s*#", l) & nzchar(trimws(l))]
  w <- fread(text = l, header = FALSE)[, 1:7]; setnames(w, c("node", "lab", "x", "y", "z", "r", "par")); w <- swc_prune_table(w)
  pi_ <- match(w$par, w$node); xyz <- as.matrix(w[, .(x, y, z)]); rad <- as.numeric(w$r); miss <- !is.finite(rad) | rad <= 1
  if (all(miss)) stop("no SWC radius on any node")
  if (any(miss)) rad[miss] <- rad[!miss][as.integer(nabor::knn(xyz[!miss, , drop = FALSE], xyz[miss, , drop = FALSE], k = 1)$nn.idx[, 1])]
  list(lab = as.integer(w$lab), xyz = xyz, rad = rad, pi = pi_)
}
grp <- function(lab) fifelse(lab == 2L, "axon", fifelse(lab == 3L, "dendrite", "other"))
simulate <- function(S, n_by) {           # uniform points in each label group's cable volume
  ch <- which(!is.na(S$pi)); a <- S$xyz[ch, , drop = FALSE]; b <- S$xyz[S$pi[ch], , drop = FALSE]; L <- sqrt(rowSums((a - b)^2))
  ok <- L > 0; ch <- ch[ok]; a <- a[ok, , drop = FALSE]; b <- b[ok, , drop = FALSE]; L <- L[ok]
  k <- pmax(1L, as.integer(ceiling(L / PIECE_NM))); e <- rep(seq_along(ch), k); j <- seq_along(e) - rep(cumsum(k) - k, k)
  r0 <- S$rad[ch][e]; r1 <- S$rad[S$pi[ch]][e]; lp <- L[e] / k[e]; vol <- pi * ((r0 + r1) / 2)^2 * lp; g <- grp(S$lab[ch][e])
  out <- list()
  for (gg in names(n_by)) { n <- n_by[[gg]]; w <- which(g == gg); if (!n || !length(w)) next
    pk <- w[sample.int(length(w), n, replace = TRUE, prob = vol[w])]; ee <- e[pk]
    u <- (j[pk] - stats::runif(n)) / k[ee]; dir <- (b[ee, , drop = FALSE] - a[ee, , drop = FALSE]) / L[ee]
    P <- a[ee, , drop = FALSE] + (b[ee, , drop = FALSE] - a[ee, , drop = FALSE]) * u
    v <- matrix(stats::rnorm(3 * n), n); v <- v - rowSums(v * dir) * dir; v <- v / sqrt(rowSums(v^2))
    rr <- (S$rad[ch][ee] + (S$rad[S$pi[ch]][ee] - S$rad[ch][ee]) * u) * sqrt(stats::runif(n))
    out[[gg]] <- P + v * rr }
  do.call(rbind, out)
}
hist_of <- function(D, Q) {               # counts of D within RMAX of each query, by 25-nm bin, summed over queries
  if (is.null(D) || !nrow(D) || !nrow(Q)) return(list(h = numeric(RMAX / BIN), capped = 0L))
  kk <- min(nrow(D), KCAP); nn <- nabor::knn(D, Q, k = kk, radius = RMAX); d <- nn$nn.dists[nn$nn.idx > 0]
  list(h = tabulate(floor(d / BIN) + 1L, nbins = RMAX / BIN), capped = sum(rowSums(nn$nn.idx > 0) >= kk & nrow(D) > kk)) }
HB <- list(); PN <- list()
for (i in seq_along(ids)) { id <- ids[i]; q <- s[pre == id]; d <- det[.(id), nomatch = 0L]
  f <- file.path(SWC_DIR[[DS]], sprintf(SWC_FMT[[DS]], id)); st <- "ok"
  S <- if (file.exists(f)) tryCatch(read_swc(f), error = function(e) NULL) else NULL
  if (is.null(S)) st <- "no_swc"
  sets <- list(np = d[is_np %in% TRUE], non = d[!(is_np %in% TRUE)], all = d)
  SIM <- NULL; nby <- c(axon = 0L, dendrite = 0L, other = 0L)
  if (!is.null(S) && nrow(d)) { lab <- S$lab[as.integer(nabor::knn(S$xyz, as.matrix(d[, .(x, y, z)]), k = 1)$nn.idx[, 1])]
    tb <- table(factor(grp(lab), names(nby))); nby <- M * as.integer(tb); names(nby) <- names(tb)
    SIM <- tryCatch(simulate(S, as.list(nby)), error = function(e) { st <<- paste("sim_error:", conditionMessage(e)); NULL }) }
  Qs <- c(split(q[, .(x, y, z)], q$cls), lapply(RP, function(r) r[pre == id, .(x, y, z)])); names(Qs)[(length(Qs) - length(RP) + 1):length(Qs)] <- paste0("row_", names(RP))
  cap <- 0L
  for (qn in names(Qs)) { Q <- as.matrix(Qs[[qn]]); if (!nrow(Q)) next
    cls <- if (startsWith(qn, "row_")) "al_row" else qn; point <- if (startsWith(qn, "row_")) sub("^row_", "", qn) else "site"
    for (sn in names(sets)) { h <- hist_of(as.matrix(sets[[sn]][, .(x, y, z)]), Q); cap <- cap + h$capped
      HB[[length(HB) + 1]] <- data.table(dataset = DS, pre = id, cls = cls, point = point, set = sn, bin = (seq_along(h$h) - 1L) * BIN, count = h$h, n_q = nrow(Q)) }
    if (!is.null(SIM)) { h <- hist_of(SIM, Q); cap <- cap + h$capped
      HB[[length(HB) + 1]] <- data.table(dataset = DS, pre = id, cls = cls, point = point, set = "null", bin = (seq_along(h$h) - 1L) * BIN, count = h$h / nrow(SIM), n_q = nrow(Q)) } }
  PN[[i]] <- data.table(dataset = DS, pre = id, status = st, n_np = nrow(sets$np), n_non = nrow(sets$non), n_all = nrow(d), n_sim = if (is.null(SIM)) 0L else nrow(SIM),
                        sim_axon = nby[["axon"]], sim_dendrite = nby[["dendrite"]], sim_other = nby[["other"]], capped = cap)
  if (i %% 25 == 0) message(i, "/", length(ids), " PNs, ", .t(), " min") }
hb <- rbindlist(HB)[count > 0]; pn <- rbindlist(PN)
fwrite(hb, file.path(OUT, sprintf("al_tbar_distance_hist_%s.csv.gz", DS))); fwrite(pn, file.path(OUT, sprintf("al_tbar_distance_pn_%s.csv", DS)))
fwrite(cbind(dataset = DS, ptab), file.path(OUT, sprintf("al_tbar_distance_points_%s.csv", DS)))
message(DS, ": done ", .t(), " min; PNs ok ", sum(pn$status == "ok"), "/", nrow(pn), "; capped queries ", sum(pn$capped))
