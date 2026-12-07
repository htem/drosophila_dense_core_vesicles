#!/usr/bin/env Rscript
########################################################################
#### al_glom_lr_calibre.R -- cable geometry at every uniglomerular- ####
#### PN dendritic T-bar site: the calibre-matched expected NP-DCV    ####
#### load and the site's position in the tuft (O2)                   ####
########################################################################
# Figure 3m.
# WHY. The glomerulus PN -> RN fold compares RN T-bars with the same PN's other T-bars. If RN T-bars sit on cable of a
# different calibre (thicker or thinner twigs) they hold more or less cytoplasm within a few hundred nm, and a uniform
# NP-DCV density would give them a different load with no synapse-specific placement at all. This producer measures, per
# site, the load a uniform-by-volume NP-DCV density would give, using the PN's own SWC cable and radii.
# DEFINITIONS
#   cable     the PN's SWC (FAFB run_final_20261107/wt/data/fafb/swc_cache/<id>.swc; BANC banc_888 split SWC, nm), radii
#             with r <= 1 nm imputed from the nearest node with a radius (as R/process/tbar_bands_measure.R). Every edge is
#             cut into pieces of <= PIECE_NM (100 nm); a piece holds pi r^2 len of cytoplasm (r interpolated).
#   K250      sum over pieces within 2 um of the site of vol (um^3) x exp(-d / 250 nm): the expected load_250 per unit
#             NP-DCV density (load_250 = sum exp(-d / 250 nm) over own NP-DCVs). Within one PN the density cancels in any
#             RN / other ratio, so O/E = load_250 / K250 is the calibre-matched load.
#   vol1      cable volume (um^3) within 1 um of the site.
#   node      nearest SWC node: d_node (nm), r_node (nm), lab_node, geo_um (geodesic from the SWC root), leaf_um (geodesic to
#             the nearest terminal node), bp_um (geodesic to the nearest branch point).
# RUN (O2; source O2 script r_env.sh): Rscript al_glom_lr_calibre.R --sites glr_sites.csv.gz --dataset fafb|banc --out DIR
#   sites: dataset, pre, tbar_id, x, y, z (nm), from data/cache/al_tbar_load/al_tbar_load_load_sites_<ds>.csv.gz (uPN dendrite)
#   -> DIR/al_glom_lr_calibre_<ds>.csv.gz, DIR/al_glom_lr_calibre_<ds>_status.csv
source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
suppressPackageStartupMessages({ library(data.table); library(nabor); library(igraph) })
args <- commandArgs(TRUE); .arg <- function(k, d = NULL) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
DS <- .arg("dataset"); OUT <- .arg("out", "."); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
D1 <- dcv_o2_root()
SWC_DIR <- list(fafb = Sys.getenv("F3R_FAFB_SWC", file.path(D1, "fig3_np_rebuild", "run_final_20261107", "wt", "data", "fafb", "swc_cache")),
                banc = dcv_connectome_path("banc/banc_888/banc_banc_space_split_swc"))
SWC_FMT <- c(fafb = "%s.swc", banc = "%s_split.swc")
PIECE_NM <- 100; LAMBDA <- 250; R_K <- 2000; K_MAX <- 6000L
s <- fread(.arg("sites"), colClasses = list(character = c("pre", "tbar_id")))[dataset == DS]
stopifnot(nrow(s) > 0)

read_swc <- function(path) {
  l <- readLines(path, warn = FALSE); l <- l[!grepl("^\\s*#", l) & nzchar(trimws(l))]
  w <- fread(text = l, header = FALSE)[, 1:7]; setnames(w, c("node", "lab", "x", "y", "z", "r", "par")); w <- swc_prune_table(w)
  pi_ <- match(w$par, w$node); root <- which(is.na(pi_))
  if (length(root) != 1) stop(length(root), " roots")
  xyz <- as.matrix(w[, .(x, y, z)]); rad <- as.numeric(w$r); miss <- !is.finite(rad) | rad <= 1
  if (all(miss)) stop("no SWC radius on any node")
  if (any(miss)) rad[miss] <- rad[!miss][as.integer(nabor::knn(xyz[!miss, , drop = FALSE], xyz[miss, , drop = FALSE], k = 1)$nn.idx[, 1])]
  list(lab = as.integer(w$lab), xyz = xyz, rad = rad, miss = miss, pi = pi_, root = root)
}

one <- function(id, q) {
  f <- file.path(SWC_DIR[[DS]], sprintf(SWC_FMT[[DS]], id))
  if (!file.exists(f)) { warning("no SWC for ", id, " (", f, "): sites get NA geometry"); return(list(res = NULL, st = data.table(pre = id, status = "no_swc"))) }
  S <- read_swc(f); n <- nrow(S$xyz); ch <- which(!is.na(S$pi))
  a <- S$xyz[ch, , drop = FALSE]; b <- S$xyz[S$pi[ch], , drop = FALSE]; L <- sqrt(rowSums((a - b)^2))
  k <- pmax(1L, as.integer(ceiling(L / PIECE_NM))); e <- rep(seq_along(ch), k); j <- seq_along(e) - rep(cumsum(k) - k, k)
  t <- (j - 0.5) / k[e]; P <- a[e, , drop = FALSE] + (b[e, , drop = FALSE] - a[e, , drop = FALSE]) * t
  pr <- S$rad[ch][e] + (S$rad[S$pi[ch]][e] - S$rad[ch][e]) * t
  vol <- pi * pr^2 * (L[e] / k[e]) / 1e9                                       # um^3
  Q <- as.matrix(q[, .(x, y, z)])
  kk <- min(K_MAX, nrow(P)); nn <- nabor::knn(P, Q, k = kk, radius = R_K)
  idx <- nn$nn.idx; dd <- nn$nn.dists; hit <- idx > 0
  V <- matrix(0, nrow(idx), ncol(idx)); V[hit] <- vol[idx[hit]]
  K250 <- rowSums(V * exp(-dd / LAMBDA) * hit); vol1 <- rowSums(V * (dd <= 1000) * hit)
  capped <- rowSums(hit) >= kk & nrow(P) > kk
  g <- graph_from_edgelist(cbind(ch, S$pi[ch]), directed = FALSE); g <- add_vertices(g, max(0, n - vcount(g)))
  E(g)$weight <- pmax(L / 1000, 1e-9)
  geo <- as.numeric(distances(g, v = S$root, weights = E(g)$weight))
  deg <- degree(g); leaves <- setdiff(which(deg == 1), S$root); bps <- which(deg >= 3)
  msrc <- function(src) { if (!length(src)) return(rep(NA_real_, n)); h <- add_vertices(g, 1); v0 <- vcount(h)
    h <- add_edges(h, as.vector(rbind(v0, src)), attr = list(weight = rep(1e-9, length(src))))
    as.numeric(distances(h, v = v0, weights = E(h)$weight))[seq_len(n)] }
  leaf <- msrc(leaves); bp <- msrc(bps)
  nd <- nabor::knn(S$xyz, Q, k = 1); ni <- as.integer(nd$nn.idx[, 1])
  res <- q[, .(dataset, pre, tbar_id, K250, vol1, capped, d_node = nd$nn.dists[, 1], r_node = S$rad[ni], r_imp = S$miss[ni],
               lab_node = S$lab[ni], geo_um = geo[ni], leaf_um = leaf[ni], bp_um = bp[ni])]
  list(res = res, st = data.table(pre = id, status = "ok", nodes = n, pieces = nrow(P), sites = nrow(q),
                                  med_d_node = median(res$d_node), n_capped = sum(capped), imp_nodes = mean(S$miss)))
}
t0 <- Sys.time(); ids <- unique(s$pre); R <- vector("list", length(ids)); ST <- R
for (i in seq_along(ids)) { o <- tryCatch(one(ids[i], s[pre == ids[i]]), error = function(e) { warning("FAILED ", ids[i], ": ", conditionMessage(e))
    list(res = NULL, st = data.table(pre = ids[i], status = paste("error:", conditionMessage(e)))) })
  R[[i]] <- o$res; ST[[i]] <- o$st
  if (i %% 25 == 0) message(i, "/", length(ids), " PNs, ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min") }
res <- rbindlist(R); st <- rbindlist(ST, fill = TRUE)
fwrite(res, file.path(OUT, sprintf("al_glom_lr_calibre_%s.csv.gz", DS))); fwrite(st, file.path(OUT, sprintf("al_glom_lr_calibre_%s_status.csv", DS)))
message(DS, ": ", nrow(res), " of ", nrow(s), " sites; PNs ok ", sum(st$status == "ok"), "/", nrow(st),
        "; median site-to-node ", round(median(res$d_node)), " nm; capped ", sum(res$capped))
