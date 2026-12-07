########################################################################
#### Exact neurite volume per compartment: truncated-cone sum over   ####
#### skeleton edges (Figure 3c)                                      ####
########################################################################
# Exact, unlike the estimate in R/analysis/compartment_volume.R (cable_c x pi x r_med,c^2): the frustum sum over every edge of the
# split skeleton, V_c = sum over edges of pi / 3 x L x (r1^2 + r1 r2 + r2^2), with the edge cut into the same 0.5 um pieces
# and the same KEEP mask as R/process/compartment_shares_measure.R (pieces > 5 um geodesic AND > 10 um Euclidean from
# the SWC root are neurite; the rest is the soma zone, whose volume is the soma export's and is not summed here). A piece's
# compartment is its distal node's label (2 axon, 3 dendrite, 4 linker, 7 primary neurite, other = undetermined). Radii are
# the SWC radius column (nm), interpolated linearly along the edge, floored at 10 nm as in pieces_of(); each piece is a
# frustum between its two end radii, so the piece sum equals the edge's frustum exactly (bar the floor).
# Also written per compartment: cable and the cable-weighted mean r^2 (the r_med^2 estimate's missing factor).
#
#   O2:  Rscript R/process/compartment_cone_volume.R <ids.txt> <out.csv> [ncores]     (BANC split SWCs, nm)
source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
source("R/startup/swc_prune.R")  # DCV_TWIG_PRUNE_UM: short terminal twigs off at the read
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
IDS <- readLines(args[1]); OUT <- args[2]; NC <- if (length(args) > 2) as.integer(args[3]) else 1L
SWC <- Sys.getenv("F3R_BANC_SWC", dcv_connectome_path("banc/banc_888/banc_banc_space_split_swc"))
PIECE_UM <- 0.5; PERI_UM <- 5; SOMA_EUC_UM <- 10; R_FLOOR_NM <- 10
LAB <- c(`2` = "axon", `3` = "dendrite", `4` = "linker", `7` = "primary_neurite")

read_swc <- function(path) {
  l <- readLines(path, warn = FALSE)
  l <- l[!grepl("^\\s*#", l) & nzchar(trimws(l))]
  w <- data.table::fread(text = l, header = FALSE)
  w <- w[, 1:7]; data.table::setnames(w, c("node", "lab", "x", "y", "z", "r", "par")); w <- swc_prune_table(w)
  pi <- match(w$par, w$node)
  root <- which(is.na(pi))
  if (length(root) != 1) stop(length(root), " roots")
  list(lab = as.integer(w$lab), xyz = as.matrix(w[, .(x, y, z)]), rad = as.numeric(w$r), pi = pi, root = root)
}

one <- function(rid) {
  f <- file.path(SWC, sprintf("%s_split.swc", rid))
  if (!file.exists(f)) return(data.table(id = rid, status = "no swc"))
  S <- tryCatch(read_swc(f), error = function(e) NULL)
  if (is.null(S) || nrow(S$xyz) < 2) return(data.table(id = rid, status = "bad swc"))
  ch <- which(!is.na(S$pi))
  a <- S$xyz[ch, , drop = FALSE]; b <- S$xyz[S$pi[ch], , drop = FALSE]
  L <- sqrt(rowSums((a - b)^2)) / 1000
  g <- igraph::graph_from_edgelist(cbind(ch, S$pi[ch]), directed = FALSE)
  g <- igraph::add_vertices(g, max(0, nrow(S$xyz) - igraph::vcount(g)))
  geo <- as.numeric(igraph::distances(g, v = S$root, weights = pmax(L, 1e-9)))
  k <- pmax(1L, as.integer(ceiling(L / PIECE_UM)))
  e <- rep(seq_along(ch), k); j <- seq_along(e) - rep(cumsum(k) - k, k)
  t0 <- (j - 1) / k[e]; t1 <- j / k[e]; tm <- (j - 0.5) / k[e]
  P <- a[e, , drop = FALSE] + (b[e, , drop = FALSE] - a[e, , drop = FALSE]) * tm
  ra <- S$rad[ch][e]; rb <- S$rad[S$pi[ch]][e]
  r0 <- pmax(ra + (rb - ra) * t0, R_FLOOR_NM) / 1000; r1 <- pmax(ra + (rb - ra) * t1, R_FLOOR_NM) / 1000    # um
  len <- L[e] / k[e]
  pgeo <- geo[ch][e] + (geo[S$pi[ch]][e] - geo[ch][e]) * tm
  keep <- pgeo > PERI_UM & sqrt(colSums((t(P) - S$xyz[S$root, ])^2)) / 1000 > SOMA_EUC_UM
  vol <- pi / 3 * len * (r0^2 + r0 * r1 + r1^2)
  rm2 <- ((r0 + r1) / 2)^2
  comp <- unname(LAB[as.character(S$lab[ch][e])]); comp[is.na(comp)] <- "undetermined"
  out <- data.table(id = rid, status = "ok")
  for (cn in c(LAB, "undetermined")) {
    m <- keep & comp == cn
    out[, paste0("vol_", cn, "_um3") := sum(vol[m])]
    out[, paste0("cable_", cn, "_um") := sum(len[m])]
    out[, paste0("r2_", cn, "_um2") := if (any(m)) sum(rm2[m] * len[m]) / sum(len[m]) else NA_real_]
  }
  out
}

t0 <- Sys.time()
res <- parallel::mclapply(IDS, function(i) tryCatch(one(i), error = function(e) data.table(id = i, status = paste("error:", conditionMessage(e)))),
                          mc.cores = NC)
R <- rbindlist(res, fill = TRUE)
fwrite(R, OUT)
message(sprintf("compartment_cone_volume: %d ids, %d ok, %.1f min -> %s", length(IDS), sum(R$status == "ok"),
                as.numeric(difftime(Sys.time(), t0, units = "mins")), OUT))
