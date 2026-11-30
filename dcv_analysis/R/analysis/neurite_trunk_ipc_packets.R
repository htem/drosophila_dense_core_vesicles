########################################################################
#### neurite_trunk_ipc_packets.R -- are the big NP-DCV packets of the    ####
#### insulin-producing cells locally regular, and does their spacing  ####
#### grow with distance from the soma? (figure 3 row 2, 2026-11-10)   ####
########################################################################
#
# Formalises an exploratory check (big IPC packets ~21 um apart, locally more regular
# than random in 12/14 IPCs, CV2 0.71 vs 0.94, sign p 0.006; spacing grows with distance). Static EM: positions only.
#
# PACKETS are the local-trend packets of R/analysis/neurite_trunk_waves.R (functions loaded from that file, never copied):
# Gaussian KDE (SD 0.5 um) peaks >= 2.5x the neuron's own 25-um-FWHM trend intensity with >= 4 NP-DCVs within +- 0.5 um.
# The trend intensity below repeats the 7 lines of one() that build `lam`; the script STOPS unless its packet count and
# CV2 reproduce the waves table for every neuron that table has (primary-neurite level).
# Per neuron (>= 3 packets): CV2 = mean 2|d_i+1 - d_i| / (d_i+1 + d_i) of successive spacings, against two nulls:
#   hard-core  the same number of packets uniform on [0, L] with spacings >= 1 um (as the waves table; B = 999)
#   trend      NP-DCVs redrawn from the neuron's own trend intensity, packets re-called (B = 99): keeps the
#              soma-to-arbour gradient, so it asks whether packets are more regular than the gradient makes them
# spacing growth: Spearman rho of successive spacing vs its midpoint (distance from the soma edge), observed vs the
# trend null (same draws). Cohort sign tests: share of neurons with CV2 below the null median (one-sided binomial vs
# 0.5), share with rho above the null median.
# LEVELS: trunk (X 0.17; the coordinator's check was on the trunk) and primary neurite (X_pn 0.03), FAFB and BANC.
#
#   Rscript R/analysis/neurite_trunk_ipc_packets.R
# Inputs: data/derived/neurite_trunk/trunk_{dcv,neurons}_{fafb,banc}*.{parquet,csv} (trunk, named subset) and
# data/cache/primary_neurite/<ds>/ (primary neurite; O2 $DCV_SSL_DATA1/f3r_trunk/<ds>_pn). Types: TYPES below. The BANC trunk
# table is read from a snappy copy (data/cache/primary_neurite/banc/trunk_dcv_banc_named_snappy.parquet = pyarrow rewrite of
# the tracked zstd file) because the laptop's R arrow is built without zstd.
# Writes data/derived/neurite_trunk/ipc_packets_per_neuron.csv, ipc_packets_summary.csv, ipc_packets_positions.csv.

suppressPackageStartupMessages({ library(data.table); library(arrow) })
set.seed(20261110)
WAVES <- "R/analysis/neurite_trunk_waves.R"
ex <- parse(WAVES, keep.source = TRUE)
txt <- vapply(attr(ex, "srcref"), function(s) paste(as.character(s), collapse = "\n"), "")
stop_at <- which(grepl("^t0 <- Sys.time\\(\\)", txt))[1]
lib <- seq_len(stop_at - 1L)
lib <- lib[!grepl("commandArgs|Sys.getenv|dir.create|args\\[", txt[lib])]
for (k in lib) eval(ex[[k]], envir = globalenv())
stopifnot(exists("local_packets"), exists("cv2_of"), exists("hardcore_uniform"), exists("freq_grid"))
B_HC <- 999L; B_TR <- 99L
TYPES <- c("m_NSC_DILP", "m_NSC_DH44", "l_NSC_CRZ")   # IPCs and the two other median/lateral neurosecretory types
OUTD <- "data/derived/neurite_trunk"

trend_of <- function(x, L) {                       # = neurite_trunk_waves.R one(): sg ... lam, cdf, rtrend
  Fg <- freq_grid(L); sg <- (seq_len(Fg$M) - 0.5) * DELTA
  sd_tr <- TREND_FWHM / (2 * sqrt(2 * log(2)))
  cnt <- tabulate(pmin(Fg$M, floor(x / DELTA) + 1L), nbins = Fg$M)
  kern <- stats::dnorm(seq(-4 * sd_tr, 4 * sd_tr, by = DELTA), 0, sd_tr)
  lam <- stats::filter(c(numeric(length(kern)), cnt, numeric(length(kern))), kern, sides = 2)
  lam <- as.numeric(lam[length(kern) + seq_len(Fg$M)])
  lam <- pmax(lam / (stats::pnorm(L, sg, sd_tr) - stats::pnorm(0, sg, sd_tr)), 0)
  cdf <- cumsum(lam) / sum(lam)
  list(lam_fun = function(v) lam[pmin(Fg$M, pmax(1L, floor(v / DELTA) + 1L))],
       rtrend = function(n) { i <- findInterval(stats::runif(n), c(0, cdf), rightmost.closed = TRUE)
         pmin(pmax((pmin(i, Fg$M) - stats::runif(n)) * DELTA, 0), L - 1e-9) })
}
sp_rho <- function(p) {
  if (length(p) < 4) return(NA_real_)
  p <- sort(p); d <- diff(p); m <- (p[-1] + p[-length(p)]) / 2
  suppressWarnings(stats::cor(d, m, method = "spearman"))
}
one_ipc <- function(id, x, L) {
  set.seed(as.integer(substr(id, nchar(id) - 8L, nchar(id))))
  x <- sort(pmin(pmax(x, 0), L - 1e-9)); N <- length(x)
  tr <- trend_of(x, L)
  lp <- local_packets(x, L, tr$lam_fun)
  xs <- sort(x); npk <- findInterval(lp + LP_WIN / 2, xs) - findInterval(lp - LP_WIN / 2, xs)
  cv2 <- cv2_of(lp); rho <- sp_rho(lp)
  hc <- if (length(lp) >= 3) vapply(seq_len(B_HC), function(b) { q <- hardcore_uniform(length(lp), L, LP_HARD)
    if (is.null(q)) NA_real_ else cv2_of(q) }, 0) else NA_real_
  trd <- lapply(seq_len(B_TR), function(b) { xt <- sort(tr$rtrend(N)); lt <- trend_of(xt, L)
    q <- local_packets(xt, L, lt$lam_fun); c(n = length(q), cv2 = cv2_of(q), rho = sp_rho(q)) })
  TR <- do.call(rbind, trd)
  pv_lo <- function(nul, o) if (is.finite(o) && any(is.finite(nul))) (1 + sum(nul <= o, na.rm = TRUE)) / (1 + sum(is.finite(nul))) else NA_real_
  pv_hi <- function(nul, o) if (is.finite(o) && any(is.finite(nul))) (1 + sum(nul >= o, na.rm = TRUE)) / (1 + sum(is.finite(nul))) else NA_real_
  list(row = data.table(id = id, n = N, L = L, n_lpk = length(lp),
    lpk_n_median = if (length(lp)) stats::median(npk) else NA_real_,
    lpk_spacing_median_um = if (length(lp) >= 2) stats::median(diff(lp)) else NA_real_,
    cv2 = cv2, cv2_hc_median = stats::median(hc, na.rm = TRUE), p_cv2_hc = pv_lo(hc, cv2),
    cv2_trend_median = stats::median(TR[, "cv2"], na.rm = TRUE), n_lpk_trend_median = stats::median(TR[, "n"]),
    p_cv2_trend = pv_lo(TR[, "cv2"], cv2),
    rho_spacing_distance = rho, rho_trend_median = stats::median(TR[, "rho"], na.rm = TRUE), p_rho_trend = pv_hi(TR[, "rho"], rho)),
    pos = if (length(lp)) data.table(id = id, s_um = lp, n_dcv = npk) else NULL)
}

annot_banc <- function() {
  A <- as.data.table(arrow::read_feather("data/banc/banc_888_annotations_cache.feather",
                                         col_select = c("root_id", "fafb_cell_type")))
  A[, id := as.character(root_id)][, .(id, fafb_cell_type)]
}
AB <- annot_banc()
inputs <- list(
  list(ds = "fafb", level = "trunk", dcv = file.path(OUTD, "trunk_dcv_fafb_named.parquet"), neu = file.path(OUTD, "trunk_neurons_fafb.csv")),
  list(ds = "banc", level = "trunk", dcv = "data/cache/primary_neurite/banc/trunk_dcv_banc_named_snappy.parquet", neu = file.path(OUTD, "trunk_neurons_banc.csv")),
  list(ds = "fafb", level = "primary_neurite", dcv = "data/cache/primary_neurite/fafb/trunk_dcv_fafb.parquet", neu = file.path(OUTD, "trunk_neurons_pn_fafb.csv"),
       waves = file.path(OUTD, "trunk_waves_pn_fafb.csv")),
  list(ds = "banc", level = "primary_neurite", dcv = "data/cache/primary_neurite/banc/trunk_dcv_banc.parquet", neu = "data/cache/primary_neurite/banc/trunk_neurons_banc.csv",
       waves = "data/cache/primary_neurite/banc/trunk_waves_banc.csv"))
ROWS <- list(); POS <- list()
for (inp in inputs) {
  N <- fread(inp$neu, colClasses = c(id = "character"))
  if (inp$ds == "banc") { N <- merge(N, AB, by = "id", all.x = TRUE); N[, type := fifelse(is.na(fafb_cell_type) | fafb_cell_type == "", cell_type, fafb_cell_type)] } else N[, type := cell_type]
  N <- N[type %in% TYPES & cohort == TRUE]
  d <- as.data.table(arrow::read_parquet(inp$dcv, col_select = c("id", "s_um"))); d[, id := as.character(id)]
  d <- d[id %in% N$id]
  if (!all(N$id %in% d$id)) warning(sprintf("ipc_packets %s %s: %d cohort neurons of the types have no DCV rows -- SKIPPED",
                                            inp$ds, inp$level, sum(!N$id %in% d$id)), call. = FALSE)
  N <- N[id %in% d$id]
  dl <- split(d$s_um, d$id)
  R <- parallel::mclapply(N$id, function(i) one_ipc(i, dl[[i]], N[id == i]$trunk_len_um), mc.cores = as.integer(Sys.getenv("F3R_IPC_CORES", "8")))
  rw <- rbindlist(lapply(R, `[[`, "row")); rw <- merge(N[, .(id, type, side)], rw, by = "id")
  rw[, `:=`(dataset = inp$ds, level = inp$level)]
  if (!is.null(inp$waves) && file.exists(inp$waves)) {          # reproduce the waves table exactly
    W <- fread(inp$waves, colClasses = c(id = "character"))[, .(id, n_lpk_w = n_lpk, cv2_w = cv2)]
    chk <- merge(rw[, .(id, n_lpk, cv2)], W, by = "id")
    bad <- chk[n_lpk != n_lpk_w | (is.finite(cv2) & abs(cv2 - cv2_w) > 1e-9)]
    if (nrow(bad)) stop(sprintf("ipc_packets: %d of %d neurons do not reproduce the waves table's local packets", nrow(bad), nrow(chk)))
    message(sprintf("ipc_packets %s %s: local packets reproduce the waves table for %d neurons", inp$ds, inp$level, nrow(chk)))
  }
  ROWS[[length(ROWS) + 1L]] <- rw
  ps <- rbindlist(lapply(R, `[[`, "pos")); if (nrow(ps)) { ps[, `:=`(dataset = inp$ds, level = inp$level)]; POS[[length(POS) + 1L]] <- ps }
}
RW <- rbindlist(ROWS, fill = TRUE)
fwrite(RW, file.path(OUTD, "ipc_packets_per_neuron.csv"))
fwrite(rbindlist(POS), file.path(OUTD, "ipc_packets_positions.csv"))
sgn <- function(k, n) if (n > 0) stats::pbinom(k - 1, n, 0.5, lower.tail = FALSE) else NA_real_
S <- RW[, {
  q <- .SD[is.finite(cv2)]; r <- .SD[is.finite(rho_spacing_distance)]
  k_hc <- sum(q$cv2 < q$cv2_hc_median); qt <- q[is.finite(cv2_trend_median)]; k_tr <- sum(qt$cv2 < qt$cv2_trend_median)
  rt <- r[is.finite(rho_trend_median)]; k_rho <- sum(rt$rho_spacing_distance > rt$rho_trend_median)
  lapply(list(n_neurons = .N, n_ge3_packets = nrow(q), lpk_median = as.numeric(stats::median(n_lpk)), lpk_n_median = stats::median(lpk_n_median, na.rm = TRUE),
       spacing_median_um = stats::median(lpk_spacing_median_um, na.rm = TRUE),
       cv2_median = stats::median(q$cv2), cv2_hc_null_median = stats::median(q$cv2_hc_median), k_below_hc = k_hc, p_sign_hc = sgn(k_hc, nrow(q)),
       n_trend = nrow(qt), cv2_trend_null_median = stats::median(qt$cv2_trend_median), k_below_trend = k_tr, p_sign_trend = sgn(k_tr, nrow(qt)),
       n_rho = nrow(rt), rho_median = stats::median(rt$rho_spacing_distance), rho_trend_null_median = stats::median(rt$rho_trend_median),
       k_rho_above_trend = k_rho, p_sign_rho = sgn(k_rho, nrow(rt)),
       k_rho_positive = sum(r$rho_spacing_distance > 0), p_sign_rho0 = sgn(sum(r$rho_spacing_distance > 0), nrow(r))), as.numeric)
}, by = .(dataset, level, type)]
fwrite(S, file.path(OUTD, "ipc_packets_summary.csv"))
print(S[type == "m_NSC_DILP"])
