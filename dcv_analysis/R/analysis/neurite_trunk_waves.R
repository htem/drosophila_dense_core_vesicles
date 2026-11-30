########################################################################
#### neurite_trunk_waves.R -- packets, stream or speckle: per-neuron     ####
#### wave statistics of NP-DCV positions along the trunk (figure 3    ####
#### panel d)                                                        ####
########################################################################
#
# Runs on the shared format written by R/process/neurite_trunk_measure.R (trunk_neurons_<ds>.csv, trunk_dcv_<ds>.parquet,
# trunk_cable_<ds>.parquet), so FAFB and BANC go through the same code. Positions x_j in [0, L] (um from the soma
# exclusion edge). Static EM: everything here describes WHERE NP-DCVs sit, not how they move.
#
# PER NEURON
#  (a) clumping. g0 = pairs with |x_i - x_j| <= 0.5 um over the uniform-per-length expectation
#      N(N-1)/2 x (2 r L - r^2) / L^2 (exact on a segment). vmr = variance / mean of counts in 2-um bins.
#  (b) periodogram P(f) = |sum_j exp(2 pi i f x_j)|^2 / N for f from 3/L to 1/1.5 um^-1, step 1/(4L) (4x oversampled);
#      computed by FFT of counts on a 0.025-um grid (phase error <= 0.05 rad at 1/1.5 um^-1). f* = the frequency of the
#      largest excess of P over the mean of the packet-preserving null; wavelength = 1/f*; amplitude A = ML fit of
#      lambda(x) = mu (1 + A cos(2 pi f* x + phi)) on [0, L] (A in [0, 1); A_mom = 2 |sum exp| / N beside it).
#  (c) nulls, B (199) Monte-Carlo draws each, same N on the same trunk:
#      uni   uniform per length;
#      cal   density proportional to SWC cross-section (radius_swc^2 x piece length);
#      pp    PACKET-PRESERVING: packets are called on a Gaussian kernel density (bandwidth = kernel SD BW_UM, edge-
#            corrected) as local maxima >= FOLD x the trunk mean whose run above FOLD x mean (split at the minimum
#            between peaks) holds >= MIN_N DCVs; each packet keeps its DCVs' offsets from its centre (mean position),
#            centres are placed in random order, uniformly over the positions where the packet does not overlap one
#            already placed (hard core = packet extents) and lies inside [0, L]; unpacketed DCVs go uniformly.
#      trend LOCAL TREND: the observed intensity smoothed by a Gaussian of FWHM 25 um (edge-corrected), so a slow
#            soma-to-arbour gradient is not read as a long wave. Valid for wavelengths < ~12 um only (the smoother
#            removes waves shorter than ~25 um from the trend and keeps longer ones; its scores are restricted to
#            f >= 1/12 um^-1).
#      pptrend  both: packets kept and placed (no overlap) with centres and unpacketed DCVs drawn from the trend
#            intensity; wavelengths < 12 um. The trend null alone does not keep packets, so its p also responds to
#            clumping; pptrend is the periodicity test that survives both packets and slow gradients.
#      p_periodic_cal: max P over f >= 1/12 against the calibre null (does a calibre modulation, e.g. beads, carry the
#            short waves? it does not keep packets either).
#      periodicity_score = max_f P_obs / q95 of max_f P under pp (the max over f is the look-elsewhere correction);
#      p_periodic = (1 + #{null max >= obs}) / (B + 1). Whitened variant (`_w`): max_f P/mean_pp(f), same null.
#      Packet spacing: CV of the gaps between consecutive packet centres (>= 3 packets) against the CV of the centres
#      placed by the pp null (regular spacing = CV below its null; p_regular = share of null CV <= observed).
#      clump_score = g0 / q95 of g0 under uni; p_clump as above. g0_cal, g0_trend = g0 against the calibre and
#      local-trend nulls' means (a soma-to-arbour gradient alone raises g0 over uniform). The trend null does NOT keep
#      packets, so its periodicity p also responds to clumping; the pp null is the periodicity test.
#  (e) LOCAL regularity (ASB 2026-11-10): packets against the 25-um local trend (KDE SD 0.5 um, >= 4 NP-DCVs within
#      +- 0.5 um of the peak, peak >= 2.5x the local trend); CV2 of successive spacings = mean 2|d_i+1 - d_i| /
#      (d_i+1 + d_i) (>= 3 packets) against K packets placed uniformly with hard core 1 um (B draws); p_cv2 = share of
#      null CV2 <= observed (small = more regular than chance).
#  (f) gradient: ML slope b of an exponential intensity exp(b s) on [0, L]; grad_log2_fold = b L / ln 2 (density at the
#      distal end over the soma edge, log2); z_grad and two-sided p_grad against the uniform draws; prox_distal_ratio =
#      share in the first third / share in the last third. share_in_packets_null = the primary packet rule on 19
#      uniform placements.
#  (d) packet-call sensitivity (one parameter at a time, B_SENS draws): BW_UM 0.25 / 1, MIN_N 3 / 10, FOLD 2 / 5.
#
#   Rscript R/analysis/neurite_trunk_waves.R <ds> [<dir>]        dir default $DCV_SSL_DATA1/f3r_trunk/<ds>
# env F3R_WAVES_CORES (default 1), F3R_WAVES_B (199), F3R_WAVES_BSENS (99), F3R_WAVES_IDS (comma list, subset),
#     F3R_WAVES_SPECTRA (comma list of ids whose spectra are written; default: the named types below),
#     F3R_WAVES_OUT (output directory; default <dir>)
# OUTPUTS (in <dir>): trunk_waves_<ds>.csv (one row per cohort neuron), trunk_waves_packets_<ds>.csv (packet calls,
#     primary rule), trunk_waves_spectra_<ds>.csv.gz (f, P_obs and null mean / q95 per null, spectrum neurons),
#     trunk_waves_sens_<ds>.csv (packet-call sensitivity per neuron and variant).

source("R/startup/o2_paths.R")   # dcv_o2_path(): O2 copy, else the public copy
args <- commandArgs(TRUE)
ds <- if (length(args)) args[1] else "fafb"
D1 <- dcv_o2_root()
DIR <- if (length(args) > 1) args[2] else file.path(D1, "f3r_trunk", ds)
OUTD <- Sys.getenv("F3R_WAVES_OUT", DIR)                 # outputs (default beside the inputs)
dir.create(OUTD, showWarnings = FALSE, recursive = TRUE)
B <- as.integer(Sys.getenv("F3R_WAVES_B", "199"))
B_SENS <- as.integer(Sys.getenv("F3R_WAVES_BSENS", "99"))
CORES <- as.integer(Sys.getenv("F3R_WAVES_CORES", "1"))
DELTA <- 0.025; OVERS <- 4; F_MAX <- 1 / 1.5; F_MIN_PERIODS <- 3
G0_R <- 0.5; BIN_UM <- 2
BW_UM <- 0.5; FOLD <- 3; MIN_N <- 5
TREND_FWHM <- 25; TREND_LAMBDA_MAX <- 12
LP_BW <- 0.5; LP_FOLD <- 2.5; LP_MIN_N <- 4; LP_WIN <- 1; LP_HARD <- 1   # local-trend packets for CV2 (ASB 2026-11-10)
N_PKNULL <- 19                                                           # uniform draws for the null packet share
SENS <- list(bw0.25 = list(bw = 0.25, fold = FOLD, min_n = MIN_N), bw1 = list(bw = 1, fold = FOLD, min_n = MIN_N),
             min3 = list(bw = BW_UM, fold = FOLD, min_n = 3), min10 = list(bw = BW_UM, fold = FOLD, min_n = 10),
             fold2 = list(bw = BW_UM, fold = 2, min_n = MIN_N), fold5 = list(bw = BW_UM, fold = 5, min_n = MIN_N))
NAMED <- c("m_NSC_DILP", "m_NSC_DH44", "l_NSC_CRZ", "l_NSC_DH31", "DNc01", "DNc02", "s-LNv_a", "s-LNv_b", "l-LNv",
           "DN1a", "EPG", "CB1508", "FB1A", "lLN1_bc", "lLN2X12", "Dm3q")

suppressPackageStartupMessages({ library(data.table); library(arrow) })

# ------------------------------------------------------------------------------------------------------- spectra
freq_grid <- function(L) {
  M <- ceiling(L / DELTA)
  nf <- stats::nextn(OVERS * M)
  f <- (0:(nf - 1)) / (nf * DELTA)
  k <- which(f >= F_MIN_PERIODS / L & f <= F_MAX)
  list(M = M, nf = nf, f = f[k], k = k)
}
pgram <- function(x, Fg) {                     # |sum exp(2 pi i f x)|^2 / N on the grid's frequencies
  cnt <- tabulate(pmin(Fg$M, floor(x / DELTA) + 1L), nbins = Fg$M)
  z <- stats::fft(c(cnt, numeric(Fg$nf - Fg$M)))[Fg$k]
  # bin centres at (i - 0.5) DELTA: a constant phase, |.| unchanged
  Mod(z)^2 / length(x)
}
g0_of <- function(x, L, r = G0_R) {
  x <- sort(x); N <- length(x)
  obs <- sum(findInterval(x + r, x) - seq_len(N))
  exp_ <- N * (N - 1) / 2 * (2 * r * L - r^2) / L^2
  obs / exp_
}
vmr_of <- function(x, L) {
  nb <- floor(L / BIN_UM); if (nb < 3) return(NA_real_)
  cn <- tabulate(floor(x[x < nb * BIN_UM] / BIN_UM) + 1L, nbins = nb)
  stats::var(cn) / mean(cn)
}
amp_ml <- function(x, f, L) {
  th <- 2 * pi * f * x
  S <- sum(exp(1i * th)); N <- length(x)
  a0 <- min(0.95, 2 * Mod(S) / N); p0 <- -Arg(S)
  nll <- function(p) {
    A <- p[1]; ph <- p[2]
    I <- (sin(2 * pi * f * L + ph) - sin(ph)) / (2 * pi * f * L)
    v <- 1 + A * cos(th + ph)
    if (any(v <= 0) || 1 + A * I <= 0) return(1e10)
    -(sum(log(v)) - N * log(1 + A * I))
  }
  o <- stats::optim(c(a0, p0), nll, method = "L-BFGS-B", lower = c(0, -10), upper = c(0.999, 10))
  c(A = o$par[1], phi = o$par[2], A_mom = 2 * Mod(S) / N)
}

# ------------------------------------------------------------------------------------------------------- packets
kde_grid <- function(x, L, bw, step = 0.05) {
  g <- seq(step / 2, L, by = step)
  d <- numeric(length(g))
  for (xx in x) {                              # local window +- 5 bw
    lo <- max(1L, floor((xx - 5 * bw) / step)); hi <- min(length(g), ceiling((xx + 5 * bw) / step) + 1L)
    d[lo:hi] <- d[lo:hi] + stats::dnorm(g[lo:hi], xx, bw)
  }
  mass <- stats::pnorm(L, g, bw) - stats::pnorm(0, g, bw)    # edge correction
  list(g = g, d = d / mass)
}
call_packets <- function(x, L, bw = BW_UM, fold = FOLD, min_n = MIN_N) {
  x <- sort(x); N <- length(x)
  K <- kde_grid(x, L, bw); d <- K$d; g <- K$g
  thr <- fold * N / L
  n <- length(d)
  dp <- c(-Inf, d, -Inf)                       # pad so a maximum at either end of the trunk is a peak too
  pk <- which(dp[2:(n + 1)] >= dp[1:n] & dp[2:(n + 1)] > dp[3:(n + 2)])
  pk <- pk[d[pk] >= thr]
  if (!length(pk)) return(list(pk = data.table::data.table(), member = rep(0L, N)))
  above <- d >= thr
  run <- cumsum(c(TRUE, diff(above) != 0)); run[!above] <- 0L
  lo <- hi <- numeric(length(pk))
  for (i in seq_along(pk)) {
    r <- run[pk[i]]; idx <- which(run == r)
    lo[i] <- g[min(idx)]; hi[i] <- g[max(idx)]
  }
  for (i in seq_along(pk)[-1]) {               # peaks sharing a run: split at the minimum between them
    if (run[pk[i]] == run[pk[i - 1]]) {
      j <- pk[i - 1] - 1L + which.min(d[pk[i - 1]:pk[i]])
      hi[i - 1] <- g[j]; lo[i] <- g[j]
    }
  }
  member <- rep(0L, N); out <- list()
  k <- 0L
  for (i in seq_along(pk)) {
    w <- which(x >= lo[i] - 0.025 & x <= hi[i] + 0.025 & member == 0L)
    if (length(w) >= min_n) {
      k <- k + 1L; member[w] <- k
      out[[k]] <- data.table::data.table(packet = k, n_dcv = length(w), centre_um = mean(x[w]), peak_um = g[pk[i]],
                                         lo_um = min(x[w]), hi_um = max(x[w]), extent_um = max(x[w]) - min(x[w]),
                                         peak_density = d[pk[i]])
    }
  }
  list(pk = data.table::rbindlist(out), member = member)
}
spacing_cv <- function(cen) {
  if (length(cen) < 3) return(NA_real_)
  g <- diff(sort(cen)); stats::sd(g) / mean(g)
}
place_packets <- function(offs, L) {
  # Uniform over all non-overlapping placements of the packets' extents [c + min(off), c + max(off)] inside [0, L]:
  # packets in random order, the free length F = L - sum(extents) cut by K sorted uniforms (exact, no rejection).
  a <- vapply(offs, min, 0); b <- vapply(offs, max, 0); e <- b - a; K <- length(offs)
  Fr <- L - sum(e)
  if (Fr < 0) return(NULL)
  o <- sample.int(K)
  u <- sort(stats::runif(K, 0, Fr))
  start <- u + cumsum(c(0, e[o][-K]))
  cen <- numeric(K); cen[o] <- start - a[o]
  cen
}
pp_draw <- function(x, member, L) {
  K <- max(member)
  if (K == 0) return(list(x = stats::runif(length(x), 0, L), cen = numeric(0)))
  offs <- lapply(seq_len(K), function(k) { v <- x[member == k]; v - mean(v) })
  cen <- place_packets(offs, L)
  if (is.null(cen)) return(NULL)
  xs <- c(unlist(Map(function(o, c0) o + c0, offs, cen)), stats::runif(sum(member == 0L), 0, L))
  list(x = pmin(pmax(xs, 0), L - 1e-9), cen = cen)
}

pptrend_draw <- function(x, member, L, rtrend) {
  # packet-preserving AND local-trend: packet centres drawn one by one from the trend intensity (rejecting overlaps,
  # 200 tries a packet, 20 restarts), unpacketed DCVs from the trend intensity. rtrend(n) draws n trend positions.
  K <- max(member)
  if (K == 0) return(list(x = rtrend(length(x)), cen = numeric(0)))
  offs <- lapply(seq_len(K), function(k) { v <- x[member == k]; v - mean(v) })
  a <- vapply(offs, min, 0); b <- vapply(offs, max, 0)
  for (restart in 1:20) {
    cen <- rep(NA_real_, K); lo <- hi <- numeric(0); ok <- TRUE
    for (i in sample.int(K)) {
      cand <- rtrend(200); cand <- cand[cand + a[i] >= 0 & cand + b[i] <= L]
      if (length(lo)) for (q in seq_along(lo)) cand <- cand[cand + b[i] <= lo[q] | cand + a[i] >= hi[q]]
      if (!length(cand)) { ok <- FALSE; break }
      cen[i] <- cand[1]; lo <- c(lo, cen[i] + a[i]); hi <- c(hi, cen[i] + b[i])
    }
    if (ok) {
      xs <- c(unlist(Map(function(o, c0) o + c0, offs, cen)), rtrend(sum(member == 0L)))
      return(list(x = pmin(pmax(xs, 0), L - 1e-9), cen = cen))
    }
  }
  NULL
}

grad_b <- function(x, L) {
  # ML slope b of an exponential intensity exp(b s) on [0, L] (per um): loglik = b sum(x) - N log((exp(bL) - 1) / b)
  N <- length(x); sx <- sum(x)
  ll <- function(b) if (abs(b) < 1e-9) -N * log(L) else b * sx - N * (log(abs(expm1(b * L))) - log(abs(b)))
  stats::optimize(ll, c(-40 / L, 40 / L), maximum = TRUE)$maximum
}
local_packets <- function(x, L, lam_fun, bw = LP_BW, fold = LP_FOLD, min_n = LP_MIN_N, win = LP_WIN) {
  # packets against the LOCAL trend: Gaussian KDE (SD bw) peaks >= fold x the 25-um trend intensity at the peak, with
  # >= min_n NP-DCVs within +- win / 2 of the peak. Returns peak positions.
  K <- kde_grid(x, L, bw); d <- K$d; g <- K$g; n <- length(d)
  dp <- c(-Inf, d, -Inf)
  pk <- which(dp[2:(n + 1)] >= dp[1:n] & dp[2:(n + 1)] > dp[3:(n + 2)])
  pk <- pk[d[pk] >= fold * lam_fun(g[pk])]
  if (!length(pk)) return(numeric(0))
  xs <- sort(x)
  cnt <- findInterval(g[pk] + win / 2, xs) - findInterval(g[pk] - win / 2, xs)
  g[pk[cnt >= min_n]]
}
cv2_of <- function(p) {
  if (length(p) < 3) return(NA_real_)
  d <- diff(sort(p)); mean(2 * abs(diff(d)) / (d[-1] + d[-length(d)]))
}
hardcore_uniform <- function(K, L, h) {
  # K points uniform on [0, L] conditioned on all spacings >= h (exact: sorted uniforms on [0, L - (K-1) h] + shifts)
  if (L - (K - 1) * h <= 0) return(NULL)
  sort(stats::runif(K, 0, L - (K - 1) * h)) + (seq_len(K) - 1) * h
}

# ------------------------------------------------------------------------------------------------------- one neuron
one <- function(id, x, L, cab, want_spec) {
  set.seed(as.integer(substr(id, nchar(id) - 8L, nchar(id))))
  x <- sort(pmin(pmax(x, 0), L - 1e-9)); N <- length(x)
  Fg <- freq_grid(L)
  Pobs <- pgram(x, Fg)
  g0 <- g0_of(x, L); vmr <- vmr_of(x, L)
  # calibre weights: radius^2 x length per piece
  w <- cab$radius_swc^2 * cab$len_um
  cal_draw <- function() { i <- sample.int(nrow(cab), N, replace = TRUE, prob = w)
    pmin(pmax(cab$s_um[i] + (stats::runif(N) - 0.5) * cab$len_um[i], 0), L - 1e-9) }
  # local trend intensity on the 0.025-um grid
  sg <- (seq_len(Fg$M) - 0.5) * DELTA
  sd_tr <- TREND_FWHM / (2 * sqrt(2 * log(2)))
  cnt <- tabulate(pmin(Fg$M, floor(x / DELTA) + 1L), nbins = Fg$M)
  kern <- stats::dnorm(seq(-4 * sd_tr, 4 * sd_tr, by = DELTA), 0, sd_tr)
  lam <- stats::filter(c(numeric(length(kern)), cnt, numeric(length(kern))), kern, sides = 2)
  lam <- as.numeric(lam[length(kern) + seq_len(Fg$M)])
  lam <- pmax(lam / (stats::pnorm(L, sg, sd_tr) - stats::pnorm(0, sg, sd_tr)), 0)
  cdf <- cumsum(lam) / sum(lam)
  rtrend <- function(n) { i <- findInterval(stats::runif(n), c(0, cdf), rightmost.closed = TRUE)
    pmin(pmax((pmin(i, Fg$M) - stats::runif(n)) * DELTA, 0), L - 1e-9) }
  trend_draw <- function() rtrend(N)
  PC <- call_packets(x, L)
  nP <- nrow(PC$pk)
  # local-trend packets and CV2 of their successive spacings vs a hard-core uniform null with the same packet number
  lam_fun <- function(v) lam[pmin(Fg$M, pmax(1L, floor(v / DELTA) + 1L))]
  lp <- local_packets(x, L, lam_fun)
  cv2_o <- cv2_of(lp)
  cv2n <- if (length(lp) >= 3) vapply(seq_len(B), function(b) { q <- hardcore_uniform(length(lp), L, LP_HARD)
    if (is.null(q)) NA_real_ else cv2_of(q) }, 0) else rep(NA_real_, B)
  # gradient: ML exponential slope vs the uniform (trend-free) null
  b_obs <- grad_b(x, L)
  ntr <- Fg$f >= 1 / TREND_LAMBDA_MAX
  Su <- Sc <- Sp <- St <- Spt <- matrix(NA_real_, B, length(Fg$f))
  g0u <- g0c <- g0t <- cvn <- numeric(B); vmru <- numeric(B); bnull <- numeric(B); shnull <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    xu <- stats::runif(N, 0, L); Su[b, ] <- pgram(xu, Fg); g0u[b] <- g0_of(xu, L); vmru[b] <- vmr_of(xu, L)
    bnull[b] <- grad_b(xu, L)
    if (b <= N_PKNULL) { pu <- call_packets(xu, L); shnull[b] <- if (nrow(pu$pk)) sum(pu$pk$n_dcv) / N else 0 }
    xc <- cal_draw(); Sc[b, ] <- pgram(xc, Fg); g0c[b] <- g0_of(xc, L)
    xt <- trend_draw(); St[b, ] <- pgram(xt, Fg); g0t[b] <- g0_of(xt, L)
    dd <- pp_draw(x, PC$member, L)
    if (!is.null(dd)) { Sp[b, ] <- pgram(dd$x, Fg); cvn[b] <- spacing_cv(dd$cen) } else cvn[b] <- NA_real_
    d2 <- pptrend_draw(x, PC$member, L, rtrend)
    if (!is.null(d2)) Spt[b, ] <- pgram(d2$x, Fg)
  }
  okpt <- stats::complete.cases(Spt)
  okp <- stats::complete.cases(Sp)
  mp <- colMeans(Sp[okp, , drop = FALSE]); mt <- colMeans(St)
  mxp <- apply(Sp[okp, , drop = FALSE], 1, max)
  kf <- which.max(Pobs - mp); fstar <- Fg$f[kf]
  am <- amp_ml(x, fstar, L)
  mxw <- apply(sweep(Sp[okp, , drop = FALSE], 2, mp, "/"), 1, max); obsw <- max(Pobs / mp)
  mxu <- apply(Su, 1, max)
  mxt <- if (any(ntr)) apply(St[, ntr, drop = FALSE], 1, max) else NA
  mxc <- if (any(ntr)) apply(Sc[, ntr, drop = FALSE], 1, max) else NA
  mxpt <- if (any(ntr) && any(okpt)) apply(Spt[okpt, ntr, drop = FALSE], 1, max) else NA
  mpt <- if (any(okpt)) colMeans(Spt[okpt, , drop = FALSE]) else rep(NA_real_, length(Fg$f))
  kpt <- if (any(ntr) && any(okpt)) which(ntr)[which.max((Pobs - mpt)[ntr])] else NA
  ktr <- if (any(ntr)) which(ntr)[which.max((Pobs - mt)[ntr])] else NA
  cv_o <- spacing_cv(PC$pk$centre_um)
  q95 <- function(v) stats::quantile(v, 0.95, na.rm = TRUE, names = FALSE)
  pv <- function(nul, o) (1 + sum(nul >= o, na.rm = TRUE)) / (1 + sum(is.finite(nul)))
  row <- data.table::data.table(
    id = id, n = N, L = L, density = N / L, g0 = g0, vmr = vmr, vmr_null_q95 = q95(vmru),
    f_star = fstar, wavelength_um = 1 / fstar, A = am[["A"]], A_mom = am[["A_mom"]], phi = am[["phi"]],
    P_max = max(Pobs), P_max_null_pp_q95 = q95(mxp), periodicity_score = max(Pobs) / q95(mxp),
    p_periodic = pv(mxp, max(Pobs)), periodicity_score_w = obsw / q95(mxw), p_periodic_w = pv(mxw, obsw),
    p_periodic_uni = pv(mxu, max(Pobs)), n_pp_draws = sum(okp),
    wavelength_trend_um = if (is.na(ktr)) NA_real_ else 1 / Fg$f[ktr],
    periodicity_score_trend = if (any(ntr)) max(Pobs[ntr]) / q95(mxt) else NA_real_,
    p_periodic_trend = if (any(ntr)) pv(mxt, max(Pobs[ntr])) else NA_real_,
    p_periodic_cal = if (any(ntr)) pv(mxc, max(Pobs[ntr])) else NA_real_,
    wavelength_pptrend_um = if (is.na(kpt)) NA_real_ else 1 / Fg$f[kpt],
    periodicity_score_pptrend = if (any(ntr) && any(okpt)) max(Pobs[ntr]) / q95(mxpt) else NA_real_,
    p_periodic_pptrend = if (any(ntr) && any(okpt)) pv(mxpt, max(Pobs[ntr])) else NA_real_, n_pptrend_draws = sum(okpt),
    n_packets = nP, share_in_packets = if (nP) sum(PC$pk$n_dcv) / N else 0,
    packet_spacing_median_um = if (nP >= 2) stats::median(diff(sort(PC$pk$centre_um))) else NA_real_,
    spacing_cv = cv_o, spacing_cv_null = stats::median(cvn, na.rm = TRUE),
    p_regular = if (is.finite(cv_o)) (1 + sum(cvn <= cv_o, na.rm = TRUE)) / (1 + sum(is.finite(cvn))) else NA_real_,
    packet_extent_median_um = if (nP) stats::median(PC$pk$extent_um) else NA_real_,
    packet_n_median = if (nP) stats::median(PC$pk$n_dcv) else NA_real_,
    clump_score = g0 / q95(g0u), p_clump = pv(g0u, g0),
    share_in_packets_null = mean(shnull, na.rm = TRUE),
    n_lpk = length(lp), lpk_spacing_median_um = if (length(lp) >= 2) stats::median(diff(sort(lp))) else NA_real_,
    cv2 = cv2_o, cv2_null_median = stats::median(cv2n, na.rm = TRUE), cv2_null_sd = stats::sd(cv2n, na.rm = TRUE),
    p_cv2 = if (is.finite(cv2_o)) (1 + sum(cv2n <= cv2_o, na.rm = TRUE)) / (1 + sum(is.finite(cv2n))) else NA_real_,
    grad_b_per_um = b_obs, grad_log2_fold = b_obs * L / log(2),
    z_grad = (b_obs - mean(bnull)) / stats::sd(bnull),
    p_grad = (1 + sum(abs(bnull - mean(bnull)) >= abs(b_obs - mean(bnull)))) / (B + 1),
    prox_distal_ratio = mean(x < L / 3) / max(mean(x > 2 * L / 3), 1 / N), g0_cal = g0 / mean(g0c), p_clump_cal = pv(g0c, g0),
    g0_trend = g0 / mean(g0t), p_clump_trend = pv(g0t, g0))
  spec <- if (want_spec) data.table::data.table(id = id, f = Fg$f, P_obs = Pobs, uni_mean = colMeans(Su),
    uni_q95 = apply(Su, 2, q95), cal_mean = colMeans(Sc), pp_mean = mp, pp_q95 = apply(Sp[okp, , drop = FALSE], 2, q95),
    trend_mean = mt, trend_q95 = apply(St, 2, q95), pptrend_mean = mpt,
    pptrend_q95 = if (any(okpt)) apply(Spt[okpt, , drop = FALSE], 2, q95) else NA_real_) else NULL
  # sensitivity of the packet rule
  sens <- data.table::rbindlist(lapply(names(SENS), function(nm) {
    s <- SENS[[nm]]; P2 <- call_packets(x, L, s$bw, s$fold, s$min_n)
    mx <- cv2 <- rep(NA_real_, B_SENS)
    for (b in seq_len(B_SENS)) { dd <- pp_draw(x, P2$member, L)
      if (!is.null(dd)) { mx[b] <- max(pgram(dd$x, Fg)); cv2[b] <- spacing_cv(dd$cen) } }
    cvo <- spacing_cv(P2$pk$centre_um)
    data.table::data.table(id = id, variant = nm, bw = s$bw, fold = s$fold, min_n = s$min_n, n_packets = nrow(P2$pk),
      share_in_packets = if (nrow(P2$pk)) sum(P2$pk$n_dcv) / N else 0,
      periodicity_score = max(Pobs) / q95(mx), p_periodic = pv(mx, max(Pobs)), spacing_cv = cvo,
      spacing_cv_null = stats::median(cv2, na.rm = TRUE),
      p_regular = if (is.finite(cvo)) (1 + sum(cv2 <= cvo, na.rm = TRUE)) / (1 + sum(is.finite(cv2))) else NA_real_)
  }))
  list(row = row, pk = if (nP) cbind(id = id, PC$pk) else NULL, spec = spec, sens = sens)
}

# ------------------------------------------------------------------------------------------------------- main
t0 <- Sys.time()
N_ <- data.table::fread(file.path(DIR, sprintf("trunk_neurons_%s.csv", ds)), colClasses = c(id = "character"))
ids <- N_$id
only <- Sys.getenv("F3R_WAVES_IDS", ""); if (nzchar(only)) ids <- intersect(ids, strsplit(only, ",")[[1]])
dcv <- arrow::open_dataset(file.path(DIR, sprintf("trunk_dcv_%s.parquet", ds))) |>
  dplyr::filter(id %in% ids) |> dplyr::select(id, s_um) |> dplyr::collect() |> data.table::as.data.table()
cab <- arrow::open_dataset(file.path(DIR, sprintf("trunk_cable_%s.parquet", ds))) |>
  dplyr::filter(id %in% ids) |> dplyr::collect() |> data.table::as.data.table()
if (!"len_um" %in% names(cab)) {
  warning("neurite_trunk_waves: trunk_cable has no len_um column -- FALLING BACK to 0.5 um pieces", call. = FALSE)
  cab[, len_um := 0.5]
}
spec_ids <- Sys.getenv("F3R_WAVES_SPECTRA", "")
spec_ids <- if (nzchar(spec_ids)) strsplit(spec_ids, ",")[[1]] else N_[cell_type %in% NAMED]$id
ds_ <- split(dcv$s_um, dcv$id); cs_ <- split(cab, cab$id)
Lmap <- stats::setNames(N_$trunk_len_um, N_$id)
message(sprintf("waves %s: %d neurons, %s NP-DCVs, B %d, sens B %d, %d cores", ds, length(ids),
                format(nrow(dcv), big.mark = ","), B, B_SENS, CORES))
run1 <- function(id) tryCatch(one(id, ds_[[id]], Lmap[[id]], cs_[[id]], id %in% spec_ids),
  error = function(e) { warning("neurite_trunk_waves: ", id, " FAILED: ", conditionMessage(e), call. = FALSE)
    list(row = data.table::data.table(id = id, error = conditionMessage(e))) })
R <- if (CORES > 1) parallel::mclapply(ids, run1, mc.cores = CORES, mc.preschedule = FALSE) else lapply(ids, run1)
W <- data.table::rbindlist(lapply(R, `[[`, "row"), fill = TRUE)
W <- merge(N_[, .(id, cell_type, super_class, side)], W, by = "id", all.y = TRUE)
data.table::fwrite(W, file.path(OUTD, sprintf("trunk_waves_%s.csv", ds)))
data.table::fwrite(data.table::rbindlist(lapply(R, `[[`, "pk"), fill = TRUE), file.path(OUTD, sprintf("trunk_waves_packets_%s.csv", ds)))
data.table::fwrite(data.table::rbindlist(lapply(R, `[[`, "spec"), fill = TRUE), file.path(OUTD, sprintf("trunk_waves_spectra_%s.csv.gz", ds)))
data.table::fwrite(data.table::rbindlist(lapply(R, `[[`, "sens"), fill = TRUE), file.path(OUTD, sprintf("trunk_waves_sens_%s.csv", ds)))
message(sprintf("waves %s done: %d rows (%d errors) in %.1f min", ds, nrow(W), if ("error" %in% names(W)) sum(!is.na(W$error)) else 0L,
                as.numeric(Sys.time() - t0, units = "mins")))
