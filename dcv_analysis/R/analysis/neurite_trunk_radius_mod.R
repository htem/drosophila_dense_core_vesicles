########################################################################
#### neurite_trunk_radius_mod.R -- is a short NP-DCV wave along the trunk ####
#### carried by the trunk's calibre? (diagnostic for phase-2 controls) ####
########################################################################
#
# Why: in FAFB the only types with short-wavelength NP-DCV periodicity beyond packets and the local trend (lLN1_bc,
# lLN2X12, Dm3q; R/analysis/neurite_trunk_waves.R, null pptrend) have dense streams, and in lLN1_bc the SWC radius looked
# modulated at the same frequency. If the trunk beads (varicosities) every
# few microns and NP-DCVs fill the beads, the "wave" is a calibre pattern, not vesicle spacing.
#
# Per cohort neuron, at f = 1 / wavelength_pptrend_um (the f* of the packet + trend test; f >= 1/12 um^-1):
#   radius periodogram  z = standardised SWC radius of the trunk pieces (radius_swc, nm); P_r(f) = |sum_i z_i
#                       exp(2 pi i f s_i)|^2 / n_pieces (about 1 for an unmodulated radius at that f).
#   radius_ratio        P_r(f) / median P_r over the frequency grid in [f/2, 2f] (step 1/(4L)): a local spectral
#                       baseline, because a smooth radius is red (P_r falls with f).
#   radius_pct          rank of P_r(f) among that band (0-1).
#   coherence           cos of the phase difference between the NP-DCV sum (sum_j exp(2 pi i f x_j)) and the radius
#                       sum at f: +1 when NP-DCV peaks sit on radius peaks.
#   rho_count_radius    Spearman of NP-DCV counts vs mean SWC radius in 1-um bins along the trunk.
# The same at the packet-preserving f* (f_star) for comparison (suffix _pp).
# Summary: by pptrend call (p_periodic_pptrend < 0.05 vs not; Wilcoxon), and per cell type for the pptrend types
# and the named types.
#
#   Rscript R/analysis/neurite_trunk_radius_mod.R <ds> <dir> [<outdir>]
#     dir holds trunk_waves_<ds>.csv, trunk_dcv_<ds>.parquet, trunk_cable_<ds>.parquet (O2: $DCV_SSL_DATA1/f3r_trunk/<ds>)
#   env F3R_RMOD_CORES (default 1)
# Writes trunk_radius_mod_<ds>.csv (per neuron) and trunk_radius_mod_summary_<ds>.csv.

args <- commandArgs(TRUE)
ds <- args[1]; DIR <- args[2]; OUTD <- if (length(args) > 2) args[3] else DIR
CORES <- as.integer(Sys.getenv("F3R_RMOD_CORES", "1"))
NAMED <- c("m_NSC_DILP", "m_NSC_DH44", "l_NSC_CRZ", "l_NSC_DH31", "DNc01", "DNc02", "s-LNv_a", "s-LNv_b", "l-LNv",
           "DN1a", "EPG", "CB1508", "FB1A", "lLN1_bc", "lLN2X12", "Dm3q")
suppressPackageStartupMessages({ library(data.table); library(arrow) })
W <- fread(file.path(DIR, sprintf("trunk_waves_%s.csv", ds)), colClasses = c(id = "character"))
dcv <- as.data.table(arrow::read_parquet(file.path(DIR, sprintf("trunk_dcv_%s.parquet", ds)), col_select = c("id", "s_um")))
cab <- as.data.table(arrow::read_parquet(file.path(DIR, sprintf("trunk_cable_%s.parquet", ds)),
                                         col_select = c("id", "s_um", "radius_swc")))
dcv[, id := as.character(id)]; cab[, id := as.character(id)]
dcv <- dcv[id %in% W$id]; cab <- cab[id %in% W$id]
dl <- split(dcv$s_um, dcv$id); cl <- split(cab, cab$id)

rmod_at <- function(f, x, cb, L) {
  if (!is.finite(f) || f <= 0 || nrow(cb) < 10 || stats::sd(cb$radius_swc) <= 0) return(rep(NA_real_, 4))
  z <- (cb$radius_swc - mean(cb$radius_swc)) / stats::sd(cb$radius_swc)
  Pr <- function(ff) Mod(sum(z * exp(2i * pi * ff * cb$s_um)))^2 / length(z)
  band <- seq(f / 2, 2 * f, by = 1 / (4 * L))
  pb <- vapply(band, Pr, 0); p0 <- Pr(f)
  Sx <- sum(exp(2i * pi * f * x)); Sr <- sum(z * exp(2i * pi * f * cb$s_um))
  c(P_r = p0, ratio = p0 / stats::median(pb), pct = mean(pb <= p0), coherence = cos(Arg(Sx) - Arg(Sr)))
}
one <- function(i) {
  w <- W[i]; x <- dl[[w$id]]; cb <- cl[[w$id]]
  if (is.null(x) || is.null(cb)) return(NULL)
  L <- w$L
  a <- rmod_at(1 / w$wavelength_pptrend_um, x, cb, L)
  b <- rmod_at(w$f_star, x, cb, L)
  br <- seq(0, ceiling(L), by = 1)
  cn <- tabulate(findInterval(x, br, rightmost.closed = TRUE), nbins = length(br) - 1)
  rb <- tapply(cb$radius_swc, factor(findInterval(cb$s_um, br, rightmost.closed = TRUE), levels = seq_len(length(br) - 1)), mean)
  ok <- !is.na(rb)
  rho <- if (sum(ok) >= 10) suppressWarnings(stats::cor(cn[ok], as.numeric(rb[ok]), method = "spearman")) else NA_real_
  data.table(id = w$id, cell_type = w$cell_type, super_class = w$super_class, side = w$side, n = w$n, L = L,
             wavelength_pptrend_um = w$wavelength_pptrend_um, p_periodic_pptrend = w$p_periodic_pptrend,
             radius_P = a[1], radius_ratio = a[2], radius_pct = a[3], coherence = a[4],
             wavelength_pp_um = w$wavelength_um, p_periodic = w$p_periodic,
             radius_ratio_pp = b[2], radius_pct_pp = b[3], coherence_pp = b[4], rho_count_radius = rho)
}
R <- rbindlist(if (CORES > 1) parallel::mclapply(seq_len(nrow(W)), one, mc.cores = CORES) else lapply(seq_len(nrow(W)), one))
fwrite(R, file.path(OUTD, sprintf("trunk_radius_mod_%s.csv", ds)))

R[, periodic_pptrend := p_periodic_pptrend < 0.05]
md <- function(v) as.numeric(stats::median(v, na.rm = TRUE))
grp <- R[, .(n = .N, radius_ratio = md(radius_ratio), radius_pct = md(radius_pct), coherence = md(coherence),
             share_coherent = mean(coherence > 0, na.rm = TRUE), rho_count_radius = md(rho_count_radius)),
         by = .(group = ifelse(periodic_pptrend, "pptrend p < 0.05", "pptrend p >= 0.05"))]
wt <- function(v) tryCatch(stats::wilcox.test(v ~ R$periodic_pptrend)$p.value, error = function(e) NA_real_)
grp[, `:=`(wilcox_p_ratio = wt(R$radius_ratio), wilcox_p_rho = wt(R$rho_count_radius))]
pt_types <- R[, .(k = sum(periodic_pptrend, na.rm = TRUE), n = .N), by = cell_type][n >= 3 & k / n >= 0.3]$cell_type
ty <- R[cell_type %in% c(pt_types, NAMED), .(n = .N, n_periodic_pptrend = sum(periodic_pptrend, na.rm = TRUE),
          wavelength_pptrend_um = md(wavelength_pptrend_um), radius_ratio = md(radius_ratio), radius_pct = md(radius_pct),
          coherence = md(coherence), share_coherent = mean(coherence > 0, na.rm = TRUE),
          rho_count_radius = md(rho_count_radius)), by = cell_type][order(-n_periodic_pptrend / n)]
fwrite(rbindlist(list(grp[, c(list(level = "pptrend_call"), .SD)], ty[, c(list(level = "cell_type"), .SD)]), fill = TRUE),
       file.path(OUTD, sprintf("trunk_radius_mod_summary_%s.csv", ds)))
message(sprintf("radius_mod %s: %d neurons; median radius_ratio pptrend-periodic %.2f vs other %.2f", ds, nrow(R),
                md(R[periodic_pptrend == TRUE]$radius_ratio), md(R[periodic_pptrend == FALSE]$radius_ratio)))
