#### How common cytonemes are, and how their presence rises with cell body NP-DCV density ####
# Shared by the panel producer (R/figures/panels_cytoneme_survey.R build_census_panels: Figure 3C BANC, Figure S9A FAFB) and
# R/text/numbers_cytoneme_census.R, so the panel and the Doc numbers come from one computation. Writes no file.
#
# Population. The cell-type census sampled its neurons from the cytoneme survey's population (R/analysis/cytoneme_census_cohort.R:
# neurons with a primary neurite found, a cell type, not afferent): every neuron of the DCV-rich types, plus a random sample of the
# same size from all other neurons, plus extra neurons of named types. To speak for every neuron of that population, each measured
# neuron is weighted by the inverse of its sampling fraction:
#   all-of-rich-types stratum  w = N(rich-type neurons in the census cohort, every status) / n(measured)
#   random stratum             w = (N(population) - N(rich-type neurons)) / n(measured)
#   named extras               w = 0 (chosen, not sampled; they stay in the type ranking only)
# Neurons the census could not measure (BANC: no skeleton; FAFB: failed) are missing from their stratum's n; the weight assumes they
# are missing at random within the stratum.
# Cytoneme: a cell body process carrying >= min_np NP-DCVs (settings/cytoneme_definition.csv), from the census process table
# de-duplicated on (id, proc), as R/figures/panels_cytoneme_survey.R .cen_neurons().
# Density: cell body NP-DCV density = the survey's soma DCV density x the neuron's NP share (R/startup/np_dcv_density.R), the
# paper's one metric (rule 15); percentiles are within the dataset's population (dcv_pct domain, rule 21); log10 for the fit (rule 14).
# Run: source("R/analysis/cytoneme_density.R"); X <- cyt_density_analysis("banc")
source("R/startup/np_dcv_density.R")

CYT_DENS_CEN_DIR <- "data/derived/cytoneme_census"
CYT_DENS_N_BINS  <- 20     # equal-percentile bins of the population's cell body NP-DCV density (5 percentiles each)
CYT_TOP_MIN_N    <- 5      # top types: at least this many measured neurons in EACH connectome ...
CYT_TOP_MIN_SHARE <- 0.6   # ... and at least this share of them with a cytoneme in each

.cyt_dens_min_np <- function(key = "min_np") {
  x <- utils::read.csv("settings/cytoneme_definition.csv", stringsAsFactors = FALSE); as.integer(x$value[x$key == key])
}

#' The survey population of a dataset with its cell body NP-DCV density and within-population percentile.
cyt_density_population <- function(ds) {
  N <- utils::read.csv(sprintf("data/derived/cytoneme_survey/cytoneme_survey_neurons_%s.csv.gz", ds), colClasses = c(id = "character"))
  N <- N[N$pn_ok %in% c(TRUE, "True") & !is.na(N$cell_type) & N$cell_type != "" & N$flow != "afferent", ]
  N$cell_type <- sub("^auto:", "", N$cell_type)
  N <- attach_np_dcv_density(N, ds, id_col = "id", dens_col = "dcv_density_score", out_col = "np_dens", share_col = "np_share")
  N$pct <- dcv_pct_local(N$np_dens)
  N
}
# the percentile domain of R/startup/dcv_colour_scale.R dcv_pct(), repeated here so this file needs no theme
dcv_pct_local <- function(x) { ok <- is.finite(x) & x > 0; out <- rep(NA_real_, length(x)); out[ok] <- 100 * stats::ecdf(x[ok])(x[ok]); out }

#' The census process table under the paper's process rule: de-duplicated on (id, proc) (neurons measured in two parts appear
#' twice) and, when strict, kept only if length_um >= min_length_um and r_eq_um >= min_radius_um (settings/cytoneme_definition.csv;
#' set on the known cytoneme-bearing types). strict = FALSE gives the census's own mesh rule (the sensitivity line). The ONE place
#' the R side applies the rule; python/cytonemes/cytoneme_census_summary.py applies the same two keys.
cyt_census_processes <- function(ds, strict = TRUE) {
  p <- utils::read.csv(file.path(CYT_DENS_CEN_DIR, sprintf("census_processes_%s.csv.gz", ds)), colClasses = c(id = "character"))
  p <- p[!duplicated(p[, c("id", "proc")]), ]
  if (strict) {
    x <- utils::read.csv("settings/cytoneme_definition.csv", stringsAsFactors = FALSE)
    L <- as.numeric(x$value[x$key == "min_length_um"]); R <- as.numeric(x$value[x$key == "min_radius_um"])
    if (length(L) != 1 || length(R) != 1) stop("cyt_census_processes: settings/cytoneme_definition.csv lacks min_length_um / min_radius_um")
    p <- p[p$length_um >= L & p$r_eq_um >= R, ]
  }
  p
}

#' Measured census neurons with the cytoneme flag at cut k, their stratum weight and their density.
cyt_density_neurons <- function(ds, k = .cyt_dens_min_np(), N = cyt_density_population(ds), strict = TRUE) {
  d  <- utils::read.csv(file.path(CYT_DENS_CEN_DIR, sprintf("census_neurons_%s.csv.gz", ds)), colClasses = c(id = "character"))
  p <- cyt_census_processes(ds, strict); mx <- tapply(p$n_np, p$id, max)
  status <- table(d$status)
  n_rich_pop <- sum(d$group == "rich")   # every neuron of the DCV-rich types was in the cohort, measured or not
  d <- d[d$status == "ok", ]
  d$max_np <- as.numeric(mx[d$id]); d$max_np[is.na(d$max_np)] <- 0
  d$pos <- d$max_np >= k
  # per-neuron process columns recomputed from the (filtered) process table: census_neurons_* holds them under the census's own rule
  d$n_proc <- as.numeric(table(factor(p$id, levels = d$id)))
  d$n_np_on_proc <- as.numeric(tapply(p$n_np, factor(p$id, levels = d$id), sum)); d$n_np_on_proc[is.na(d$n_np_on_proc)] <- 0
  d$len_total_um <- as.numeric(tapply(p$length_um, factor(p$id, levels = d$id), sum)); d$len_total_um[is.na(d$len_total_um)] <- 0
  n_pool <- nrow(N) - n_rich_pop
  if (n_pool <= 0) stop("cyt_density_neurons(", ds, "): the population (", nrow(N), ") is not larger than the rich-type cohort (", n_rich_pop, ")")
  w_rich <- n_rich_pop / sum(d$group == "rich"); w_ref <- n_pool / sum(d$group == "reference")
  d$w <- ifelse(d$group == "rich", w_rich, ifelse(d$group == "reference", w_ref, 0))
  m <- match(d$id, N$id)
  d$np_dens <- N$np_dens[m]; d$pct <- N$pct[m]
  miss <- d$w > 0 & is.na(m)
  if (any(miss)) warning(sprintf("cyt_density_neurons(%s): %d measured cohort neurons (%.1f%%) are no longer in the survey population -- they keep their weight in the share but have no density",
                                 ds, sum(miss), 100 * mean(miss[d$w > 0])), call. = FALSE)
  attr(d, "info") <- list(population = nrow(N), n_rich_pop = n_rich_pop, n_pool = n_pool, w_rich = w_rich, w_ref = w_ref,
                          status = status, n_named = sum(d$group == "named"))
  d
}

# weighted share with a linearised 95% interval (ratio estimator; strata weights)
.cyt_wshare <- function(pos, w) {
  p <- sum(w * pos) / sum(w); se <- sqrt(sum(w^2 * (pos - p)^2)) / sum(w)
  c(share = p, lo = max(0, p - 1.96 * se), hi = min(1, p + 1.96 * se))
}

#' Everything the panel and the numbers need, for one dataset.
cyt_density_analysis <- function(ds, k = .cyt_dens_min_np(), strict = TRUE) {
  N <- cyt_density_population(ds)
  d <- cyt_density_neurons(ds, k, N, strict); info <- attr(d, "info")
  s <- d[d$w > 0, ]
  all <- .cyt_wshare(s$pos, s$w)
  # continuous relationship: neurons with a positive density, binned on the POPULATION's percentiles
  f <- s[is.finite(s$np_dens) & s$np_dens > 0, ]
  br <- seq(0, 100, length.out = CYT_DENS_N_BINS + 1)
  f$bin <- cut(f$pct, br, include.lowest = TRUE, labels = FALSE)
  pop_dens <- N$np_dens[is.finite(N$np_dens) & N$np_dens > 0]
  B <- do.call(rbind, lapply(split(f, f$bin), function(z) {
    ws <- .cyt_wshare(z$pos, z$w); b <- z$bin[1]
    data.frame(bin = b, pct_lo = br[b], pct_hi = br[b + 1], pct_mid = (br[b] + br[b + 1]) / 2,
               dens_mid = stats::quantile(pop_dens, (br[b] + br[b + 1]) / 200, names = FALSE),
               n = nrow(z), n_pos = sum(z$pos), share = ws[["share"]], lo = ws[["lo"]], hi = ws[["hi"]])
  }))
  tenth <- function(lo, hi) { z <- f[f$pct > lo & f$pct <= hi, ]; .cyt_wshare(z$pos, z$w) }
  low <- tenth(-Inf, 10); high <- tenth(90, 100); half <- tenth(-Inf, 50)
  # the definition is a count of NP-DCVs, so a denser cell body passes it more easily. The parts that are not circular:
  # (1) any cell body process at all (every weighted neuron, as the headline share), and its rank correlation with the
  #     density percentile (sampled neurons with a positive density, unweighted);
  # (2) among neurons with a process, NP-DCVs per um of process against cell body NP-DCV density (Spearman)
  anyp <- .cyt_wshare(s$n_proc >= 1, s$w)
  any_rho <- suppressWarnings(stats::cor(as.numeric(f$n_proc >= 1), f$pct, method = "spearman"))
  g <- f[f$n_proc >= 1 & f$len_total_um > 0, ]
  load_rho <- suppressWarnings(stats::cor(g$n_np_on_proc / g$len_total_um, g$np_dens, method = "spearman"))
  # weighted logistic fit on log10 density, sandwich (HC0) standard errors for the design weights
  f$lx <- log10(f$np_dens); f$wn <- f$w / mean(f$w)
  m <- suppressWarnings(stats::glm(pos ~ lx, stats::binomial, f, weights = wn))
  V <- sandwich::vcovHC(m, type = "HC0"); b1 <- stats::coef(m)[["lx"]]; se1 <- sqrt(V["lx", "lx"])
  z1 <- b1 / se1; p1 <- 2 * stats::pnorm(-abs(z1))
  xr <- log10(stats::quantile(pop_dens, c(0.01, 0.99), names = FALSE))   # the fit is drawn over the population's 1st-99th percentile
  xs <- seq(xr[1], xr[2], length.out = 200)
  fit <- data.frame(dens = 10^xs, share = stats::plogis(stats::coef(m)[[1]] + b1 * xs))
  # type level: types (pooled to cell types, rule 23) with >= CYT_TOP_MIN_N measured neurons, share vs median density
  t <- d[is.finite(d$np_dens) & d$np_dens > 0, ]; t$ct <- sub("_[a-z]$", "", t$cell_type)
  TY <- do.call(rbind, lapply(split(t, t$ct), function(z) data.frame(cell_type = z$ct[1], n = nrow(z), n_pos = sum(z$pos),
                                                                      share = mean(z$pos), med_dens = stats::median(z$np_dens))))
  TY5 <- TY[TY$n >= CYT_TOP_MIN_N, ]
  ct <- suppressWarnings(stats::cor.test(TY5$share, TY5$med_dens, method = "spearman", exact = FALSE))
  list(ds = ds, k = k, info = info, n_used = nrow(s), n_used_dens = nrow(f), n_no_dens = sum(!(is.finite(s$np_dens) & s$np_dens > 0)),
       all = all, bins = B, low = low, high = high, half = half, any_proc = anyp, any_proc_rho = any_rho,
       load_rho = load_rho, load_n = nrow(g), pop_pct_dens = stats::setNames(stats::quantile(pop_dens, c(.05, .25, .5, .75, .95, .99), names = FALSE), c(5, 25, 50, 75, 95, 99)),
       or = exp(b1), or_lo = exp(b1 - 1.96 * se1), or_hi = exp(b1 + 1.96 * se1), or_p = p1, fit = fit,
       types = TY, type_rho = unname(ct$estimate), type_rho_p = ct$p.value, type_rho_n = nrow(TY5))
}

#' Cell types with a cytoneme in most of their neurons in BOTH connectomes (>= CYT_TOP_MIN_N measured neurons and
#' >= CYT_TOP_MIN_SHARE with a cytoneme in each), ordered by the smaller of the two shares.
cyt_top_types <- function(A_banc, A_fafb) {
  m <- merge(A_banc$types, A_fafb$types, by = "cell_type", suffixes = c("_banc", "_fafb"))
  m <- m[m$n_banc >= CYT_TOP_MIN_N & m$n_fafb >= CYT_TOP_MIN_N & m$share_banc >= CYT_TOP_MIN_SHARE & m$share_fafb >= CYT_TOP_MIN_SHARE, ]
  m[order(-pmin(m$share_banc, m$share_fafb), -(m$n_banc + m$n_fafb)), ]
}
