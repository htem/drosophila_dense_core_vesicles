#!/usr/bin/env Rscript
########################################################################
#### al_pn_load_glmm.R -- is there ANY cell-type heterogeneity in the AL  ####
#### PN -> receptor-neuron band-1 preference? Variance components.    ####
########################################################################
# Run from the repo root, after R/analysis/al_pn_load_tables.R:
#   Rscript R/analysis/al_pn_load_glmm.R [--cores 6] [--joint 1] [--only joint|joint2|nojoint] [--assemble 1]
#   Each fit is checkpointed to data/cache/al_pn_load/al_pn_load_glmm_fit_<name>.rds; the tables are assembled from every
#   checkpoint present (--assemble 1 skips fitting).
#
# MODEL (lme4, Poisson-lognormal GLMM at the T-bar-site level; one row per site of an included PN (>= 30 AL presynapse
# rows) whose partners include an RN ("RN" site) or, failing that, a PN or LN ("PNLN" site)):
#   b1_med ~ rn + poly + (1 + rn || pre) + (0 + rn | type) [+ (0 + rn | type:side)] + (1 | site)
#   b1_med  band-1 NP-DCV count at the site's medoid presynaptic point (<= 200 nm; al_pn_load_tables.R)
#   rn      1 for an RN site; its coefficient is the log fold for the median PN
#   poly    polyady stratum (1, 2, 3+ partners at the site), a base-rate covariate
#   (1|pre) and (0+rn|pre): each PN's own base rate and its own RN preference = WITHIN-TYPE BETWEEN-NEURON spread
#   (0+rn|type): the BETWEEN-TYPE SD of the true log fold (sigma_type) -- the quantity whose existence 3(j) presumes
#   (0+rn|type:side): a side-specific type deviation (sigma_type_side); 0 means a type's left and right copies share
#           one true fold
#   (1|site): observation-level random effect = site-level overdispersion (DCVs clump; packets)
# FITS
#   side   one per dataset x side (4): sigma_type within a hemisphere; LRT for sigma_type = 0 (boundary: P/2)
#   ds     one per dataset (2): adds (0+rn|type:side); LRTs for sigma_type, sigma_type_side, sigma_neuron_rn
#   joint  (--joint 1) both datasets: (0+rn|type) + (0+rn|type:dataset) + (0+rn|type:dataset:side), dataset-specific
#          fixed effects; sigma_type_dataset is an animal-specific type pattern (reproducible L-R within an animal,
#          absent across animals) -- the life-history component.
# PROFILE: deviance with sigma_type held at a grid (all other parameters re-optimised, lme4 devFunOnly + bobyqa);
#   95% interval = grid values within 3.84 deviance units of the minimum (linear interpolation at the boundary).
#   chi2_type_profile = profile deviance at sigma_type = 0 minus the minimum: the LRT for sigma_type = 0 without a
#   separate reduced refit (refits can land ~1 unit off the nested optimum; the profile starts from the full fit).
# OUTPUTS data/derived/al_pn_load/
#   al_pn_load_glmm_varcomp.csv    one row per fit x component: SD, LRT chi2 (-2 logLik difference, reduced refit) and
#                              boundary P for that component; m2loglik of the full fit
#   al_pn_load_glmm_profile.csv    profile deviance of sigma_type per fit
#   al_pn_load_glmm_fixef.csv      fixed effects per fit
#   data/cache/al_pn_load/al_pn_load_glmm_fit_<name>.rds   per-fit checkpoints with the fitted model (gitignored)
suppressMessages({ library(data.table); library(lme4); library(parallel) })
args <- commandArgs(trailingOnly = TRUE)
.arg <- function(k, d = NULL) { i <- match(paste0("--", k), args); if (is.na(i)) d else args[i + 1] }
CORES <- as.integer(.arg("cores", "6")); JOINT <- .arg("joint", "0") == "1"
OUT <- "data/derived/al_pn_load"; CACHE <- "data/cache/al_pn_load"
GRID <- c(0, 0.15, 0.3, 0.45, 0.6, 0.8, 1.0, 1.3)
CTRL <- glmerControl(optimizer = "bobyqa", calc.derivs = FALSE)

pn <- fread(file.path(OUT, "al_pn_load_pn.csv"), colClasses = list(character = "pre"))
s <- rbindlist(lapply(c("fafb", "banc"), function(d)
  fread(file.path(CACHE, sprintf("al_pn_load_sites_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")),
        select = c("dataset", "pre", "tbar_id", "site_class", "n_partners", "b1_med"))))
s <- merge(s, pn[, .(dataset, pre, type, side, included)], by = c("dataset", "pre"))
s <- s[included == TRUE & site_class != "none"]
s[, rn := as.numeric(site_class == "RN")]; s[, poly := factor(pmin(n_partners, 3))]
s[, ts := paste(type, side)]; s[, td := paste(type, dataset)]; s[, tds := paste(type, dataset, side)]
s[, obs := factor(seq_len(.N))]

FIT <- list()
for (d in c("fafb", "banc")) {
  for (sd in c("left", "right")) FIT[[paste("side", d, sd)]] <- list(data = s[dataset == d & side == sd], kind = "side",
    full = b1_med ~ rn + poly + (1 + rn || pre) + (0 + rn | type) + (1 | obs),
    drops = list(type = b1_med ~ rn + poly + (1 + rn || pre) + (1 | obs)))
  FIT[[paste("ds", d)]] <- list(data = s[dataset == d], kind = "ds",
    full = b1_med ~ rn + poly + (1 + rn || pre) + (0 + rn | type) + (0 + rn | ts) + (1 | obs),
    drops = list(type = b1_med ~ rn + poly + (1 + rn || pre) + (0 + rn | ts) + (1 | obs),
                 type_side = b1_med ~ rn + poly + (1 + rn || pre) + (0 + rn | type) + (1 | obs),
                 neuron_rn = b1_med ~ rn + poly + (1 | pre) + (0 + rn | type) + (0 + rn | ts) + (1 | obs)))
}
if (JOINT) {
  s[, fafb := as.numeric(dataset == "fafb")]; s[, banc := 1 - fafb]
  FIT[["joint"]] <- list(data = s, kind = "joint",
    full = b1_med ~ 0 + fafb + banc + rn:fafb + rn:banc + poly:fafb + poly:banc + (1 + rn || pre) + (0 + rn | type) +
      (0 + rn | td) + (0 + rn | tds) + (0 + fafb | obs) + (0 + banc | obs),
    drops = list(type = b1_med ~ 0 + fafb + banc + rn:fafb + rn:banc + poly:fafb + poly:banc + (1 + rn || pre) +
      (0 + rn | td) + (0 + rn | tds) + (0 + fafb | obs) + (0 + banc | obs),
      type_dataset = b1_med ~ 0 + fafb + banc + rn:fafb + rn:banc + poly:fafb + poly:banc + (1 + rn || pre) +
      (0 + rn | type) + (0 + rn | tds) + (0 + fafb | obs) + (0 + banc | obs)))
}

# joint2: every neuron-level and type-x-dataset variance DATASET-SPECIFIC (FAFB's between-PN slope SD is ~2x BANC's in
# the "ds" fits, and a shared neuron SD pushes FAFB's excess into type:dataset). Components:
#   (0 + rn | type)                      sigma_type   shared by both animals = a reproducible cell-type pattern
#   (0 + rn_f | td) + (0 + rn_b | td)    sigma_td_F, sigma_td_B  animal-specific type pattern, shared by its two sides
#   (0 + rn | tds)                       side-specific type deviation
#   drops: type (1 df, P = 0.5 chi2_1); td (both, 2 df, P = 0.25 chi2_1 + 0.25 chi2_2 boundary mixture)
if (JOINT) {
  s[, rn_f := rn * fafb]; s[, rn_b := rn * banc]
  rhs_fix <- "0 + fafb + banc + rn_f + rn_b + poly:fafb + poly:banc"
  rhs_neu <- "(0 + fafb + rn_f || pre) + (0 + banc + rn_b || pre) + (0 + fafb | obs) + (0 + banc | obs)"
  FIT[["joint2"]] <- list(data = s, kind = "joint",
    full = stats::as.formula(paste("b1_med ~", rhs_fix, "+", rhs_neu, "+ (0 + rn | type) + (0 + rn_f | td) + (0 + rn_b | td) + (0 + rn | tds)")),
    drops = list(type = stats::as.formula(paste("b1_med ~", rhs_fix, "+", rhs_neu, "+ (0 + rn_f | td) + (0 + rn_b | td) + (0 + rn | tds)")),
                 td2 = stats::as.formula(paste("b1_med ~", rhs_fix, "+", rhs_neu, "+ (0 + rn | type) + (0 + rn | tds)"))))
}

run_one <- function(nm) {
  fit_spec <- FIT[[nm]]; dat <- fit_spec$data; t0 <- Sys.time()
  full <- glmer(fit_spec$full, data = dat, family = poisson, control = CTRL)
  m2ll <- function(m) -2 * as.numeric(stats::logLik(m))      # not deviance(): for glmer that is the conditional deviance
  vc <- as.data.frame(VarCorr(full))
  out <- data.table(fit = nm, kind = fit_spec$kind, component = vc$grp, term = vc$var1, sd = vc$sdcor,
                    n_sites = nrow(dat), n_rn_sites = sum(dat$rn), n_pn = uniqueN(dat$pre), n_types = uniqueN(dat$type),
                    m2loglik = m2ll(full), chi2 = NA_real_, p_boundary = NA_real_, chi2_raw = NA_real_)
  for (k in names(fit_spec$drops)) {
    red <- glmer(fit_spec$drops[[k]], data = dat, family = poisson, control = CTRL)
    chi_raw <- m2ll(red) - m2ll(full); chi <- max(0, chi_raw)   # chi_raw < -0.5 would flag a non-converged full fit
    if (k == "td2") {                                  # two variances dropped: boundary mixture
      ix <- which(grepl("^td(\\.[0-9]+)?$", out$component))
      pb <- 0.25 * stats::pchisq(chi, 1, lower.tail = FALSE) + 0.25 * stats::pchisq(chi, 2, lower.tail = FALSE)
      out[ix, `:=`(chi2 = chi, chi2_raw = chi_raw, p_boundary = pb)]
      next
    }
    grp <- c(type = "type", type_side = "ts", neuron_rn = "pre", type_dataset = "td")[[k]]
    ix <- which(out$component == grp & out$term == "rn")
    if (!length(ix)) ix <- which(out$component == paste0(grp, ".1") & out$term == "rn")
    out[ix, `:=`(chi2 = chi, chi2_raw = chi_raw, p_boundary = 0.5 * stats::pchisq(chi, 1, lower.tail = FALSE))]
  }
  # profile deviance of sigma_type
  th <- getME(full, "theta"); k <- which(names(th) == "type.rn"); prof <- NULL
  if (length(k) == 1 && fit_spec$kind != "joint") {           # the joint fit is not profiled (hours on one CPU)
    dfun <- update(full, devFunOnly = TRUE)
    p0 <- c(th, fixef(full)); lower <- c(getME(full, "lower"), rep(-Inf, length(fixef(full))))
    prof <- rbindlist(lapply(GRID, function(g) {
      f <- function(par) { q <- p0; q[-k] <- par; q[k] <- g; dfun(q) }
      st <- p0[-k]
      o <- tryCatch(minqa::bobyqa(st, f, lower = lower[-k], control = list(maxfun = 20000)), error = function(e) NULL)
      data.table(fit = nm, sigma_type = g, deviance = if (is.null(o)) NA_real_ else o$fval)
    }))
    prof <- rbind(prof, data.table(fit = nm, sigma_type = th[k], deviance = m2ll(full)))   # same scale as dfun
  }
  message(nm, ": ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  r <- list(vc = out, prof = prof, fixef = data.table(fit = nm, term = names(fixef(full)), estimate = fixef(full)), model = full)
  saveRDS(r, file.path(CACHE, sprintf("al_pn_load_glmm_fit_%s.rds", gsub(" ", "_", nm))))   # per-fit checkpoint
  r
}
ONLY <- .arg("only", NULL)                                  # "joint" or "nojoint": run a subset, then --assemble 1
if (!is.null(ONLY)) FIT <- if (ONLY %in% names(FIT)) FIT[ONLY] else FIT[!grepl("^joint", names(FIT))]
if (.arg("assemble", "0") != "1") {
  invisible(mclapply(names(FIT), function(nm) tryCatch(run_one(nm), error = function(e) { message(nm, ": ", conditionMessage(e)); NULL }),
                     mc.cores = CORES, mc.preschedule = FALSE))
}
# assemble every per-fit checkpoint present
ff <- list.files(CACHE, "^al_pn_load_glmm_fit_.*\\.rds$", full.names = TRUE)
res <- lapply(ff, readRDS); names(res) <- sapply(res, function(r) r$vc$fit[1])
vc <- rbindlist(lapply(res, `[[`, "vc")); prof <- rbindlist(lapply(res, `[[`, "prof")); fx <- rbindlist(lapply(res, `[[`, "fixef"))
# 95% profile interval for sigma_type
ci <- prof[is.finite(deviance), {
  o <- order(sigma_type); g <- sigma_type[o]; dv <- deviance[o] - min(deviance); inside <- dv <= 3.84
  hi <- if (all(inside)) NA_real_ else { j <- max(which(inside)); if (j < length(g)) g[j] + (3.84 - dv[j]) / (dv[j + 1] - dv[j]) * (g[j + 1] - g[j]) else g[j] }
  lo <- if (inside[1]) 0 else { j <- min(which(inside)); g[j - 1] + (3.84 - dv[j - 1]) / (dv[j] - dv[j - 1]) * (g[j] - g[j - 1]) }
  chi_p <- max(0, deviance[sigma_type == 0][1] - min(deviance))   # profile LRT for sigma_type = 0 (starts from the full fit)
  .(sigma_type_lo95 = lo, sigma_type_hi95 = hi, chi2_type_profile = chi_p, p_type_profile = 0.5 * stats::pchisq(chi_p, 1, lower.tail = FALSE))
}, by = fit]
vc <- merge(vc, ci, by = "fit", all.x = TRUE)
fwrite(vc, file.path(OUT, "al_pn_load_glmm_varcomp.csv")); fwrite(prof, file.path(OUT, "al_pn_load_glmm_profile.csv"))
fwrite(fx, file.path(OUT, "al_pn_load_glmm_fixef.csv"))
print(vc[, .(fit, component, term, sd = round(sd, 3), chi2 = round(chi2, 2), p_boundary = signif(p_boundary, 2),
             sigma_type_lo95 = round(sigma_type_lo95, 2), sigma_type_hi95 = round(sigma_type_hi95, 2))])
print(fx)
