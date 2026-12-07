#!/usr/bin/env Rscript
########################################################################
#### al_glom_lr_unnorm.R -- UNNORMALISED glomerulus quantities: is   ####
#### NP-DCV load at RN synapses glomerulus-specific through how       ####
#### DCV-rich a type's PN dendrites are?                            ####
########################################################################
# Unnormalised form: glomerulus-specific loading as a function of how DCV-rich PN dendrites are, since NP-DCV loading at or
# near synapses likely differs between types.
#   /Library/Frameworks/R.framework/Resources/bin/Rscript R/analysis/al_glom_lr_unnorm.R
# SITES and COPIES as R/analysis/al_glom_lr.R (uPN dendritic T-bars with >= 1 identified partner, PNs >= 30 AL rows, unit = PN
#   cell type, copy = type x dataset x side with >= 10 RN T-bars). PN-level analyses use PNs with >= 5 RN and >= 5 other T-bars.
# QUANTITIES (log2; per copy = over all the copy's T-bars of that kind, or ratio of sums for densities)
#   rn_load, rn_load_w     mean load_250 at RN T-bars (raw; capped at the PN's other-site 95th percentile, as 3m)
#   rn_n200                mean NP-DCVs <= 0.2 um per RN T-bar (log2(x + 0.01))
#   oth_load, oth_load_w   mean load_250 at the PN's other (non-RN) T-bars (raw; capped)
#   dens_um, dens_um3      dendritic NP-DCVs per um of label-3 cable and per um^3 of its volume (O2 R/process/al_glom_lr_dend_density.R,
#                          job 05f45812); per um^3 is within-dataset only (BANC SWC radii run ~5x smaller in volume)
#   ratio_w                rn_load_w - oth_load_w (the 3m winsorised fold, for reference)
# METRICS  Spearman between copies: FAFB L-R, BANC L-R, FAFB-BANC (sides pooled), 95% CI over 2,000 type resamples; ceiling:
#   T-bar quantities = site split-half (sites split within PN x RN class, 20 seeds, Spearman-Brown); densities = binomial split of
#   each PN's dendritic NP-DCVs with half its cable (20 seeds). PN pairs of one type (same side / opposite / FAFB-BANC): double-entry
#   pair correlation. Variance shares: PN-level LMM y ~ dataset + (1|type) + (1|type:dataset) + (1|type:dataset:side), residual =
#   individual PN (with its measurement noise).
# DCV RICHNESS  per copy: lm(q ~ predictor + dataset), predictors dendritic density and/or other-T-bar load; R^2 added, within-dataset
#   rho, and the residual's L-R and FAFB-BANC rho.
# OUTPUT data/derived/al_glom_lr/unnorm/al_glom_lr_unnorm_{copy,rho,pairs,varcomp,richness}.csv
suppressMessages({ library(data.table); library(lme4) })
OUT <- "data/derived/al_glom_lr/unnorm"; IN <- "data/cache/al_tbar_load"; O2 <- "data/derived/al_tbar_load/o2_inputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_SYN <- 30L; MIN_REST <- 5L; MIN_RN <- 10L; N_SPLIT <- 20L; DSS <- c("fafb", "banc"); set.seed(3)
cl <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))[class == "PN", .(dataset = tolower(dataset), id, pn_sub)]
neu <- rbindlist(lapply(DSS, function(d) fread(file.path(O2, sprintf("al_tbar_load_load_neurons_%s.csv", d)), colClasses = list(character = "id"))))
neu <- merge(neu, cl, by = c("dataset", "id"), all.x = TRUE)
st <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_sites_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")),
  select = c("pre", "tbar_id", "dataset", "comp", "neuropil", "n_rows", "n_rn_rows", "n_pn_rows", "n_ln_rows", "n_cn_rows", "n_oth_rows", "load_250", "n_200"))))
st <- merge(st, neu[, .(dataset, pre = id, labelled, side, type, pn_sub)], by = c("dataset", "pre"))
inc <- st[neuropil %in% "AL", .(rows_al = sum(n_rows)), by = .(dataset, pre)][rows_al >= MIN_SYN]
st[, comp := fifelse(labelled %in% TRUE & comp %in% c("axon", "dendrite", "pnl"), comp, fifelse(neuropil %in% "AL", "dendrite", "axon"))]
s <- st[pn_sub %in% "uPN" & comp == "dendrite" & paste(dataset, pre) %in% inc[, paste(dataset, pre)] & (n_rn_rows + n_pn_rows + n_ln_rows + n_cn_rows + n_oth_rows) > 0]
rm(st); s[, rn := n_rn_rows > 0]; s[, glom := type]
s[, load_w := pmin(load_250, stats::quantile(load_250[!rn], 0.95)), by = .(dataset, pre)]
dd <- rbindlist(lapply(DSS, function(d) fread(file.path("data/derived/al_glom_lr/dend_density", sprintf("al_glom_lr_dend_density_%s.csv", d)), colClasses = list(character = "pre"))), fill = TRUE)
# the density table may cover more PNs than the analysis uses; every PN used here needs a measured density
dd <- dd[paste(dataset, pre) %in% s[, paste(dataset, pre)]]
stopifnot(all(dd$status == "ok"), all(unique(s[, paste(dataset, pre)]) %in% dd[, paste(dataset, pre)]))
# n_np_dend_vol: the count beside a volume from another split, where a table has one (else n_np_dend)
if (!"n_np_dend_vol" %in% names(dd)) dd[, n_np_dend_vol := n_np_dend]
dd[is.na(n_np_dend_vol) & is.finite(dend_vol_um3), n_np_dend_vol := n_np_dend]   # a PN without a published volume stays NA
CP <- c("dataset", "side", "glom")
qual <- s[, .(n_rn = sum(rn), n_pn = uniqueN(pre)), by = CP][n_rn >= MIN_RN]
L2 <- function(x) log2(x + 0.01)
copy_q <- function(x, dens = dd) {   # every quantity per copy (x = sites, possibly a split half)
  a <- x[, .(rn_load = log2(mean(load_250[rn])), rn_load_w = log2(mean(load_w[rn])), rn_n200 = L2(mean(n_200[rn])),
             oth_load = log2(mean(load_250[!rn])), oth_load_w = log2(mean(load_w[!rn]))), by = CP]
  a[, ratio_w := rn_load_w - oth_load_w]
  pnl <- unique(x[, c(CP, "pre"), with = FALSE]); dz <- merge(pnl, dens, by = c("dataset", "pre"))
  b <- dz[, .(dens_um = log2(sum(n_np_dend) / sum(dend_cable_um)), dens_um3 = log2(sum(n_np_dend_vol, na.rm = TRUE) / sum(dend_vol_um3, na.rm = TRUE))), by = CP]
  merge(merge(a, b, by = CP), qual[, ..CP], by = CP) }
Q <- c("rn_load", "rn_load_w", "rn_n200", "oth_load", "oth_load_w", "dens_um", "dens_um3", "ratio_w")
cpv <- copy_q(s); fwrite(cpv, file.path(OUT, "al_glom_lr_unnorm_copy.csv"))
sp <- function(a, b) suppressWarnings(stats::cor(a, b, method = "spearman", use = "complete.obs"))
bci <- function(a, b) unname(stats::quantile(replicate(2000, { k <- sample(length(a), replace = TRUE); sp(a[k], b[k]) }), c(.025, .975), na.rm = TRUE))
both <- qual[, .N, by = .(dataset, glom)][, .N, by = glom][N == 2, glom]
pool_ds <- function(x) {   # sides pooled per dataset (for FAFB-BANC): copies merged into one per type and dataset
  y <- copy(x); y[, side := "both"]; q0 <- qual; qual <<- unique(qual[, .(dataset, side = "both", glom, n_rn = 1, n_pn = 1)])
  r <- copy_q(y); qual <<- q0; r[glom %in% both] }
rho3 <- function(cp, gp, q) { w <- dcast(cp, dataset + glom ~ side, value.var = q)
  g <- dcast(gp, glom ~ dataset, value.var = q)
  one <- function(lab, a, b) { ok <- is.finite(a) & is.finite(b); ci <- bci(a[ok], b[ok]); data.table(quantity = q, comparison = lab, rho = sp(a[ok], b[ok]), lo = ci[1], hi = ci[2], n = sum(ok)) }
  rbind(one("lr_fafb", w[dataset == "fafb", left], w[dataset == "fafb", right]), one("lr_banc", w[dataset == "banc", left], w[dataset == "banc", right]),
        one("fb_pooled", g$fafb, g$banc)) }
gpv <- pool_ds(s)
RHO <- rbindlist(lapply(Q, function(q) rho3(cpv, gpv, q)))
# ceilings: T-bar quantities by site split; densities by binomial split of each PN's dendritic NP-DCVs
ceil <- rbindlist(lapply(seq_len(N_SPLIT), function(i) { set.seed(100 + i)
  x <- copy(s); x[, half := sample(rep(1:2, length.out = .N)), by = .(dataset, pre, rn)]
  d1 <- copy(dd)[, n_np_dend := stats::rbinom(.N, n_np_dend, 0.5)][, n_np_dend_vol := suppressWarnings(stats::rbinom(.N, n_np_dend_vol, 0.5))][, dend_cable_um := dend_cable_um / 2][, dend_vol_um3 := dend_vol_um3 / 2]
  d2 <- merge(dd[, .(dataset, pre, n0 = n_np_dend, v0 = n_np_dend_vol)], d1[, .(dataset, pre, n1 = n_np_dend, v1 = n_np_dend_vol)], by = c("dataset", "pre"))[
    , .(dataset, pre, n_np_dend = n0 - n1, n_np_dend_vol = v0 - v1)][dd[, .(dataset, pre, dend_cable_um = dend_cable_um / 2, dend_vol_um3 = dend_vol_um3 / 2)], on = c("dataset", "pre")]
  h1 <- copy_q(x[half == 1], d1); h2 <- copy_q(x[half == 2], d2); m <- merge(h1, h2, by = CP)
  rbindlist(lapply(Q, function(q) m[, .(quantity = q, r = sp(get(paste0(q, ".x")), get(paste0(q, ".y")))), by = dataset])) }))
ceil <- ceil[, .(r_half = mean(r, na.rm = TRUE)), by = .(quantity, dataset)][, ceiling := 2 * pmax(r_half, 0) / (1 + pmax(r_half, 0))]
cw <- dcast(ceil, quantity ~ dataset, value.var = "ceiling")
RHO <- merge(RHO, rbind(cw[, .(quantity, comparison = "lr_fafb", ceiling = fafb)], cw[, .(quantity, comparison = "lr_banc", ceiling = banc)],
                        cw[, .(quantity, comparison = "fb_pooled", ceiling = sqrt(fafb * banc))]), by = c("quantity", "comparison"))
fwrite(RHO, file.path(OUT, "al_glom_lr_unnorm_rho.csv"))
# ---- PN level: pairs and variance components ----------------------------------------------------------------------------
pn <- s[, .(side = side[1], glom = glom[1], nrn = sum(rn), nr = sum(!rn), rn_load = log2(mean(load_250[rn])), rn_load_w = log2(mean(load_w[rn])),
            rn_n200 = L2(mean(n_200[rn])), oth_load = log2(mean(load_250[!rn])), oth_load_w = log2(mean(load_w[!rn]))), by = .(dataset, pre)][nrn >= 5 & nr >= MIN_REST]
pn[, ratio_w := rn_load_w - oth_load_w]
pn <- merge(pn, dd[, .(dataset, pre, dens_um = log2(dens_um), dens_um3 = log2(dens_um3))], by = c("dataset", "pre"))
P <- merge(pn, pn, by = "glom", allow.cartesian = TRUE)[pre.x < pre.y]
P[, cls := fifelse(dataset.x != dataset.y, "FAFB vs BANC", fifelse(side.x == side.y, "same side", "opposite side"))]
P[, ds := fifelse(dataset.x == dataset.y, dataset.x, "fafb-banc")]
pic <- function(a, b) { stats::cor(c(a, b), c(b, a), use = "complete.obs") }
PAIRS <- rbindlist(lapply(Q, function(q) P[, .(quantity = q, pairs = .N, r = pic(get(paste0(q, ".x")), get(paste0(q, ".y")))), by = .(ds, cls)]))
fwrite(PAIRS, file.path(OUT, "al_glom_lr_unnorm_pairs.csv"))
VC <- rbindlist(lapply(setdiff(Q, "dens_um3"), function(q) {
  m <- suppressMessages(lmer(as.formula(paste(q, "~ dataset + (1|glom) + (1|glom:dataset) + (1|glom:dataset:side)")), data = pn, REML = TRUE))
  v <- as.data.table(as.data.frame(VarCorr(m)))[, .(term = grp, var = vcov)]; v[, share := var / sum(var)]
  v[, term := c(glom = "shared type (both animals)", "glom:dataset" = "animal-specific type", "glom:dataset:side" = "side-specific", Residual = "individual PN")[term]]
  cbind(quantity = q, n_pn = nrow(pn), v) }))
fwrite(VC, file.path(OUT, "al_glom_lr_unnorm_varcomp.csv"))
# ---- does dendritic DCV richness explain the RN-synapse load? ---------------------------------------------------------------
RICH <- rbindlist(lapply(list(c("rn_load", "dens_um"), c("rn_load_w", "dens_um"), c("rn_n200", "dens_um"), c("oth_load_w", "dens_um"),
                              c("rn_load_w", "oth_load_w"), c("rn_load_w", "dens_um + oth_load_w")), function(qp) { q <- qp[1]; pr <- qp[2]
  x <- copy(cpv); f <- stats::lm(as.formula(paste(q, "~", pr, "+ dataset")), data = x); x[, res := stats::residuals(f)]
  f0 <- stats::lm(as.formula(paste(q, "~ dataset")), data = x)
  w <- dcast(x, dataset + glom ~ side, value.var = "res")
  gx <- copy(gpv); fg <- stats::lm(as.formula(paste(q, "~", pr, "+ dataset")), data = gx); gx[, res := stats::residuals(fg)]; g <- dcast(gx, glom ~ dataset, value.var = "res")
  p1 <- strsplit(pr, " + ", fixed = TRUE)[[1]][1]
  data.table(quantity = q, predictor = pr, n_copies = nrow(x), r2_total = summary(f)$r.squared, r2_dataset_only = summary(f0)$r.squared,
             r2_added_by_predictor = summary(f)$r.squared - summary(f0)$r.squared,
             rho_within_fafb = sp(x[dataset == "fafb", get(q)], x[dataset == "fafb", get(p1)]), rho_within_banc = sp(x[dataset == "banc", get(q)], x[dataset == "banc", get(p1)]),
             resid_lr_fafb = sp(w[dataset == "fafb", left], w[dataset == "fafb", right]), resid_lr_banc = sp(w[dataset == "banc", left], w[dataset == "banc", right]),
             resid_fb_pooled = sp(g$fafb, g$banc)) }))
fwrite(RICH, file.path(OUT, "al_glom_lr_unnorm_richness.csv"))
print(dcast(RHO, quantity ~ comparison, value.var = c("rho", "ceiling"))[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
print(dcast(PAIRS, quantity ~ ds + cls, value.var = "r")[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
print(dcast(VC, quantity ~ term, value.var = "share")[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
print(RICH[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
