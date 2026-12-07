#!/usr/bin/env Rscript
########################################################################
#### al_pn_load_pn_rn_load_by_glom.R -- the PN -> RN connection weighted  ####
#### by NP-DCV load, per glomerulus and hemisphere (figure 3p cand.)  ####
########################################################################
# PN-RN synapses weighted by NP-DCV load, by glomerulus.
#   /Library/Frameworks/R.framework/Resources/bin/Rscript R/analysis/al_pn_load_pn_rn_load_by_glom.R
# SITES as R/analysis/al_glom_lr.R: uniglomerular-PN dendritic T-bars with >= 1 identified partner (PNs >= 30 AL rows); RN T-bar =
#   >= 1 receptor-neuron partner row. Unit = GLOMERULUS (PN types of one glomerulus pooled); copy = glomerulus x dataset x side with
#   >= 10 RN T-bars.
# QUANTITIES per copy (log2)
#   total     load-weighted PN -> RN connection: sum over the copy's PN -> RN T-bars of load_250 (NP-DCVs, lambda 250 nm)
#   per_syn   load-weighted mean per PN -> RN synapse: sum(load_250 x RN rows) / sum(RN rows) (each synapse carries its T-bar's load)
#   per_tbar  mean load_250 per PN -> RN T-bar (the unnormalised quantity of section 12, glomerulus unit)
#   n_syn     PN -> RN synapse rows; n_tbar PN -> RN T-bars; dens dendritic NP-DCVs per um (R/process/al_glom_lr_dend_density.R)
# AGREEMENT Spearman over glomeruli: FAFB L-R, BANC L-R, FAFB-BANC (sides pooled: the dataset's two sides summed / combined), 95% CI
#   over glomerulus resamples, one-sided permutation P (10,000). EXPLAINED: within-dataset Spearman with n_syn and dens; R^2 added by
#   log n_syn and log dens (lm with dataset); agreement of the residuals.
# OUTPUT data/derived/al_glom_lr/load_by_glom/al_pn_load_pn_rn_load_by_glom_{copy,rho,explained}.csv
suppressMessages(library(data.table))
OUT <- "data/derived/al_glom_lr/load_by_glom"; IN <- "data/cache/al_tbar_load"; O2 <- "data/derived/al_tbar_load/o2_inputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_SYN <- 30L; MIN_RN <- 10L; DSS <- c("fafb", "banc"); set.seed(5)
cl <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))[class == "PN", .(dataset = tolower(dataset), id, pn_sub)]
neu <- rbindlist(lapply(DSS, function(d) fread(file.path(O2, sprintf("al_tbar_load_load_neurons_%s.csv", d)), colClasses = list(character = "id"))))
neu <- merge(neu, cl, by = c("dataset", "id"), all.x = TRUE)
st <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_sites_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")),
  select = c("pre", "tbar_id", "dataset", "comp", "neuropil", "n_rows", "n_rn_rows", "n_pn_rows", "n_ln_rows", "n_cn_rows", "n_oth_rows", "load_250"))))
st <- merge(st, neu[, .(dataset, pre = id, labelled, side, type, pn_sub)], by = c("dataset", "pre"))
inc <- st[neuropil %in% "AL", .(rows_al = sum(n_rows)), by = .(dataset, pre)][rows_al >= MIN_SYN]
st[, comp := fifelse(labelled %in% TRUE & comp %in% c("axon", "dendrite", "pnl"), comp, fifelse(neuropil %in% "AL", "dendrite", "axon"))]
s <- st[pn_sub %in% "uPN" & comp == "dendrite" & paste(dataset, pre) %in% inc[, paste(dataset, pre)] & (n_rn_rows + n_pn_rows + n_ln_rows + n_cn_rows + n_oth_rows) > 0]
rm(st); s[, glom := sub("_[^_]*PN[0-9]*$", "", type)]
r <- s[n_rn_rows > 0]
dd <- rbindlist(lapply(DSS, function(d) fread(file.path("data/derived/al_glom_lr/dend_density", sprintf("al_glom_lr_dend_density_%s.csv", d)), colClasses = list(character = "pre"))), fill = TRUE)
agg <- function(x, by) {
  a <- x[, .(total = log2(sum(load_250)), per_syn = log2(sum(load_250 * n_rn_rows) / sum(n_rn_rows)), per_tbar = log2(mean(load_250)),
             n_syn = sum(n_rn_rows), n_tbar = .N), by = by]
  pn <- unique(s[, c(by, "pre"), with = FALSE]); dz <- merge(pn, dd, by = c("dataset", "pre"))
  merge(a, dz[, .(dens = log2(sum(n_np_dend) / sum(dend_cable_um))), by = by], by = by) }
cp <- agg(r, c("dataset", "side", "glom"))[n_tbar >= MIN_RN]
both_sides <- cp[, .N, by = .(dataset, glom)][N == 2]
gl <- agg(r, c("dataset", "glom"))[n_tbar >= MIN_RN]          # sides pooled (summed / combined)
gl <- gl[glom %in% gl[, .N, by = glom][N == 2, glom]]
fwrite(rbind(cp, gl[, side := "both"], use.names = TRUE), file.path(OUT, "al_pn_load_pn_rn_load_by_glom_copy.csv"))
sp <- function(a, b) suppressWarnings(stats::cor(a, b, method = "spearman", use = "complete.obs"))
test <- function(a, b) { ok <- is.finite(a) & is.finite(b); a <- a[ok]; b <- b[ok]; o <- sp(a, b)
  nl <- replicate(10000, sp(a, sample(b))); ci <- stats::quantile(replicate(2000, { k <- sample(length(a), replace = TRUE); sp(a[k], b[k]) }), c(.025, .975), na.rm = TRUE, names = FALSE)
  data.table(rho = o, lo = ci[1], hi = ci[2], p_perm = (1 + sum(nl >= o)) / 10001, n = length(a)) }
Q <- c("total", "per_syn", "per_tbar", "n_syn", "dens")
pairs3 <- function(cpx, glx, q) { w <- dcast(cpx, dataset + glom ~ side, value.var = q); g <- dcast(glx, glom ~ dataset, value.var = q)
  rbind(cbind(quantity = q, comparison = "lr_fafb", test(w[dataset == "fafb", left], w[dataset == "fafb", right])),
        cbind(quantity = q, comparison = "lr_banc", test(w[dataset == "banc", left], w[dataset == "banc", right])),
        cbind(quantity = q, comparison = "fb_pooled", test(g$fafb, g$banc))) }
RHO <- rbindlist(lapply(Q, function(q) pairs3(cp, gl, q)))
# what explains the load-weighted connection: synapse count and dendritic density; agreement of what is left
EX <- rbindlist(lapply(c("total", "per_syn"), function(q) rbindlist(lapply(c("n_syn", "dens", "n_syn + dens"), function(pr) {
  f0 <- stats::lm(as.formula(paste(q, "~ dataset")), data = cp); f1 <- stats::lm(as.formula(paste(q, "~ dataset +", gsub("n_syn", "log2(n_syn)", pr))), data = cp)
  x <- copy(cp)[, res := stats::residuals(f1)]; g <- copy(gl); g[, res := stats::residuals(stats::lm(as.formula(paste(q, "~ dataset +", gsub("n_syn", "log2(n_syn)", pr))), data = g))]
  w <- dcast(x, dataset + glom ~ side, value.var = "res"); gg <- dcast(g, glom ~ dataset, value.var = "res"); p1 <- strsplit(pr, " + ", fixed = TRUE)[[1]][1]
  data.table(quantity = q, predictor = pr, r2_added = summary(f1)$r.squared - summary(f0)$r.squared,
             rho_with_fafb = if (pr == "n_syn + dens") NA_real_ else sp(cp[dataset == "fafb", get(q)], cp[dataset == "fafb", get(p1)]),
             rho_with_banc = if (pr == "n_syn + dens") NA_real_ else sp(cp[dataset == "banc", get(q)], cp[dataset == "banc", get(p1)]),
             resid_lr_fafb = sp(w[dataset == "fafb", left], w[dataset == "fafb", right]), resid_lr_banc = sp(w[dataset == "banc", left], w[dataset == "banc", right]),
             resid_fb_pooled = sp(gg$fafb, gg$banc)) }))))
fwrite(RHO, file.path(OUT, "al_pn_load_pn_rn_load_by_glom_rho.csv")); fwrite(EX, file.path(OUT, "al_pn_load_pn_rn_load_by_glom_explained.csv"))
print(dcast(RHO, quantity ~ comparison, value.var = c("rho", "p_perm", "n"))[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 2) else z)])
print(EX[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
message("copies: ", paste(cp[, .N, by = .(dataset, side)][, paste(dataset, side, N)], collapse = ", "), "; glomeruli in all four: ", cp[, .N, by = glom][N == 4, .N])
