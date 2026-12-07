#!/usr/bin/env Rscript
########################################################################
#### al_pn_load_rn_az_robust.R -- robustness of the AL active-zone result ####
#### (figure 3o): PN T-bars onto receptor neurons more often have an  ####
#### NP-DCV within 0.2 um than the same PN's other T-bars             ####
########################################################################
# Figure 3p: a second analysis showing the robustness of the PN-RN observation.
#   /Library/Frameworks/R.framework/Resources/bin/Rscript R/analysis/al_pn_load_rn_az_robust.R
# POPULATION as figure 3k (R/analysis/al_tbar_load_class_tables.R, R/analysis/al_glom_lr_class.R): AL PNs >= 30 AL rows (uni- and
#   multiglomerular), dendritic T-bars with >= 1 identified partner; RN T-bar = >= 1 receptor-neuron partner (ORN, HRN/TRN, AC);
#   other = every other such T-bar of the PN. A PN enters a row with >= 1 RN and >= 5 other T-bars.
# READOUT occupancy: >= 1 own NP-DCV within 0.2 um of the T-bar (medoid point). Fold = sum over PNs of RN T-bars occupied / sum over
#   PNs of n_RN x the PN's occupied share at its other T-bars (pooled within-PN O/E, as 3k). 95% CI: 2,000 PN resamples.
#   Null: RN labels shuffled among each PN's own T-bars (200 shuffles), the same estimator; the grey band is its 2.5-97.5%.
# VARIANTS (rows; criterion pre-stated in the report: "robust" = fold > 1 with CI excluding 1 in both datasets for rows 1-9)
#   1 main                       as above (reproduces the class table's occ_az fold)
#   2 per-PN median              median over PNs (>= 5 RN T-bars) of (O + 0.5) / (E + 0.5); PN bootstrap CI
#   3 drop most loaded PNs       PNs with the top 5% mean NP-DCV load at their dendritic T-bars removed
#   4 per-T-bar cap              active-zone COUNT, each T-bar capped at its PN's 95th percentile of other T-bars (at least 1)
#   5 cutoff 0.15 / 0.3 um       occupancy at 150 and 300 nm (O2 R/process/al_pn_load_rn_az_counts.R)
#   6 matched polyadic size      O/E within strata of the T-bar's postsynaptic row count (1, 2, 3, >= 4) inside each PN
#     matched cable caliber      O/E within strata of local cable volume (K250 quintile, O2 R/process/al_glom_lr_calibre.R) inside each PN
#   7 ORN only / hygro-thermo    RN T-bars restricted to ORN partners, or to HRN/TRN/AC partners (other T-bars as before)
#   8 left / right PNs
#   9 uniglomerular / multiglomerular PNs
#  10 all DCVs / non-NP DCVs     the same occupancy with every DCV detection, or non-NP detections only (sensitivity, not criterion)
#  11 label-shuffle null         the main estimator with RN labels shuffled within PN (median and 95% of 200 shuffles)
# OUTPUT data/derived/al_glom_lr/az_robust/al_pn_load_rn_az_robust.csv (one row per variant x dataset)
suppressMessages(library(data.table))
OUT <- "data/derived/al_glom_lr/az_robust"; IN <- "data/cache/al_tbar_load"; O2 <- "data/derived/al_tbar_load/o2_inputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_SYN <- 30L; MIN_REST <- 5L; B <- 2000L; NS <- 200L; DSS <- c("fafb", "banc")
cl <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))[class == "PN", .(dataset = tolower(dataset), id, pn_sub)]
neu <- rbindlist(lapply(DSS, function(d) fread(file.path(O2, sprintf("al_tbar_load_load_neurons_%s.csv", d)), colClasses = list(character = "id"))))
neu <- merge(neu, cl, by = c("dataset", "id"), all.x = TRUE); neu[, included := rows_al >= MIN_SYN]
st <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_sites_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")),
  select = c("pre", "tbar_id", "dataset", "comp", "neuropil", "n_rows", "n_rn_rows", "n_pn_rows", "n_ln_rows", "n_cn_rows", "n_oth_rows", "load_250", "n_200"))))
st <- merge(st, neu[, .(dataset, pre = id, labelled, included, side, pn_sub)], by = c("dataset", "pre"))
st[, comp_src := fifelse(labelled %in% TRUE & comp %in% c("axon", "dendrite", "pnl"), "swc", "neuropil")]
st[comp_src == "neuropil", comp := fifelse(neuropil %in% "AL", "dendrite", fifelse(is.na(neuropil) | neuropil == "", NA_character_, "axon"))]
s <- st[included == TRUE & comp == "dendrite" & (n_rn_rows + n_pn_rows + n_ln_rows + n_cn_rows + n_oth_rows) > 0]; rm(st)
pt <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_partners_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
pt <- merge(pt, s[, .(dataset, tbar_id)], by = c("dataset", "tbar_id"))
pt[post_class == "RN" & !grepl("^(ORN|HRN|TRN|AC neuron)", post_type), post_class := fifelse(grepl("LN", post_type), "LN", "PN")]
k_rn <- unique(pt[post_class == "RN", paste(dataset, tbar_id)]); k_orn <- unique(pt[post_class == "RN" & grepl("^ORN", post_type), paste(dataset, tbar_id)])
s[, key := paste(dataset, tbar_id)]; s[, `:=`(rn = key %in% k_rn, orn = key %in% k_orn)]
s[, hrn := key %in% unique(pt[post_class == "RN" & !grepl("^ORN", post_type), paste(dataset, tbar_id)])]
# O2 radius counts (np / all / non at 150, 200, 300 nm) and SWC cable volume (K250)
cn <- rbindlist(lapply(DSS, function(d) fread(file.path(OUT, sprintf("al_pn_load_rn_az_counts_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
s <- merge(s, cn[, !"pre"], by = c("dataset", "tbar_id")); stopifnot(mean(s$n200_np == s$n_200) > 0.999)
kv <- rbindlist(lapply(DSS, function(d) fread(file.path(OUT, sprintf("al_glom_lr_calibre_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
# T-bar ids are assigned per O2 run, so a calibre table from another run joins to the wrong sites: within a PN it covers,
# every site must have a row
orphan <- s[paste(dataset, pre) %in% kv[, paste(dataset, pre)] & !paste(dataset, tbar_id) %in% kv[, paste(dataset, tbar_id)], .N]
if (orphan > 0) stop("al_pn_load_rn_az_robust: ", orphan, " sites of PNs in al_glom_lr_calibre_<ds>.csv.gz have no row there -- the calibre table was not made ",
                     "from these site tables; re-run R/process/al_glom_lr_calibre.R on O2 on the current sites")
s <- merge(s, kv[, .(dataset, tbar_id, K250, d_node)], by = c("dataset", "tbar_id"), all.x = TRUE)
s[, cal_ok := !is.na(K250) & d_node <= 1500 & K250 > 0]
s[, cal_q := NA_integer_][cal_ok == TRUE, cal_q := cut(frank(K250, ties.method = "random") / .N, seq(0, 1, 0.2), labels = FALSE, include.lowest = TRUE), by = dataset]
s[, poly_q := pmin(n_rows, 4L)]
for (v in c("np", "all", "non")) for (r in c(150, 200, 300)) s[, paste0("o", r, "_", v) := as.numeric(get(paste0("n", r, "_", v)) >= 1)]
s[, n200_cap := pmin(n_200, pmax(1, stats::quantile(n_200[!rn], 0.95))), by = .(dataset, pre)]
s[, pn_load := mean(load_250), by = .(dataset, pre)]
message("sites ", nrow(s), "; RN ", sum(s$rn), "; calibre ok ", round(mean(s$cal_ok), 3))

# ---- estimators ---------------------------------------------------------------------------------------------------------
# a site table x with columns rn (logical), y (readout), pre, optionally strat; returns per-PN O and E (E within strata)
pn_oe <- function(x, strat = NULL) {
  k <- c("pre", strat)
  r <- x[, .(O = sum(y[rn]), nc = sum(rn), mo = if (any(!rn)) mean(y[!rn]) else NA_real_, nr = sum(!rn)), by = k]
  r <- r[nc >= 1 & nr >= (if (is.null(strat)) MIN_REST else 3L) & is.finite(mo)]
  pn_ok <- x[, .(nr_all = sum(!rn), nc_all = sum(rn)), by = pre][nr_all >= MIN_REST & nc_all >= 1, pre]
  r[pre %in% pn_ok, .(O = sum(O), E = sum(nc * mo), nc = sum(nc)), by = pre] }
pooled <- function(a) sum(a$O) / sum(a$E)
pn_median <- function(a) { a <- a[nc >= 5]; stats::median((a$O + 0.5) / (a$E + 0.5)) }
boot <- function(a, f, seed = 42) { set.seed(seed); n <- nrow(a); q <- stats::quantile(replicate(B, f(a[sample.int(n, n, TRUE)])), c(.025, .975), na.rm = TRUE, names = FALSE); q }
shuffle_null <- function(x, f, strat = NULL, seed = 7) { set.seed(seed)
  v <- replicate(NS, { z <- copy(x); z[, rn := sample(rn), by = pre]; f(pn_oe(z, strat)) })
  stats::quantile(v, c(.025, .5, .975), na.rm = TRUE, names = FALSE) }
row_fit <- function(x, f = pooled, strat = NULL) { a <- pn_oe(x, strat); ci <- boot(a, f); nu <- shuffle_null(x, f, strat)
  data.table(fold = f(a), lo = ci[1], hi = ci[2], null_lo = nu[1], null_mid = nu[2], null_hi = nu[3], n_pn = if (identical(f, pn_median)) sum(a$nc >= 5) else nrow(a), n_rn = sum(a$nc)) }
V <- list(
  list(id = 1,  grp = "main",      label = "all PNs, pooled",                 x = function(d) d[, .(pre, rn, y = o200_np)]),
  list(id = 2,  grp = "per PN",    label = "median PN",                       x = function(d) d[, .(pre, rn, y = o200_np)], f = pn_median),
  list(id = 3,  grp = "outliers",  label = "without the most loaded 5% of PNs", x = function(d) d[pn_load <= stats::quantile(unique(d[, .(pre, pn_load)])$pn_load, 0.95), .(pre, rn, y = o200_np)]),
  list(id = 4,  grp = "outliers",  label = "NP-DCV count, capped per T-bar",  x = function(d) d[, .(pre, rn, y = n200_cap)]),
  list(id = 5,  grp = "distance",  label = "within 0.15 \u00b5m",              x = function(d) d[, .(pre, rn, y = o150_np)]),
  list(id = 5,  grp = "distance",  label = "within 0.3 \u00b5m",               x = function(d) d[, .(pre, rn, y = o300_np)]),
  list(id = 6,  grp = "matched",   label = "matched on partner count",        x = function(d) d[, .(pre, rn, y = o200_np, s = poly_q)], strat = "s"),
  list(id = 6,  grp = "matched",   label = "matched on cable caliber",        x = function(d) d[cal_ok == TRUE, .(pre, rn, y = o200_np, s = cal_q)], strat = "s"),
  list(id = 7,  grp = "partner",   label = "olfactory RNs only",              x = function(d) d[orn | !rn, .(pre, rn, y = o200_np)]),
  list(id = 7,  grp = "partner",   label = "hygro-/thermo-RNs only",          x = function(d) d[hrn | !rn, .(pre, rn, y = o200_np)]),
  list(id = 8,  grp = "side",      label = "left PNs",                        x = function(d) d[side == "left", .(pre, rn, y = o200_np)]),
  list(id = 8,  grp = "side",      label = "right PNs",                       x = function(d) d[side == "right", .(pre, rn, y = o200_np)]),
  list(id = 9,  grp = "PN class",  label = "uniglomerular PNs",               x = function(d) d[pn_sub %in% "uPN", .(pre, rn, y = o200_np)]),
  list(id = 9,  grp = "PN class",  label = "multiglomerular PNs",             x = function(d) d[pn_sub %in% "mPN", .(pre, rn, y = o200_np)]),
  list(id = 10, grp = "vesicles",  label = "all DCVs",                        x = function(d) d[, .(pre, rn, y = o200_all)]),
  list(id = 10, grp = "vesicles",  label = "non-NP DCVs only",                x = function(d) d[, .(pre, rn, y = o200_non)]))
res <- rbindlist(lapply(DSS, function(ds) { d <- s[dataset == ds]
  rbindlist(lapply(seq_along(V), function(i) { v <- V[[i]]; message(ds, " ", v$label)
    r <- row_fit(v$x(d), if (is.null(v$f)) pooled else v$f, v$strat)
    cbind(data.table(dataset = ds, order = i, row_id = v$id, group = v$grp, label = v$label), r) })) }))
# row 11: the null itself (median and 95% of the main estimator under shuffled labels)
nul <- res[label == "all PNs, pooled", .(dataset, order = length(V) + 1L, row_id = 11, group = "null", label = "RN labels shuffled within PN",
                                         fold = null_mid, lo = null_lo, hi = null_hi, null_lo, null_mid, null_hi, n_pn, n_rn)]
res <- rbind(res, nul)
res[, ci_excludes_1 := lo > 1 | hi < 1]; res[, above_null := lo > null_hi]
crit <- res[row_id <= 9, .(robust_both = all(fold > 1 & lo > 1)), by = .(label)][, .(label, robust_both)]
res <- merge(res, crit, by = "label", all.x = TRUE)[order(dataset, order)]
chk <- fread("data/derived/al_glom_lr/class/al_glom_lr_class_variants.csv")[stratum == "all" & readout == "occ_az" & variant == "b_winsorised_or_occupancy", .(dataset, value)]
print(merge(res[label == "all PNs, pooled", .(dataset, fold)], chk, by = "dataset")); stopifnot(max(abs(merge(res[label == "all PNs, pooled", .(dataset, fold)], chk, by = "dataset")[, fold - value])) < 1e-9)
fwrite(res, file.path(OUT, "al_pn_load_rn_az_robust.csv"))
print(dcast(res, order + label ~ dataset, value.var = c("fold", "lo", "hi", "null_hi"))[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
print(crit)
