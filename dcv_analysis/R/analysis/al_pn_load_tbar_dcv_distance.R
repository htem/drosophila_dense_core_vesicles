#!/usr/bin/env Rscript
########################################################################
#### al_pn_load_tbar_dcv_distance.R -- where around a PN T-bar point do  ####
#### its own DCVs concentrate, FAFB vs BANC? ("active zone" check)   ####
########################################################################
# Checks the "active zone" wording.
# INPUT data/derived/al_glom_lr/tbar_distance/ from R/process/al_pn_load_tbar_dcv_distance.R (O2 job 405c6fb3): per PN, query class
#   (rn / other dendritic sites, axon sites, al_row = AL synapse rows) x point (site; row point variants) x set (np / non / all / null)
#   counts of own DCVs by 25-nm distance bin; null = per simulated uniform-in-cytoplasm point (M = 10 per detection, by compartment).
# QUANTITIES (50-nm bins, 0-1.5 um; PNs with an SWC only)
#   g     observed / expected count, expected = null per simulated point x n_sim / M x (n_set / n_all) [the PN's own set fraction;
#         exact for "all"]. g > 1 = more DCVs at that distance from T-bar points than if the PN's DCVs filled its cytoplasm uniformly.
#   g_rel g divided by its 1.0-1.5 um mean (shape only).
#   rn_fold  within-PN O/E of the count in each bin, RN vs other dendritic sites (the 3o contrast, resolved by distance).
#   CIs: 1,000 PN resamples.
# OUTPUT data/derived/al_glom_lr/tbar_distance/al_tbar_distance_{g,rnfold,onset}.csv
suppressMessages(library(data.table))
D <- "data/derived/al_glom_lr/tbar_distance"; DSS <- c("fafb", "banc"); M <- 10; B <- 1000L; W <- 50; set.seed(23)
h <- rbindlist(lapply(DSS, function(d) fread(file.path(D, sprintf("al_tbar_distance_hist_%s.csv.gz", d)), colClasses = list(character = "pre"))))
pn <- rbindlist(lapply(DSS, function(d) fread(file.path(D, sprintf("al_tbar_distance_pn_%s.csv", d)), colClasses = list(character = "pre"))))[status == "ok" & n_all > 0]
h <- h[paste(dataset, pre) %in% pn[, paste(dataset, pre)]]
h[, b := (bin %/% W) * W]
nq <- unique(h[, .(dataset, pre, cls, point, n_q)])
a <- h[, .(count = sum(count)), by = .(dataset, pre, cls, point, set, b)]
gr <- CJ(b = seq(0, 1500 - W, W), set = c("np", "non", "all", "null"))[, k := 1L]
full <- merge(copy(nq)[, k := 1L], gr, by = "k", allow.cartesian = TRUE)[, k := NULL]
a <- merge(full, a, by = c("dataset", "pre", "cls", "point", "set", "b"), all.x = TRUE); a[is.na(count), count := 0]
w <- dcast(a, dataset + pre + cls + point + n_q + b ~ set, value.var = "count")
w <- merge(w, pn[, .(dataset, pre, n_np, n_non, n_all, n_sim)], by = c("dataset", "pre"))
w[, exp_all := null * n_sim / M]                                            # expected all-DCV count at this distance
for (s in c("np", "non", "all")) w[, paste0("exp_", s) := exp_all * get(paste0("n_", s)) / n_all]
# g per dataset x cls x point x set x bin, with PN bootstrap
gstat <- function(x, s) sum(x[[s]]) / sum(x[[paste0("exp_", s)]])
G <- list()
for (k in split(w, by = c("dataset", "cls", "point"))) { ids <- unique(k$pre)
  for (s in c("np", "non", "all")) {
    O <- as.matrix(dcast(k, b ~ pre, value.var = s)[, -1]); E <- as.matrix(dcast(k, b ~ pre, value.var = paste0("exp_", s))[, -1]); bb <- sort(unique(k$b))
    bt <- replicate(B, { j <- sample.int(ncol(O), ncol(O), TRUE); rowSums(O[, j, drop = FALSE]) / rowSums(E[, j, drop = FALSE]) })
    G[[length(G) + 1]] <- data.table(dataset = k$dataset[1], cls = k$cls[1], point = k$point[1], set = s, b = bb, obs = rowSums(O), exp = rowSums(E), g = rowSums(O) / rowSums(E),
      lo = apply(bt, 1, stats::quantile, 0.025, na.rm = TRUE), hi = apply(bt, 1, stats::quantile, 0.975, na.rm = TRUE), n_pn = length(ids), n_q = sum(unique(k[, .(pre, n_q)])$n_q)) } }
g <- rbindlist(G)
g[, g_far := mean(g[b >= 1000]), by = .(dataset, cls, point, set)]; g[, g_rel := g / g_far]
# RN vs other by distance, within PN (dendritic sites)
rf <- w[point == "site" & cls %in% c("rn", "other")]
rf <- dcast(rf, dataset + pre + b ~ cls, value.var = c("np", "all", "n_q"))
rf <- rf[!is.na(n_q_rn) & n_q_rn >= 1 & n_q_other >= 5]
RF <- list()
for (ds in DSS) for (s in c("np", "all")) { x <- rf[dataset == ds]; x[, e := n_q_rn * get(paste0(s, "_other")) / n_q_other]
  O <- as.matrix(dcast(x, b ~ pre, value.var = paste0(s, "_rn"))[, -1]); E <- as.matrix(dcast(x, b ~ pre, value.var = "e")[, -1])
  bt <- replicate(B, { j <- sample.int(ncol(O), ncol(O), TRUE); rowSums(O[, j, drop = FALSE]) / rowSums(E[, j, drop = FALSE]) })
  RF[[length(RF) + 1]] <- data.table(dataset = ds, set = s, b = sort(unique(x$b)), fold = rowSums(O) / rowSums(E), lo = apply(bt, 1, stats::quantile, 0.025, na.rm = TRUE),
                                     hi = apply(bt, 1, stats::quantile, 0.975, na.rm = TRUE), n_pn = ncol(O)) }
rfo <- rbindlist(RF)
# summary per curve: first bin (lower edge, nm) whose lower CI exceeds 1, peak bin, the end of the run of such bins that starts there
# (upper edge, nm), and values in the first five 50-nm bins
summ <- function(b, v, lo) { f <- which(lo > 1)[1]; end <- if (is.na(f)) NA_real_ else { k <- which(!(lo[f:length(lo)] > 1))[1]; if (is.na(k)) max(b) + W else b[f + k - 2] + W }
  list(first_excess_nm = if (is.na(f)) NA_real_ else b[f], run_end_nm = end, peak_nm = b[which.max(v)], peak = max(v), v_0_50 = v[b == 0], v_50_100 = v[b == 50],
       v_100_150 = v[b == 100], v_150_200 = v[b == 150], v_200_250 = v[b == 200], v_far = mean(v[b >= 1000])) }
ON <- rbind(g[set == "np", c(list(measure = "g vs uniform cytoplasm"), summ(b, g, lo)), by = .(dataset, cls, point)],
            g[set == "all", c(list(measure = "g vs uniform cytoplasm, all DCVs"), summ(b, g, lo)), by = .(dataset, cls, point)],
            rfo[, c(list(cls = "rn_vs_other", point = "site", measure = paste("RN / other fold,", set)), summ(b, fold, lo)), by = .(dataset, set)][, set := NULL], fill = TRUE)
fwrite(g, file.path(D, "al_tbar_distance_g.csv")); fwrite(rfo, file.path(D, "al_tbar_distance_rnfold.csv")); fwrite(ON, file.path(D, "al_tbar_distance_onset.csv"))
print(ON[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
print(rfo[set == "np", .(dataset, b, fold = round(fold, 2), lo = round(lo, 2), hi = round(hi, 2))])
print(g[set == "np" & b <= 300 & point %in% c("site", "row", "presyn", "postsyn"), .(dataset, cls, point, b, g = round(g, 2), lo = round(lo, 2), hi = round(hi, 2))])
