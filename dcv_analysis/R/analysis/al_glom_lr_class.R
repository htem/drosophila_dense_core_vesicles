#!/usr/bin/env Rscript
########################################################################
#### al_glom_lr_class.R -- does the CLASS-level PN dendrite -> RN    ####
#### NP-DCV excess (figure 3k / 3l) hold per PN, or rest on a few?    ####
########################################################################
# Is PN->RN loading in the AL glomerulus-specific, or a class-level effect? Checks the class-level claim behind 3k / 3l.
#   /Library/Frameworks/R.framework/Resources/bin/Rscript R/analysis/al_glom_lr_class.R
# POPULATION and CLASSES: exactly R/analysis/al_tbar_load_class_tables.R (3k): AL PNs >= 30 AL rows, dendritic T-bar sites with >= 1
#   identified partner, RN site = member of class "receptor neurons" (ORN + HRN/TRN + AC), other = every other such site of the
#   PN; PNs need >= 1 RN site and >= MIN_REST other sites. The data block below repeats v4_tables' (sourcing it would rewrite
#   its outputs); the variant (a) reproduces its fold (asserted).
# READOUTS  load_250 (3k), l250_az (<= 0.2 um part), l250_peri (0.2-1 um part), n_200 (active-zone count) (3l bands).
# VARIANTS of the pooled within-PN fold sum_PN O / sum_PN E, E = n_RN x the PN's mean at its other sites; 95% CI over 2,000 PN
#   resamples:
#   a  as 3k.
#   b  every site's readout capped at the PN's 95th percentile of its other sites (3m's rule). For the sparse az / count readouts
#      the cap is usually 0, so b is replaced there by occupancy (>= 1 NP-DCV <= 0.2 um) and reported as such.
#   c  per PN: median over PNs of the PN's ratio mean(RN) / mean(other) (count: (O + 0.5) / (E + 0.5)); PN-bootstrap CI;
#      for PNs with >= 1 and >= 5 RN sites; plus the share of PNs with ratio > 1.
#   d  pooled fold after dropping the 5% of PNs with the highest mean dendritic load (all their dendritic sites), and (d2) after
#      dropping the 5% with the largest excess O - E.
# CONCENTRATION  per PN excess x = O - E; number of PNs (sorted by x) whose excess sums to half the pooled excess, and the share
#   of the pooled excess carried by the top 10 PNs. Strata: all PNs (3k), uniglomerular, multiglomerular.
#   NULL for c: RN labels shuffled within each PN (200 shuffles): median of per-PN ratios and share > 1 expected with no preference.
# OUTPUT data/derived/al_glom_lr/class/al_glom_lr_class_{variants,concentration,pn,pn_null}.csv
suppressMessages(library(data.table))
OUT <- "data/derived/al_glom_lr/class"; IN <- "data/cache/al_tbar_load"; O2 <- "data/derived/al_tbar_load/o2_inputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_SYN <- 30L; MIN_REST <- 5L; B <- 2000L; DSS <- c("fafb", "banc")
# ---- data: as R/analysis/al_tbar_load_class_tables.R ----------------------------------------------------------------------------
cl <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))[class == "PN", .(dataset = tolower(dataset), id, pn_sub)]
neu <- rbindlist(lapply(DSS, function(d) fread(file.path(O2, sprintf("al_tbar_load_load_neurons_%s.csv", d)), colClasses = list(character = "id"))))
neu <- merge(neu, cl, by = c("dataset", "id"), all.x = TRUE)
neu[, class5 := fifelse(pn_sub %in% c("uPN", "mPN"), pn_sub, NA_character_)]; neu[, included := rows_al >= MIN_SYN]
st <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_sites_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")),
  select = c("pre", "tbar_id", "dataset", "comp", "neuropil", "n_rn_rows", "n_pn_rows", "n_ln_rows", "n_cn_rows", "n_oth_rows", "load_250", "l250_az", "l250_peri", "n_200"))))
st <- merge(st, neu[, .(dataset, pre = id, labelled, included, side, type, class5)], by = c("dataset", "pre"))
st[, comp_src := fifelse(labelled %in% TRUE & comp %in% c("axon", "dendrite", "pnl"), "swc", "neuropil")]
st[comp_src == "neuropil", comp := fifelse(neuropil %in% "AL", "dendrite", fifelse(is.na(neuropil) | neuropil == "", NA_character_, "axon"))]
st <- st[included == TRUE & comp == "dendrite" & (n_rn_rows + n_pn_rows + n_ln_rows + n_cn_rows + n_oth_rows) > 0]
pt <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_partners_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
pt <- merge(pt, st[, .(dataset, tbar_id)], by = c("dataset", "tbar_id"))
pt[post_class == "RN" & !grepl("^(ORN|HRN|TRN|AC neuron)", post_type), post_class := fifelse(grepl("LN", post_type), "LN", "PN")]
rn_ids <- unique(pt[post_class == "RN", .(dataset, tbar_id)])
st[, rn := paste(dataset, tbar_id) %in% rn_ids[, paste(dataset, tbar_id)]]
st[, occ := as.numeric(n_200 >= 1)]
RD <- c(load_250 = "load_250", az = "l250_az", peri = "l250_peri", count_az = "n_200", occ_az = "occ")
for (r in c("load_250", "l250_peri")) st[, paste0(r, "_w") := pmin(get(r), stats::quantile(get(r)[!rn], 0.95)), by = .(dataset, pre)]
# ---- per PN aggregates --------------------------------------------------------------------------------------------------
pn <- st[, c(list(side = side[1], type = type[1], class5 = class5[1], nc = sum(rn), nr = sum(!rn), mean_load = mean(load_250)),
             unlist(lapply(c(RD, w_load = "load_250_w", w_peri = "l250_peri_w"), function(v) list(O = sum(get(v)[rn]), R = mean(get(v)[!rn]))), recursive = FALSE)),
         by = .(dataset, pre)][nc >= 1 & nr >= MIN_REST]
RDX <- c(RD, w_load = "load_250_w", w_peri = "l250_peri_w")
nm <- names(pn); for (k in names(RDX)) { setnames(pn, c(paste0(k, ".O"), paste0(k, ".R")), c(paste0("O_", k), paste0("R_", k))) }
fwrite(pn, file.path(OUT, "al_glom_lr_class_pn.csv"))
pooled <- function(a, k) sum(a[[paste0("O_", k)]]) / sum(a$nc * a[[paste0("R_", k)]])
boot_ci <- function(a, f, seed = 42) { set.seed(seed); n <- nrow(a); b <- replicate(B, f(a[sample.int(n, n, TRUE)])); stats::quantile(b, c(.025, .975), na.rm = TRUE, names = FALSE) }
pn_ratio <- function(a, k) { O <- a[[paste0("O_", k)]]; E <- a$nc * a[[paste0("R_", k)]]
  if (k %in% c("count_az", "occ_az")) (O + 0.5) / (E + 0.5) else (O / a$nc) / a[[paste0("R_", k)]] }
STRATA <- list(all = c("uPN", "mPN", NA), uPN = "uPN", mPN = "mPN")
V <- list(); C <- list()
for (d in DSS) for (sn in names(STRATA)) { a0 <- pn[dataset == d & (class5 %in% STRATA[[sn]] | (sn == "all"))]
  for (k in names(RDX)) {
    one <- function(variant, a, f) { ci <- boot_ci(a, f); data.table(dataset = d, stratum = sn, readout = k, variant, value = f(a), lo = ci[1], hi = ci[2], n_pn = nrow(a), n_rn_sites = sum(a$nc)) }
    V[[length(V) + 1]] <- one("a_pooled", a0, function(a) pooled(a, k))
    for (m in c(1L, 5L)) { a1 <- a0[nc >= m]; if (nrow(a1) >= 5) {
      V[[length(V) + 1]] <- one(sprintf("c_median_pn_ratio_minRN%d", m), a1, function(a) stats::median(pn_ratio(a, k), na.rm = TRUE))
      V[[length(V) + 1]] <- one(sprintf("c_share_pn_ratio_gt1_minRN%d", m), a1, function(a) mean(pn_ratio(a, k) > 1, na.rm = TRUE)) } }
    q <- stats::quantile(a0$mean_load, 0.95); V[[length(V) + 1]] <- one("d_drop_top5pct_loaded_pn", a0[mean_load <= q], function(a) pooled(a, k))
    x <- a0[[paste0("O_", k)]] - a0$nc * a0[[paste0("R_", k)]]; qx <- stats::quantile(x, 0.95)
    V[[length(V) + 1]] <- one("d2_drop_top5pct_excess_pn", a0[x <= qx], function(a) pooled(a, k))
    X <- sum(x); xs <- sort(x, decreasing = TRUE)
    C[[length(C) + 1]] <- data.table(dataset = d, stratum = sn, readout = k, n_pn = nrow(a0), pooled_fold = pooled(a0, k), total_excess = X,
      n_pn_half_excess = if (X > 0) which(cumsum(xs) >= X / 2)[1] else NA_integer_, n_pn_positive = sum(x > 0),
      share_top10 = if (X > 0) sum(xs[1:min(10, length(xs))]) / X else NA_real_, positive_sum_over_total = if (X > 0) sum(x[x > 0]) / X else NA_real_) } }
v <- rbindlist(V); cc <- rbindlist(C)
# ---- null for the per-PN summaries: RN labels shuffled among each PN's sites (keeps its counts and load distribution) -------
# Per-PN ratios of heavy-tailed loads have a median below 1 even with no preference, so variant c is read against this null.
NS <- 200L; set.seed(7)
sp <- split(st[paste(dataset, pre) %in% pn[, paste(dataset, pre)]], by = c("dataset", "pre"))
NULLS <- rbindlist(lapply(sp, function(x) { n1 <- sum(x$rn)
  data.table(dataset = x$dataset[1], pre = x$pre[1], class5 = x$class5[1], nc = n1, it = seq_len(NS),
    t(vapply(seq_len(NS), function(i) { r <- sample(x$rn); c(load_250 = mean(x$load_250[r]) / mean(x$load_250[!r]),
      az = mean(x$l250_az[r]) / mean(x$l250_az[!r]),
      occ_az = (sum(x$occ[r]) + 0.5) / (n1 * mean(x$occ[!r]) + 0.5)) }, numeric(3)))) }))
nul <- rbindlist(lapply(names(STRATA), function(sn) rbindlist(lapply(c(1L, 5L), function(m) {
  z <- NULLS[nc >= m & (class5 %in% STRATA[[sn]] | sn == "all")]
  melt(z, id.vars = c("dataset", "pre", "class5", "nc", "it"), variable.name = "readout")[, .(med = stats::median(value, na.rm = TRUE), gt1 = mean(value > 1, na.rm = TRUE)), by = .(dataset, readout, it)][
    , .(stratum = sn, min_rn = m, null_median = stats::median(med), null_median_lo = stats::quantile(med, .025), null_median_hi = stats::quantile(med, .975),
        null_share_gt1 = stats::median(gt1), null_share_lo = stats::quantile(gt1, .025), null_share_hi = stats::quantile(gt1, .975)), by = .(dataset, readout)] }))))
fwrite(nul, file.path(OUT, "al_glom_lr_class_pn_null.csv")); print(nul[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
# the winsorised rows are variant b; a_pooled of w_load / w_peri / occ_az is b
v[readout %in% c("w_load", "w_peri", "occ_az") & variant == "a_pooled", variant := "b_winsorised_or_occupancy"]
chk <- merge(v[variant == "a_pooled" & stratum == "all" & readout == "load_250", .(dataset, value)],
             fread("data/derived/al_tbar_load/class_load/al_tbar_load_byclass_class_fold.csv")[stratum == "both" & comp == "dendrite" & class == "receptor neurons" & readout == "load_250", .(dataset, fold)], by = "dataset")
print(chk); stopifnot(max(abs(chk$value - chk$fold)) < 1e-6)
fwrite(v, file.path(OUT, "al_glom_lr_class_variants.csv")); fwrite(cc, file.path(OUT, "al_glom_lr_class_concentration.csv"))
print(dcast(v[stratum == "all"], dataset + readout ~ variant, value.var = "value")[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
print(cc[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
