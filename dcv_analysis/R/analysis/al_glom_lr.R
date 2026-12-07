#!/usr/bin/env Rscript
########################################################################
#### al_glom_lr.R -- does any estimator of the glomerulus PN -> RN  ####
#### NP-DCV fold reach its left-right reliability ceiling? (fig 3m) ####
########################################################################
# Track al_glom_lr. The biology should be stereotyped,
# so poor left-right agreement of glomerulus-level NP-DCV loading means the metric or the normalisation is suspect.
#   /Library/Frameworks/R.framework/Resources/bin/Rscript R/analysis/al_glom_lr.R
# DATA  as R/analysis/al_tbar_load_glom_estimators.R: uniglomerular-PN dendritic T-bar sites (PNs >= 30 AL rows) with >= 1
#       identified partner; RN site = >= 1 receptor-neuron partner row; load_250 = sum exp(-d / 250 nm) over the PN's own
#       NP-DCVs (triage NP-DCV call); glomerulus = uPN type; copy = glomerulus x dataset x side, entering with
#       >= MIN_RN RN sites. The same copies for every estimator.
# ESTIMATORS of a copy's RN preference (all within PN: each RN site is compared with the same PN's other sites)
#   a        within-PN O/E of load_250 (the current figure 3 heatmap)
#   vol      volume-expected O/E: the expected load of an RN T-bar = its K250 (O2 R/process/al_glom_lr_calibre.R: cytoplasm within
#            ~2 um weighted exp(-d / 250 nm), from the PN's SWC radii) x the PN's load per unit K250 at its other T-bars. Sites > 1.5 um
#            from their skeleton or with K250 = 0 are dropped (BANC 5.6%, FAFB 0.1%). vol_wins: the same on the capped load.
#   cal      calibre-matched O/E: strata = K250 quintiles within dataset (the T-bar-to-skeleton offset proxy gives the same
#            strata, rho = 1 with d_node; reported as "proxy"). wins_cal: capped load, K250 strata.
#   pos      tuft-depth matched O/E: strata = terciles of geodesic distance from the SWC root, ranked within PN. pos_euc: the
#            Euclidean version (distance from the PN's dendritic-site centroid).
#   nbr      clustering matched O/E: strata = terciles of the number of the PN's own T-bar sites within 1 um.
#   calpos   calibre x position strata (5 x 3).
#   occ      within-PN O/E of occupancy (>= 1 own NP-DCV <= 0.2 um; robust to heavy tails).
#   top10    within-PN O/E of the share of sites above the PN's other-site 90th percentile (counts heavily loaded sites,
#            not their size). occ and top10 carry a 0.5 pseudo-count on observed and expected, so a copy with no RN T-bar in
#            the tail stays finite.
#   wins     within-PN O/E of load capped at the PN's other-site 95th percentile.
#   rank     within-PN rank: mean over RN sites of the share of the PN's other sites with lower load (ties 1/2), minus 1/2.
#   rank_cal the same rank within the PN's calibre quintile.
#   shrink   a, empirically Bayes shrunk to the dataset mean with a two-stage (PN, then site) bootstrap SE.
#   joint    site-level LMM on the within-PN rank of RN sites: (1 | glom) + (1 | glom:dataset) + (1 | glom:dataset:side)
#            + (1 | PN); its variance components say how much of the RN preference is shared by a glomerulus's four copies.
#            (Its copy BLUPs borrow from the other copies, so their L-R correlation is not reported: it is built in.)
# POSITIVE CONTROLS (stereotyped quantities, same copies): log mean load at RN sites, at other sites; RN sites per PN.
# CEILINGS  site split-half: sites split at random within PN x RN class, the estimator re-run on each half, Spearman
#           between halves over qualifying copies, Spearman-Brown corrected, mean of N_SPLIT seeds; this is the best L-R
#           (or FAFB-BANC) agreement reachable given site-sampling noise if the copies shared one truth. PN split-half: in
#           copies with >= 2 PNs, PNs split into two groups; Spearman between groups (uncorrected; compare with the site
#           split-half's uncorrected r on the same copies) = agreement between different PNs of one glomerulus, one side.
# ASYMMETRY  FAFB (and BANC) left vs right, per glomerulus: PNs, sites per PN, RN sites per PN, RN rows per RN site, RN
#           share of sites, own NP-DCVs per PN, other-site load; annotated RNs by glomerulus (data/derived/al_pn_load).
# DM6      (Somhegyi 2018's glomerulus) each estimator's four copy values and its FAFB rank.
# SETS    GLR_SET=np (default; figure 3) | all | non: the vesicle set whose load_250 / n_200 enter every estimator (other sets from
#         O2 R/process/al_glom_lr_dcvsets.R -> data/derived/al_glom_lr/dcvsets/; outputs under data/derived/al_glom_lr/sets/<set>/<unit>/).
# OUTPUTS data/derived/al_glom_lr/<unit>/: al_glom_lr_{copy,copy_se,rho,ceiling,pnsplit,controls,pn_scores,pn_pairs,varcomp,
#         varcomp_by_dataset,covariates,asym,asym_test,dm6}.csv   (GLR_UNIT=type primary; GLR_UNIT=glom per glomerulus)
suppressMessages({ library(data.table); library(lme4); library(nabor) })
UNIT <- Sys.getenv("GLR_UNIT", "type")   # type = uPN cell type (primary); glom = glomerulus, types pooled (7 glomeruli pool 2 types)
stopifnot(UNIT %in% c("type", "glom"))
SET <- Sys.getenv("GLR_SET", "np")    # vesicle set: np = NP-DCVs (figure 3); all = every DCV detection; non = non-NP only
stopifnot(SET %in% c("np", "all", "non"))
OUT <- if (SET == "np") file.path("data/derived/al_glom_lr", UNIT) else file.path("data/derived/al_glom_lr/sets", SET, UNIT)
OUT <- Sys.getenv("GLR_OUT", OUT); VSDIR <- Sys.getenv("GLR_DCVSETS_DIR", "data/derived/al_glom_lr/dcvsets"); IN <- "data/cache/al_tbar_load"; O2 <- "data/derived/al_tbar_load/o2_inputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_SYN <- 30L; MIN_REST <- 5L; MIN_CELL <- 3L; MIN_RN <- 10L; DSS <- c("fafb", "banc")
N_SPLIT <- as.integer(Sys.getenv("GLR_NSPLIT", "20")); N_BOOT <- as.integer(Sys.getenv("GLR_NBOOT", "200")); N_PERM <- 10000L
set.seed(1)

# ---- data (rules of R/analysis/al_tbar_load_glom_estimators.R) ------------------------------------------------------------------
cl <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))[class == "PN", .(dataset = tolower(dataset), id, pn_sub)]
neu <- rbindlist(lapply(DSS, function(d) fread(file.path(O2, sprintf("al_tbar_load_load_neurons_%s.csv", d)), colClasses = list(character = "id"))))
neu <- merge(neu, cl, by = c("dataset", "id"), all.x = TRUE)
st <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_sites_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")),
  select = c("pre", "tbar_id", "dataset", "comp", "neuropil", "x", "y", "z", "n_rows", "n_rn_rows", "n_pn_rows", "n_ln_rows", "n_cn_rows", "n_oth_rows",
             "load_250", "n_200", "n_own", "comp_offset_nm"))))
st <- merge(st, neu[, .(dataset, pre = id, labelled, side, type, pn_sub)], by = c("dataset", "pre"))
inc <- st[neuropil %in% "AL", .(rows_al = sum(n_rows)), by = .(dataset, pre)][rows_al >= MIN_SYN]
st[, comp := fifelse(labelled %in% TRUE & comp %in% c("axon", "dendrite", "pnl"), comp, fifelse(neuropil %in% "AL", "dendrite", "axon"))]
s <- st[pn_sub %in% "uPN" & comp == "dendrite" & paste(dataset, pre) %in% inc[, paste(dataset, pre)] & (n_rn_rows + n_pn_rows + n_ln_rows + n_cn_rows + n_oth_rows) > 0]
rm(st); invisible(gc())
if (SET != "np") {   # swap in the set's load and active-zone count from R/process/al_glom_lr_dcvsets.R (O2); its np columns must reproduce the cache
  vs <- rbindlist(lapply(DSS, function(d) fread(file.path(VSDIR, sprintf("al_glom_lr_dcvsets_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
  s <- merge(s, vs[, !"pre"], by = c("dataset", "tbar_id"), all.x = TRUE)
  stopifnot(!anyNA(s$load_np))
  # The O2 recomputation has the same detections (n_own = n_np for every PN), identical n_200, load r = 0.9999999; 0.4% of
  # FAFB sites differ by <= 0.09 (k = 256 boundary ties), so the check is on agreement, not bit identity
  chk <- s[, .(max_dload = max(abs(load_np - load_250)), share_dload_gt_1e3 = mean(abs(load_np - load_250) > 1e-3), r_load = stats::cor(load_np, load_250),
               share_n200_equal = mean(n200_np == n_200)), by = dataset]
  message("dcvsets np vs cache: ", paste(capture.output(print(chk)), collapse = " "))
  if (any(chk$r_load < 0.99999) || any(chk$share_dload_gt_1e3 > 0.01) || any(chk$share_n200_equal < 0.999)) stop("dcvsets np columns do not reproduce the cached NP load; check vintage before using the other sets")
  s[, `:=`(load_250 = get(paste0("load_", SET)), n_200 = get(paste0("n200_", SET)))]
  s[, grep("^(load|n200|trunc)_(np|all|non)$", names(s), value = TRUE) := NULL]
}
s[, rn := as.integer(n_rn_rows > 0)]; s[, glom := if (UNIT == "type") type else sub("_[^_]*PN[0-9]*$", "", type)]; s[, occ := as.numeric(n_200 >= 1)]
stopifnot(!anyNA(s$comp_offset_nm), all(s$side %in% c("left", "right")))
# SWC geometry per site (R/process/al_glom_lr_calibre.R, on O2): K250 = expected load_250 per unit NP-DCV
# density under a uniform-by-volume density in the PN's own cable; geo_um = geodesic distance from the SWC root (tuft depth)
geo <- rbindlist(lapply(DSS, function(d) fread(file.path("data/derived/al_glom_lr/calibre", sprintf("al_glom_lr_calibre_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
s <- merge(s, geo[, .(dataset, tbar_id, K250, d_node, r_node, geo_um, leaf_um)], by = c("dataset", "tbar_id"), all.x = TRUE)
# T-bar ids are assigned per O2 run: a calibre table from another run leaves sites without a row (and mis-joins others)
if (anyNA(s$K250)) stop("al_glom_lr: ", sum(is.na(s$K250)), " of ", nrow(s), " sites have no row in data/derived/al_glom_lr/calibre/ -- the calibre ",
                        "table was not made from these site tables; re-run R/process/al_glom_lr_calibre.R on O2 on the current sites")
# the geometric expectation needs the site on its own skeleton: BANC split SWCs miss cable at 5.6% of sites (> 1.5 um away; 2.3% K250 = 0)
s[, cal_ok := d_node <= 1500 & K250 > 0]
fwrite(s[, .(sites = .N, excluded_off_skeleton = sum(!cal_ok), share_excluded = mean(!cal_ok)), by = dataset], file.path(OUT, "al_glom_lr_calibre_coverage.csv"))
# covariates: calibre quintile (within dataset), position tercile (within PN), clustering tercile (within PN)
s[, cal_q := cut(frank(K250, ties.method = "random") / .N, seq(0, 1, 0.2), labels = FALSE, include.lowest = TRUE), by = dataset]
s[, dc := sqrt((x - mean(x))^2 + (y - mean(y))^2 + (z - mean(z))^2), by = .(dataset, pre)]
s[, pos_q := cut(frank(geo_um, ties.method = "random") / .N, c(0, 1/3, 2/3, 1), labels = FALSE, include.lowest = TRUE), by = .(dataset, pre)]
s[, pos_euc_q := cut(frank(dc, ties.method = "random") / .N, c(0, 1/3, 2/3, 1), labels = FALSE, include.lowest = TRUE), by = .(dataset, pre)]
s[, nbr := { X <- cbind(x, y, z); k <- min(.N, 200L); rowSums(nabor::knn(X, X, k = k, radius = 1000)$nn.idx > 0) - 1L }, by = .(dataset, pre)]
s[, nbr_q := cut(frank(nbr, ties.method = "random") / .N, c(0, 1/3, 2/3, 1), labels = FALSE, include.lowest = TRUE), by = .(dataset, pre)]
s[, calpos := paste(cal_q, pos_q)]
# heavy-tail-robust cargo readouts, thresholds from the PN's own other sites
s[, `:=`(top10 = as.numeric(load_250 > stats::quantile(load_250[rn == 0], 0.9)), load_w = pmin(load_250, stats::quantile(load_250[rn == 0], 0.95))), by = .(dataset, pre)]
cp_n <- s[, .(n_rn = sum(rn), n_pn = uniqueN(pre)), by = .(dataset, side, glom)]; qual <- cp_n[n_rn >= MIN_RN]
message("sites ", nrow(s), "; copies qualifying: ", paste(qual[, .N, by = .(dataset, side)][, paste(dataset, side, N)], collapse = ", "))
cov_tab <- s[, .(off_pct_rn = mean(frank(comp_offset_nm)[rn == 1] / .N), pos_pct_rn = mean(frank(dc)[rn == 1] / .N),
                 nbr_pct_rn = mean(frank(nbr)[rn == 1] / .N)), by = .(dataset, pre)][, lapply(.SD, mean, na.rm = TRUE), by = dataset, .SDcols = -"pre"]
cov_rho <- s[, .(rho_load_offset = cor(load_250, comp_offset_nm, method = "spearman"), rho_load_pos = cor(load_250, dc, method = "spearman"),
                 rho_load_nbr = cor(load_250, nbr, method = "spearman")), by = dataset]
fwrite(merge(cov_tab, cov_rho, by = "dataset"), file.path(OUT, "al_glom_lr_covariates.csv"))

# ---- estimators: each returns log2 fold (or rank score) per `by` group -----------------------------------------------------
oe <- function(x, by, strat = NULL, val = "load_250", pc = 0) {   # within-PN (x stratum) O/E; pc = pseudo-count for 0/1 readouts
  k <- c("dataset", "pre", strat)
  ref <- x[rn == 0, .(mu = mean(get(val)), nr = .N), by = k]
  r <- merge(x[rn == 1, c(k, by[!by %in% k], val), with = FALSE], ref, by = k)
  r <- r[nr >= (if (is.null(strat)) MIN_REST else MIN_CELL)]
  r[, .(v = log2((sum(get(val)) + pc) / (sum(mu) + pc)), n = .N), by = by] }
rk <- function(x, by, strat = NULL) {                           # within-PN (x stratum) rank of RN sites among other sites
  k <- c("dataset", "pre", strat)
  r <- x[, { o <- sort(load_250[rn == 0]); no <- length(o)
    if (no < (if (is.null(strat)) MIN_REST else MIN_CELL) || !any(rn == 1)) NULL else {
      v <- load_250[rn == 1]; lo <- findInterval(v, o, left.open = TRUE); hi <- findInterval(v, o)
      .(p = (lo + 0.5 * (hi - lo)) / no) } }, by = k]
  r <- merge(r, unique(x[, c(k, by[!by %in% k]), with = FALSE]), by = k)
  r[, .(v = mean(p) - 0.5, n = .N), by = by] }
oe_vol <- function(x, by, val = "load_250") {   # expected load of an RN site = its K250 x the PN's load per unit K250 at its other sites
  x <- x[cal_ok == TRUE]
  ref <- x[rn == 0, .(rho_ = sum(get(val)) / sum(K250), nr = .N), by = .(dataset, pre)][nr >= MIN_REST]
  r <- merge(x[rn == 1, c("dataset", "pre", by[!by %in% c("dataset", "pre")], val, "K250"), with = FALSE], ref, by = c("dataset", "pre"))
  r[, .(v = log2(sum(get(val)) / sum(K250 * rho_)), n = .N), by = by] }
EST <- list(
  a        = function(x, by) oe(x, by),
  cal      = function(x, by) oe(x, by, "cal_q"),
  pos      = function(x, by) oe(x, by, "pos_q"),
  nbr      = function(x, by) oe(x, by, "nbr_q"),
  calpos   = function(x, by) oe(x, by, "calpos"),
  occ      = function(x, by) oe(x, by, val = "occ", pc = 0.5),
  top10    = function(x, by) oe(x, by, val = "top10", pc = 0.5),
  wins     = function(x, by) oe(x, by, val = "load_w"),
  rank     = function(x, by) rk(x, by),
  rank_cal = function(x, by) rk(x, by, "cal_q"),
  vol      = function(x, by) oe_vol(x, by),
  vol_wins = function(x, by) oe_vol(x, by, "load_w"),
  wins_cal = function(x, by) oe(x, by, "cal_q", val = "load_w"),
  pos_euc  = function(x, by) oe(x, by, "pos_euc_q"))
LABEL <- c(a = "within-PN O/E (current)", vol = "volume-expected O/E (SWC K250)", vol_wins = "volume-expected O/E, winsorised",
           wins_cal = "winsorised O/E within K250 quintile", pos_euc = "Euclidean tuft-position matched O/E",
           cal = "calibre-matched O/E (K250 quintile)", pos = "geodesic tuft-depth matched O/E", nbr = "T-bar-clustering matched O/E",
           calpos = "calibre x position matched O/E", occ = "occupancy O/E (>= 1 NP-DCV <= 0.2 um)", rank = "within-PN rank", top10 = "upper-tail share O/E (load > PN's other-site 90th percentile)",
           wins = "winsorised O/E (load capped at PN's other-site 95th percentile)",
           rank_cal = "within-PN rank, calibre-matched", shrink = "within-PN O/E, empirical-Bayes shrunk")
CP <- c("dataset", "side", "glom"); GL <- c("dataset", "glom")
qcp <- function(ft) merge(ft[is.finite(v)], qual[, ..CP], by = CP)
both_ds <- qual[, .N, by = .(dataset, glom)][, .N, by = glom][N == 2, glom]
sp <- function(a, b) suppressWarnings(stats::cor(a, b, method = "spearman"))
perm_p <- function(a, b, n = N_PERM) { o <- sp(a, b); nl <- replicate(n, sp(a, sample(b))); (1 + sum(nl >= o)) / (1 + n) }
boot_ci <- function(a, b, n = 2000) { q <- stats::quantile(replicate(n, { k <- sample(length(a), replace = TRUE); sp(a[k], b[k]) }), c(.025, .975), na.rm = TRUE); unname(q) }
rho_set <- function(cp, gl) {
  w <- dcast(cp, dataset + glom ~ side, value.var = "v")
  one <- function(lab, a, b) { ok <- is.finite(a) & is.finite(b); a <- a[ok]; b <- b[ok]
    ci <- boot_ci(a, b); data.table(comparison = lab, rho = sp(a, b), lo = ci[1], hi = ci[2], p_perm = perm_p(a, b), n = length(a)) }
  wf <- w[dataset == "fafb"]; wb <- w[dataset == "banc"]
  g <- dcast(gl[glom %in% both_ds], glom ~ dataset, value.var = "v")
  ss <- merge(cp[dataset == "fafb"], cp[dataset == "banc"], by = c("side", "glom"))
  rbind(one("lr_fafb", wf$left, wf$right), one("lr_banc", wb$left, wb$right), one("fb_pooled", g$fafb, g$banc), one("fb_same_side", ss$v.x, ss$v.y)) }
copy_tables <- function(x, f) list(cp = qcp(f(x, CP)), gl = f(x, GL))

# ---- shrinkage: two-stage bootstrap SE of the copy log2 fold (a) -----------------------------------------------------------
boot_se <- function(x, nb = N_BOOT) {
  xs <- x[paste(dataset, side, glom) %in% qual[, paste(dataset, side, glom)]]
  ids <- unique(xs[, .(dataset, side, glom, pre)]); byp <- split(seq_len(nrow(xs)), paste(xs$dataset, xs$pre))
  B <- rbindlist(lapply(seq_len(nb), function(b) {
    pk <- ids[, .(pre = sample(pre, replace = TRUE)), by = .(dataset, side, glom)][, rep := .I]
    rows <- unlist(lapply(seq_len(nrow(pk)), function(i) { r <- byp[[paste(pk$dataset[i], pk$pre[i])]]; r[sample.int(length(r), replace = TRUE)] }))
    xb <- xs[rows][, pre := paste(pre, rep(pk$rep, vapply(seq_len(nrow(pk)), function(i) length(byp[[paste(pk$dataset[i], pk$pre[i])]]), 1L)))]
    oe(xb, CP)[, b := b] }))
  B[is.finite(v), .(se = stats::sd(v)), by = CP] }
eb <- function(cp, se) { m <- merge(cp, se, by = CP)
  m[, { mu <- mean(v); t2 <- max(stats::var(v) - mean(se^2), 0); .(side, glom, v = mu + t2 / (t2 + se^2) * (v - mu), tau2 = t2) }, by = dataset] }

# ---- run every estimator ----------------------------------------------------------------------------------------------------
COPY <- list(); RHO <- list()
for (k in names(EST)) { message("estimator ", k); ct <- copy_tables(s, EST[[k]])
  COPY[[k]] <- rbind(ct$cp[, .(estimator = k, level = "copy", dataset, side, glom, v, n)], ct$gl[, .(estimator = k, level = "glom", dataset, side = "both", glom, v, n)])
  RHO[[k]] <- cbind(estimator = k, rho_set(ct$cp, ct$gl)) }
message("shrinkage bootstrap"); se_a <- boot_se(s)
sh_cp <- eb(COPY$a[level == "copy"], se_a)
gse <- local({ x <- copy(s); x[, side := "both"]; qual0 <- qual; qual <<- unique(qual[, .(dataset, side = "both", glom, n_rn = 1)]); r <- boot_se(x); qual <<- qual0; r })
sh_gl <- eb(COPY$a[level == "glom"][, side := "both"], gse)
COPY$shrink <- rbind(sh_cp[, .(estimator = "shrink", level = "copy", dataset, side, glom, v, n = NA_integer_)],
                     sh_gl[, .(estimator = "shrink", level = "glom", dataset, side = "both", glom, v, n = NA_integer_)])
RHO$shrink <- cbind(estimator = "shrink", rho_set(COPY$shrink[level == "copy"], COPY$shrink[level == "glom"]))
copy_all <- rbindlist(COPY); rho_all <- rbindlist(RHO)
fwrite(copy_all, file.path(OUT, "al_glom_lr_copy.csv")); fwrite(merge(se_a, qual, by = CP), file.path(OUT, "al_glom_lr_copy_se.csv"))

# ---- ceilings: site split-half and PN split-half ----------------------------------------------------------------------------
split_one <- function(f, seed) { set.seed(seed); x <- copy(s); x[, half := sample(rep(1:2, length.out = .N)), by = .(dataset, pre, rn)]
  h <- lapply(1:2, function(i) f(x[half == i], CP)); m <- merge(qcp(h[[1]]), qcp(h[[2]]), by = CP)
  gh <- lapply(1:2, function(i) f(x[half == i], GL)[glom %in% both_ds]); g <- merge(gh[[1]], gh[[2]], by = GL)[is.finite(v.x) & is.finite(v.y)]
  rbind(m[is.finite(v.x) & is.finite(v.y), .(level = "copy", r = sp(v.x, v.y), n = .N), by = dataset],
        g[, .(level = "glom", r = sp(v.x, v.y), n = .N), by = dataset]) }
pn_split_one <- function(f, seed) { set.seed(seed)
  g2 <- qual[n_pn >= 2]; x <- s[paste(dataset, side, glom) %in% g2[, paste(dataset, side, glom)]]
  grp <- unique(x[, .(dataset, side, glom, pre)])[, grp := sample(rep(1:2, length.out = .N)), by = CP]
  x <- merge(x, grp, by = c(CP, "pre"))
  m <- merge(f(x[grp == 1], CP), f(x[grp == 2], CP), by = CP)[is.finite(v.x) & is.finite(v.y)]
  ys <- copy(x); ys[, half := sample(rep(1:2, length.out = .N)), by = .(dataset, pre, rn)]
  ms <- merge(f(ys[half == 1], CP), f(ys[half == 2], CP), by = CP)[is.finite(v.x) & is.finite(v.y)]
  rbind(m[, .(split = "pn", r = sp(v.x, v.y), n = .N), by = dataset], ms[, .(split = "site", r = sp(v.x, v.y), n = .N), by = dataset]) }
CEIL <- list(); PNS <- list()
for (k in names(EST)) { message("ceiling ", k)
  CEIL[[k]] <- cbind(estimator = k, rbindlist(lapply(seq_len(N_SPLIT), function(i) split_one(EST[[k]], 100 + i))))
  PNS[[k]] <- cbind(estimator = k, rbindlist(lapply(seq_len(N_SPLIT), function(i) pn_split_one(EST[[k]], 500 + i)))) }
ceil <- rbindlist(CEIL)[, .(r_half = mean(r), r_half_sd = stats::sd(r), n = round(mean(n))), by = .(estimator, dataset, level)]
ceil[, ceiling := 2 * pmax(r_half, 0) / (1 + pmax(r_half, 0))]
pns <- rbindlist(PNS)[, .(r = mean(r, na.rm = TRUE), r_sd = stats::sd(r, na.rm = TRUE), n = round(mean(n))), by = .(estimator, dataset, split)]
fwrite(ceil, file.path(OUT, "al_glom_lr_ceiling.csv")); fwrite(pns, file.path(OUT, "al_glom_lr_pnsplit.csv"))
# attach ceilings to the rho table: L-R in a dataset -> that dataset's copy ceiling; FAFB-BANC -> geometric mean of the two
cw <- dcast(ceil, estimator + level ~ dataset, value.var = "ceiling")
rho_all <- merge(rho_all, rbind(cw[level == "copy", .(estimator, comparison = "lr_fafb", ceiling = fafb)], cw[level == "copy", .(estimator, comparison = "lr_banc", ceiling = banc)],
                                cw[level == "glom", .(estimator, comparison = "fb_pooled", ceiling = sqrt(fafb * banc))], cw[level == "copy", .(estimator, comparison = "fb_same_side", ceiling = sqrt(fafb * banc))]),
                 by = c("estimator", "comparison"), all.x = TRUE)
rho_all[, frac_ceiling := rho / ceiling]
fwrite(rho_all, file.path(OUT, "al_glom_lr_rho.csv"))

# ---- positive controls: stereotyped per-copy quantities on the same copies --------------------------------------------------
ctrl_f <- list(rn_load = function(x, by) x[rn == 1, .(v = log2(mean(load_250)), n = .N), by = by],
               other_load = function(x, by) x[rn == 0, .(v = log2(mean(load_250)), n = .N), by = by],
               rn_sites_per_pn = function(x, by) x[, .(v = log2(sum(rn) / uniqueN(pre)), n = .N), by = by],
               np_dcv_per_pn = function(x, by) unique(x[, c(by, "pre", "n_own"), with = FALSE])[, .(v = log2(mean(n_own)), n = .N), by = by])
ctrl <- rbindlist(lapply(names(ctrl_f), function(k) { ct <- copy_tables(s, ctrl_f[[k]])
  cbind(estimator = k, rho_set(ct$cp, ct$gl)) }))
fwrite(ctrl, file.path(OUT, "al_glom_lr_controls.csv"))

# ---- joint hierarchical model on the within-PN rank of each RN site ---------------------------------------------------------
site_rank <- s[, { o <- sort(load_250[rn == 0]); no <- length(o)
  if (no < MIN_REST || !any(rn == 1)) NULL else { v <- load_250[rn == 1]; lo <- findInterval(v, o, left.open = TRUE); hi <- findInterval(v, o)
    .(p = (lo + 0.5 * (hi - lo)) / no - 0.5, occ = occ[rn == 1] - mean(occ[rn == 0])) } }, by = .(dataset, side, glom, pre)]
site_rank <- merge(site_rank, qual[, ..CP], by = CP)
VC <- list()
for (resp in c("p", "occ")) { message("joint LMM ", resp)
  m <- lmer(as.formula(paste(resp, "~ 1 + (1 | glom) + (1 | glom:dataset) + (1 | glom:dataset:side) + (1 | pre)")), data = site_rank, REML = TRUE)
  vc <- as.data.table(as.data.frame(VarCorr(m)))[, .(term = grp, sd = sdcor)]
  ci <- tryCatch({ pr <- confint(m, method = "profile", oldNames = FALSE, quiet = TRUE); data.table(par = rownames(pr), lo = pr[, 1], hi = pr[, 2]) }, error = function(e) {
    warning("profile CI failed for ", resp, ": ", conditionMessage(e)); data.table(par = character(), lo = numeric(), hi = numeric()) })
  ci <- ci[grepl("^sd_", par)][, term := sub("^sd_\\(Intercept\\)\\|", "", par)][, term := sub("^sigma$", "Residual", term)]
  ci[par == "sigma", term := "Residual"]
  vc <- merge(vc, ci[, .(term, lo, hi)], by = "term", all.x = TRUE)
  VC[[resp]] <- cbind(response = resp, fixed = fixef(m)[[1]], n_sites = nrow(site_rank), vc) }
varcomp <- rbindlist(VC)
varcomp[, share_of_nonresidual := sd^2 / sum(sd[term != "Residual"]^2), by = response][term == "Residual", share_of_nonresidual := NA]
fwrite(varcomp, file.path(OUT, "al_glom_lr_varcomp.csv"))

# ---- PN-level agreement: pairs of PNs of one unit, by relation (same side / opposite side / other dataset) ------------------
pn_sc <- s[, { o <- sort(load_250[rn == 0]); no <- length(o)
  if (no < MIN_REST || sum(rn) < 5) NULL else { v <- load_250[rn == 1]; lo <- findInterval(v, o, left.open = TRUE); hi <- findInterval(v, o)
    .(rank = mean((lo + 0.5 * (hi - lo)) / no) - 0.5, a = log2(mean(v) / mean(o)), base = log2(mean(o)), np = log2(n_own[1]), top10 = log2((sum(top10[rn == 1]) + 0.5) / (sum(rn) * mean(top10[rn == 0]) + 0.5)),
    wins = log2(mean(load_w[rn == 1]) / mean(load_w[rn == 0])), n_rn = sum(rn)) } }, by = .(dataset, side, glom, pre)]
pair_icc <- function(P, v) { x <- c(P[[paste0(v, ".x")]], P[[paste0(v, ".y")]]); y <- c(P[[paste0(v, ".y")]], P[[paste0(v, ".x")]]); stats::cor(x, y) }
pairs_of <- function(d) { P <- merge(d, d, by = "glom", allow.cartesian = TRUE)[pre.x < pre.y]
  P[, cls := fifelse(dataset.x != dataset.y, "other dataset", fifelse(side.x == side.y, "same side", "opposite side"))]
  P[, ds := fifelse(dataset.x == dataset.y, dataset.x, "fafb-banc")]; P }
P0 <- pairs_of(pn_sc)
PAIR <- rbindlist(lapply(c("rank", "a", "top10", "wins", "base", "np"), function(v) P0[, .(pairs = .N, units = uniqueN(glom), icc = pair_icc(.SD, v)), by = .(ds, cls)][, metric := v]))
# permutation: side labels shuffled among a unit's PNs within dataset (keeps each PN's score); P(icc_opp - icc_same >= obs)
perm_side <- function(v, ds_, n = 2000) { d <- pn_sc[dataset == ds_]
  dif <- function(dd) { P <- pairs_of(dd); pair_icc(P[cls == "opposite side"], v) - pair_icc(P[cls == "same side"], v) }
  o <- dif(d); nl <- replicate(n, { e <- copy(d); e[, side := sample(side), by = glom]; dif(e) }); c(obs = o, p = (1 + sum(nl >= o)) / (1 + n)) }
PAIR <- merge(PAIR, rbindlist(lapply(c("rank", "a", "top10", "wins"), function(v) rbindlist(lapply(DSS, function(d) { r <- perm_side(v, d)
  data.table(metric = v, ds = d, cls = "opposite side", opp_minus_same = r[["obs"]], p_opp_gt_same = r[["p"]]) })))), by = c("metric", "ds", "cls"), all.x = TRUE)
# within-PN split-half on the same PNs (noise-only agreement of one PN with itself)
set.seed(7); hx <- copy(s)[paste(dataset, pre) %in% pn_sc[, paste(dataset, pre)]]; hx[, h := sample(rep(1:2, length.out = .N)), by = .(dataset, pre, rn)]
hr <- hx[, { o <- sort(load_250[rn == 0]); no <- length(o); if (no < 3 || sum(rn) < 3) NULL else { v <- load_250[rn == 1]
  lo <- findInterval(v, o, left.open = TRUE); hi <- findInterval(v, o); t1 <- top10[rn == 1]; t0 <- top10[rn == 0]
  .(rank = mean((lo + 0.5 * (hi - lo)) / no) - 0.5, a = log2(mean(v) / mean(o)), base = log2(mean(o)),
    top10 = log2((sum(t1) + 0.5) / (length(t1) * mean(t0) + 0.5)), wins = log2(mean(load_w[rn == 1]) / mean(load_w[rn == 0]))) } }, by = .(dataset, pre, h)]
hw <- dcast(hr, dataset + pre ~ h, value.var = c("rank", "a", "base", "top10", "wins"))
PAIR <- rbind(PAIR, rbindlist(lapply(c("rank", "a", "base", "top10", "wins"), function(v) hw[is.finite(get(paste0(v, "_1"))) & is.finite(get(paste0(v, "_2"))),
  .(cls = "same PN, split halves", pairs = .N, units = NA_integer_, icc = { a <- get(paste0(v, "_1")); b <- get(paste0(v, "_2")); stats::cor(c(a, b), c(b, a)) }, metric = v), by = .(ds = dataset)])), fill = TRUE)
# 95% CI: resample PN types (pairs) or PNs (halves) with replacement, 2,000 times
set.seed(11); P0[, .r := .I]
ci_pair <- rbindlist(lapply(c("rank", "a", "top10", "wins", "base", "np"), function(v) P0[, { u <- unique(glom); sp_ <- split(.r, glom)
  b <- replicate(2000, { k <- sample(u, replace = TRUE); pair_icc(P0[unlist(sp_[k], use.names = FALSE)], v) })
  .(lo = stats::quantile(b, .025, na.rm = TRUE), hi = stats::quantile(b, .975, na.rm = TRUE)) }, by = .(ds, cls)][, metric := v]))
ci_half <- rbindlist(lapply(c("rank", "a", "base", "top10", "wins"), function(v) hw[is.finite(get(paste0(v, "_1"))) & is.finite(get(paste0(v, "_2"))), {
  a <- get(paste0(v, "_1")); bb <- get(paste0(v, "_2"))
  b <- replicate(2000, { k <- sample(.N, replace = TRUE); stats::cor(c(a[k], bb[k]), c(bb[k], a[k])) })
  .(cls = "same PN, split halves", lo = stats::quantile(b, .025), hi = stats::quantile(b, .975)) }, by = .(ds = dataset)][, metric := v]))
PAIR <- merge(PAIR, rbind(ci_pair, ci_half), by = c("metric", "ds", "cls"), all.x = TRUE)
fwrite(pn_sc, file.path(OUT, "al_glom_lr_pn_scores.csv"))
fwrite(PAIR[order(metric, ds, cls)], file.path(OUT, "al_glom_lr_pn_pairs.csv"))
# per-dataset model with a side term: is any of the RN preference side-specific within one animal?
VCD <- rbindlist(lapply(DSS, function(d) { m <- lmer(p ~ 1 + (1 | glom) + (1 | glom:side) + (1 | pre), data = site_rank[dataset == d], REML = TRUE)
  vc <- as.data.table(as.data.frame(VarCorr(m)))[, .(term = grp, sd = sdcor)]
  m0 <- lmer(p ~ 1 + (1 | glom:side) + (1 | pre), data = site_rank[dataset == d], REML = FALSE); m1 <- update(m, REML = FALSE)
  cbind(dataset = d, vc, p_glom_shared_lrt = stats::anova(m0, m1)[["Pr(>Chisq)"]][2]) }))
fwrite(VCD, file.path(OUT, "al_glom_lr_varcomp_by_dataset.csv"))

# ---- left-right asymmetries (both datasets) ---------------------------------------------------------------------------------
pn_tab <- s[, .(sites = .N, rn_sites = sum(rn), rn_rows = sum(n_rn_rows), np = n_own[1], other_load = mean(load_250[rn == 0]),
                offset = median(comp_offset_nm)), by = .(dataset, side, glom, pre)]
asym <- pn_tab[, .(n_pn = .N, sites_per_pn = mean(sites), rn_sites_per_pn = mean(rn_sites), rn_rows_per_rn_site = sum(rn_rows) / max(sum(rn_sites), 1),
                   rn_share = sum(rn_sites) / sum(sites), np_per_pn = mean(np), other_load = mean(other_load), offset = mean(offset)), by = .(dataset, side, glom)]
# annotated receptor neurons (ORN + HRN + TRN) per cell type x side x dataset, counted here from the metadata as it stands
# (data/fafb/fafb_783_meta.feather, data/banc/banc_888_annotations_cache.feather) and written beside the other tables; until
# 4 December 2026 the 30 November table of the retired R/analysis/al_pn_load_tables.R was read
rn_cls <- c("olfactory_receptor_neuron", "hygrosensory_receptor_neuron", "thermosensory_receptor_neuron")
rn_meta <- list(
  fafb = { m <- arrow::read_feather("data/fafb/fafb_783_meta.feather", col_select = c("fafb_783_id", "cell_class", "cell_type", "side"))
           data.table(id = as.character(m$fafb_783_id), cell_class = m$cell_class, rn_type = m$cell_type, side = m$side) },
  banc = { m <- arrow::read_feather("data/banc/banc_888_annotations_cache.feather", col_select = c("root_id", "cell_class", "cell_type", "side"))
           data.table(id = as.character(m$root_id), cell_class = m$cell_class, rn_type = m$cell_type, side = m$side) })
rpg <- rbindlist(lapply(names(rn_meta), function(d) unique(rn_meta[[d]], by = "id")[cell_class %in% rn_cls, .(n_rn = .N), by = .(rn_type, side)][, dataset := d]))
rpg <- dcast(rpg, rn_type ~ dataset + side, value.var = "n_rn", fill = 0)
stopifnot(all(c("fafb_left", "fafb_right", "banc_left", "banc_right") %in% names(rpg)))
fwrite(rpg, "data/derived/al_pn_load/al_pn_load_rn_per_glomerulus.csv")
rpg <- melt(rpg, id.vars = "rn_type", measure.vars = c("fafb_left", "fafb_right", "banc_left", "banc_right"), value.name = "rn_annotated")
rpg[, c("dataset", "side") := tstrsplit(as.character(variable), "_")][, glom := sub("^(ORN|HRN|TRN)_|_(ORN|HRN|TRN)$", "", rn_type)]
rpg <- rpg[, .(rn_annotated = sum(rn_annotated)), by = .(dataset, side, glom)]
asym[, g0 := sub("_[^_]*PN[0-9]*$", "", glom)]; setnames(rpg, "glom", "g0")
asym <- merge(asym, rpg, by = c("dataset", "side", "g0"), all.x = TRUE)[, g0 := NULL]
fwrite(asym, file.path(OUT, "al_glom_lr_asym.csv"))
mv <- c("n_pn", "sites_per_pn", "rn_sites_per_pn", "rn_rows_per_rn_site", "rn_share", "np_per_pn", "other_load", "offset", "rn_annotated")
al <- melt(asym, id.vars = c("dataset", "side", "glom"), measure.vars = mv)
aw <- dcast(al, dataset + glom + variable ~ side, value.var = "value")[is.finite(left) & is.finite(right) & left > 0 & right > 0]
asym_test <- aw[, .(n_glom = .N, median_ratio_r_over_l = 2^stats::median(log2(right / left)), rho_lr = sp(left, right),
                    p_wilcox = suppressWarnings(stats::wilcox.test(log2(right / left))$p.value)), by = .(dataset, variable)]
# does a glomerulus's L-R disagreement in fold track its asymmetry in RN-site count?
dis <- dcast(copy_all[estimator == "a" & level == "copy"], dataset + glom ~ side, value.var = "v")[is.finite(left) & is.finite(right)]
dis <- merge(dis[, .(dataset, glom, dfold = abs(left - right))], aw[variable == "rn_sites_per_pn", .(dataset, glom, dcount = abs(log2(right / left)))], by = c("dataset", "glom"))
asym_test <- rbind(asym_test, dis[, .(variable = "abs_dfold_vs_abs_drn_sites", n_glom = .N, median_ratio_r_over_l = NA_real_, rho_lr = sp(dfold, dcount), p_wilcox = NA_real_), by = dataset], fill = TRUE)
fwrite(asym_test, file.path(OUT, "al_glom_lr_asym_test.csv"))

# ---- DM6 --------------------------------------------------------------------------------------------------------------------
dm6 <- copy_all[grepl("^DM6($|_)", glom)][, .(estimator, level, dataset, side, v, n)]
rk6 <- copy_all[level == "glom" & dataset == "fafb" & glom %in% qual[dataset == "fafb", unique(glom)] & is.finite(v)][
  , .(fafb_rank_dm6 = which(grepl("^DM6($|_)", glom[order(-v)])), n_fafb = .N), by = estimator]
fwrite(merge(dm6, rk6, by = "estimator", all.x = TRUE), file.path(OUT, "al_glom_lr_dm6.csv"))
print(dcast(rho_all, estimator ~ comparison, value.var = "rho")); print(ceil[level == "copy"]); print(ctrl[, .(estimator, comparison, rho, n)])
print(varcomp); print(asym_test)
message("al_glom_lr: done")
