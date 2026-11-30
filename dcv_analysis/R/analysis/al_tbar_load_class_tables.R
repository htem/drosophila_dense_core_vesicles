#!/usr/bin/env Rscript
########################################################################
#### al_tbar_load_class_tables.R -- figure 3 row 4 v4 (ASB 2026-11-09):    ####
#### three questions on PN -> partner-class DCV load in the AL       ####
########################################################################
# Track al_tbar_load v4. Laptop, repo root:
#   /usr/local/bin/Rscript R/analysis/al_tbar_load_class_tables.R
# INPUTS (as v3; O2 R/process/al_tbar_load_load_measure.R, jobs f182802a FAFB, d21211a4 BANC)
#   data/cache/al_tbar_load/al_tbar_load_load_{sites,partners}_{fafb,banc}.csv.gz (gitignored), data/derived/al_tbar_load/o2_inputs/
#   al_tbar_load_load_neurons_{fafb,banc}.csv; PN classes data/derived/al/al_dcv_neuron_density.csv.
# DEFINITIONS
#   site       one T-bar site of an AL PN (>= 30 AL synapse rows), at its medoid presynaptic point; only sites with >= 1
#              identified partner. Compartment as v3 (split-SWC label; neuropil stand-in AL = dendrite where no split).
#   readouts   load_250 = sum exp(-d / 250 nm) over the PN's 256 nearest own NP-DCVs, and its parts by DCV distance:
#              active zone (<= 0.2 um), perisynaptic (0.2-1 um), beyond 1 um (> 1 um; 98% of that weight lies 1-2 um for
#              locally uniform DCVs). Active-zone COUNT n_200 = own NP-DCVs <= 0.2 um. Regional density = own NP-DCVs per
#              um^3 inside the 256-nearest-DCV radius (median 9 um at the dendrite), the neuron's DCV supply around the
#              site independent of the synapse.
#   partner class (of a site; a polyadic site belongs to every class it contacts)
#              dendrite: ORN (ORN_*), HRN/TRN (HRN_*, TRN_*, AC neuron), receptor neurons (ORN + HRN/TRN), uniglomerular PN,
#              multiglomerular PN, LN, CN/other (centrifugal + every other identified type).
#              axon: KC (KC*), LH neuron (LH* types), PN, APL, other (every other identified type, incl. CB-named).
#              PN partners: uni/multi from the cohort table (dataset majority, then cross-dataset); else by name: "M_",
#              "MZ_", "+" or CB-named -> multiglomerular, glomerulus-named -> uniglomerular.
#   fold (within PN, paired)  fold_c = sum_PN sum_{sites in c} v / sum_PN n_c * mean_PN(v at the PN's other sites in the
#              compartment, i.e. identified sites without a class-c partner). PNs need >= 1 class site and >= 5 other
#              sites. 95% CI over 2,000 PN resamples (seed 42; the same resamples for every readout). Strata: dataset x
#              (both sides, left PNs, right PNs).
#   extra-load share  (O - E) of each band / (O - E) of load_250, per class (point estimates).
#   type fold  per uniglomerular PN type x dataset x side ("copy"): the same within-PN O/E over the type's PNs, RN vs other
#              dendritic sites; copies with >= 10 RN sites (MIN_RN_TYPE). 95% CI: 1,000 resamples of sites within each PN
#              (RN and other sites separately). Readouts load_250 and the active-zone count n_200 (log2 with 0.5 added to
#              O and E for the count).
#   reproducibility  Spearman of log2 type folds between copies (FAFB L-R, BANC L-R, FAFB-BANC sides pooled, FAFB-BANC same
#              side). Ceiling: rho if each type had ONE fold (its pooled log2 fold) in both copies and the copies differed
#              only by their bootstrap noise (2,000 simulations; generous, the pooled fold itself carries noise). No
#              structure: copy-B folds permuted over types (2,000). Between-type SD: tau^2 = cov(copy A, copy B) over types
#              (noise is independent between copies), tau = sqrt(max(tau^2, 0)); 95% CI over 2,000 type resamples.
# OUTPUTS data/derived/al_tbar_load/class_load/
#   al_tbar_load_byclass_class_fold.csv     Q1/Q2: dataset x stratum x comp x class x readout fold, CI, n PN, n sites
#   al_tbar_load_byclass_class_share.csv    Q2: share of each class's extra load by band
#   al_tbar_load_byclass_type_fold.csv      Q3: type copy folds (load_250, n_200) with CI
#   al_tbar_load_byclass_type_repro.csv     Q3: rho, ceiling, null, tau per comparison x readout
#   al_tbar_load_byclass_type_fold_ds.csv   Q3: type folds per dataset with both sides pooled (>= 10 RN sites)
suppressMessages(library(data.table))
OUT <- "data/derived/al_tbar_load/class_load"; IN <- "data/cache/al_tbar_load"; O2 <- "data/derived/al_tbar_load/o2_inputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_SYN <- 30L; MIN_REST <- 5L; MIN_RN_TYPE <- 10L; B <- 2000L; B_TYPE <- 1000L; NSIM <- 2000L
DSS <- c("fafb", "banc")
cl <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))[class == "PN", .(dataset = tolower(dataset), id, pn_sub)]
neu <- rbindlist(lapply(DSS, function(d) fread(file.path(O2, sprintf("al_tbar_load_load_neurons_%s.csv", d)), colClasses = list(character = "id"))))
neu <- merge(neu, cl, by = c("dataset", "id"), all.x = TRUE)
neu[, class5 := fifelse(pn_sub %in% c("uPN", "mPN"), pn_sub, NA_character_)]
neu[, included := rows_al >= MIN_SYN]
st <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_sites_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")),
  select = c("pre", "tbar_id", "dataset", "comp", "neuropil", "n_rn_rows", "n_pn_rows", "n_ln_rows", "n_cn_rows", "n_oth_rows",
             "load_250", "l250_az", "l250_peri", "l250_far", "n_200", "n_own", "trunc_nm"))))
st <- merge(st, neu[, .(dataset, pre = id, labelled, included, side, type, class5)], by = c("dataset", "pre"))
st[, comp_src := fifelse(labelled %in% TRUE & comp %in% c("axon", "dendrite", "pnl"), "swc", "neuropil")]
st[comp_src == "neuropil", comp := fifelse(neuropil %in% "AL", "dendrite", fifelse(is.na(neuropil) | neuropil == "", NA_character_, "axon"))]
st <- st[included == TRUE & comp %in% c("dendrite", "axon") & (n_rn_rows + n_pn_rows + n_ln_rows + n_cn_rows + n_oth_rows) > 0]
st[, dens := n_own / (4 / 3 * pi * (pmax(trunc_nm, 1) / 1000)^3)]
message("sites: ", paste(capture.output(print(st[, .N, by = .(dataset, comp)])), collapse = "\n"))

# ---- partner classes -------------------------------------------------------------------------------------------------
pt <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_partners_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
pt <- merge(pt, st[, .(dataset, tbar_id, comp)], by = c("dataset", "tbar_id"))
# RN-class rows whose type is a PN or LN name are annotation conflicts (BANC, 36 rows): class them by the type name;
# "AC neuron" (thermosensory anterior cells) joins HRN/TRN
pt[post_class == "RN" & !grepl("^(ORN|HRN|TRN|AC neuron)", post_type), post_class := fifelse(grepl("LN", post_type), "LN", "PN")]
tm_d <- neu[!is.na(class5), .N, by = .(dataset, type, class5)][order(-N)][, .SD[1], by = .(dataset, type)]
tm_g <- neu[!is.na(class5), .N, by = .(type, class5)][order(-N)][, .SD[1], by = type]
pn_rule <- function(t) fifelse(grepl("^M_|^MZ_|\\+|^CB", t), "mPN", "uPN")
pt[post_class == "PN", pc := tm_d[.SD, on = .(dataset, type = post_type), x.class5]]
pt[post_class == "PN" & is.na(pc), pc := tm_g[.SD, on = .(type = post_type), x.class5]]
pt[post_class == "PN" & is.na(pc), pc := pn_rule(post_type)]
message("partner-PN rows classed by table: ", round(pt[post_class == "PN", mean(post_type %in% tm_g$type)], 3))
DCL <- c("receptor neurons", "ORN", "HRN/TRN", "uniglomerular PN", "multiglomerular PN", "LN", "CN/other")
ACL <- c("KC", "LH neuron", "PN", "APL", "other")
pt[comp == "dendrite", cls := fcase(post_class == "RN" & grepl("^ORN", post_type), "ORN", post_class == "RN", "HRN/TRN",
                                    post_class == "PN" & pc == "uPN", "uniglomerular PN", post_class == "PN", "multiglomerular PN",
                                    post_class == "LN", "LN", default = "CN/other")]
pt[comp == "axon", cls := fcase(grepl("^KC", post_type), "KC", post_class == "PN", "PN", post_type == "APL", "APL",
                                grepl("^LH", post_type), "LH neuron", default = "other")]
mem <- unique(pt[, .(dataset, tbar_id, comp, cls)])
mem <- rbind(mem, unique(mem[cls %in% c("ORN", "HRN/TRN"), .(dataset, tbar_id, comp, cls = "receptor neurons")]))
message("RN partner types not ORN/HRN/TRN/AC (should be none): ", paste(unique(pt[post_class == "RN" & !grepl("^(ORN|HRN|TRN|AC neuron)", post_type), post_type]), collapse = " "))

# ---- Q1/Q2: within-PN O/E by class ------------------------------------------------------------------------------------
RD <- c(load_250 = "load_250", az = "l250_az", peri = "l250_peri", far = "l250_far", count_az = "n_200", density = "dens")
agg_class <- function(s, ids) {   # per PN: n in class, n other, sums of every readout in class and among other sites
  s[, inc := tbar_id %in% ids]
  a <- s[, c(list(nc = sum(inc), nr = sum(!inc)), lapply(setNames(RD, paste0("O_", names(RD))), function(v) sum(get(v)[inc])),
             lapply(setNames(RD, paste0("R_", names(RD))), function(v) sum(get(v)[!inc]))), by = .(pre, side)]
  a[nc >= 1 & nr >= MIN_REST] }
fold_boot <- function(a, seed = 42) {
  set.seed(seed); n <- nrow(a)
  W <- t(vapply(seq_len(B), function(b) tabulate(sample.int(n, n, TRUE), n), numeric(n)))
  rbindlist(lapply(names(RD), function(r) {
    O <- a[[paste0("O_", r)]]; E <- a$nc * a[[paste0("R_", r)]] / a$nr
    fb <- (W %*% O) / (W %*% E); q <- stats::quantile(fb, c(.025, .975), na.rm = TRUE, names = FALSE)
    data.table(readout = r, fold = sum(O) / sum(E), lo95 = q[1], hi95 = q[2], O = sum(O), E = sum(E),
               fold_rom = (sum(O) / sum(a$nc)) / (sum(a[[paste0("R_", r)]]) / sum(a$nr)))   # v3 ratio of pooled means
  }))[, `:=`(n_pn = n, n_sites = sum(a$nc))] }
cf <- rbindlist(lapply(DSS, function(d) rbindlist(lapply(c("dendrite", "axon"), function(cp) {
  s0 <- st[dataset == d & comp == cp]; cls_set <- if (cp == "dendrite") DCL else ACL
  rbindlist(lapply(cls_set, function(cc) { ids <- mem[dataset == d & comp == cp & cls == cc, tbar_id]
    if (!length(ids)) return(NULL)
    a <- agg_class(copy(s0), ids)
    rbindlist(lapply(c("both", "left", "right"), function(sd) { b <- if (sd == "both") a else a[side == sd]
      if (nrow(b) < 3) return(NULL); cbind(data.table(dataset = d, stratum = sd, comp = cp, class = cc), fold_boot(b)) })) })) }))))
fwrite(cf, file.path(OUT, "al_tbar_load_byclass_class_fold.csv"))
print(cf[readout %in% c("load_250", "az", "count_az") & stratum == "both", .(dataset, comp, class, readout, fold = round(fold, 2), lo = round(lo95, 2), hi = round(hi95, 2), n_pn, n_sites)])
sh <- cf[stratum == "both" & readout %in% c("load_250", "az", "peri", "far")][, .(dataset, comp, class, readout, xs = O - E)]
sh <- dcast(sh, dataset + comp + class ~ readout, value.var = "xs")
sh[, `:=`(share_az = az / load_250, share_peri = peri / load_250, share_far = far / load_250)]
fwrite(sh, file.path(OUT, "al_tbar_load_byclass_class_share.csv")); print(sh[, .(dataset, comp, class, extra = signif(load_250, 2), share_az = round(share_az, 2), share_peri = round(share_peri, 2), share_far = round(share_far, 2))])

# ---- Q3: per uniglomerular type x copy -----------------------------------------------------------------------------------
rn_ids <- mem[comp == "dendrite" & cls == "receptor neurons", .(dataset, tbar_id)]
dd <- st[comp == "dendrite" & class5 %in% "uPN"]
dd[, rn := tbar_id %in% rn_ids$tbar_id]
pnl <- dd[, .(nc = sum(rn), nr = sum(!rn)), by = .(dataset, side, type, pre)][nc >= 1 & nr >= MIN_REST]
dd <- dd[pre %in% pnl$pre]
TR <- c(load_250 = "load_250", count_az = "n_200")
lf <- function(O, E, r) if (r == "count_az") log2((O + 0.5) / (E + 0.5)) else log2(O / E)
type_fold <- function(s, r, boot = TRUE) {
  v <- s[[TR[[r]]]]; by_pn <- split(seq_len(nrow(s)), s$pre)
  oe <- function(idx_list) { O <- 0; E <- 0
    for (ix in idx_list) { r1 <- ix[s$rn[ix]]; r0 <- ix[!s$rn[ix]]; O <- O + sum(v[r1]); E <- E + length(r1) * mean(v[r0]) }; c(O, E) }
  o <- oe(by_pn)
  bs <- if (boot) vapply(seq_len(B_TYPE), function(b) oe(lapply(by_pn, function(ix) { r1 <- ix[s$rn[ix]]; r0 <- ix[!s$rn[ix]]
    c(r1[sample.int(length(r1), length(r1), TRUE)], r0[sample.int(length(r0), length(r0), TRUE)]) })), c(0, 0)) else NULL
  lb <- if (boot) lf(bs[1, ], bs[2, ], r) else NA_real_
  data.table(readout = r, O = o[1], E = o[2], fold = o[1] / o[2], log2fold = lf(o[1], o[2], r),
             lo95 = if (boot) 2^stats::quantile(lb, .025, names = FALSE) else NA_real_, hi95 = if (boot) 2^stats::quantile(lb, .975, names = FALSE) else NA_real_,
             se_log2 = if (boot) stats::sd(lb[is.finite(lb)]) else NA_real_, n_rn = sum(s$rn), n_oth = sum(!s$rn), n_pn = length(by_pn)) }
set.seed(7)
tf <- dd[, rbindlist(lapply(names(TR), function(r) type_fold(.SD, r))), by = .(dataset, side, type)]
tf <- tf[n_rn >= MIN_RN_TYPE]
pooled <- dd[type %in% tf$type, rbindlist(lapply(names(TR), function(r) type_fold(.SD, r, boot = FALSE))), by = type][, .(type, readout, pooled_fold = fold, pooled_log2 = log2fold, pooled_n_rn = n_rn)]
tf <- merge(tf, pooled, by = c("type", "readout"))
tf[, dm6 := type == "DM6_adPN"]
fwrite(tf, file.path(OUT, "al_tbar_load_byclass_type_fold.csv"))
message("type copies with >= ", MIN_RN_TYPE, " RN sites: ", paste(capture.output(print(tf[readout == "load_250", .N, by = .(dataset, side)])), collapse = "\n"))
CMP <- list(lr_fafb = list(a = quote(dataset == "fafb" & side == "left"), b = quote(dataset == "fafb" & side == "right"), key = "type"),
            lr_banc = list(a = quote(dataset == "banc" & side == "left"), b = quote(dataset == "banc" & side == "right"), key = "type"),
            fb_same_side = list(a = quote(dataset == "fafb"), b = quote(dataset == "banc"), key = c("type", "side")))
rep1 <- function(A, B, key, r) {
  m <- merge(A, B, by = key, suffixes = c(".a", ".b")); n <- nrow(m); if (n < 5) return(NULL)
  ya <- m$log2fold.a; yb <- m$log2fold.b
  rho <- stats::cor(ya, yb, method = "spearman")
  set.seed(11); mu <- m$pooled_log2.a
  ceil <- replicate(NSIM, stats::cor(mu + rnorm(n, 0, m$se_log2.a), mu + rnorm(n, 0, m$se_log2.b), method = "spearman"))
  nul <- replicate(NSIM, stats::cor(ya, sample(yb), method = "spearman"))
  tb <- replicate(NSIM, { k <- sample.int(n, n, TRUE); stats::cov(ya[k], yb[k]) })
  t2 <- stats::cov(ya, yb)
  data.table(readout = r, n_types = n, rho = rho, ceiling_med = stats::median(ceil), ceiling_lo = stats::quantile(ceil, .025, names = FALSE),
             ceiling_hi = stats::quantile(ceil, .975, names = FALSE), null_lo = stats::quantile(nul, .025, names = FALSE),
             null_hi = stats::quantile(nul, .975, names = FALSE), p_null = (1 + sum(nul >= rho)) / (1 + NSIM),
             p_below_ceiling = (1 + sum(ceil <= rho)) / (1 + NSIM),
             tau2 = t2, tau = sqrt(max(t2, 0)), tau_lo = sqrt(max(stats::quantile(tb, .025, names = FALSE), 0)), tau_hi = sqrt(max(stats::quantile(tb, .975, names = FALSE), 0)),
             mean_se = mean(c(m$se_log2.a, m$se_log2.b)), sd_obs = stats::sd(c(ya, yb))) }
pd_all <- list()
rp <- rbindlist(lapply(names(TR), function(r) { t <- tf[readout == r]
  out <- rbindlist(lapply(names(CMP), function(k) { cc <- CMP[[k]]; z <- rep1(t[eval(cc$a)], t[eval(cc$b)], cc$key, r); if (!is.null(z)) cbind(comparison = k, z) }))
  # FAFB vs BANC with sides pooled: the type fold over both sides per dataset
  pd <- dd[type %in% t$type, rbindlist(list(type_fold(.SD, r))), by = .(dataset, type)][n_rn >= MIN_RN_TYPE]
  pd <- merge(pd, unique(t[, .(type, pooled_log2)]), by = "type")
  pd_all[[r]] <<- pd
  rbind(out, cbind(comparison = "fb_pooled", rep1(pd[dataset == "fafb"], pd[dataset == "banc"], "type", r))) }))
fwrite(rp, file.path(OUT, "al_tbar_load_byclass_type_repro.csv"))
# per dataset, both sides pooled (the FAFB vs BANC "sides pooled" comparison; figure 3 compact glomerulus panel)
fwrite(rbindlist(pd_all)[, dm6 := type == "DM6_adPN"], file.path(OUT, "al_tbar_load_byclass_type_fold_ds.csv"))
print(rp[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 2) else x)])
message("al_tbar_load_class_tables: done")
