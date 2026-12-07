########################################################################
#### kind_placement.R -- DCV appearance vs placement: summaries, type    ####
#### reproducibility, two-kind neurons                             ####
########################################################################
# This file applies rules fixed before the data were examined; it does not choose thresholds.
# INPUT  data/cache/kind_placement/kind_placement_{q1,q2,twokind_dcv}_{fafb,banc}.csv.gz  (gitignored; R/process/kind_placement_measure.R
#          merge stage on O2, copied from the job out/ folders; job ids in the report)
#        data/derived/presynapse/presyn_pools_er_per_neuron.csv.gz (R/analysis/presyn_pools_enhancement.R): the scored set (group, filters
#          >= 5 own presynapses in the compartment, >= 2 um presynaptic and >= 10 um eligible cable), cell type, side
#        data/derived/presynapse/presyn_pools_cohort.csv: cell type / side / fafb_cell_type for neuron-level (Q2) rows
# OUTPUT data/derived/kind_placement/ kind_placement_q1_per_neuron.csv.gz, kind_placement_q1_summary.csv, kind_placement_q1_by_type.csv,
#        kind_placement_q2_per_neuron.csv.gz, kind_placement_q2_summary.csv, kind_placement_q2_by_type.csv, kind_placement_twokind.csv,
#        kind_placement_twokind_scale.csv, kind_placement_twokind_by_type.csv, kind_placement_pairs_summary.csv, kind_placement_stats.txt
#        (+ data/cache/kind_placement/kind_placement_pairs_{fafb,banc}.csv.gz, amendment A2, read if present)
#   Rscript R/analysis/kind_placement.R
suppressPackageStartupMessages({ library(data.table) })
set.seed(20261109)
IN <- "data/cache/kind_placement"; OUT <- "data/derived/kind_placement"; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_TYPE <- 3L
VLAB <- c(size = "size", dark = "darkness", con = "contrast", ecc = "eccentricity", ring = "surround darkness",
          size_radj = "size | surround")
log_lines <- character(0)
say <- function(...) { s <- sprintf(...); log_lines <<- c(log_lines, s); message(s) }
say("kind_placement  Date: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
# SKELETON USE RULE (R/startup/skeleton_source.R), per-cable scope: placement is measured along the skeleton, so every BANC O2
# table (name ends _banc) loses the neurons whose skeleton is for cell-body / whole-cell measures only; the ids dropped are pooled
source("R/startup/skeleton_source.R"); KP_SKEL_IDS <- character(0)
rd <- function(f) {
  x <- fread(f, colClasses = c(id = "character"))
  if (grepl("_banc\\.csv(\\.gz)?$", f)) {
    k <- x$id %in% skeleton_use_ids("per_cable"); KP_SKEL_IDS <<- union(KP_SKEL_IDS, unique(x$id[k])); x <- x[!k]
  }
  x
}
rdq <- function(q) rbindlist(lapply(c("fafb", "banc"), function(d) {
  f <- file.path(IN, sprintf("kind_placement_%s_%s.csv.gz", q, d))
  if (!file.exists(f)) { warning("kind_placement: ", f, " ABSENT -- ", d, " NOT ASSESSED", call. = FALSE); return(NULL) }
  rd(f) }), fill = TRUE)
q1 <- rdq("q1"); q2 <- rdq("q2")
pn <- rd("data/derived/presynapse/presyn_pools_er_per_neuron.csv.gz")
co <- rd("data/derived/presynapse/presyn_pools_cohort.csv")
grp <- unique(pn[, .(dataset, id, group)])
q2 <- merge(q2, co[, .(dataset, id, cell_type, fafb_cell_type, side, super_class)], by = c("dataset", "id"), all.x = TRUE)
q2 <- merge(q2, grp, by = c("dataset", "id"), all.x = TRUE)
say("Q2 rows: %s; status ok: FAFB %d, BANC %d; in the scored (core) set: FAFB %d, BANC %d",
    format(nrow(q2)), q2[dataset == "fafb" & status == "ok", .N], q2[dataset == "banc" & status == "ok", .N],
    q2[dataset == "fafb" & group == "core", .N], q2[dataset == "banc" & group == "core", .N])

# ---------------------------------------------------------------------------------------------------------- Q1
# scored set = presyn_pools_er_per_neuron rows (the figure-3 ER filters), core group
q1 <- merge(q1, pn[, .(dataset, id, comp, group, cell_type, fafb_cell_type, side, ER_near_pools = ER_near, ER_az_pools = ER_az)],
            by = c("dataset", "id", "comp"))
q1 <- q1[group == "core"]
l2 <- function(a, b) fifelse(is.finite(a) & is.finite(b) & a > 0 & b > 0, log2(a / b), NA_real_)
q1[, `:=`(lr_near = l2(er_near_hi, er_near_lo), lr_az = l2(er_az_hi, er_az_lo), lr_peri = l2(er_peri_hi, er_peri_lo))]
# check: the random split brackets the pools ER (same geometry, same DCVs)
chk <- q1[var == "random" & is.finite(ER_near_pools) & ER_near_pools > 0 & er_near_hi > 0 & er_near_lo > 0,
          .(rho = cor(log(sqrt(er_near_hi * er_near_lo)), log(ER_near_pools), method = "spearman"), n = .N), by = .(dataset, comp)]
for (i in seq_len(nrow(chk))) say("CHECK random-split geometric mean ER vs presyn_pools ER_near, %s %s: Spearman %.4f (n %d)",
                                  chk$dataset[i], chk$comp[i], chk$rho[i], chk$n[i])
keep_cols <- c("dataset", "id", "comp", "var", "cell_type", "fafb_cell_type", "side", "n_dcv", "n_b1", "n_b2", "n_b3",
               "er_near_hi", "er_near_lo", "er_az_hi", "er_az_lo", "er_peri_hi", "er_peri_lo", "lr_near", "lr_az", "lr_peri",
               "d_az", "d_peri", "n_sites", "occ_obs_hi", "occ_pred_hi", "occ_obs_lo", "occ_pred_lo")
o1 <- q1[comp == "axon", ..keep_cols]                      # axon only (the planned compartment), 4 significant digits,
nm1 <- names(o1)[vapply(o1, is.double, TRUE)]             # to keep the table < 10 MB; arbour/dendrite rows stay in data/cache
o1[, (nm1) := lapply(.SD, signif, 4), .SDcols = nm1]
fwrite(o1, file.path(OUT, "kind_placement_q1_per_neuron.csv.gz"))

say("")
say("== Q1. PER NEURON: log2(ER upper half / ER lower half), core neurons, presyn_pools scoring filters")
say("   (random = a random half split of the same DCVs: the noise floor)")
qs <- function(x) { x <- x[is.finite(x)]; c(n = length(x), med = median(x), q1 = quantile(x, .25, names = FALSE),
                                             q3 = quantile(x, .75, names = FALSE), absmed = median(abs(x)), pos = mean(x > 0),
                                             p = if (length(x) > 10) wilcox.test(x)$p.value else NA_real_) }
S1 <- list()
for (ds in c("fafb", "banc")) for (cp in c("axon", "dendrite", "arbour")) {
  say("  %s %s", toupper(ds), cp)
  for (v in c("size", "size_res", "size_radj", "dark", "dark_res", "con", "con_res", "ring", "ring_res", "ecc", "ecc_res", "random")) {
    x <- q1[dataset == ds & comp == cp & var == v]
    if (!nrow(x)) next
    for (st in c("lr_near", "lr_az", "lr_peri", "d_az", "d_peri")) {
      if (v == "random" && st %in% c("d_az", "d_peri")) next
      s <- qs(x[[st]])
      S1[[length(S1) + 1L]] <- data.table(dataset = ds, comp = cp, var = v, stat = st, n = s[["n"]], median = s[["med"]],
                                          q1 = s[["q1"]], q3 = s[["q3"]], median_abs = s[["absmed"]], share_pos = s[["pos"]],
                                          p_wilcox = s[["p"]])
    }
    s <- qs(x$lr_near); sa <- qs(x$lr_az); sd_ <- qs(x$d_az); sp <- qs(x$d_peri)
    say("    %-10s near: median %+.3f [%+.3f, %+.3f] |med| %.3f  >0 %.0f%% | az: %+.3f |med| %.3f | d_az %+.3f SD (%.0f%% > 0, P %s) d_peri %+.3f SD",
        v, s[["med"]], s[["q1"]], s[["q3"]], s[["absmed"]], 100 * s[["pos"]], sa[["med"]], sa[["absmed"]],
        if (v == "random") NA else sd_[["med"]], if (v == "random") NA else 100 * sd_[["pos"]],
        if (v == "random") "-" else formatC(sd_[["p"]], format = "g", digits = 2), if (v == "random") NA else sp[["med"]])
  }
}
S1 <- rbindlist(S1)
# active-zone occupancy by half vs the Poisson prediction
say("")
say("== Q1. ACTIVE-ZONE OCCUPANCY BY HALF (share of T-bar sites with >= 1 band-1 NP-DCV of the half) vs POISSON 1-exp(-mean)")
OC <- list()
for (ds in c("fafb", "banc")) for (cp in c("axon", "arbour")) for (v in c("size", "dark", "size_radj")) {
  x <- q1[dataset == ds & comp == cp & var == v & is.finite(occ_obs_hi) & is.finite(occ_obs_lo) & n_sites >= 5]
  if (!nrow(x)) next
  r_hi <- cor(x$occ_obs_hi, x$occ_pred_hi, method = "spearman"); r_lo <- cor(x$occ_obs_lo, x$occ_pred_lo, method = "spearman")
  OC[[length(OC) + 1L]] <- data.table(dataset = ds, comp = cp, var = v, n = nrow(x), rho_hi = r_hi, rho_lo = r_lo,
     obs_hi = mean(x$occ_obs_hi), pred_hi = mean(x$occ_pred_hi), obs_lo = mean(x$occ_obs_lo), pred_lo = mean(x$occ_pred_lo),
     med_diff_obs = median(x$occ_obs_hi - x$occ_obs_lo), share_hi_lower = mean(x$occ_obs_hi < x$occ_obs_lo))
  say("  %s %-6s %-9s n %5d: upper half obs %.3f vs Poisson %.3f (rho %.3f); lower half obs %.3f vs %.3f (rho %.3f); median obs(upper)-obs(lower) %+.3f",
      toupper(ds), cp, v, nrow(x), mean(x$occ_obs_hi), mean(x$occ_pred_hi), r_hi, mean(x$occ_obs_lo), mean(x$occ_pred_lo), r_lo,
      median(x$occ_obs_hi - x$occ_obs_lo))
}
OC <- rbindlist(OC)
S1 <- rbindlist(list(S1, OC), fill = TRUE)
fwrite(S1, file.path(OUT, "kind_placement_q1_summary.csv"))

# ---- absolute size of the active-zone size difference: band contrast (within-neuron SD units) x the neuron's SD of log
# diameter -> log difference -> percent and nm at the neuron's mean diameter. The segmentation is 16 nm.
say("")
say("== Q1. ABSOLUTE SIZE DIFFERENCE, band 1 (active zone) and band 2 vs band 3, axon, within strata (raw size)")
AB <- merge(q1[comp == "axon" & var == "size", .(dataset, id, d_az, d_peri, n_b1)],
            q2[, .(dataset, id, sd_size, mu_size)], by = c("dataset", "id"))
AB[, `:=`(pct_az = 100 * (exp(d_az * sd_size) - 1), nm_az = exp(mu_size) * (exp(d_az * sd_size) - 1),
          pct_peri = 100 * (exp(d_peri * sd_size) - 1), nm_peri = exp(mu_size) * (exp(d_peri * sd_size) - 1), diam = exp(mu_size))]
for (ds in unique(AB$dataset)) { x <- AB[dataset == ds & n_b1 >= 5 & is.finite(nm_az) & is.finite(nm_peri)]
  say("  %s (%d axons with >= 5 band-1 DCVs): mean diameter median %.1f nm (SD of log diameter %.3f); band 1 - band 3: %+.1f%% = %+.1f nm [IQR %+.1f, %+.1f]; band 2 - band 3: %+.1f%% = %+.1f nm",
      toupper(ds), nrow(x), median(x$diam), median(x$sd_size), median(x$pct_az), median(x$nm_az), quantile(x$nm_az, .25),
      quantile(x$nm_az, .75), median(x$pct_peri), median(x$nm_peri)) }
fwrite(AB[, lapply(.SD, function(v) if (is.double(v)) signif(v, 4) else v)], file.path(OUT, "kind_placement_az_size_nm.csv"))

# ---- type level: dependence reproducible? ER ranking independent of appearance?
say("")
say("== Q1. TYPE LEVEL (core types >= %d neurons; axon; L-R needs >= 2 neurons per side; FAFB-BANC on fafb_cell_type)", MIN_TYPE)
TY <- list(); CRIT2 <- list()
spear <- function(a, b) { ok <- is.finite(a) & is.finite(b); if (sum(ok) < 8) return(c(NA, NA, sum(ok)))
  r <- suppressWarnings(cor.test(a[ok], b[ok], method = "spearman", exact = FALSE)); c(unname(r$estimate), r$p.value, sum(ok)) }
for (cp in c("axon", "arbour")) for (v in c("size", "size_res", "size_radj", "dark", "dark_res", "con", "con_res", "ring", "ecc", "random")) {
  per <- list()
  for (ds in c("fafb", "banc")) {
    x <- q1[dataset == ds & comp == cp & var == v]
    key <- if (ds == "fafb") x$cell_type else x$fafb_cell_type
    x[, tkey := key]
    t <- x[!is.na(tkey) & tkey != "", .(n = .N, lr_near = median(lr_near, na.rm = TRUE), lr_az = median(lr_az, na.rm = TRUE),
             d_az = median(d_az, na.rm = TRUE),
             er_hi = median(er_near_hi[er_near_hi > 0], na.rm = TRUE), er_lo = median(er_near_lo[er_near_lo > 0], na.rm = TRUE),
             lr_L = if (sum(side == "left") >= 2) median(lr_near[side == "left"], na.rm = TRUE) else NA_real_,
             lr_R = if (sum(side == "right") >= 2) median(lr_near[side == "right"], na.rm = TRUE) else NA_real_), by = tkey]
    t <- t[n >= MIN_TYPE]; t[, `:=`(dataset = ds, comp = cp, var = v)]
    per[[ds]] <- t
    lr <- spear(t$lr_L, t$lr_R); hl <- spear(log(t$er_hi), log(t$er_lo))
    CRIT2[[length(CRIT2) + 1L]] <- data.table(dataset = ds, comp = cp, var = v, n_types = nrow(t), rho_lr = lr[1], p_lr = lr[2],
                                              n_lr = lr[3], rho_hi_lo = hl[1], n_hi_lo = hl[3])
  }
  fb <- if (nrow(per$fafb) && nrow(per$banc)) { j <- merge(per$fafb, per$banc, by = "tkey", suffixes = c("_f", "_b"))
    spear(j$lr_near_f, j$lr_near_b) } else c(NA, NA, 0)
  CRIT2[[length(CRIT2)]][, `:=`(rho_fb = fb[1], p_fb = fb[2], n_fb = fb[3])]
  CRIT2[[length(CRIT2) - 1L]][, `:=`(rho_fb = fb[1], p_fb = fb[2], n_fb = fb[3])]
  TY[[length(TY) + 1L]] <- rbindlist(per)
}
TY <- rbindlist(TY); setnames(TY, "tkey", "cell_type"); CRIT2 <- rbindlist(CRIT2, fill = TRUE)
fwrite(TY, file.path(OUT, "kind_placement_q1_by_type.csv"))
for (i in seq_len(nrow(CRIT2))) with(CRIT2[i], say("  %s %-6s %-9s types %4d: type log2(ER hi/lo) L-R rho %+.3f (P %s, %d types); FAFB-BANC rho %+.3f (P %s, %d); type ER(hi) vs ER(lo) rho %.3f",
    toupper(dataset), comp, var, n_types, rho_lr, formatC(p_lr, format = "g", digits = 2), n_lr, rho_fb,
    formatC(p_fb, format = "g", digits = 2), n_fb, rho_hi_lo))

# ---- named types: are the exceptions exceptions in both halves?
NAMED <- c("s-LNv", "l-LNv", "DN1a", "DN1pA", "m_NSC_DILP", "DNc01", "DNc02", "EL", "EPG", "CB1508")
say("")
say("== Q1. NAMED TYPES, FAFB axon: type median ER_near from the upper / lower half, and its percentile among core types")
for (v in c("size", "dark", "random")) {
  t <- TY[dataset == "fafb" & comp == "axon" & var == v]
  t[, `:=`(pct_hi = 100 * frank(er_hi, na.last = "keep") / sum(is.finite(er_hi)), pct_lo = 100 * frank(er_lo, na.last = "keep") / sum(is.finite(er_lo)))]
  tt <- t[cell_type %in% NAMED]
  say("  %-6s %s", v, paste(sprintf("%s %.2f (%.0f) / %.2f (%.0f)", tt$cell_type, tt$er_hi, tt$pct_hi, tt$er_lo, tt$pct_lo), collapse = "; "))
}

# ---- planned criterion
say("")
say("== Q1 CRITERION (planned): (i) median |log2 ER hi/lo| (axon, near) >= 0.32 or median |band contrast| >= 0.2 SD in both")
say("   datasets, raw AND residualised; or (ii) type log2 ratio L-R rho >= 0.3 (P < 0.001) and FAFB-BANC rho > 0 (P < 0.05).")
for (v in c("size", "dark", "con", "ring", "ecc")) {
  vv <- c(v, paste0(v, "_res"))
  ci <- all(vapply(vv, function(u) all(vapply(c("fafb", "banc"), function(ds) {
    a <- S1[dataset == ds & comp == "axon" & var == u & stat == "lr_near"]; b <- S1[dataset == ds & comp == "axon" & var == u & stat %in% c("d_az", "d_peri")]
    (nrow(a) && abs(a$median) >= 0.32) || (nrow(b) && any(abs(b$median) >= 0.2)) }, TRUE)), TRUE))
  cii <- all(vapply(vv, function(u) { x <- CRIT2[comp == "axon" & var == u]
    nrow(x) == 2 && all(x$rho_lr >= 0.3 & x$p_lr < 0.001, na.rm = FALSE) && x$rho_fb[1] > 0 && x$p_fb[1] < 0.05 }, TRUE))
  say("  %-5s (i) %s  (ii) %s", v, ci, cii)
}
rnd <- CRIT2[comp == "axon" & var == "random"]
for (v in c("size", "dark", "con", "ring")) { x <- CRIT2[comp == "axon" & var == v]
  say("  ER ranking: type ER(hi) vs ER(lo) rho, %s: FAFB %.3f, BANC %.3f; random split FAFB %.3f, BANC %.3f -> within 0.05 of random: %s",
      v, x[dataset == "fafb"]$rho_hi_lo, x[dataset == "banc"]$rho_hi_lo, rnd[dataset == "fafb"]$rho_hi_lo, rnd[dataset == "banc"]$rho_hi_lo,
      all(abs(x$rho_hi_lo - rnd$rho_hi_lo[match(x$dataset, rnd$dataset)]) <= 0.05)) }

# ---------------------------------------------------------------------------------------------------------- Q2c
say("")
say("== Q2c. CONTINUOUS: Moran's I on the 8-nearest-own-DCV graph, excess over 100 stratified shuffles (compartment x")
say("   geodesic decile x calibre decile); core neurons with Moran computed")
V2 <- c("size", "dark", "con", "ring", "ecc", "size_res", "dark_res", "con_res", "ring_res", "ecc_res")
for (v in V2) if (paste0("I_", v) %in% names(q2)) {
  q2[, (paste0("ex_", v)) := get(paste0("I_", v)) - get(paste0("Inull_", v))]
  q2[, (paste0("z_", v)) := (get(paste0("I_", v)) - get(paste0("Inull_", v))) / get(paste0("Isd_", v))]
}
S2 <- list()
for (ds in c("fafb", "banc")) for (v in V2) {
  x <- q2[dataset == ds & group == "core"]; e <- x[[paste0("ex_", v)]]; z <- x[[paste0("z_", v)]]; ok <- is.finite(e)
  if (!any(ok)) next
  S2[[length(S2) + 1L]] <- data.table(dataset = ds, var = v, n = sum(ok), I_obs = median(x[[paste0("I_", v)]][ok]),
                                      I_null = median(x[[paste0("Inull_", v)]][ok]), excess = median(e[ok]),
                                      q1 = quantile(e[ok], .25, names = FALSE), q3 = quantile(e[ok], .75, names = FALSE),
                                      share_z2 = mean(z[ok] > 2), share_z309 = mean(z[ok] > 3.09))
  say("  %s %-9s n %5d: I %.3f vs null %.3f; excess median %+.3f [%+.3f, %+.3f]; z > 2 in %.0f%%, z > 3.09 in %.0f%%",
      toupper(ds), v, sum(ok), median(x[[paste0("I_", v)]][ok]), median(x[[paste0("Inull_", v)]][ok]), median(e[ok]),
      quantile(e[ok], .25), quantile(e[ok], .75), 100 * mean(z[ok] > 2), 100 * mean(z[ok] > 3.09))
}
for (ds in c("fafb", "banc")) { x <- q2[dataset == ds & group == "core"]
  say("  %s r_env (own value vs other neurons' 2 um mean at the same spot): size median %.3f, darkness %.3f", toupper(ds),
      median(x$r_env_size, na.rm = TRUE), median(x$r_env_dark, na.rm = TRUE)) }
S2 <- rbindlist(S2)
# type reproducibility of the excess
T2 <- list(); R2 <- list()
for (v in c("size_res", "dark_res", "con_res", "size", "dark")) {
  per <- list()
  for (ds in c("fafb", "banc")) {
    x <- q2[dataset == ds & group == "core" & is.finite(get(paste0("ex_", v)))]
    x[, tkey := if (ds == "fafb") cell_type else fafb_cell_type]; x[, e := get(paste0("ex_", v))]
    t <- x[!is.na(tkey) & tkey != "", .(n = .N, excess = median(e),
             ex_L = if (sum(side == "left") >= 2) median(e[side == "left"]) else NA_real_,
             ex_R = if (sum(side == "right") >= 2) median(e[side == "right"]) else NA_real_), by = tkey][n >= MIN_TYPE]
    t[, `:=`(dataset = ds, var = v)]; per[[ds]] <- t
    r <- spear(t$ex_L, t$ex_R)
    R2[[length(R2) + 1L]] <- data.table(dataset = ds, var = v, rho_lr = r[1], p_lr = r[2], n_lr = r[3])
  }
  fb <- if (nrow(per$fafb) && nrow(per$banc)) { j <- merge(per$fafb, per$banc, by = "tkey"); spear(j$excess.x, j$excess.y) } else c(NA, NA, 0)
  for (k in (length(R2) - 1L):length(R2)) R2[[k]][, `:=`(rho_fb = fb[1], p_fb = fb[2], n_fb = fb[3])]
  T2[[length(T2) + 1L]] <- rbindlist(per)
}
T2 <- rbindlist(T2); setnames(T2, "tkey", "cell_type"); R2 <- rbindlist(R2, fill = TRUE)
for (i in seq_len(nrow(R2))) with(R2[i], say("  type Moran excess %s %-9s: L-R rho %+.3f (P %s, %d types); FAFB-BANC rho %+.3f (P %s, %d)",
  toupper(dataset), var, rho_lr, formatC(p_lr, format = "g", digits = 2), n_lr, rho_fb, formatC(p_fb, format = "g", digits = 2), n_fb))
fwrite(T2, file.path(OUT, "kind_placement_q2_by_type.csv"))

# ---------------------------------------------------------------------------------------------------------- Q2a/b
say("")
say("== Q2a. TWO-KIND NEURONS (rule: >= 300 arbour DCVs; 2-D VVV mixture on z size, z darkness; dBIC >= 10, minor weight")
say("   >= 0.15, Ashman D >= 2). Primary = residualised features.")
for (ds in c("fafb", "banc")) {
  x <- q2[dataset == ds & status == "ok"]
  say("  %s: assessed (res) %d; two-kind res %d (%.2f%%); raw %d; both %d. Failing on: dBIC %d, weight %d, D %d (res)",
      toupper(ds), sum(is.finite(x$tk_res_D)), sum(x$tk_res_two %in% TRUE), 100 * mean(x$tk_res_two[is.finite(x$tk_res_D)] %in% TRUE),
      sum(x$tk_raw_two %in% TRUE), sum(x$tk_res_two %in% TRUE & x$tk_raw_two %in% TRUE),
      sum(x$tk_res_dbic < 10, na.rm = TRUE), sum(x$tk_res_minw < 0.15, na.rm = TRUE), sum(x$tk_res_D < 2, na.rm = TRUE))
  say("     Ashman D (res): median %.2f, 95th pct %.2f, 99th %.2f, max %.2f", median(x$tk_res_D, na.rm = TRUE),
      quantile(x$tk_res_D, .95, na.rm = TRUE), quantile(x$tk_res_D, .99, na.rm = TRUE), max(x$tk_res_D, na.rm = TRUE))
}
tk <- q2[tk_res_two %in% TRUE | tk_raw_two %in% TRUE]
for (set in c("res", "raw")) {
  cp <- paste0("tk_", set, "_coloc_p"); bp <- paste0("tk_", set, "_bandor_p")
  if (cp %in% names(tk)) {
    tk[, (paste0("q_coloc_", set)) := NA_real_]; ok <- is.finite(tk[[cp]])
    tk[ok, (paste0("q_coloc_", set)) := p.adjust(get(cp), "BH")]
    tk[, (paste0("q_band_", set)) := NA_real_]; ok <- is.finite(tk[[bp]])
    tk[ok, (paste0("q_band_", set)) := p.adjust(get(bp), "BH")]
  }
}
fwrite(tk, file.path(OUT, "kind_placement_twokind.csv"))
say("")
say("== Q2b. CO-LOCATION IN TWO-KIND NEURONS (8-NN same-kind share vs 500 stratified shuffles; MH log OR of kind A at <= 1 um)")
for (set in c("res", "raw")) {
  x <- tk[get(paste0("tk_", set, "_two")) %in% TRUE & is.finite(get(paste0("tk_", set, "_coloc")))]
  if (!nrow(x)) { say("  %s: no two-kind neuron with tests", set); next }
  ex <- x[[paste0("tk_", set, "_coloc")]] - x[[paste0("tk_", set, "_coloc_null")]]
  zz <- ex / x[[paste0("tk_", set, "_coloc_sd")]]
  bo <- x[[paste0("tk_", set, "_bandor")]] - x[[paste0("tk_", set, "_bandor_null")]]
  rat_s <- abs(x[[paste0("tk_", set, "_denv_size")]]) / abs(x[[paste0("tk_", set, "_down_size")]])
  rat_d <- abs(x[[paste0("tk_", set, "_denv_dark")]]) / abs(x[[paste0("tk_", set, "_down_dark")]])
  say("  %s: %d neurons (FAFB %d, BANC %d). same-kind share obs median %.3f vs null %.3f; excess median %+.3f [%+.3f, %+.3f], z median %.2f;",
      set, nrow(x), sum(x$dataset == "fafb"), sum(x$dataset == "banc"), median(x[[paste0("tk_", set, "_coloc")]]),
      median(x[[paste0("tk_", set, "_coloc_null")]]), median(ex), quantile(ex, .25), quantile(ex, .75), median(zz))
  say("     q < 0.05 (BH) in %d of %d (%.0f%%); band log OR excess median %+.3f, q < 0.05 in %d; d_env/d_own median: size %.2f, darkness %.2f",
      sum(x[[paste0("q_coloc_", set)]] < 0.05, na.rm = TRUE), nrow(x), 100 * mean(x[[paste0("q_coloc_", set)]] < 0.05, na.rm = TRUE),
      median(bo, na.rm = TRUE), sum(x[[paste0("q_band_", set)]] < 0.05, na.rm = TRUE), median(rat_s, na.rm = TRUE), median(rat_d, na.rm = TRUE))
  say("     kind-A share axon vs dendrite (neurons with >= 20 labelled DCVs in both): median difference %+.3f (n %d)",
      median(x[[paste0("tk_", set, "_shareA_axon")]] - x[[paste0("tk_", set, "_shareA_dendrite")]], na.rm = TRUE),
      sum(is.finite(x[[paste0("tk_", set, "_shareA_axon")]] - x[[paste0("tk_", set, "_shareA_dendrite")]])))
  tt <- x[, .N, by = .(dataset, ct = fifelse(dataset == "fafb", cell_type, paste0(cell_type, " [", fafb_cell_type, "]")))][order(-N)]
  say("     types: %s", paste(head(sprintf("%s %s (%d)", toupper(tt$dataset), tt$ct, tt$N), 40), collapse = "; "))
}
# ---- descriptive, not planned: the length scale of the like-with-like excess in two-kind neurons (residualised
# labels, posterior >= 0.9), as same-kind share among the k-th nearest labelled own DCVs minus the share expected from the
# kind proportions alone; k = 1, 8, 32, 128, with the median distance to the k-th neighbour
say("")
say("== Q2b, descriptive (not planned): length scale of the like-with-like excess, two-kind neurons (res labels)")
SC <- list()
for (ds in c("fafb", "banc")) {
  f <- file.path(IN, sprintf("kind_placement_twokind_dcv_%s.csv.gz", ds)); if (!file.exists(f)) next
  d <- rd(f); d <- d[postA >= 0.9 | postA <= 0.1]
  for (nid in unique(d$id)) {
    g <- d[id == nid]; if (nrow(g) < 200) next
    A <- g$postA >= 0.9; X <- as.matrix(g[, .(x, y, z)])
    kk <- nabor::knn(X, X, k = min(129L, nrow(g)))
    e0 <- mean(A)^2 + (1 - mean(A))^2
    for (k in c(1L, 8L, 32L, 128L)) if (k < ncol(kk$nn.idx))
      SC[[length(SC) + 1L]] <- data.table(dataset = ds, id = nid, k = k, excess = mean(A[kk$nn.idx[, k + 1L]] == A) - e0,
                                          d_k_um = stats::median(kk$nn.dists[, k + 1L]) / 1000)
  }
}
SC <- rbindlist(SC)
# kind-A share per two-kind neuron by compartment and by band (labelled DCVs, posterior >= 0.9): where the kinds go
SH <- rbindlist(lapply(c("fafb", "banc"), function(ds) {
  f <- file.path(IN, sprintf("kind_placement_twokind_dcv_%s.csv.gz", ds)); if (!file.exists(f)) return(NULL)
  d <- rd(f)[postA >= 0.9 | postA <= 0.1][, A := postA >= 0.9]
  m <- function(x) if (length(x) >= 20) mean(x) else NA_real_
  d[, .(dataset = ds, n_lab = .N, shareA = mean(A), shareA_axon = m(A[comp == "axon"]), shareA_dend = m(A[comp == "dendrite"]),
        shareA_near = m(A[band <= 2L]), shareA_far = m(A[band == 3L]), shareA_az = m(A[band == 1L]),
        n_axon = sum(comp == "axon"), n_dend = sum(comp == "dendrite"), n_near = sum(band <= 2L), n_far = sum(band == 3L)), by = id]
}))
if (nrow(SH)) {
  SH <- merge(SH, q2[, .(dataset, id, cell_type, fafb_cell_type, side, group)], by = c("dataset", "id"), all.x = TRUE)
  fwrite(SH, file.path(OUT, "kind_placement_twokind_shares.csv"))
  for (ds in unique(SH$dataset)) { x <- SH[dataset == ds]
    say("  %s kind-A share, two-kind neurons (%d): axon - dendrite median %+.3f [%+.3f, %+.3f] (n %d), |diff| > 0.2 in %d; near (<= 1 um) - far median %+.3f [%+.3f, %+.3f] (n %d), |diff| > 0.2 in %d",
        toupper(ds), nrow(x), median(x$shareA_axon - x$shareA_dend, na.rm = TRUE), quantile(x$shareA_axon - x$shareA_dend, .25, na.rm = TRUE),
        quantile(x$shareA_axon - x$shareA_dend, .75, na.rm = TRUE), sum(is.finite(x$shareA_axon - x$shareA_dend)),
        sum(abs(x$shareA_axon - x$shareA_dend) > 0.2, na.rm = TRUE),
        median(x$shareA_near - x$shareA_far, na.rm = TRUE), quantile(x$shareA_near - x$shareA_far, .25, na.rm = TRUE),
        quantile(x$shareA_near - x$shareA_far, .75, na.rm = TRUE), sum(is.finite(x$shareA_near - x$shareA_far)),
        sum(abs(x$shareA_near - x$shareA_far) > 0.2, na.rm = TRUE)) }
}
if (nrow(SC)) {
  sm <- SC[, .(n = .N, excess = median(excess), q1 = quantile(excess, .25), q3 = quantile(excess, .75), d_um = median(d_k_um)), by = .(dataset, k)]
  for (i in seq_len(nrow(sm))) with(sm[i], say("  %s k-th neighbour %3d (median %.2f um): same-kind excess median %+.3f [%+.3f, %+.3f], %d neurons",
                                               toupper(dataset), k, d_um, excess, q1, q3, n))
  fwrite(SC, file.path(OUT, "kind_placement_twokind_scale.csv"))
}

# ---- the insulin-producing cells (m_NSC_DILP), the one type called two-kind in both connectomes
say("")
say("== Q2, IPCs (m_NSC_DILP): two-kind calls and placement of the two groups")
ipc <- q2[cell_type == "m_NSC_DILP" | fafb_cell_type == "m_NSC_DILP"]
for (ds in unique(ipc$dataset)) { x <- ipc[dataset == ds]
  say("  %s: %d IPCs assessed, two-kind (res) %d, (raw) %d; Ashman D (res) median %.2f; component means (z size, z darkness) A %+.2f/%+.2f, B %+.2f/%+.2f",
      toupper(ds), sum(is.finite(x$tk_res_D)), sum(x$tk_res_two %in% TRUE), sum(x$tk_raw_two %in% TRUE), median(x$tk_res_D, na.rm = TRUE),
      median(x$tk_res_mA_size, na.rm = TRUE), median(x$tk_res_mA_dark, na.rm = TRUE), median(x$tk_res_mB_size, na.rm = TRUE), median(x$tk_res_mB_dark, na.rm = TRUE))
  y <- x[tk_res_two %in% TRUE & is.finite(tk_res_coloc)]
  if (nrow(y)) say("     two-kind IPCs: kind-A share %.2f; same-kind neighbour share %.3f vs null %.3f; A share axon %.2f, dendrite %.2f (medians)",
      median(y$tk_res_shareA), median(y$tk_res_coloc), median(y$tk_res_coloc_null), median(y$tk_res_shareA_axon, na.rm = TRUE),
      median(y$tk_res_shareA_dendrite, na.rm = TRUE)) }
if (exists("SH") && nrow(SH)) { z <- SH[cell_type == "m_NSC_DILP" | fafb_cell_type == "m_NSC_DILP"]
  for (ds in unique(z$dataset)) say("     %s two-kind IPCs (%d): A share near (<= 1 um) %.2f vs far %.2f; axon %.2f vs dendrite %.2f (medians)", toupper(ds),
      nrow(z[dataset == ds]), median(z[dataset == ds]$shareA_near, na.rm = TRUE), median(z[dataset == ds]$shareA_far, na.rm = TRUE),
      median(z[dataset == ds]$shareA_axon, na.rm = TRUE), median(z[dataset == ds]$shareA_dend, na.rm = TRUE)) }
# kind sizes in nm for the IPCs, from the per-DCV two-kind tables (raw size of labelled DCVs)
for (ds in c("fafb", "banc")) { f <- file.path(IN, sprintf("kind_placement_twokind_dcv_%s.csv.gz", ds)); if (!file.exists(f)) next
  ii <- ipc[dataset == ds & tk_res_two %in% TRUE]$id; if (!length(ii)) next
  d <- rd(f)[id %in% ii & (postA >= 0.9 | postA <= 0.1)]
  k <- d[, .(diam_nm = exp(median(size)), dark = median(dark), n = .N), by = .(id, kind = fifelse(postA >= 0.9, "A", "B"))]
  say("     %s IPC kinds, median over neurons: A %.0f nm (darkness %.1f), B %.0f nm (darkness %.1f)", toupper(ds),
      median(k[kind == "A"]$diam_nm), median(k[kind == "A"]$dark), median(k[kind == "B"]$diam_nm), median(k[kind == "B"]$dark)) }

say("")
say("== Q2 CRITERION (planned): two kinds go to different places if T-coloc q < 0.05 in >= 10%% of two-kind neurons")
say("   (residualised labels) with d_env < 0.25 x d_own, and the type-level call reproduces L-R where >= 2 two-kind neurons per side.")
x <- tk[tk_res_two %in% TRUE & is.finite(tk_res_coloc)]
c1 <- mean(x$q_coloc_res < 0.05, na.rm = TRUE)
c2 <- median(pmax(abs(x$tk_res_denv_size) / abs(x$tk_res_down_size), abs(x$tk_res_denv_dark) / abs(x$tk_res_down_dark)), na.rm = TRUE)
say("  share with T-coloc q < 0.05: %.2f (>= 0.10: %s); median max(d_env/d_own) over size, darkness: %.3f (< 0.25: %s)", c1, c1 >= 0.10, c2, c2 < 0.25)
# two-kind call by type and side: share of assessed neurons called two-kind
TT <- q2[is.finite(tk_res_D)][, tkey := fifelse(dataset == "fafb", cell_type, fafb_cell_type)][!is.na(tkey) & tkey != ""][,
        .(n = .N, n_two = sum(tk_res_two %in% TRUE),
          n_L = sum(side == "left"), two_L = sum(side == "left" & tk_res_two %in% TRUE),
          n_R = sum(side == "right"), two_R = sum(side == "right" & tk_res_two %in% TRUE)), by = .(dataset, tkey)]
for (ds in unique(TT$dataset)) {
  t <- TT[dataset == ds & n_L >= 3 & n_R >= 3]
  r <- spear(t$two_L / t$n_L, t$two_R / t$n_R)
  both <- t[two_L >= 2 & two_R >= 2]
  say("  %s two-kind share by type, left vs right (types >= 3 assessed per side, %d): Spearman %+.3f (P %s); types with >= 2 two-kind neurons on BOTH sides: %s",
      toupper(ds), nrow(t), r[1], formatC(r[2], format = "g", digits = 2),
      if (nrow(both)) paste(sprintf("%s (L %d/%d, R %d/%d)", both$tkey, both$two_L, both$n_L, both$two_R, both$n_R), collapse = "; ") else "none")
}
if (all(c("fafb", "banc") %in% TT$dataset)) {
  j <- merge(TT[dataset == "fafb" & n >= 3], TT[dataset == "banc" & n >= 3], by = "tkey")
  r <- spear(j$n_two.x / j$n.x, j$n_two.y / j$n.y)
  say("  FAFB vs BANC two-kind share by type (%d shared types >= 3 assessed): Spearman %+.3f (P %s); two-kind in both: %s", nrow(j), r[1],
      formatC(r[2], format = "g", digits = 2), paste(j[n_two.x >= 1 & n_two.y >= 1, sprintf("%s (%d/%d, %d/%d)", tkey, n_two.x, n.x, n_two.y, n.y)], collapse = "; "))
}
fwrite(TT, file.path(OUT, "kind_placement_twokind_by_type.csv"))
# ---- amendment A2: matched-distance pairs, own nearest DCV vs nearest other-neuron DCV (R/process/kind_placement_measure.R pairs)
say("")
say("== Q2, amendment A2 (post hoc, declared): similarity to the nearest OWN vs nearest OTHER-neuron DCV at matched distance")
say("   (Pearson r of within-neuron z, per neuron and distance bin; median over neurons; paired own - other per neuron)")
PR <- rbindlist(lapply(c("fafb", "banc"), function(d) { f <- file.path(IN, sprintf("kind_placement_pairs_%s.csv.gz", d))
  if (!file.exists(f)) { warning("kind_placement: ", f, " ABSENT", call. = FALSE); return(NULL) }
  x <- rd(f); x[, dataset := d]; x }), fill = TRUE)
if (nrow(PR)) {
  PR <- PR[is.finite(r)]
  w <- dcast(PR, dataset + id + two_kind + var + bin_um ~ pair, value.var = "r")
  PS <- w[, .(n_own = sum(is.finite(own)), n_other = sum(is.finite(other)), r_own = median(own, na.rm = TRUE),
              r_other = median(other, na.rm = TRUE), n_paired = sum(is.finite(own - other)),
              d_med = median(own - other, na.rm = TRUE), share_own_gt = mean(own > other, na.rm = TRUE),
              p = if (sum(is.finite(own - other)) > 10) wilcox.test(own - other)$p.value else NA_real_),
          by = .(dataset, two_kind, var, bin_um)][order(dataset, -two_kind, var, bin_um)]
  for (i in seq_len(nrow(PS))) with(PS[i], say("  %s %-9s %-9s %-7s um: r own %.3f (%d) vs other %.3f (%d); paired own-other %+.3f, own > other in %.0f%% (P %s)",
    toupper(dataset), if (two_kind) "two-kind" else "random", var, bin_um, r_own, n_own, r_other, n_other, d_med, 100 * share_own_gt,
    formatC(p, format = "g", digits = 2)))
  fwrite(PS, file.path(OUT, "kind_placement_pairs_summary.csv"))
}

fwrite(q2, file.path(OUT, "kind_placement_q2_per_neuron.csv.gz"))
fwrite(S2, file.path(OUT, "kind_placement_q2_summary.csv"))
say("%s", skeleton_use_line(list(scope = "per_cable", n_neurons = length(KP_SKEL_IDS), types = character(0))))
writeLines(log_lines, file.path(OUT, "kind_placement_stats.txt"))
message("wrote ", OUT)
