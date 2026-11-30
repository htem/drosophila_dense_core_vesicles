#!/usr/bin/env Rscript
########################################################################
#### al_tbar_load_load_tables.R -- figure 3 v3 row 4 (j, k), S14 and    ####
#### the 3d exemplar choice, on the CONTINUOUS synapse load          ####
########################################################################
# Track al_tbar_load v3. Laptop, repo root:
#   /usr/local/bin/Rscript R/analysis/al_tbar_load_load_tables.R
# INPUTS (O2, R/process/al_tbar_load_load_measure.R; jobs f182802a FAFB, d21211a4 BANC):
#   data/cache/al_tbar_load/al_tbar_load_load_{sites,partners}_{fafb,banc}.csv.gz (gitignored), data/derived/al_tbar_load/o2_inputs/
#   al_tbar_load_load_neurons_{fafb,banc}.csv; classes data/derived/al/al_dcv_neuron_density.csv (uniglomerular / multiglomerular).
# DEFINITIONS (binding, ASB 2026-11-09)
#   load_s     sum_j exp(-d_sj / 250 nm) over the PN's own NP-DCVs at T-bar site s (medoid point, k = 256).
#   compartment  split-SWC label of the site (axon / dendrite / pnl); where the PN has no labelled split SWC, the NEUROPIL
#              stands in (AL = dendrite, any other neuropil = axon; comp_src = "neuropil"). Sites without either: dropped.
#   connection PN x compartment x partner cell type; a polyadic site counts once for EACH partner type it contacts;
#              connection load = mean load_s over its sites; >= 5 sites (MIN_CONN).
#   type pair  X -> Y load = median over X's neurons of their connection loads to Y (per dataset; per side for L-R).
#   RN contrast (Somhegyi's claim, panels j, k): within the DENDRITE, sites with >= 1 receptor-neuron partner (RN) vs sites
#              with identified partners and no RN partner (OTHER). Per PN: mean load at RN vs OTHER sites (PNs >= 30 AL
#              rows and >= 5 dendritic RN sites); P = one-sided label shuffle among the PN's dendritic contrast sites
#              (2,000). Pooled fold = ratio of means over sites pooled across PNs (>= 30 AL rows); 95% CI over 2,000 PN
#              resamples, seed 42. Variants: whole neuron (all compartments; mixes the axon-dendrite difference in),
#              comparator PN/LN partners only, lambda 500 / 1000, count <= 1 um, band-1 count, polyady split.
#   band split load_250 = l250_az (DCVs <= 0.2 um) + l250_peri (0.2-1 um) + l250_far (> 1 um, within the 256): the fold of
#              each part, and each part's share of the RN - OTHER difference in mean load, pooled with CIs over PNs.
#   partner preference  per PN x compartment with >= 2 partner types of >= 5 sites: F = site-weighted variance of the
#              connection loads across types / that expected when the PN's site loads are permuted among its own sites
#              in the compartment (site x type membership kept; 1,000 permutations); P one-sided, BH over PN x comp.
#   reproducibility  type-pair loads RELATIVE to the PN's compartment mean (log2), left vs right copies of X, then FAFB vs
#              BANC (Spearman over X x comp x Y with values in both copies).
#   axon-dendrite  every within-PN contrast Y vs Z (both >= 5 sites, whole neuron) with |log2 fold| >= 1 is classed
#              "within compartment" when Y and Z are both contacted (>= 5 sites) from one compartment and that contrast has
#              the same sign and |log2| >= 0.5; "compartment" when >= 80% of Y's sites and of Z's sites lie in different
#              compartments and the compartment mean loads differ in the same direction; else "unresolved".
# OUTPUTS data/derived/al_tbar_load/rn_load/
#   al_tbar_load_rn_pn.csv               per PN: RN vs OTHER dendritic load, ratio, P; whole-neuron variant; class, DM6, type
#   al_tbar_load_rn_fold.csv             pooled RN fold per dataset x stratum (all, PN side, polyady) x readout x scope
#   al_tbar_load_rn_band_split.csv       pooled band folds and shares of the RN - OTHER difference (CI over PNs)
#   al_tbar_load_rn_connections.csv      PN x comp x partner type connections (>= 5 sites; also scope "whole")
#   al_tbar_load_rn_typepair.csv         X x comp x Y loads per dataset (and per side), absolute and relative
#   al_tbar_load_rn_preference.csv       per PN x comp partner-preference test
#   al_tbar_load_rn_repro.csv            Spearman of relative type-pair loads, L-R and FAFB-BANC
#   al_tbar_load_rn_axdend.csv           contrast classification counts (+ the RN vs OTHER contrast per scope)
#   al_tbar_load_rn_exemplar.csv         the 3d candidates and the choice
suppressMessages(library(data.table))
OUT <- "data/derived/al_tbar_load/rn_load"; IN <- "data/cache/al_tbar_load"; O2 <- "data/derived/al_tbar_load/o2_inputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_SYN <- 30L; MIN_RN <- 5L; MIN_CONN <- 5L; B <- 2000L; NPERM_PN <- 2000L; NPERM_PREF <- 1000L
DSS <- c("fafb", "banc")[file.exists(file.path(IN, sprintf("al_tbar_load_load_sites_%s.csv.gz", c("fafb", "banc"))))]
message("datasets: ", paste(DSS, collapse = ", "))
cl <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))[class == "PN", .(dataset = tolower(dataset), id, pn_sub)]
neu <- rbindlist(lapply(DSS, function(d) fread(file.path(O2, sprintf("al_tbar_load_load_neurons_%s.csv", d)), colClasses = list(character = "id"))))
neu <- merge(neu, cl, by = c("dataset", "id"), all.x = TRUE)
neu[, class5 := fifelse(pn_sub %in% c("uPN", "mPN"), pn_sub, NA_character_)]
neu[, included := rows_al >= MIN_SYN]; neu[, dm6 := cell_type %in% "DM6_adPN"]
st <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_sites_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
pt <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_partners_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
st <- merge(st, neu[, .(dataset, pre = id, labelled, included, side, type, class5, dm6)], by = c("dataset", "pre"))
st[, comp_src := fifelse(labelled %in% TRUE & comp %in% c("axon", "dendrite", "pnl"), "swc", "neuropil")]
st[comp_src == "neuropil", comp := fifelse(neuropil %in% "AL", "dendrite", fifelse(is.na(neuropil), NA_character_, "axon"))]
st <- st[!is.na(comp)]
st[, n_id := n_rn_rows + n_pn_rows + n_ln_rows + n_cn_rows + n_oth_rows]
st[, sc := fifelse(n_rn_rows > 0, "RN", fifelse(n_id > 0, "OTHER", "none"))]
st[, sc_pnln := fifelse(n_rn_rows > 0, "RN", fifelse(n_pn_rows + n_ln_rows > 0, "OTHER", "none"))]
st[, poly := fifelse(n_part_id >= 3, "3+", as.character(n_part_id))]
message("sites by dataset x comp x comp_src:\n", paste(capture.output(print(st[, .N, by = .(dataset, comp, comp_src)][order(dataset, comp)])), collapse = "\n"))
message("AL sites by compartment (swc-labelled PNs): ", paste(capture.output(print(st[neuropil %in% "AL" & comp_src == "swc", .N, by = .(dataset, comp)])), collapse = "\n"))

# ---- per PN: RN vs OTHER within the dendrite (j) ----------------------------------------------------------------------
dd <- st[included == TRUE & comp == "dendrite" & sc != "none"]
set.seed(20261109)
# The per-PN P is the share of label shuffles whose RN - OTHER difference in mean load is >= the observed one. Its null is
# uniform whatever the load distribution. The raw ratio is NOT a fair per-PN readout: load is heavily right-skewed, and the
# mean of a few RN sites usually falls below the population mean, so a PN's ratio sits below 1 under the null too.
# ratio_null_med (the median ratio over the same shuffles) is kept so the panel can show where the null puts each PN.
pp <- dd[, { lab <- sc == "RN"; v <- load_250; o <- mean(v[lab]) - mean(v[!lab])
  ok <- sum(lab) >= MIN_RN && sum(!lab) >= MIN_RN
  if (ok) { nl <- vapply(seq_len(NPERM_PN), function(b) { l <- sample(lab); c(mean(v[l]) - mean(v[!l]), mean(v[l]) / mean(v[!l])) }, c(0, 0))
    P <- (1 + sum(nl[1, ] >= o)) / (1 + NPERM_PN); Pl <- (1 + sum(nl[1, ] <= o)) / (1 + NPERM_PN); rnm <- stats::median(nl[2, ]) } else {
    P <- NA_real_; Pl <- NA_real_; rnm <- NA_real_ }
  .(n_rn = sum(lab), n_oth = sum(!lab), load_rn = mean(v[lab]), load_oth = mean(v[!lab]), P = P, P_low = Pl, ratio_null_med = rnm,
    az_rn = mean(l250_az[lab]), az_oth = mean(l250_az[!lab]), peri_rn = mean(l250_peri[lab]), peri_oth = mean(l250_peri[!lab])) },
  by = .(dataset, pre, side, type, class5, dm6)]
pp[, ratio := load_rn / load_oth]; pp[, testable := n_rn >= MIN_RN & n_oth >= MIN_RN]
wh <- st[included == TRUE & sc != "none", .(load_rn_whole = mean(load_250[sc == "RN"]), load_oth_whole = mean(load_250[sc == "OTHER"])), by = .(dataset, pre)]
pp <- merge(pp, wh, by = c("dataset", "pre"), all.x = TRUE); pp[, ratio_whole := load_rn_whole / load_oth_whole]
fwrite(pp, file.path(OUT, "al_tbar_load_rn_pn.csv"))
ppt <- pp[testable == TRUE]
psum <- ppt[, .(n_pn = .N, median_ratio = stats::median(ratio), median_null_ratio = stats::median(ratio_null_med), share_gt1 = mean(ratio > 1),
                share_above_null_med = mean(ratio > ratio_null_med), p_binom_null = stats::binom.test(sum(ratio > ratio_null_med), .N)$p.value,
                n_p05 = sum(P < 0.05), expected_p05 = 0.05 * .N, p_excess_p05 = stats::binom.test(sum(P < 0.05), .N, 0.05, "greater")$p.value,
                n_p05_low = sum(P_low < 0.05), p_excess_p05_low = stats::binom.test(sum(P_low < 0.05), .N, 0.05, "greater")$p.value,
                stouffer_z = sum(stats::qnorm(1 - pmin(P, 1 - 0.5 / (1 + NPERM_PN)))) / sqrt(.N), dm6_P = paste(signif(P[dm6], 2), collapse = " "),
                p_signrank = suppressWarnings(stats::wilcox.test(log2(pmax(ratio, 1e-3)), mu = 0)$p.value),
                p_binom = stats::binom.test(sum(ratio > 1), .N)$p.value, share_p05 = mean(P < 0.05),
                n_dm6 = sum(dm6), dm6_ratios = paste(sprintf("%.2f", ratio[dm6]), collapse = " ")), by = dataset]
psum2 <- ppt[, .(n_pn = .N, median_ratio = stats::median(ratio), share_gt1 = mean(ratio > 1)), by = .(dataset, class5)]
fwrite(rbind(psum, psum2, fill = TRUE), file.path(OUT, "al_tbar_load_rn_pn_summary.csv"))
print(psum); print(psum2)

# ---- pooled folds with PN bootstrap (k, S14) ------------------------------------------------------------------------------
pf <- function(s, v, scol = "sc") {
  a <- data.table(pre = s$pre, sc = s[[scol]], v = v)[sc != "none", .(sr = sum(v[sc == "RN"]), nr = sum(sc == "RN"), so = sum(v[sc == "OTHER"]),
                                                                      no = sum(sc == "OTHER")), by = pre]
  f <- (sum(a$sr) / sum(a$nr)) / (sum(a$so) / sum(a$no))
  set.seed(42); bs <- replicate(B, { k <- sample(nrow(a), replace = TRUE); (sum(a$sr[k]) / sum(a$nr[k])) / (sum(a$so[k]) / sum(a$no[k])) })
  q <- stats::quantile(bs, c(.025, .975), na.rm = TRUE, names = FALSE)
  data.table(fold = f, lo95 = q[1], hi95 = q[2], n_pn = nrow(a), n_rn = sum(a$nr), n_oth = sum(a$no)) }
RD <- list(load_250 = "load_250", load_500 = "load_500", load_1000 = "load_1000", count_1um = "n_1000", count_b1 = "n_200")
SC <- list(dendrite = function(s) s[comp == "dendrite"], whole = function(s) s)
ST <- list(all = function(s) list(all = s), pn_side = function(s) split(s, s$side), poly_id = function(s) split(s, s$poly))
fo <- rbindlist(lapply(DSS, function(d) rbindlist(lapply(names(SC), function(sc_) { s0 <- SC[[sc_]](st[dataset == d & included == TRUE])
  rbindlist(lapply(names(ST), function(stt) { parts <- ST[[stt]](s0)
    rbindlist(lapply(names(parts), function(lv) { s <- parts[[lv]]
      rbind(rbindlist(lapply(names(RD), function(rd) cbind(data.table(dataset = d, scope = sc_, comparator = "identified non-RN", stratum = stt,
                                                                       level = lv, readout = rd), pf(s, s[[RD[[rd]]]])))),
            if (stt == "all") cbind(data.table(dataset = d, scope = sc_, comparator = "PN/LN only", stratum = stt, level = lv, readout = "load_250"),
                                    pf(s, s$load_250, "sc_pnln"))) })) })) }))))
fwrite(fo, file.path(OUT, "al_tbar_load_rn_fold.csv"))
print(fo[readout == "load_250" & stratum != "poly_id", .(dataset, scope, comparator, stratum, level, fold = round(fold, 2), lo95 = round(lo95, 2), hi95 = round(hi95, 2), n_pn)])

# ---- band split of the RN excess in load_250 -------------------------------------------------------------------------------
bsplit <- function(s) {
  a <- s[sc != "none", .(nr = sum(sc == "RN"), no = sum(sc == "OTHER"),
                         t_r = sum(load_250[sc == "RN"]), t_o = sum(load_250[sc == "OTHER"]), a_r = sum(l250_az[sc == "RN"]), a_o = sum(l250_az[sc == "OTHER"]),
                         p_r = sum(l250_peri[sc == "RN"]), p_o = sum(l250_peri[sc == "OTHER"]), f_r = sum(l250_far[sc == "RN"]), f_o = sum(l250_far[sc == "OTHER"])), by = pre]
  one <- function(k) { g <- function(x) sum(x[k]); nr <- g(a$nr); no <- g(a$no)
    m <- c(tot_r = g(a$t_r) / nr, tot_o = g(a$t_o) / no, az_r = g(a$a_r) / nr, az_o = g(a$a_o) / no, peri_r = g(a$p_r) / nr, peri_o = g(a$p_o) / no,
           far_r = g(a$f_r) / nr, far_o = g(a$f_o) / no)
    dt <- m["tot_r"] - m["tot_o"]
    c(fold_total = m[["tot_r"]] / m[["tot_o"]], fold_az = m[["az_r"]] / m[["az_o"]], fold_peri = m[["peri_r"]] / m[["peri_o"]], fold_far = m[["far_r"]] / m[["far_o"]],
      share_az = (m[["az_r"]] - m[["az_o"]]) / dt, share_peri = (m[["peri_r"]] - m[["peri_o"]]) / dt, share_far = (m[["far_r"]] - m[["far_o"]]) / dt,
      az_of_load_rn = m[["az_r"]] / m[["tot_r"]], az_of_load_oth = m[["az_o"]] / m[["tot_o"]], diff_total = dt[[1]],
      diff_az = m[["az_r"]] - m[["az_o"]], diff_peri = m[["peri_r"]] - m[["peri_o"]], diff_far = m[["far_r"]] - m[["far_o"]]) }
  e <- one(seq_len(nrow(a))); set.seed(42); bs <- t(replicate(B, one(sample(nrow(a), replace = TRUE))))
  data.table(quantity = names(e), value = unname(e), lo95 = apply(bs, 2, stats::quantile, .025, na.rm = TRUE),
             hi95 = apply(bs, 2, stats::quantile, .975, na.rm = TRUE), n_pn = nrow(a)) }
bsp <- rbindlist(lapply(DSS, function(d) rbindlist(lapply(c("all", "left", "right"), function(sd) {
  s <- st[dataset == d & included == TRUE & comp == "dendrite"]; if (sd != "all") s <- s[side == sd]
  cbind(data.table(dataset = d, side = sd), bsplit(s)) }))))
# per PN: share of each PN's RN - OTHER difference carried by the active-zone part (PNs with a positive difference)
ppt[, d_tot := load_rn - load_oth]; ppt[, d_az := az_rn - az_oth]; ppt[, d_peri := peri_rn - peri_oth]
pbs <- ppt[d_tot > 0, .(quantity = c("per_pn_median_share_az", "per_pn_median_share_peri", "per_pn_n_positive"),
                        value = c(stats::median(d_az / d_tot), stats::median(d_peri / d_tot), .N)), by = dataset]
bsp <- rbind(bsp, pbs[, .(dataset, side = "all", quantity, value, lo95 = NA_real_, hi95 = NA_real_, n_pn = NA_integer_)])
fwrite(bsp, file.path(OUT, "al_tbar_load_rn_band_split.csv"))
print(bsp[side == "all", .(dataset, quantity, value = round(value, 3), lo95 = round(lo95, 3), hi95 = round(hi95, 3))])

# ---- connections, type pairs, preference, reproducibility, axon-dendrite ------------------------------------------------------
sp <- merge(pt[, .(dataset, pre, tbar_id, post_type, post_class)], st[included == TRUE, .(dataset, pre, tbar_id, comp, load_250)],
            by = c("dataset", "pre", "tbar_id"))
sp <- unique(sp, by = c("dataset", "tbar_id", "post_type"))
cn <- rbind(sp[, .(n_sites = .N, load = mean(load_250), post_class = post_class[1]), by = .(dataset, pre, comp, post_type)][, scope := "compartment"],
            sp[, .(n_sites = .N, load = mean(load_250), post_class = post_class[1]), by = .(dataset, pre, post_type)][, `:=`(comp = "whole", scope = "whole")])
cmean <- rbind(st[included == TRUE, .(cmean = mean(load_250)), by = .(dataset, pre, comp)],
               st[included == TRUE, .(cmean = mean(load_250), comp = "whole"), by = .(dataset, pre)])
cn <- merge(cn, cmean, by = c("dataset", "pre", "comp"))
cn <- cn[n_sites >= MIN_CONN]; cn[, rel := log2((load + 1e-3) / (cmean + 1e-3))]
cn <- merge(cn, neu[, .(dataset, pre = id, type, side, class5)], by = c("dataset", "pre"))
fwrite(cn, file.path(OUT, "al_tbar_load_rn_connections.csv"))
tp <- rbind(cn[, .(side = "both", n_neurons = .N, load_med = stats::median(load), rel_med = stats::median(rel)), by = .(dataset, X = type, comp, Y = post_type, post_class)],
            cn[, .(n_neurons = .N, load_med = stats::median(load), rel_med = stats::median(rel)), by = .(dataset, side, X = type, comp, Y = post_type, post_class)])
fwrite(tp, file.path(OUT, "al_tbar_load_rn_typepair.csv"))
# partner preference per PN x compartment
set.seed(20261109)
spc <- sp[comp %in% c("axon", "dendrite")]
# vectorised: one membership matrix A (types x sites) per PN x compartment; the permuted site loads are the columns of V,
# so the per-type sums of every permutation are A %*% V at once
pref <- spc[, { tt <- .SD[, .N, by = post_type][N >= MIN_CONN, post_type]
  if (length(tt) < 2) list(n_types = length(tt), F = NA_real_, P = NA_real_) else {
    s <- .SD[post_type %in% tt]; site <- unique(s[, .(tbar_id, load_250)])
    A <- matrix(0, length(tt), nrow(site)); A[cbind(match(s$post_type, tt), match(s$tbar_id, site$tbar_id))] <- 1
    n <- rowSums(A); N <- sum(n)
    V <- cbind(site$load_250, vapply(seq_len(NPERM_PREF), function(b) sample(site$load_250), numeric(nrow(site))))
    M <- (A %*% V) / n; gm <- colSums(n * M) / N
    stat <- colSums(n * (M - rep(gm, each = length(tt)))^2) / N
    list(n_types = length(tt), F = stat[1] / mean(stat[-1]), P = (1 + sum(stat[-1] >= stat[1])) / (1 + NPERM_PREF)) } },
  by = .(dataset, pre, comp)]
pref <- pref[!is.na(P)]; pref[, q := stats::p.adjust(P, "BH"), by = dataset]
pref <- merge(pref, neu[, .(dataset, pre = id, type, side, class5)], by = c("dataset", "pre"))
fwrite(pref, file.path(OUT, "al_tbar_load_rn_preference.csv"))
print(pref[, .(n = .N, share_p05 = mean(P < 0.05), share_q05 = mean(q < 0.05), median_F = stats::median(F)), by = .(dataset, comp)])
# reproducibility of relative type-pair loads
rr <- function(a, b, by = c("X", "comp", "Y")) { m <- merge(a, b, by = by); if (nrow(m) < 5) return(data.table(n = nrow(m), rho = NA_real_, p = NA_real_))
  ct <- suppressWarnings(stats::cor.test(m$rel_med.x, m$rel_med.y, method = "spearman")); data.table(n = nrow(m), rho = unname(ct$estimate), p = ct$p.value) }
rep <- rbind(
  rbindlist(lapply(DSS, function(d) rbindlist(lapply(c("dendrite", "axon", "whole"), function(cc) cbind(data.table(comparison = paste0(d, " left vs right"), comp = cc),
    rr(tp[dataset == d & side == "left" & comp == cc], tp[dataset == d & side == "right" & comp == cc])))))),
  if (length(DSS) == 2) rbindlist(lapply(c("dendrite", "axon", "whole"), function(cc) cbind(data.table(comparison = "FAFB vs BANC", comp = cc),
    rr(tp[dataset == "fafb" & side == "both" & comp == cc], tp[dataset == "banc" & side == "both" & comp == cc])))))
fwrite(rep, file.path(OUT, "al_tbar_load_rn_repro.csv")); print(rep)
# axon-dendrite classification of within-PN contrasts
cw <- cn[scope == "whole"]; cc_ <- cn[scope == "compartment" & comp %in% c("axon", "dendrite")]
cshare <- sp[comp %in% c("axon", "dendrite"), .(n = .N), by = .(dataset, pre, post_type, comp)][, sh := n / sum(n), by = .(dataset, pre, post_type)]
cls <- cw[, { if (.N < 2) NULL else { pr <- t(utils::combn(.N, 2)); data.table(Y = post_type[pr[, 1]], Z = post_type[pr[, 2]], lw = rel[pr[, 1]] - rel[pr[, 2]]) } },
          by = .(dataset, pre)][abs(lw) >= 1]
ccm <- cmean[comp %in% c("axon", "dendrite")]
# vectorised joins: (1) the same pair inside one compartment, (2) each partner's majority compartment and the PN's
# compartment means
wc <- merge(cls, cc_[, .(dataset, pre, comp, Y = post_type, relY = rel)], by = c("dataset", "pre", "Y"), allow.cartesian = TRUE)
wc <- merge(wc, cc_[, .(dataset, pre, comp, Z = post_type, relZ = rel)], by = c("dataset", "pre", "Z", "comp"))
wc <- unique(wc[sign(relY - relZ) == sign(lw) & abs(relY - relZ) >= 0.5, .(dataset, pre, Y, Z)])
maj <- cshare[sh >= 0.8, .(dataset, pre, post_type, mcomp = comp)]
cm2 <- dcast(ccm, dataset + pre ~ comp, value.var = "cmean")
cls <- merge(cls, maj[, .(dataset, pre, Y = post_type, cY = mcomp)], by = c("dataset", "pre", "Y"), all.x = TRUE)
cls <- merge(cls, maj[, .(dataset, pre, Z = post_type, cZ = mcomp)], by = c("dataset", "pre", "Z"), all.x = TRUE)
cls <- merge(cls, cm2, by = c("dataset", "pre"), all.x = TRUE)
cls[, mY := fifelse(cY == "axon", axon, dendrite)]; cls[, mZ := fifelse(cZ == "axon", axon, dendrite)]
cls[, kind := "unresolved"]
cls[!is.na(cY) & !is.na(cZ) & cY != cZ & !is.na(mY) & !is.na(mZ) & sign(mY - mZ) == sign(lw), kind := "compartment"]
cls[wc, on = .(dataset, pre, Y, Z), kind := "within compartment"]
ax <- cls[, .N, by = .(dataset, kind)][, share := N / sum(N), by = dataset]
# the RN vs OTHER contrast itself: whole-neuron vs within-dendrite pooled folds
rnc <- fo[readout == "load_250" & stratum == "all" & comparator == "identified non-RN", .(dataset, kind = paste0("RN vs OTHER pooled fold, ", scope), N = NA_integer_, share = fold)]
fwrite(rbind(ax, rnc), file.path(OUT, "al_tbar_load_rn_axdend.csv")); print(rbind(ax, rnc))

# ---- 3d exemplar ----------------------------------------------------------------------------------------------------------
# Rule (stated in the report): the soma DCV-rich PN types (data/derived/presynapse/presyn_pools_cohort.csv) make <= 1 RN T-bar site per neuron
# in FAFB, below the connection minimum; so among FAFB uniglomerular PNs in the top quartile of AL-PN NP-DCV density (whole
# cell, final call) with >= 20 dendritic RN T-bar sites, take the one whose RN / OTHER dendritic load ratio is nearest the
# median ratio of that set.
if ("fafb" %in% DSS) {
  dn <- fread("data/derived/al_tbar_load/al_tbar_load_density_neurons.csv", colClasses = list(character = "id"))[dataset == "FAFB", .(pre = id, density)]
  ex <- merge(pp[dataset == "fafb"], dn, by = "pre")
  q75 <- stats::quantile(dn[pre %in% neu[dataset == "fafb" & included == TRUE, id], density], .75)
  ex <- ex[class5 == "uPN" & density >= q75 & n_rn >= 20]
  ex[, d_med := abs(log2(ratio) - stats::median(log2(ratio)))]; setorder(ex, d_med); ex[, chosen := seq_len(.N) == 1]
  ex[, density_q75 := q75]
  fwrite(ex, file.path(OUT, "al_tbar_load_rn_exemplar.csv"))
  print(ex[, .(pre, type, side, density = round(density, 2), n_rn, n_oth, load_rn = round(load_rn, 3), load_oth = round(load_oth, 3), ratio = round(ratio, 2), P, chosen)])
}
