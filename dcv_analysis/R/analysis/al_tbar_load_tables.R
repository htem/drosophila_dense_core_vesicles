#!/usr/bin/env Rscript
########################################################################
#### al_tbar_load_tables.R -- figure 3 row 4 (j, k) and the AL          ####
#### supplement: T-bar occupancy by class and the PN -> receptor-    ####
#### neuron fold, under OUR band-1 and Somhegyi's definitions        ####
########################################################################
# Run from the repo root:
#   /usr/local/bin/Rscript R/analysis/al_tbar_load_tables.R
# INPUTS (written on O2 by R/process/al_tbar_load_measure.R --stage measure / cluster)
#   data/cache/al_tbar_load/al_tbar_load_sites_{fafb,banc}.csv.gz     one row per AL T-bar site of every AL neuron (gitignored)
#   data/derived/al_tbar_load/o2/al_tbar_load_{neurons,cluster}_{fafb,banc}.csv
#   data/derived/al/al_dcv_neuron_density.csv (class; PN uniglomerular / multiglomerular), data/derived/al_pn_load/al_pn_load_pn.csv (PN type)
# DEFINITIONS (sites scored at their medoid presynaptic point; own NP-DCVs, triage NP-DCV call):
#   b1   OUR band 1: own NP-DCVs <= 200 nm (the active zone). "loaded" = b1 >= 1.
#   h    SOMHEGYI: each own NP-DCV assigned to its nearest own AL site (Euclidean; hers was path length) and counted there
#        when <= the class's mean presynaptic site size (receptor 616, PN 881, LN 720 nm). "loaded" = h >= 1.
#   r    her radius WITHOUT the one-site assignment (own NP-DCVs within 616 / 881 / 720 nm of the site): a sensitivity.
#   Neurons: >= 30 AL presynapse rows (MIN_SYN, as 3j). Occupancy per neuron = share of its AL T-bar sites loaded.
#   Fold (PN -> receptor neuron): site class RN = any receptor-neuron partner; PNLN = no RN partner, >= 1 PN or LN partner
#   (as R/analysis/al_pn_load_tables.R); ratio of means over sites pooled across PNs; 95% CI over 2,000 PN resamples, seed 42.
# OUTPUTS data/derived/al_tbar_load/
#   al_tbar_load_occupancy_neurons.csv   per AL neuron x dataset: class5, occupancy and mean count under b1 / h / r, DCV shares
#   al_tbar_load_occupancy_summary.csv   dataset x class5 x definition (x subset all / DM6): neurons, mean / median / IQR of
#                                     per-neuron occupancy, pooled site share; share of AL NP-DCVs at a site (Somhegyi's ~60%)
#   al_tbar_load_fold.csv                PN -> RN fold per dataset x stratum (all, PN side, identified-partner polyady) x readout
#   al_tbar_load_dm6_pn.csv              DM6 uniglomerular PNs: occupancy at RN vs other sites, per-PN label-shuffle P (10,000)
#   al_tbar_load_cluster.csv             Somhegyi's clustering test per PN (both datasets), with class and DM6 flag
#   al_tbar_load_cluster_summary.csv     share of PNs with P < 0.05 (path length; Euclidean), by dataset x uni/multi x DM6
suppressMessages(library(data.table))
OUT <- "data/derived/al_tbar_load"; IN <- "data/cache/al_tbar_load"; O2 <- file.path(OUT, "o2")
MIN_SYN <- 30L; B <- 2000L; H_R <- c(RN = 616, PN = 881, LN = 720)
DSS <- c("fafb", "banc")[file.exists(file.path(IN, sprintf("al_tbar_load_sites_%s.csv.gz", c("fafb", "banc"))))]
message("datasets: ", paste(DSS, collapse = ", "))
cl <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))
cl[, class5 := fcase(class %in% c("ORN", "HRN", "TRN"), "RN", class == "PN" & pn_sub %in% "uPN", "uPN",
                     class == "PN" & pn_sub %in% "mPN", "mPN", class == "LN", "LN", class == "CN", "CN", default = NA_character_)]
cl[, dataset := tolower(dataset)]
pnt <- fread("data/derived/al_pn_load/al_pn_load_pn.csv", colClasses = list(character = "pre"))[, .(dataset, id = pre, type)]

# ---- per neuron --------------------------------------------------------------------------------------------------------
sites <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_sites_%s.csv.gz", d)),
                                                 colClasses = list(character = c("pre", "tbar_id")))))
sites[, r := fcase(class == "RN", n_616, class == "PN", n_881, class == "LN", n_720, default = NA_integer_)]
neu <- rbindlist(lapply(DSS, function(d) fread(file.path(O2, sprintf("al_tbar_load_neurons_%s.csv", d)), colClasses = list(character = "id"))))
neu <- merge(neu, cl[, .(dataset, id, class5, glomerulus)], by = c("dataset", "id"), all.x = TRUE)
neu <- merge(neu, pnt, by = c("dataset", "id"), all.x = TRUE)
neu[class5 %in% "", class5 := NA_character_]
ns <- sites[, .(occ_r = mean(r >= 1), mean_r = mean(r)), by = .(dataset, id = pre)]
neu <- merge(neu, ns, by = c("dataset", "id"), all.x = TRUE)
neu[, included := rows_al >= MIN_SYN]
neu[, dm6 := (class5 == "RN" & cell_type == "ORN_DM6") | (class5 == "uPN" & cell_type == "DM6_adPN")]
message("neurons without a class5 (dropped from summaries): ", neu[is.na(class5), .N])
fwrite(neu, file.path(OUT, "al_tbar_load_occupancy_neurons.csv"))

# ---- occupancy summary ---------------------------------------------------------------------------------------------------
sites <- merge(sites, neu[, .(dataset, pre = id, class5, included, dm6)], by = c("dataset", "pre"))
osum <- function(nn, ss, sub) rbindlist(lapply(c("b1", "h", "r"), function(def) {
  oc <- paste0("occ_", def); sc <- if (def == "h") "h_count" else def
  a <- nn[included == TRUE & !is.na(get(oc)), .(n_neurons = .N, occ_mean = mean(get(oc)), occ_median = stats::median(get(oc)),
          occ_q25 = stats::quantile(get(oc), .25), occ_q75 = stats::quantile(get(oc), .75),
          share_dcv_at_site = if (def == "h") sum(n_np_assigned, na.rm = TRUE) / sum(n_np_al, na.rm = TRUE) else NA_real_),
          by = .(dataset, class5)]
  b <- ss[included == TRUE & !is.na(get(sc)), .(n_sites = .N, occ_pooled = mean(get(sc) >= 1), mean_count = mean(get(sc))),
          by = .(dataset, class5)]
  merge(a, b, by = c("dataset", "class5"))[, `:=`(definition = def, subset = sub)] }))
occ <- rbind(osum(neu[!is.na(class5)], sites[!is.na(class5)], "all"), osum(neu[dm6 == TRUE], sites[dm6 == TRUE], "DM6"))
setcolorder(occ, c("dataset", "subset", "definition", "class5"))
fwrite(occ, file.path(OUT, "al_tbar_load_occupancy_summary.csv"))
print(occ[subset == "all", .(dataset, definition, class5, n_neurons, occ_mean = round(occ_mean, 3), occ_median = round(occ_median, 3),
          occ_pooled = round(occ_pooled, 3), share_dcv_at_site = round(share_dcv_at_site, 3))])

# ---- PN -> RN fold --------------------------------------------------------------------------------------------------------
ps <- sites[class == "PN" & included == TRUE]
ps[, sc := fifelse(n_rn_rows > 0, "RN", fifelse(n_pn_rows + n_ln_rows > 0, "PNLN", "none"))]
ps <- ps[sc != "none"]
ps <- merge(ps, neu[, .(dataset, pre = id, side)], by = c("dataset", "pre"))
ps[, poly := fifelse(n_part_id >= 3, "3+", as.character(n_part_id))]
RD <- list(b1_mean = function(s) s$b1, b1_occ = function(s) as.numeric(s$b1 >= 1), h_mean = function(s) s$h_count,
           h_occ = function(s) as.numeric(s$h_count >= 1), r_mean = function(s) s$r, r_occ = function(s) as.numeric(s$r >= 1),
           n100_mean = function(s) s$n_100, n300_mean = function(s) s$n_300, n1000_band2_mean = function(s) s$n_1000 - s$n_200)
fold <- function(s, f) { v <- f(s); mean(v[s$sc == "RN"]) / mean(v[s$sc == "PNLN"]) }
boot <- function(s, f) {
  # per-PN sums, so a resample is a weighted sum (fast)
  a <- data.table(pre = s$pre, sc = s$sc, v = f(s))[, .(sr = sum(v[sc == "RN"]), nr = sum(sc == "RN"), so = sum(v[sc == "PNLN"]),
                                                       no = sum(sc == "PNLN")), by = pre]
  set.seed(42); bs <- replicate(B, { k <- sample(nrow(a), replace = TRUE); (sum(a$sr[k]) / sum(a$nr[k])) / (sum(a$so[k]) / sum(a$no[k])) })
  stats::quantile(bs, c(.025, .975), na.rm = TRUE, names = FALSE) }
strata <- list(all = function(s) list(all = s), pn_side = function(s) split(s, s$side), poly_id = function(s) split(s, s$poly))
fo <- rbindlist(lapply(DSS, function(d) rbindlist(lapply(names(strata), function(st) {
  parts <- strata[[st]](ps[dataset == d])
  rbindlist(lapply(names(parts), function(lv) { s <- parts[[lv]]
    rbindlist(lapply(names(RD), function(rd) { ci <- boot(s, RD[[rd]])
      data.table(dataset = d, stratum = st, level = lv, readout = rd, fold = fold(s, RD[[rd]]), lo95 = ci[1], hi95 = ci[2],
                 n_pn = uniqueN(s$pre), n_rn_sites = sum(s$sc == "RN"), n_pnln_sites = sum(s$sc == "PNLN")) })) })) }))))
fwrite(fo, file.path(OUT, "al_tbar_load_fold.csv"))
print(fo[readout %in% c("b1_mean", "h_mean", "h_occ", "r_mean") & stratum != "poly_id" | (stratum == "poly_id" & readout %in% c("b1_mean", "h_mean")),
         .(dataset, stratum, level, readout, fold = round(fold, 2), lo95 = round(lo95, 2), hi95 = round(hi95, 2), n_pn)])

# ---- DM6 uniglomerular PNs: Somhegyi's "PN sites with an ORN partner more often carry DCVs" -------------------------------
dm <- ps[dm6 == TRUE]
set.seed(20261109)
dmp <- dm[, { lab <- sc == "RN"; o <- function(v) mean(v[lab]) - mean(v[!lab])
  hv <- as.numeric(h_count >= 1); bv <- as.numeric(b1 >= 1)
  nh <- replicate(10000, { l <- sample(lab); mean(hv[l]) - mean(hv[!l]) })
  nb <- replicate(10000, { l <- sample(lab); mean(bv[l]) - mean(bv[!l]) })
  .(n_sites = .N, n_rn_sites = sum(lab), h_occ_rn = mean(hv[lab]), h_occ_oth = mean(hv[!lab]), h_mean_rn = mean(h_count[lab]),
    h_mean_oth = mean(h_count[!lab]), P_h = (1 + sum(nh >= o(hv))) / 10001,
    b1_occ_rn = mean(bv[lab]), b1_occ_oth = mean(bv[!lab]), b1_mean_rn = mean(b1[lab]), b1_mean_oth = mean(b1[!lab]),
    P_b1 = (1 + sum(nb >= o(bv))) / 10001) }, by = .(dataset, pre, side)]
fwrite(dmp, file.path(OUT, "al_tbar_load_dm6_pn.csv"))
print(dmp[, .(dataset, side, n_sites, n_rn_sites, h_occ_rn = round(h_occ_rn, 2), h_occ_oth = round(h_occ_oth, 2), P_h = signif(P_h, 2),
              b1_occ_rn = round(b1_occ_rn, 2), b1_occ_oth = round(b1_occ_oth, 2), P_b1 = signif(P_b1, 2))])

# ---- clustering ------------------------------------------------------------------------------------------------------------
cf <- file.path(O2, sprintf("al_tbar_load_cluster_%s.csv", DSS)); cf <- cf[file.exists(cf)]
if (length(cf)) {
  cu <- rbindlist(lapply(cf, fread, colClasses = list(character = "pre")))
  cu <- merge(cu, neu[, .(dataset, pre = id, class5, type)], by = c("dataset", "pre"), all.x = TRUE)
  cu[, dm6 := cell_type %in% "DM6_adPN"]
  fwrite(cu, file.path(OUT, "al_tbar_load_cluster.csv"))
  csum <- rbind(cu[, .(n_pn = .N, n_skel = sum(!is.na(swc) & nzchar(swc)), share_p05_path = mean(P_path < 0.05, na.rm = TRUE),
                       share_p05_euc = mean(P_euc < 0.05), median_z_path = stats::median(z_path, na.rm = TRUE)), by = .(dataset, class5)],
                cu[dm6 == TRUE, .(class5 = "DM6_adPN", n_pn = .N, n_skel = sum(!is.na(swc) & nzchar(swc)), share_p05_path = mean(P_path < 0.05, na.rm = TRUE),
                       share_p05_euc = mean(P_euc < 0.05), median_z_path = stats::median(z_path, na.rm = TRUE)), by = dataset])
  fwrite(csum, file.path(OUT, "al_tbar_load_cluster_summary.csv")); print(csum)
}
