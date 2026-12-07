#!/usr/bin/env Rscript
########################################################################
#### al_pn_load_glom_rn_enrich.R -- figure 3p: PN -> RN synapse NP-DCV  ####
#### enrichment, glomerulus by glomerulus (uniglomerular PNs)       ####
########################################################################
# Figure 3p: PN-RN synapse enrichment broken down by glomerulus.
#   /Library/Frameworks/R.framework/Resources/bin/Rscript R/analysis/al_pn_load_glom_rn_enrich.R
# SITES   uniglomerular-PN dendritic T-bar sites with >= 1 identified partner (figure 3k population restricted to uPNs: AL PNs
#         with >= 30 AL rows); RN T-bar = >= 1 receptor-neuron partner (ORN / HRN / TRN / AC neuron), other = the rest. A PN enters
#         with >= 1 RN and >= 5 other T-bars. Glomerulus = PN type stripped of its lineage suffix; types of one glomerulus pooled.
# BANDS   az    occupancy: >= 1 own NP-DCV within 0.2 um of the T-bar point (n_200 > 0)   [the 3o readout]
#         peri  NP-DCV count in the 0.2-1 um shell (n_1000 - n_200; occupancy of this band is ~89% and saturates)
#         sensitivities: load in the two bands (l250_az, l250_peri), occupancy of the 0.2-1 um shell.
# FOLD    pooled within-glomerulus O/E: sum over the glomerulus's PNs of y at RN T-bars / sum over PNs of n_RN x the PN's mean y at
#         its other T-bars (sides pooled for the panel; per side for left-right agreement). Copy qualifies with >= 10 RN T-bars.
# CI      two-level bootstrap (2,000): PNs of the glomerulus resampled, then each PN's RN and other T-bars resampled. "Enriched" /
#         "depleted" = CI above / below 1. Calibration: the same call on RN labels shuffled within PN (20 shuffles, 500 resamples).
# AGREEMENT  Spearman over glomeruli, FAFB vs BANC (sides pooled) and left vs right within each dataset; one-sided permutation P.
# SCENE   odour scene = modal cell_function_detailed of the glomerulus's FAFB receptor neurons (al_odour_scene()'s rule; the
#         S14 colour key); valence = hemibrainr::odour_scenes classes (food / pheromone / aversive / other, as al_pn_valence.R).
# OUTPUT  data/derived/al_glom_lr/glom_enrich/al_pn_load_glom_rn_enrich_{glom,rho,calib,scene}.csv
suppressMessages(library(data.table))
OUT <- "data/derived/al_glom_lr/glom_enrich"; IN <- "data/cache/al_tbar_load"; O2 <- "data/derived/al_tbar_load/o2_inputs"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_SYN <- 30L; MIN_REST <- 5L; MIN_RN <- 10L; B <- 2000L; NSH <- 20L; BSH <- 500L; DSS <- c("fafb", "banc"); set.seed(17)
cl <- fread("data/derived/al/al_dcv_neuron_density.csv", colClasses = list(character = "id"))[class == "PN", .(dataset = tolower(dataset), id, pn_sub)]
neu <- rbindlist(lapply(DSS, function(d) fread(file.path(O2, sprintf("al_tbar_load_load_neurons_%s.csv", d)), colClasses = list(character = "id"))))
neu <- merge(neu, cl, by = c("dataset", "id"), all.x = TRUE)
st <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_sites_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")),
  select = c("pre", "tbar_id", "dataset", "comp", "neuropil", "n_rows", "n_rn_rows", "n_pn_rows", "n_ln_rows", "n_cn_rows", "n_oth_rows", "n_200", "n_1000", "l250_az", "l250_peri"))))
st <- merge(st, neu[, .(dataset, pre = id, labelled, side, type, pn_sub, rows_al)], by = c("dataset", "pre"))
st[, comp := fifelse(labelled %in% TRUE & comp %in% c("axon", "dendrite", "pnl"), comp, fifelse(neuropil %in% "AL", "dendrite", "axon"))]
s <- st[pn_sub %in% "uPN" & rows_al >= MIN_SYN & comp == "dendrite" & (n_rn_rows + n_pn_rows + n_ln_rows + n_cn_rows + n_oth_rows) > 0]; rm(st)
pt <- rbindlist(lapply(DSS, function(d) fread(file.path(IN, sprintf("al_tbar_load_load_partners_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
pt <- pt[paste(dataset, tbar_id) %in% s[, paste(dataset, tbar_id)]]
pt[post_class == "RN" & !grepl("^(ORN|HRN|TRN|AC neuron)", post_type), post_class := fifelse(grepl("LN", post_type), "LN", "PN")]
s[, rn := paste(dataset, tbar_id) %in% pt[post_class == "RN", paste(dataset, tbar_id)]]
s[, glom := sub("\\+$", "", sub("_[^_]*PN[0-9]*$", "", type))]
s <- s[!grepl("PN", glom)]                                          # unparsed type names (e.g. M_lvPNm46) dropped
s[, `:=`(az = as.numeric(n_200 > 0), peri = as.numeric(n_1000 - n_200), peri_occ = as.numeric(n_1000 - n_200 > 0), l_az = l250_az, l_peri = l250_peri)]
YS <- c("az", "peri", "l_az", "l_peri", "peri_occ")
s[, `:=`(n_rn = sum(rn), n_oth = sum(!rn)), by = .(dataset, pre)]; s <- s[n_rn >= 1 & n_oth >= MIN_REST]
# per-PN sufficient pieces: RN values and other values per readout
fold <- function(x, y) { a <- x[, .(o = sum(get(y)[rn]), e = sum(rn) * mean(get(y)[!rn])), by = pre]; sum(a$o) / sum(a$e) }
boot2 <- function(x, y, B) { L <- split(x, by = "pre"); np <- length(L)
  R <- lapply(L, function(p) list(r = p[[y]][p$rn], o = p[[y]][!p$rn]))
  replicate(B, { k <- sample.int(np, np, TRUE); oo <- 0; ee <- 0
    for (i in k) { r <- R[[i]]$r; o <- R[[i]]$o; rr <- r[sample.int(length(r), length(r), TRUE)]; ob <- o[sample.int(length(o), length(o), TRUE)]
      oo <- oo + sum(rr); ee <- ee + length(rr) * mean(ob) }
    oo / ee }) }
CK <- file.path(OUT, "al_pn_load_glom_rn_enrich_ckpt.rds")   # bootstrap + calibration checkpoint (rerun-safe; delete to recompute)
if (file.exists(CK)) { ck <- readRDS(CK); gl <- ck$gl; cal <- ck$cal } else {
G <- list()
for (ds in DSS) for (y in YS) { x0 <- s[dataset == ds]
  gq <- x0[, .(n_rn = sum(rn)), by = glom][n_rn >= MIN_RN, glom]
  for (g in gq) { x <- x0[glom == g]; bt <- if (y %in% c("az", "peri")) boot2(x, y, B) else boot2(x, y, 500L)
    ci <- stats::quantile(bt, c(.025, .975), na.rm = TRUE, names = FALSE)
    G[[length(G) + 1]] <- data.table(dataset = ds, side = "both", glom = g, band = y, fold = fold(x, y), lo = ci[1], hi = ci[2],
      n_pn = uniqueN(x$pre), n_rn = sum(x$rn), n_other = sum(!x$rn)) }
  for (sd in c("left", "right")) { xs <- x0[side == sd]; gq2 <- xs[, .(n_rn = sum(rn)), by = glom][n_rn >= MIN_RN, glom]
    for (g in gq2) { x <- xs[glom == g]
      G[[length(G) + 1]] <- data.table(dataset = ds, side = sd, glom = g, band = y, fold = fold(x, y), lo = NA_real_, hi = NA_real_,
        n_pn = uniqueN(x$pre), n_rn = sum(x$rn), n_other = sum(!x$rn)) } } }
gl <- rbindlist(G); gl[, call := fifelse(lo > 1, "enriched", fifelse(hi < 1, "depleted", "ns"))]
# calibration: how many glomeruli the same call flags when RN labels are shuffled among each PN's T-bars
CAL <- list()
for (ds in DSS) for (y in c("az", "peri")) { x0 <- s[dataset == ds]; gq <- gl[dataset == ds & side == "both" & band == y, glom]
  for (k in seq_len(NSH)) { xs <- copy(x0)[glom %in% gq]; xs[, rn := sample(rn), by = pre]
    calls <- vapply(gq, function(g) { ci <- stats::quantile(boot2(xs[glom == g], y, BSH), c(.025, .975), na.rm = TRUE, names = FALSE)
      if (ci[1] > 1) "enriched" else if (ci[2] < 1) "depleted" else "ns" }, "")
    CAL[[length(CAL) + 1]] <- data.table(dataset = ds, band = y, shuffle = k, n_glom = length(gq), n_enriched = sum(calls == "enriched"), n_depleted = sum(calls == "depleted")) } }
cal <- rbindlist(CAL); saveRDS(list(gl = gl, cal = cal), CK) }
# Occupancy (az) is a count of occupied RN T-bars (often 0-5 per glomerulus); the PN/T-bar bootstrap collapses to [0, 0] when none
# is occupied. For az the reported CI is the UNION of the bootstrap interval and the exact Poisson interval of O (occupied RN
# T-bars) over E (expected from the same PNs' other T-bars), so a glomerulus with O = 0 is not called "depleted" unless E is
# large enough. Calibrated the same way on shuffled labels (az only; checkpointed separately).
pois_ci <- function(O, E) c(if (O > 0) stats::qgamma(0.025, O) / E else 0, stats::qgamma(0.975, O + 1) / E)
oe <- function(x, y) { a <- x[, .(o = sum(get(y)[rn]), e = sum(rn) * mean(get(y)[!rn])), by = pre]; c(sum(a$o), sum(a$e)) }
gl <- copy(gl); gl[, `:=`(O = NA_real_, E = NA_real_, lo_pois = NA_real_, hi_pois = NA_real_, lo_boot = NA_real_, hi_boot = NA_real_)]
for (i in which(gl$band == "az")) { r <- gl[i]; x <- s[dataset == r$dataset & glom == r$glom & (r$side == "both" | side == r$side)]
  v <- oe(x, "az"); pc <- pois_ci(v[1], v[2]); set(gl, i, c("O", "E", "lo_pois", "hi_pois", "lo_boot", "hi_boot"), list(v[1], v[2], pc[1], pc[2], r$lo, r$hi))
  if (r$side == "both") set(gl, i, c("lo", "hi"), list(min(r$lo, pc[1]), max(r$hi, pc[2]))) }
gl[, call := fifelse(lo > 1, "enriched", fifelse(hi < 1, "depleted", "ns"))]
CK2 <- file.path(OUT, "al_pn_load_glom_rn_enrich_ckpt_azunion.rds")
if (file.exists(CK2)) cal_az <- readRDS(CK2) else {
  CA <- list()
  for (ds in DSS) { x0 <- s[dataset == ds]; gq <- gl[dataset == ds & side == "both" & band == "az", glom]
    for (k in seq_len(NSH)) { xs <- copy(x0)[glom %in% gq]; xs[, rn := sample(rn), by = pre]
      calls <- vapply(gq, function(g) { xg <- xs[glom == g]; ci <- stats::quantile(boot2(xg, "az", BSH), c(.025, .975), na.rm = TRUE, names = FALSE)
        v <- oe(xg, "az"); pc <- pois_ci(v[1], v[2]); lo <- min(ci[1], pc[1]); hi <- max(ci[2], pc[2])
        if (lo > 1) "enriched" else if (hi < 1) "depleted" else "ns" }, "")
      CA[[length(CA) + 1]] <- data.table(dataset = ds, band = "az", shuffle = k, n_glom = length(gq), n_enriched = sum(calls == "enriched"), n_depleted = sum(calls == "depleted")) } }
  cal_az <- rbindlist(CA); saveRDS(cal_az, CK2) }
cal <- rbind(cal[band != "az"], cal_az)
# CALIBRE CONTROL for the 0.2-1 um band: RN T-bars sit on thinner cable (report section 10), so less cytoplasm lies within 1 um.
# peri_vol = shell count against the SWC cable volume within 1 um of each site (vol1, um^3; R/process/al_glom_lr_calibre.R on all 3k sites,
# O2 job b501306f; sites without calibre or > 1.5 um from the cable dropped). Fold and 500-resample CI as above (sides pooled only).
kv <- rbindlist(lapply(DSS, function(d) fread(file.path("data/derived/al_glom_lr/az_robust", sprintf("al_glom_lr_calibre_%s.csv.gz", d)), colClasses = list(character = c("pre", "tbar_id")))))
# T-bar ids are assigned per O2 run, so a calibre table from another run joins to the wrong sites: within a PN it covers,
# every site must have a row
orphan <- s[paste(dataset, pre) %in% kv[, paste(dataset, pre)] & !paste(dataset, tbar_id) %in% kv[, paste(dataset, tbar_id)], .N]
if (orphan > 0) stop("al_pn_load_glom_rn_enrich: ", orphan, " sites of PNs in al_glom_lr_calibre_<ds>.csv.gz have no row there -- the calibre table was not made ",
                     "from these site tables; re-run R/process/al_glom_lr_calibre.R on O2 on the current sites")
sv <- merge(s, kv[, .(dataset, tbar_id, vol1, d_node)], by = c("dataset", "tbar_id"))[is.finite(vol1) & vol1 > 0 & d_node <= 1500]
sv[, `:=`(n_rn = sum(rn), n_oth = sum(!rn)), by = .(dataset, pre)]; sv <- sv[n_rn >= 1 & n_oth >= MIN_REST]
# volume-expected: O = sum of shell counts at RN T-bars; E = their summed cable volume x the PN's count per um^3 at its other T-bars
foldv <- function(x) { a <- x[, .(o = sum(peri[rn]), e = sum(vol1[rn]) * sum(peri[!rn]) / sum(vol1[!rn])), by = pre]; sum(a$o) / sum(a$e) }
bootv <- function(x, B) { L <- split(x, by = "pre"); R <- lapply(L, function(p) list(rp = p$peri[p$rn], rv = p$vol1[p$rn], op = p$peri[!p$rn], ov = p$vol1[!p$rn])); np <- length(R)
  replicate(B, { k <- sample.int(np, np, TRUE); oo <- 0; ee <- 0
    for (i in k) { r <- R[[i]]; a <- sample.int(length(r$rp), length(r$rp), TRUE); b <- sample.int(length(r$op), length(r$op), TRUE)
      oo <- oo + sum(r$rp[a]); ee <- ee + sum(r$rv[a]) * sum(r$op[b]) / sum(r$ov[b]) }
    oo / ee }) }
GV <- list()
for (ds in DSS) { x0 <- sv[dataset == ds]; gq <- x0[, .(n_rn = sum(rn)), by = glom][n_rn >= MIN_RN, glom]
  for (g in gq) { x <- x0[glom == g]; ci <- stats::quantile(bootv(x, 500L), c(.025, .975), na.rm = TRUE, names = FALSE)
    GV[[length(GV) + 1]] <- data.table(dataset = ds, side = "both", glom = g, band = "peri_vol", fold = foldv(x), lo = ci[1], hi = ci[2], n_pn = uniqueN(x$pre), n_rn = sum(x$rn), n_other = sum(!x$rn)) } }
gl <- rbind(gl, rbindlist(GV)[, call := fifelse(lo > 1, "enriched", fifelse(hi < 1, "depleted", "ns"))], fill = TRUE)
message("calibre control: ", nrow(sv), " of ", nrow(s), " sites with cable volume")
# agreement
sp <- function(a, b) suppressWarnings(stats::cor(a, b, method = "spearman", use = "complete.obs"))
test <- function(a, b) { ok <- is.finite(a) & is.finite(b); a <- a[ok]; b <- b[ok]; o <- sp(a, b)
  nl <- replicate(10000, sp(a, sample(b))); ci <- stats::quantile(replicate(2000, { k <- sample(length(a), replace = TRUE); sp(a[k], b[k]) }), c(.025, .975), na.rm = TRUE, names = FALSE)
  data.table(rho = o, lo = ci[1], hi = ci[2], p_perm = (1 + sum(nl >= o)) / 10001, n = length(a)) }
RH <- rbindlist(lapply(YS, function(y) { b <- dcast(gl[side == "both" & band == y], glom ~ dataset, value.var = "fold")
  w <- dcast(gl[side != "both" & band == y], dataset + glom ~ side, value.var = "fold")
  rbind(cbind(band = y, comparison = "fb_pooled", test(log2(b$fafb), log2(b$banc))),
        cbind(band = y, comparison = "lr_fafb", test(log2(w[dataset == "fafb", left]), log2(w[dataset == "fafb", right]))),
        cbind(band = y, comparison = "lr_banc", test(log2(w[dataset == "banc", left]), log2(w[dataset == "banc", right])))) }))
# odour scene and valence
m <- arrow::read_feather("data/fafb/fafb_783_meta.feather", col_select = c("cell_class", "cell_type", "cell_function_detailed"))
m <- m[m$cell_class %in% c("olfactory_receptor_neuron", "hygrosensory_receptor_neuron", "thermosensory_receptor_neuron") & grepl("^[A-Z]RN_", m$cell_type) & !is.na(m$cell_function_detailed), ]
pg <- tapply(m$cell_function_detailed, sub("^[A-Z]RN_", "", m$cell_type), function(x) names(sort(table(x), decreasing = TRUE))[1])
FOOD <- c("fruity", "decaying_fruit", "yeasty", "alcoholic_fermentation")
CLASS_OF <- c(fruity = "food", decaying_fruit = "food", yeasty = "food", alcoholic_fermentation = "food", pheromones = "pheromone", dangerous = "aversive",
              plant_matter = "other", animal_matter = "other", thermo_hygro = "other", unknown = "other")
os <- as.data.table(as.data.frame(hemibrainr::odour_scenes))
lab <- os[, .(scenes = paste(sort(unique(odour_scene)), collapse = "/"), food_any = any(odour_scene %in% FOOD),
              valence = paste(sort(unique(valence)), collapse = "/"), cls = paste(sort(unique(CLASS_OF[odour_scene])), collapse = "/")), by = .(glom = sub("\\+$", "", glomerulus))]
gl[, scene := unname(pg[glom])]; gl <- merge(gl, lab, by = "glom", all.x = TRUE)
FALLBACK <- c(fruity = "fruity_volatile", decaying_fruit = "decaying_fruit_volatile", yeasty = "yeasty_volatile", alcoholic_fermentation = "alcoholic_fermentation_volatile",
              pheromones = "pheromone_volatile", dangerous = "aversive_volatile", plant_matter = "plant_matter_volatile", animal_matter = "animal_matter_volatile", thermo_hygro = "hygro")
gl[, scene_src := fifelse(is.na(scene), fifelse(is.na(scenes), "none", "hemibrainr"), "fafb_rn")]
gl[is.na(scene) & !is.na(scenes), scene := unname(FALLBACK[sub("/.*$", "", scenes)])]
# do the enriched glomeruli share a scene or valence? (per dataset and band; Wilcoxon of log2 fold, food vs not; Fisher, enriched x food)
SC <- rbindlist(lapply(DSS, function(ds) rbindlist(lapply(c("az", "peri"), function(y) { x <- gl[dataset == ds & side == "both" & band == y & !is.na(food_any)]
  ft <- stats::fisher.test(table(factor(x$call == "enriched", c(FALSE, TRUE)), factor(x$food_any, c(FALSE, TRUE))))
  wt <- suppressWarnings(stats::wilcox.test(log2(x$fold[x$food_any]), log2(x$fold[!x$food_any])))
  kw <- suppressWarnings(stats::kruskal.test(log2(fold) ~ factor(sub("/.*", "", cls)), data = x))
  data.table(dataset = ds, band = y, n_glom = nrow(x), n_food = sum(x$food_any), n_enriched = sum(x$call == "enriched"), n_enriched_food = sum(x$call == "enriched" & x$food_any),
             fisher_or = unname(ft$estimate), fisher_p = ft$p.value, median_fold_food = median(x$fold[x$food_any]), median_fold_other = median(x$fold[!x$food_any]),
             wilcox_p = wt$p.value, kruskal_class_p = kw$p.value) }))))
fwrite(gl, file.path(OUT, "al_pn_load_glom_rn_enrich_glom.csv")); fwrite(RH, file.path(OUT, "al_pn_load_glom_rn_enrich_rho.csv"))
fwrite(cal, file.path(OUT, "al_pn_load_glom_rn_enrich_calib.csv")); fwrite(SC, file.path(OUT, "al_pn_load_glom_rn_enrich_scene.csv"))
print(gl[side == "both" & band %in% c("az", "peri", "peri_vol"), .(n = .N, enriched = sum(call == "enriched"), depleted = sum(call == "depleted"), median_fold = median(fold), share_gt1 = mean(fold > 1)), by = .(dataset, band)])
print(gl[side == "both", .N, by = .(scene_src)])
print(cal[, .(enr = mean(n_enriched), dep = mean(n_depleted), enr_max = max(n_enriched), dep_max = max(n_depleted)), by = .(dataset, band)])
print(RH[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 2) else z)]); print(SC[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 2) else z)])
