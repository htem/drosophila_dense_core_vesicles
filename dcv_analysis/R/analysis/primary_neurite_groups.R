########################################################################
#### primary_neurite_groups.R -- do cell types fall into discrete        ####
#### statistical groups of NP-DCV placement along the primary neurite? ####
########################################################################
#
# Which neurons and cell types show different trafficking phenomena down the primary neurite, and can they be
# separated into statistical groups? Static EM: these are placement phenotypes.
#
# 1. FEATURES per neuron, each referenced to the neuron's own null, so NP-DCV count drops out:
#      density   log10 NP-DCVs per um
#      clump_u   log g0 (pairs <= 0.5 um over the uniform expectation)
#      clump_cal log g0_cal (same over the calibre-weighted null mean)
#      packet    share in packets - the same rule's share on uniform placements
#      cv2_z     (CV2 - null median) / null SD, local-trend packets vs hard-core uniform (NA with < 3 packets)
#      period    log(periodicity_score_pptrend): max P (f >= 1/12) over the 95th pct of the packet + trend null
#      grad_z    z of the ML exponential slope vs uniform (trend-free) draws (< 0 = soma-heavy)
#      cal_rho   Spearman of NP-DCV counts vs SWC radius in 1-um bins (null 0)
#      beaded    log radius periodogram at f* over its local spectral baseline (R/analysis/neurite_trunk_radius_mod.R)
# 2. RELIABILITY: one-way ICC (between-type variance / total) over types with >= 3 neurons; features with ICC < ICC_CUT
#    (0.2) are dropped.
# 3. TYPE PROFILES: per type median of the kept features (cv2_z NA -> 0 = null when a type has no neuron with >= 3
#    packets), standardised across types. Gaussian mixtures (mclust, all covariance models) for k = 1..8, k by BIC;
#    silhouette of the best k; Hartigan dip test per feature and on PC1. k = 1 -> a continuum: PCA, extreme types named.
# 4. STABILITY: (a) 200 bootstraps of neurons within types -> profiles -> the best model refitted at the same k and
#    covariance -> ARI with the full-data assignment (k = 1: Spearman of PC1 scores); (b) FAFB left vs right: profiles
#    from each side (types with >= 2 neurons per side); the model fitted on the full data assigns each side, ARI between
#    sides, and per-feature Spearman L vs R; (c) BANC (when a BANC pn waves table is given): the FAFB model assigns BANC
#    types matched by name, agreement = ARI with the FAFB assignment.
# 5. DESCRIPTIONS (rule labels, descriptive only): per neuron placement (speckled = p_clump >= 0.05; packets = clumped
#    and packet excess >= 0.2; else continuous), spacing (regular = p_cv2 < 0.05; irregular; NA < 3 packets),
#    periodicity (beaded = p_periodic_pptrend < 0.05 with radius_pct >= 0.9 and coherence > 0; periodic; none),
#    gradient (soma-heavy / distal-heavy = p_grad < 0.05 and |log2 fold| >= 1; flat). Per type: the modal value per axis
#    if >= 60% of neurons share it (else "mixed"); the periodicity label comes from the type binomial instead (periodic
#    when BH q < 0.05 and >= half the neurons, "periodic minority" when q < 0.05 below half); reproduced L-R when the modal value is the same on each side (>= 1
#    neuron a side); type-level CV2 sign test (share of neurons with CV2 < null median vs 0.5, binomial, BH across types).
#
#   Rscript R/analysis/primary_neurite_groups.R <ds> <dir> [<banc_waves_csv>]
#     dir: trunk_waves_pn_<ds>.csv, trunk_radius_mod_pn_<ds>.csv (data/derived/neurite_trunk)
# Writes pn_groups_<ds>.csv, pn_groups_model_<ds>.rds, pn_groups_stability_<ds>.csv, pn_phenotype_by_type_<ds>.csv,
# pn_groups_neuron_features_<ds>.csv.gz, pn_groups_stats_<ds>.txt.

args <- commandArgs(TRUE)
ds <- args[1]; DIR <- args[2]; BANC <- if (length(args) > 2) args[3] else ""
ICC_CUT <- 0.2; KMAX <- 8; NBOOT <- as.integer(Sys.getenv("F3R_GROUPS_NBOOT", "200")); MIN_TYPE <- 3
suppressPackageStartupMessages({ library(data.table); library(mclust); library(cluster); library(diptest) })
set.seed(20261110)
W <- fread(file.path(DIR, sprintf("trunk_waves_pn_%s.csv", ds)), colClasses = c(id = "character"))
RM <- fread(file.path(DIR, sprintf("trunk_radius_mod_pn_%s.csv", ds)), colClasses = c(id = "character"))
W <- merge(W, RM[, .(id, rho_count_radius, radius_ratio, radius_pct, coherence)], by = "id", all.x = TRUE)
W[, q_clump := stats::p.adjust(p_clump, "BH")]
feat_of <- function(D) D[, .(id, cell_type, side,
  density = log10(density), clump_u = log(g0), clump_cal = log(g0_cal),
  packet = share_in_packets - share_in_packets_null,
  cv2_z = ifelse(is.finite(cv2_null_sd) & cv2_null_sd > 0, (cv2 - cv2_null_median) / cv2_null_sd, NA_real_),
  period = log(periodicity_score_pptrend), grad_z = z_grad, cal_rho = rho_count_radius, beaded = log(radius_ratio))]
FE <- c("density", "clump_u", "clump_cal", "packet", "cv2_z", "period", "grad_z", "cal_rho", "beaded")
F <- feat_of(W)
for (f in FE) F[!is.finite(get(f)), (f) := NA_real_]
fwrite(F, file.path(DIR, sprintf("pn_groups_neuron_features_%s.csv.gz", ds)))
stab <- list(); put <- function(metric, value, note = "") stab[[length(stab) + 1]] <<- data.table(metric = metric, value = value, note = note)

# ---- 2. ICC
types3 <- F[!is.na(cell_type) & cell_type != "", .N, by = cell_type][N >= MIN_TYPE]$cell_type
icc <- function(v, g) {
  ok <- is.finite(v); v <- v[ok]; g <- factor(g[ok]); k <- nlevels(g); n <- length(v)
  if (k < 3) return(NA_real_)
  ni <- tabulate(g); mi <- tapply(v, g, mean); m <- mean(v)
  msb <- sum(ni * (mi - m)^2) / (k - 1); msw <- sum((v - mi[g])^2) / (n - k)
  n0 <- (n - sum(ni^2) / n) / (k - 1)
  (msb - msw) / (msb + (n0 - 1) * msw)
}
F3 <- F[cell_type %in% types3]
ICC <- sapply(FE, function(f) icc(F3[[f]], F3$cell_type))
for (f in FE) put(paste0("icc_", f), ICC[[f]], sprintf("one-way ICC over %d types with >= %d neurons (%d neurons with the feature)",
                                                      length(types3), MIN_TYPE, sum(is.finite(F3[[f]]))))
KEEP <- names(ICC)[is.finite(ICC) & ICC >= ICC_CUT]
put("features_kept", length(KEEP), paste(KEEP, collapse = ", "))

# ---- 3. type profiles and mixtures
prof <- function(D) {
  P <- D[cell_type %in% types3, c(list(n = .N), lapply(.SD, function(v) as.numeric(stats::median(v, na.rm = TRUE)))),
         by = cell_type, .SDcols = KEEP]
  if ("cv2_z" %in% KEEP) P[!is.finite(cv2_z), cv2_z := 0]
  for (f in KEEP) P[!is.finite(get(f)), (f) := 0]
  P
}
P <- prof(F)
mu <- sapply(P[, ..KEEP], mean); sdv <- sapply(P[, ..KEEP], stats::sd)
Z <- scale(as.matrix(P[, ..KEEP]), center = mu, scale = sdv)
fit <- mclust::Mclust(Z, G = 1:KMAX, verbose = FALSE)
bic <- fit$BIC
for (g in seq_len(KMAX)) put(sprintf("bic_best_k%d", g), max(bic[g, ], na.rm = TRUE), "max BIC over covariance models (mclust: larger is better)")
K <- fit$G; put("k_best", K, sprintf("model %s; BIC %.1f", fit$modelName, fit$bic))
put("bic_gain_best_vs_k1", fit$bic - max(bic[1, ], na.rm = TRUE), "BIC(best) - BIC(k = 1)")
pc <- stats::prcomp(Z)
# A principal component's sign is arbitrary. PC1 is oriented so that clumping loads negatively and PC2 so that NP-DCV
# density loads positively: the orientation the exemplar rule and the continuum panel read.
PC_ANCHOR <- list(c("clump_u", -1), c("density", 1))
for (j in 1:2) { a_ <- PC_ANCHOR[[j]][1]; s_ <- as.numeric(PC_ANCHOR[[j]][2])
  if (!a_ %in% KEEP) { warning("primary_neurite_groups: ", a_, " is not a kept feature, so PC", j, " keeps prcomp's arbitrary sign", call. = FALSE, immediate. = TRUE); next }
  if (sign(pc$rotation[a_, j]) == -s_) { pc$rotation[, j] <- -pc$rotation[, j]; pc$x[, j] <- -pc$x[, j]
    message("PC", j, " sign flipped (", a_, " loading made ", if (s_ > 0) "positive" else "negative", ")") } }
put("pc1_var_share", summary(pc)$importance[2, 1]); put("pc2_var_share", summary(pc)$importance[2, 2])
for (f in KEEP) put(paste0("dip_p_", f), diptest::dip.test(Z[, f])$p.value, "Hartigan dip test across type profiles (small = multimodal)")
put("dip_p_pc1", diptest::dip.test(pc$x[, 1])$p.value)
cls <- fit$classification
if (K > 1) put("silhouette_mean", mean(cluster::silhouette(cls, stats::dist(Z))[, 3]), "Euclidean on standardised profiles")

# ---- 4. stability
boot_stat <- numeric(0)
for (b in seq_len(NBOOT)) {
  Fb <- F3[, .SD[sample.int(.N, .N, replace = TRUE)], by = cell_type]
  Pb <- prof(Fb)[match(P$cell_type, cell_type)]
  Zb <- scale(as.matrix(Pb[, ..KEEP]), center = mu, scale = sdv)
  if (K > 1) {
    fb <- tryCatch(mclust::Mclust(Zb, G = K, modelNames = fit$modelName, verbose = FALSE), error = function(e) NULL)
    boot_stat <- c(boot_stat, if (is.null(fb)) NA_real_ else mclust::adjustedRandIndex(fb$classification, cls))
  } else boot_stat <- c(boot_stat, stats::cor(stats::predict(pc, Zb)[, 1], pc$x[, 1], method = "spearman"))
}
put(if (K > 1) "boot_ari_median" else "boot_pc1_rho_median", stats::median(boot_stat, na.rm = TRUE),
    sprintf("%d bootstraps of neurons within types; IQR %.3f-%.3f", NBOOT, stats::quantile(boot_stat, .25, na.rm = TRUE),
            stats::quantile(boot_stat, .75, na.rm = TRUE)))
side_prof <- function(sd) {
  D <- F3[side == sd]; ok <- D[, .N, by = cell_type][N >= 2]$cell_type
  Pq <- D[cell_type %in% ok, lapply(.SD, function(v) as.numeric(stats::median(v, na.rm = TRUE))), by = cell_type, .SDcols = KEEP]
  for (f in KEEP) Pq[!is.finite(get(f)), (f) := 0]
  Pq
}
PL <- side_prof("left"); PR <- side_prof("right"); both <- intersect(PL$cell_type, PR$cell_type)
PL <- PL[match(both, cell_type)]; PR <- PR[match(both, cell_type)]
ZL <- scale(as.matrix(PL[, ..KEEP]), center = mu, scale = sdv); ZR <- scale(as.matrix(PR[, ..KEEP]), center = mu, scale = sdv)
for (f in KEEP) put(paste0("lr_rho_", f), stats::cor(PL[[f]], PR[[f]], method = "spearman"), sprintf("type medians L vs R, %d types", length(both)))
if (K > 1) {
  aL <- stats::predict(fit, ZL)$classification; aR <- stats::predict(fit, ZR)$classification
  put("lr_ari", mclust::adjustedRandIndex(aL, aR), sprintf("full-data model assigns L and R profiles, %d types", length(both)))
  put("lr_same_group", mean(aL == aR))
} else put("lr_pc1_rho", stats::cor(stats::predict(pc, ZL)[, 1], stats::predict(pc, ZR)[, 1], method = "spearman"),
           sprintf("%d types", length(both)))
if (nzchar(BANC) && file.exists(BANC)) {
  WB <- fread(BANC, colClasses = c(id = "character"))
  rb <- sub("trunk_waves_pn_", "trunk_radius_mod_pn_", BANC)
  if (file.exists(rb)) WB <- merge(WB, fread(rb, colClasses = c(id = "character"))[, .(id, rho_count_radius, radius_ratio)], by = "id", all.x = TRUE)
  else { warning("primary_neurite_groups: no BANC radius_mod table -- cal_rho / beaded NA for BANC", call. = FALSE)
         WB[, `:=`(rho_count_radius = NA_real_, radius_ratio = NA_real_)] }
  if (!"fafb_cell_type" %in% names(WB)) {          # rule 19: BANC joins FAFB on fafb_cell_type, never BANC cell_type
    AB <- as.data.table(arrow::read_feather("data/banc/banc_888_annotations_cache.feather", col_select = c("root_id", "fafb_cell_type")))
    AB[, id := as.character(root_id)]
    WB <- merge(WB, unique(AB[, .(id, fafb_cell_type)], by = "id"), by = "id", all.x = TRUE)
  }
  WB <- WB[!is.na(fafb_cell_type) & fafb_cell_type != ""]
  WB[, cell_type := fafb_cell_type]
  FB <- feat_of(WB)
  PB <- FB[cell_type %in% P$cell_type, c(list(n = .N), lapply(.SD, function(v) as.numeric(stats::median(v, na.rm = TRUE)))),
           by = cell_type, .SDcols = KEEP]
  PB <- PB[n >= 2]; for (f in KEEP) PB[!is.finite(get(f)), (f) := 0]
  ZB <- scale(as.matrix(PB[, ..KEEP]), center = mu, scale = sdv); idx <- match(PB$cell_type, P$cell_type)
  for (f in KEEP) put(paste0("fafb_banc_rho_", f), stats::cor(P[[f]][idx], PB[[f]], method = "spearman"), sprintf("%d matched types", nrow(PB)))
  if (K > 1) put("fafb_banc_ari", mclust::adjustedRandIndex(cls[idx], stats::predict(fit, ZB)$classification), sprintf("%d matched types", nrow(PB)))
  else put("fafb_banc_pc1_rho", stats::cor(pc$x[idx, 1], stats::predict(pc, ZB)[, 1], method = "spearman"))
} else put("fafb_banc", NA_real_, "BANC primary-neurite tables not given: replication pending (BANC track)")

# ---- 5. descriptions per neuron and type
W[, placement := fifelse(p_clump >= 0.05, "speckled", fifelse(share_in_packets - share_in_packets_null >= 0.2, "packets", "continuous"))]
W[, spacing := fifelse(is.na(p_cv2), NA_character_, fifelse(p_cv2 < 0.05, "regular", "irregular"))]
W[, periodicity := fifelse(p_periodic_pptrend < 0.05 & radius_pct >= 0.9 & coherence > 0, "beaded periodic",
                    fifelse(p_periodic_pptrend < 0.05, "periodic", "none"), na = "none")]
W[, gradient := fifelse(p_grad < 0.05 & grad_log2_fold <= -1, "soma-heavy", fifelse(p_grad < 0.05 & grad_log2_fold >= 1, "distal-heavy", "flat"))]
modal <- function(v) { v <- v[!is.na(v)]; if (!length(v)) return(list(NA_character_, NA_real_)); t <- sort(table(v), decreasing = TRUE)
  list(names(t)[1], as.numeric(t[1]) / length(v)) }
axes <- c("placement", "spacing", "periodicity", "gradient")
CAT <- W[!is.na(cell_type) & cell_type != "", {
  o <- list(n = .N, n_left = sum(side == "left", na.rm = TRUE), n_right = sum(side == "right", na.rm = TRUE),
            density = stats::median(density), g0 = stats::median(g0), g0_cal = stats::median(g0_cal),
            share_in_packets = stats::median(share_in_packets), packet_n = stats::median(packet_n_median, na.rm = TRUE),
            lpk_spacing_um = stats::median(lpk_spacing_median_um, na.rm = TRUE), cv2 = stats::median(cv2, na.rm = TRUE),
            cv2_null = stats::median(cv2_null_median, na.rm = TRUE), n_cv2 = sum(is.finite(cv2)),
            k_cv2_below = sum(cv2 < cv2_null_median, na.rm = TRUE),
            wavelength_pptrend_um = stats::median(wavelength_pptrend_um, na.rm = TRUE), A = stats::median(A),
            n_periodic_pptrend = sum(p_periodic_pptrend < 0.05, na.rm = TRUE), n_beaded = sum(periodicity == "beaded periodic"),
            grad_log2_fold = stats::median(grad_log2_fold),
            rho_count_radius = stats::median(rho_count_radius, na.rm = TRUE), radius_ratio = stats::median(radius_ratio, na.rm = TRUE))
  for (a in axes) {
    mv <- modal(get(a)); o[[a]] <- if (!is.na(mv[[2]]) && mv[[2]] >= 0.6) mv[[1]] else "mixed"; o[[paste0(a, "_share")]] <- mv[[2]]
    l <- modal(get(a)[side == "left"])[[1]]; r <- modal(get(a)[side == "right"])[[1]]
    o[[paste0(a, "_lr")]] <- !is.na(l) && !is.na(r) && l == mv[[1]] && r == mv[[1]]
  }
  o }, by = .(cell_type, super_class)]
CAT[, p_cv2_sign := ifelse(n_cv2 > 0, stats::pbinom(k_cv2_below - 1, n_cv2, 0.5, lower.tail = FALSE), NA_real_)]
CAT[n >= MIN_TYPE & n_cv2 >= 3, q_cv2_sign := stats::p.adjust(p_cv2_sign, "BH")]
CAT[, `:=`(p_periodic_binom = stats::pbinom(n_periodic_pptrend - 1, n, 0.05, lower.tail = FALSE))]
CAT[n >= MIN_TYPE, q_periodic_binom := stats::p.adjust(p_periodic_binom, "BH")]
CAT[, label := paste(placement,
  fifelse(!is.na(q_cv2_sign) & q_cv2_sign < 0.05, "regular spacing", ""),
  fifelse(!is.na(q_periodic_binom) & q_periodic_binom < 0.05,
          paste0(fifelse(n_periodic_pptrend / n >= 0.5, "periodic", "periodic minority"), " (", n_periodic_pptrend, "/", n,
                 fifelse(n_beaded > 0, paste0(", ", n_beaded, " beaded"), ""), ")"), ""),
  fifelse(gradient %in% c("soma-heavy", "distal-heavy"), gradient, ""), sep = "; ")]
CAT[, label := gsub("(; )+", "; ", gsub("^(; )+|(; )+$", "", label))]
CAT[, reproduced_lr := placement_lr & gradient_lr]
CAT[, small_type := n < MIN_TYPE]
# exemplar neuron per type: nearest the type medians of the standardised neuron features
Fz <- copy(F); for (f in KEEP) Fz[, (f) := (get(f) - stats::median(get(f), na.rm = TRUE)) / stats::mad(get(f), na.rm = TRUE)]
ex <- Fz[!is.na(cell_type), { M <- as.matrix(.SD); M[!is.finite(M)] <- 0; med <- apply(M, 2, stats::median)
  list(exemplar_id = id[order(rowSums(sweep(M, 2, med)^2), id)][1]) }, by = cell_type, .SDcols = KEEP]
CAT <- merge(CAT, ex, by = "cell_type", all.x = TRUE)
CAT <- merge(CAT, data.table(cell_type = P$cell_type, group = cls, posterior = apply(fit$z, 1, max)), by = "cell_type", all.x = TRUE)
fwrite(CAT[order(small_type, label, -n)], file.path(DIR, sprintf("pn_phenotype_by_type_%s.csv", ds)))

# ---- outputs
G <- cbind(P[, .(cell_type, n)], group = cls, posterior = apply(fit$z, 1, max), as.data.table(Z)[, lapply(.SD, round, 3)])
setnames(G, KEEP, paste0("z_", KEEP), skip_absent = TRUE)
G <- merge(G, P[, c("cell_type", KEEP), with = FALSE], by = "cell_type")
G <- merge(G, CAT[, .(cell_type, super_class, label, reproduced_lr, exemplar_id)], by = "cell_type", all.x = TRUE)
G <- cbind(G, data.table(pc1 = pc$x[match(G$cell_type, P$cell_type), 1], pc2 = pc$x[match(G$cell_type, P$cell_type), 2]))
fwrite(G[order(group, -posterior)], file.path(DIR, sprintf("pn_groups_%s.csv", ds)))
if (K > 1) for (g in sort(unique(cls))) {
  m_ <- colMeans(Z[cls == g, , drop = FALSE])
  put(sprintf("group%d_n_types", g), sum(cls == g), paste(sprintf("%s %+.2f", KEEP, m_), collapse = "; "))
}
for (j in 1:2) put(sprintf("pc%d_loadings", j), NA_real_, paste(sprintf("%s %+.2f", KEEP, pc$rotation[, j]), collapse = "; "))
for (j in 1:2) { o <- order(pc$x[, j]); put(sprintf("pc%d_low_types", j), NA_real_, paste(P$cell_type[head(o, 8)], collapse = ", "))
  put(sprintf("pc%d_high_types", j), NA_real_, paste(P$cell_type[tail(o, 8)], collapse = ", ")) }
S <- rbindlist(stab); fwrite(S, file.path(DIR, sprintf("pn_groups_stability_%s.csv", ds)))
saveRDS(list(fit = fit, features = KEEP, center = mu, scale = sdv, icc = ICC, pca = pc, icc_cut = ICC_CUT,
             note = "Mclust on standardised type-median profiles; predict(fit, scale(newprofile, center, scale))"),
        file.path(DIR, sprintf("pn_groups_model_%s.rds", ds)))
st <- c(sprintf("pn groups %s, %s", ds, format(Sys.time(), "%Y-%m-%d %H:%M")),
        sprintf("neurons %d, types with >= %d neurons %d", nrow(F), MIN_TYPE, length(types3)),
        sprintf("population medians: density %.3f / um, g0 %.2f, g0_cal %.2f, share in packets %.2f, CV2 %.2f (null %.2f), grad log2 fold %.2f",
                stats::median(W$density), stats::median(W$g0), stats::median(W$g0_cal), stats::median(W$share_in_packets),
                stats::median(W$cv2, na.rm = TRUE), stats::median(W$cv2_null_median, na.rm = TRUE), stats::median(W$grad_log2_fold)),
        sprintf("shares: speckled %.3f, packets %.3f, continuous %.3f; regular (p_cv2 < 0.05, >= 3 packets) %.3f; pptrend periodic %.3f; soma-heavy %.3f, distal-heavy %.3f",
                mean(W$placement == "speckled"), mean(W$placement == "packets"), mean(W$placement == "continuous"),
                mean(W$spacing == "regular", na.rm = TRUE), mean(W$p_periodic_pptrend < 0.05, na.rm = TRUE),
                mean(W$gradient == "soma-heavy"), mean(W$gradient == "distal-heavy")),
        sprintf("k_best %d (%s)", K, fit$modelName))
writeLines(st, file.path(DIR, sprintf("pn_groups_stats_%s.txt", ds)))
message(paste(st, collapse = "\n")); print(S)
