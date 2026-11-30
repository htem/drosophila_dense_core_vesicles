#### Cross-validated efferent motor-vs-visceral/circulatory DCV cut (Figure 5a; review item A8) ####
# Figure 5a's cut is Youden's J on light-microscopy-known types (motor vs visceral/circulatory, VC),
# so its AUC / sensitivity / specificity are in-sample. This reuses the panel builder's own inputs
# and fit (sources R/figures/panels_efferent_identity_split.R for .eis_neurons(), .eis_types(),
# .eis_fit_cut(); nothing is drawn), then:
#   1. stratified 5-fold CV repeated 200 times: cut refitted on the 4 training folds, held-out
#      types scored with it; out-of-fold sens/spec pooled over the 5 folds of each repeat
#      (17 VC types give only 3-4 per fold, so per-fold rates are too coarse to average);
#      out-of-fold AUC = the rank AUC of the pooled held-out scores (the score has no fitted
#      parameter, so this equals the in-sample AUC -- reported to make that explicit) and the
#      mean per-fold AUC.
#   2. stratified bootstrap (2,000 resamples within each class): percentile 95% CI for the AUC;
#      for sens/spec, the cut fitted on the resample and scored on the OUT-OF-BAG types
#      (an out-of-sample interval), alongside the in-sample (resubstitution) interval.
# Out: data/derived/dcv_calls/efferent_cut_cross_validation_summary.csv, data/derived/dcv_calls/efferent_cut_cross_validation_repeats.csv,
#      data/derived/dcv_calls/efferent_cut_cut_boot.csv, data/derived/dcv_calls/efferent_cut_known_types.csv
# Run from repo root:  Rscript R/analysis/efferent_cut_cross_validation.R
suppressMessages({ source("R/startup/load_light.R"); library(dplyr) })
if (!exists("banc.dcv.all")) source("R/startup/load_meta.R")
source("R/figures/panels_efferent_identity_split.R")
set.seed(20261015)
n <- .eis_neurons(); ct <- .eis_types(n)
known <- ct[ct$evidence_class %in% c("lm_motor", "lm_vc"), ] |>
  transform(grp = ifelse(evidence_class == "lm_vc", "vc", "motor"))
known <- known[is.finite(known$dcv), ]
write.csv(known[, c("cell_type", "evidence_class", "banc_class", "n_neurons", "dcv")],
          "data/derived/dcv_calls/efferent_cut_known_types.csv", row.names = FALSE)
fit0 <- .eis_fit_cut(known)
nm <- sum(known$grp == "motor"); nv <- sum(known$grp == "vc")
cat(sprintf("in-sample: %d motor, %d VC; cut %.5g AUC %.3f sens %.2f spec %.2f\n",
            nm, nv, fit0$cut, fit0$auc, fit0$sens, fit0$spec))
# Mann-Whitney AUC: probability a VC score (v) exceeds a motor score (m).
rank_auc <- function(v, m) { r <- rank(c(v, m)); (sum(r[seq_along(v)]) - length(v) * (length(v) + 1) / 2) / (length(v) * length(m)) }

# ---- 1. repeated stratified 5-fold CV --------------------------------------------------
K <- 5L; R <- 200L
im <- which(known$grp == "motor"); iv <- which(known$grp == "vc")
reps <- vector("list", R)
for (r in seq_len(R)) {
  fm <- sample(rep_len(seq_len(K), length(im))); fv <- sample(rep_len(seq_len(K), length(iv)))
  fold <- integer(nrow(known)); fold[im] <- fm; fold[iv] <- fv
  call_vc <- logical(nrow(known)); fold_auc <- numeric(K); cuts <- numeric(K)
  for (k in seq_len(K)) {
    te <- fold == k
    f <- .eis_fit_cut(known[!te, ])
    cuts[k] <- f$cut
    call_vc[te] <- known$dcv[te] >= f$cut          # same direction as .eis_fit_cut: VC if >= cut
    fold_auc[k] <- rank_auc(known$dcv[te & known$grp == "vc"], known$dcv[te & known$grp == "motor"])
  }
  reps[[r]] <- data.frame(rep = r, sens = mean(call_vc[known$grp == "vc"]),
                          spec = mean(!call_vc[known$grp == "motor"]),
                          mean_fold_auc = mean(fold_auc), cut_min = min(cuts), cut_max = max(cuts),
                          cut_median = median(cuts))
}
rp <- do.call(rbind, reps)
write.csv(rp, "data/derived/dcv_calls/efferent_cut_cross_validation_repeats.csv", row.names = FALSE)

# ---- 2. stratified bootstrap -----------------------------------------------------------
B <- 2000L
bo <- vector("list", B)
for (b in seq_len(B)) {
  sm <- sample(im, replace = TRUE); sv <- sample(iv, replace = TRUE)
  kb <- known[c(sm, sv), ]
  f <- .eis_fit_cut(kb)
  oob_m <- setdiff(im, sm); oob_v <- setdiff(iv, sv)
  bo[[b]] <- data.frame(b = b, auc = f$auc, cut = f$cut, sens_in = f$sens, spec_in = f$spec,
                        sens_oob = if (length(oob_v)) mean(known$dcv[oob_v] >= f$cut) else NA_real_,
                        spec_oob = if (length(oob_m)) mean(known$dcv[oob_m] < f$cut) else NA_real_,
                        n_oob_vc = length(oob_v), n_oob_motor = length(oob_m))
}
bt <- do.call(rbind, bo)
write.csv(bt, "data/derived/dcv_calls/efferent_cut_cut_boot.csv", row.names = FALSE)
q <- function(x) unname(quantile(x, c(0.025, 0.975), na.rm = TRUE))
S <- rbind(
  data.frame(metric = "AUC", in_sample = fit0$auc,
             cv_mean = mean(rp$mean_fold_auc), cv_lo = q(rp$mean_fold_auc)[1], cv_hi = q(rp$mean_fold_auc)[2],
             boot_lo = q(bt$auc)[1], boot_hi = q(bt$auc)[2], boot_kind = "bootstrap AUC (percentile)"),
  data.frame(metric = "sensitivity (VC called VC)", in_sample = fit0$sens,
             cv_mean = mean(rp$sens), cv_lo = q(rp$sens)[1], cv_hi = q(rp$sens)[2],
             boot_lo = q(bt$sens_oob)[1], boot_hi = q(bt$sens_oob)[2], boot_kind = "out-of-bag, cut refitted per resample"),
  data.frame(metric = "specificity (motor left below)", in_sample = fit0$spec,
             cv_mean = mean(rp$spec), cv_lo = q(rp$spec)[1], cv_hi = q(rp$spec)[2],
             boot_lo = q(bt$spec_oob)[1], boot_hi = q(bt$spec_oob)[2], boot_kind = "out-of-bag, cut refitted per resample"),
  data.frame(metric = "cut", in_sample = fit0$cut,
             cv_mean = mean(rp$cut_median), cv_lo = min(rp$cut_min), cv_hi = max(rp$cut_max),
             boot_lo = q(bt$cut)[1], boot_hi = q(bt$cut)[2], boot_kind = "bootstrap cut (percentile); CV columns = range of fold cuts"))
S$boot_mean_oob_sens <- mean(bt$sens_oob, na.rm = TRUE); S$boot_mean_oob_spec <- mean(bt$spec_oob, na.rm = TRUE)
S$boot_in_sens_lo <- q(bt$sens_in)[1]; S$boot_in_sens_hi <- q(bt$sens_in)[2]
S$boot_in_spec_lo <- q(bt$spec_in)[1]; S$boot_in_spec_hi <- q(bt$spec_in)[2]
S$n_motor <- nm; S$n_vc <- nv; S$cv <- sprintf("stratified %d-fold x %d", K, R); S$n_boot <- B
write.csv(S, "data/derived/dcv_calls/efferent_cut_cross_validation_summary.csv", row.names = FALSE)
print(S, digits = 3)
