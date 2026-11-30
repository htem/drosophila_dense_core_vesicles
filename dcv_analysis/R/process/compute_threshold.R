#!/usr/bin/env Rscript
# Single source of truth for the DCV-rich ("peptidergic") threshold.
# -----------------------------------------------------------------------------
# CELL-TYPE-LEVEL calibration (ASB, 2026-07): the threshold is a property of cell
# types, not neurons. For each dataset we take the MEDIAN soma DCV density per
# cell type and find the ROC/Youden threshold that best separates the cell types
# that are KNOWN peptidergic at HIGH CONFIDENCE (protein/immuno-level evidence in
# drosophila_neuropeptides) from the rest. Because the positive set is a shared
# panel of cell types and cell types are largely common to FAFB and BANC, the two
# thresholds are calibrated on the same biology and become comparable -- even
# though the absolute soma-DCV scales differ ~4x between datasets (so a single
# shared threshold is still not meaningful; we keep one per dataset).
#
# This replaces the previous per-NEURON ROC, which sat at very different
# percentiles in each dataset (FAFB 80th vs BANC 90th) and inflated the FAFB
# DCV-rich cell-type fraction to ~53%. The cell-type version puts both at ~13-15%.
#
# METRIC (ASB 2026-11-28): soma NP-DCV density (soma DCV density x triage NP share), not all-DCV density.
# The all-DCV fit of the same rule is kept in the RDS as `all_dcv` with stay/leave/join tables, for the Methods comparison.
#
# Run from repo root: Rscript R/process/compute_threshold.R
# Output: data/thresholds/peptidergic_threshold.rds (consumed by the figure builds).
suppressMessages({ source("R/startup/load_light.R"); library(dplyr); library(pROC) })

# High-confidence peptidergic = protein/immuno-level evidence, KCs excluded.
.HIGH_CONF_EVIDENCE <- "protein_expression"

# CALIBRATE ON THE BRAIN, APPLY CNS-WIDE (ASB, 2026-08-04)
# -----------------------------------------------------------------------------
# FAFB is a brain volume, so its threshold is necessarily brain-calibrated. BANC covers
# brain and nerve cord, so left alone its ROC trains on both -- and the two thresholds
# are then not analogous, which is the comparison the paper makes. `calibrate_on`
# restricts the ROC's TRAINING rows to brain neurons for BANC; the returned threshold is
# still applied CNS-wide, unchanged, everywhere downstream.
#
# This also turns the nerve cord into a genuine HELD-OUT test. The VNC peptide ground
# truth (reached via the MANC-nomenclature join in banc_load_meta.R) contributes 10
# positive cell types; with them in the training set, "the brain-trained threshold also
# separates nerve-cord positives" was circular. Calibrating on the brain alone makes it
# an out-of-region validation we can actually report.
celltype_threshold <- function(data, density_col, label, calibrate_on = NULL) {
  ct_all <- function(d) d %>%
    dplyr::filter(!is.na(.data[[density_col]]), .data[[density_col]] > 0,
                  !is.na(cell_type), cell_type != "", !grepl("^KC", cell_type)) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(
      med = median(.data[[density_col]]),
      is_pep = as.integer(any(known_peptides_evidence %in% .HIGH_CONF_EVIDENCE &
                                !is.na(known_peptides) & known_peptides != "")),
      n = dplyr::n(), .groups = "drop")

  ct <- ct_all(data)                     # every type, CNS-wide -- what the threshold is APPLIED to
  train <- ct                            # the subset the ROC is FIT on
  n_train_pos_heldout <- NA_integer_
  if (!is.null(calibrate_on)) {
    if (!calibrate_on %in% names(data)) {
      warning(sprintf(paste("compute_threshold: %s has NO `%s` column -- FALLING BACK to a",
                            "CNS-WIDE calibration. The %s threshold will NOT be analogous to",
                            "FAFB's brain-only one, and the nerve cord will be training data",
                            "rather than a held-out test. Fix banc_load_meta.R and rerun."),
                      label, calibrate_on, label))
    } else {
      brain <- data[!(data[[calibrate_on]] %in% "ventral_nerve_cord"), , drop = FALSE]
      train <- ct_all(brain)
      # positives that exist CNS-wide but are excluded from training = the held-out set
      n_train_pos_heldout <- sum(ct$is_pep) - sum(train$is_pep)
      cat(sprintf("%s: calibrating on BRAIN only -- %d of %d cell types, %d of %d positives; %d positives held out to the nerve cord.\n",
                  label, nrow(train), nrow(ct), sum(train$is_pep), sum(ct$is_pep), n_train_pos_heldout))
    }
  }

  n_pos <- sum(train$is_pep)
  if (n_pos < 10) { cat(sprintf("%s: only %d high-confidence peptidergic cell types; ROC skipped.\n", label, n_pos)); return(NULL) }
  r <- pROC::roc(train$is_pep, train$med, direction = "<", quiet = TRUE)
  yt <- pROC::coords(r, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"))
  thr <- yt$threshold[1]
  cat(sprintf("%s (cell-type ROC): %d positive / %d cell types TRAINED; threshold = %.4e (AUC %.3f, sens %.2f, spec %.2f)\n",
              label, n_pos, nrow(train), thr, pROC::auc(r), yt$sensitivity[1], yt$specificity[1]))
  cat(sprintf("   -> applied CNS-wide: %d of %d cell types DCV-rich (%.1f%%)\n",
              sum(ct$med > thr), nrow(ct), 100 * mean(ct$med > thr)))
  # The out-of-region check, reported every run so it cannot quietly stop holding.
  heldout_recall <- NA_real_
  if (!is.na(n_train_pos_heldout) && n_train_pos_heldout > 0) {
    ho <- ct %>% dplyr::filter(is_pep == 1, !cell_type %in% train$cell_type[train$is_pep == 1])
    heldout_recall <- mean(ho$med > thr)
    cat(sprintf("   -> HELD-OUT nerve-cord positives above the brain-trained threshold: %d / %d (%.0f%%)\n",
                sum(ho$med > thr), nrow(ho), 100 * heldout_recall))
  }
  # CROSS-VALIDATED AUC AND SENSITIVITY. The numbers above are RESUBSTITUTION: Youden's J picks
  # the cut that maximises sensitivity+specificity on this very set, and the AUC is then read off
  # the same set, so both flatter the threshold. Every DCV-rich call in the paper rests on this
  # cut, so an honest out-of-sample estimate belongs beside it.
  #
  # Stratified 5-fold, repeated, refitting the Youden cut inside each training fold and scoring
  # the held-out fold with it. The AUC is computed per fold on held-out data only. Folds are
  # drawn with a fixed seed so the number is reproducible run to run.
  cv <- local({
    set.seed(42)
    K <- 5; R <- 20
    aucs <- numeric(0); sens <- numeric(0); spec <- numeric(0); n_bad_folds <- 0L
    pos <- which(train$is_pep == 1); neg <- which(train$is_pep == 0)
    if (length(pos) < K || length(neg) < K) return(NULL)
    for (rep in seq_len(R)) {
      fp <- sample(rep_len(seq_len(K), length(pos)))
      fn <- sample(rep_len(seq_len(K), length(neg)))
      for (k in seq_len(K)) {
        te <- c(pos[fp == k], neg[fn == k]); tr <- setdiff(seq_len(nrow(train)), te)
        if (length(unique(train$is_pep[tr])) < 2 || length(unique(train$is_pep[te])) < 2) next
        rk <- try(pROC::roc(train$is_pep[tr], train$med[tr], direction = "<", quiet = TRUE), silent = TRUE)
        if (inherits(rk, "try-error")) { n_bad_folds <- n_bad_folds + 1L; next }
        tk <- pROC::coords(rk, "best", best.method = "youden", ret = "threshold")$threshold[1]
        rt <- try(pROC::roc(train$is_pep[te], train$med[te], direction = "<", quiet = TRUE), silent = TRUE)
        if (!inherits(rt, "try-error")) aucs <- c(aucs, as.numeric(pROC::auc(rt)))
        sens <- c(sens, mean(train$med[te][train$is_pep[te] == 1] > tk))
        spec <- c(spec, mean(train$med[te][train$is_pep[te] == 0] <= tk))
      }
    }
    if (n_bad_folds > 0) warning(label, ": ", n_bad_folds, " CV fold(s) errored and were dropped; ",
                                 "the reported CV AUC averages fewer folds.", call. = FALSE)
    if (!length(aucs)) return(NULL)
    list(auc = mean(aucs), auc_sd = stats::sd(aucs), sens = mean(sens), spec = mean(spec),
         n_folds = length(aucs))
  })
  if (is.null(cv)) {
    warning(label, ": cross-validation SKIPPED (too few positives or negatives to fold). ",
            "The reported AUC is resubstitution only -- do not quote it as performance.",
            call. = FALSE)
  } else {
    cat(sprintf("   -> CROSS-VALIDATED (%d folds): AUC %.3f (SD %.3f), sens %.2f, spec %.2f  [resubstitution AUC %.3f]\n",
                cv$n_folds, cv$auc, cv$auc_sd, cv$sens, cv$spec, as.numeric(pROC::auc(r))))
  }

  list(threshold = thr, auc = as.numeric(pROC::auc(r)), n_pos = n_pos, n_types = nrow(train),
       cv_auc = if (is.null(cv)) NA_real_ else cv$auc,
       cv_auc_sd = if (is.null(cv)) NA_real_ else cv$auc_sd,
       cv_sens = if (is.null(cv)) NA_real_ else cv$sens,
       cv_spec = if (is.null(cv)) NA_real_ else cv$spec,
       sens = yt$sensitivity[1], spec = yt$specificity[1], celltypes = ct,
       n_types_all = nrow(ct), n_pos_all = sum(ct$is_pep),
       n_heldout_pos = n_train_pos_heldout, heldout_recall = heldout_recall)
}

# THE WHOLE RULE AS ONE FUNCTION OF THE DENSITY COLUMNS (ASB 2026-11-28). Since 2026-11-28 the exported
# threshold is fitted on soma NP-DCV density (soma DCV density x the neuron's triage NP share; R/startup/np_dcv_density.R,
# Option A: the contrastive and supervised networks are not retrained). The same rule -- positives, BANC plateau start, FAFB
# kappa concordance, bootstrap seeds -- is also fitted on all-DCV soma density and kept as `all_dcv` for the Methods comparison.
fit_threshold_rule <- function(fcol, bcol, label) {
  sh <- NULL
  f <- celltype_threshold(fafb.meta, fcol, paste("FAFB", label))
  # BANC TRAINS ON THE WHOLE CNS (ASB 2026-10-23: "If we have VNC GT to add to our calibration, we need to add it").
  # The nerve-cord ground truth (MANC-nomenclature join in banc_load_meta.R) now trains the ROC with the brain types.
  # The 2026-08 brain-only fit is kept as a CHECK (b_brain): fitted without any nerve-cord type, it gives the same Youden
  # cut, and its held-out recall (banc_heldout_recall, banc_n_heldout_pos) is the out-of-region evidence the paper can
  # still quote. On 2026-10-23 both fits gave Youden 7.7081e-03 and the same type-concordance cut, 8.0511e-03.
  b <- celltype_threshold(banc.dcv,  bcol, paste("BANC", label))
  b_brain <- celltype_threshold(banc.dcv, bcol, paste("BANC brain-only check", label), calibrate_on = "banc_region")

  # Cross-dataset per-cell-type correlation (a sanity check the user asked for).
  # BANC types are addressed by their FAFB name (`fafb_cell_type`, rule 19; release review 2026-11-27): BANC's own
  # `cell_type` agrees with the per-neuron FAFB match only 91%. Same filters as the concordance block below.
  xcor_sp <- xcor_n <- NA_real_
  if (!is.null(f) && !is.null(b) && !"fafb_cell_type" %in% names(banc.dcv)) {
    warning("compute_threshold: banc.dcv has NO `fafb_cell_type` column -- the cross-dataset per-type Spearman ",
            "is SKIPPED (NA), not joined on BANC's own cell_type. Fix banc_load_meta.R and rerun.", call. = FALSE)
  } else if (!is.null(f) && !is.null(b)) {
    bxc <- banc.dcv %>%
      dplyr::filter(!is.na(.data[[bcol]]), .data[[bcol]] > 0,
                    !is.na(fafb_cell_type), fafb_cell_type != "",
                    !grepl(",", fafb_cell_type), !grepl("^KC", fafb_cell_type)) %>%
      dplyr::group_by(cell_type = fafb_cell_type) %>%
      dplyr::summarise(banc = median(.data[[bcol]]), .groups = "drop")
    m <- dplyr::inner_join(f$celltypes %>% dplyr::select(cell_type, fafb = med), bxc, by = "cell_type")
    xcor_sp <- cor(m$fafb, m$banc, method = "spearman"); xcor_n <- nrow(m)
    cat(sprintf("\nCross-dataset per-cell-type median soma DCV: n = %d shared types, Spearman = %.3f.\n", xcor_n, xcor_sp))
  }

  threshold.roc <- if (!is.null(f)) f$threshold else NA_real_
  banc.youden.threshold <- if (!is.null(b)) b$threshold else NA_real_

  # SPECIFICITY-MATCHED BANC THRESHOLD (ASB, 2026-08-11, "option 2"). Each dataset's own
  # Youden optimum lands at a different operating point, which made per-neuron prevalence
  # incomparable: FAFB's cut kept the top 4.2% of its neurons, BANC's the top 7.4% -- a
  # 1.7x gap on the same tissue that is calibration, not biology. The exported
  # banc_threshold is now the cut whose SPECIFICITY on BANC's own ground-truth negatives
  # equals FAFB's specificity at its Youden point, so a neuron called DCV-rich pays the
  # same false-positive price in both connectomes. The Youden value is retained alongside
  # for the audit trail.
  banc.matched.threshold <- NA_real_
  banc.matched.sens <- NA_real_
  if (!is.null(f) && !is.null(b)) {
    target_spec <- f$spec
    # is_pep is INTEGER 0/1 -- compare, never index with it (med[is_pep] silently returns
    # the first row repeated, which is how a 0.86 sensitivity printed as 0.00 once)
    neg <- b$celltypes$med[b$celltypes$is_pep == 0]
    pos <- b$celltypes$med[b$celltypes$is_pep == 1]
    # specificity = fraction of negative types BELOW the cut; the matching cut is the
    # target_spec quantile of the negatives (type 7, the same interpolation quantile() uses)
    banc.matched.threshold <- as.numeric(stats::quantile(neg, probs = target_spec, na.rm = TRUE))
    banc.matched.sens <- mean(pos > banc.matched.threshold, na.rm = TRUE)
    cat(sprintf(paste0("
  Specificity-matched BANC threshold: %.4e (target spec %.3f from FAFB;",
                       " sens at match %.2f; Youden value was %.4e)
  "),
                banc.matched.threshold, target_spec, banc.matched.sens, banc.youden.threshold))
  }

  # TYPE-CONCORDANCE BANC THRESHOLD (ASB, 2026-09-15). THIS IS THE EXPORTED ONE.
  # -----------------------------------------------------------------------------
  # The specificity match above is RETAINED ONLY AS AN AUDIT NUMBER -- it is what the paper
  # quoted until today and keeping it makes the move legible. It is no longer the rule.
  #
  # Why it was replaced. Matching specificity matches a RATE, and that is why "24.2% of cell
  # types are DCV-rich in FAFB and 24.2% in BANC" was coupled by construction: fix the
  # false-positive rate in both connectomes and the positive-call rates follow whatever the
  # biology does. ASB, 2026-09-15: *"the same cell types should clear the bar in both
  # datasets by design rather than trying to match proportions."*
  #
  # So the cut is now chosen to maximise agreement on WHICH TYPES clear it. FAFB's calls are
  # fixed by FAFB's Youden threshold; over the types present in both connectomes we sweep
  # every candidate BANC cut and keep the one with the highest Cohen's kappa against those
  # calls. Ties break toward BANC's own Youden value, so the cut stays anchored to BANC's own
  # ground truth instead of drifting to an extreme that happens to score equally.
  #
  # JOINED ON `fafb_cell_type`, NOT `cell_type`, and here that is load-bearing rather than
  # cosmetic: the shared-type set is now the CALIBRATION TARGET. BANC's own `cell_type`
  # agrees with the FAFB-match ground truth 91.3% of the time and `fafb_cell_type` 100%
  # (n = 57,029), so the weaker key would calibrate against ~9% wrong pairings. Comma-valued
  # `fafb_cell_type` means BANC matched one neuron to several FAFB types; those are dropped
  # rather than guessed.
  #
  # WHAT THIS COSTS THE PAPER, written here so nobody re-reports it as replication: under
  # this rule NEITHER the rate agreement NOR the type-level concordance is independent
  # evidence, because concordance is the objective being maximised. The independent
  # cross-dataset quantity is the Spearman correlation of the continuous per-type medians
  # (printed above), which no thresholding touches. Quote that one.
  .kappa01 <- function(a, b) {
    po <- mean(a == b); pa <- mean(a); pb <- mean(b)
    pe <- pa * pb + (1 - pa) * (1 - pb)
    if (!is.finite(pe) || pe >= 1) NA_real_ else (po - pe) / (1 - pe)
  }

  banc.concord.threshold <- NA_real_
  banc.concord.kappa <- NA_real_
  banc.concord.n <- NA_integer_
  banc.concord.agree <- NA_real_
  banc.concord.sens <- NA_real_
  banc.concord.spec <- NA_real_
  if (!is.null(f) && !is.null(b) && !is.na(threshold.roc)) {
    if (!"fafb_cell_type" %in% names(banc.dcv)) {
      warning("compute_threshold: banc.dcv has NO `fafb_cell_type` column -- FALLING BACK ",
              "to the BANC Youden threshold. The two datasets' DCV-rich calls will NOT be ",
              "type-concordant by design, which is the whole point of the 2026-09-15 rule. ",
              "Fix banc_load_meta.R and rerun.")
    } else {
      bx <- banc.dcv %>%
        dplyr::filter(!is.na(.data[[bcol]]), .data[[bcol]] > 0,
                      !is.na(fafb_cell_type), fafb_cell_type != "",
                      !grepl(",", fafb_cell_type), !grepl("^KC", fafb_cell_type)) %>%
        dplyr::group_by(cell_type = fafb_cell_type) %>%
        dplyr::summarise(banc_med = median(.data[[bcol]]), .groups = "drop")
      sh <- dplyr::inner_join(f$celltypes %>% dplyr::select(cell_type, fafb_med = med),
                              bx, by = "cell_type")
      banc.concord.n <- nrow(sh)
      if (banc.concord.n < 30) {
        warning(sprintf(paste("compute_threshold: only %d cell types are shared between FAFB and",
                              "BANC on `fafb_cell_type` -- too few to calibrate a threshold on.",
                              "FALLING BACK to the BANC Youden value."), banc.concord.n))
      } else {
        fc <- as.integer(sh$fafb_med > threshold.roc)
        if (all(fc == 0L) || all(fc == 1L)) {
          warning("compute_threshold: FAFB calls every shared type the same way, so kappa is ",
                  "undefined -- FALLING BACK to the BANC Youden value.")
        } else {
          cand <- sort(unique(sh$banc_med))
          cuts <- c(cand[1] * 0.5, (utils::head(cand, -1) + utils::tail(cand, -1)) / 2,
                    cand[length(cand)] * 2)
          ks <- vapply(cuts, function(t) .kappa01(fc, as.integer(sh$banc_med > t)), numeric(1))
          if (all(is.na(ks))) {
            warning("compute_threshold: no candidate cut gives a defined kappa -- FALLING BACK ",
                    "to the BANC Youden value.")
          } else {
            top <- which(!is.na(ks) & ks == max(ks, na.rm = TRUE))
            pick <- if (is.na(banc.youden.threshold)) top[1]
                    else top[which.min(abs(cuts[top] - banc.youden.threshold))]
            banc.concord.threshold <- cuts[pick]
            banc.concord.kappa <- ks[pick]
            bc <- as.integer(sh$banc_med > banc.concord.threshold)
            banc.concord.agree <- mean(bc == fc)
            # What the chosen cut does on BANC's OWN ground truth. Not an objective here --
            # a check, and the only part of this block that is not circular.
            pos <- b$celltypes$med[b$celltypes$is_pep == 1]
            neg <- b$celltypes$med[b$celltypes$is_pep == 0]
            banc.concord.sens <- mean(pos > banc.concord.threshold, na.rm = TRUE)
            banc.concord.spec <- mean(neg <= banc.concord.threshold, na.rm = TRUE)
            cat(sprintf(paste0("\nType-concordance BANC threshold: %.4e over %d shared types",
                               " (kappa %.3f, raw agreement %.1f%%).\n",
                               "  On BANC's own ground truth that cut gives sens %.2f / spec %.2f",
                               " (Youden gave sens %.2f / spec %.2f).\n",
                               "  Audit: Youden %.4e | specificity-matched (old rule) %.4e\n"),
                        banc.concord.threshold, banc.concord.n, banc.concord.kappa,
                        100 * banc.concord.agree, banc.concord.sens, banc.concord.spec,
                        b$sens, b$spec, banc.youden.threshold, banc.matched.threshold))
            if (!is.na(banc.concord.kappa) && banc.concord.kappa < 0.2)
              warning(sprintf(paste("compute_threshold: the best achievable type concordance is",
                                    "kappa = %.3f, which is near chance. The exported BANC",
                                    "threshold is still the argmax, but the two datasets do NOT",
                                    "agree on which types are DCV-rich and no cut makes them."),
                              banc.concord.kappa))
          }
        }
      }
    }
  }
  # THE RATE AT THE EXPORTED CUT. The per-dataset DCV-rich percentages printed by
  # celltype_threshold() are at each dataset's OWN Youden point, which is NOT what gets
  # exported for BANC -- so the number the paper quotes (24.2% of cell types) appeared
  # nowhere in this script's output and had to be recovered from a figure sidecar. Printed
  # here at the cut actually saved, for both datasets, next to each other.
  .rich_pct <- function(ct, cut) if (is.na(cut)) NA_real_ else 100 * mean(ct$med > cut, na.rm = TRUE)

  # ==== THE RULE SINCE 2026-10-23: BANC IS THE REFERENCE, FAFB FOLLOWS ====================================================
  # ASB: "fit should be made in BANC, based on brain AND nerve cord cells, then applied to FAFB: which is the opposite of
  # what it was before. In FAFB, we can report whether or not we would get a similar threshold, but we want to make sure
  # the same cell types clear the bar in both datasets. In the end, our DCV-rich categorisation applies to neurons
  # cross-dataset."
  #   BANC: its own cell-type Youden cut, trained on every protein-level positive in brain AND nerve cord (b, above).
  #   FAFB: the cut maximising Cohen's kappa against BANC's calls over the types shared on fafb_cell_type (`sh`, built in
  #         the block above); ties break toward FAFB's own Youden value. FAFB's own Youden cut is kept as
  #         fafb_threshold_youden: the "would FAFB alone give a similar threshold?" check.
  # The block above (BANC cut chosen to agree with FAFB's calls) is the 2026-09-15 rule; it still runs, and its cut is
  # exported as banc_threshold_concordance_oldrule_audit only. As before, kappa is the OBJECTIVE and not evidence of
  # replication; the independent cross-dataset number is the Spearman of per-type medians.
  fafb.youden.threshold <- threshold.roc
  # ---- BANC cut = START OF THE PLATEAU (ASB 2026-10-23: "Let's go with Plateau start") ---------------------------------
  # Youden's J is flat over a wide range of cuts (2026-10-23: within 0.02 of its maximum from 6% to 18% of BANC types), so
  # the Youden point is one arbitrary spot on a plateau and moved ~3-fold under bootstrap. The rule: the MOST INCLUSIVE cut
  # whose J is within one bootstrap standard error of the maximum (a one-standard-error rule, Breiman et al. 1984, applied
  # toward sensitivity). Inclusive because the "negatives" are unlabelled types, not confirmed non-peptidergic ones, so
  # specificity is underestimated. The SE is of max J over resamples of BANC cell types (all types, positive share free;
  # no stratification). Youden is kept as banc_threshold_youden.
  .youden_scan <- function(med, is_pep) {
    o <- order(med); m <- med[o]; y <- is_pep[o]; u <- unique(m)
    cuts <- c(u[1] / 2, (utils::head(u, -1) + utils::tail(u, -1)) / 2)
    k <- findInterval(cuts, m); cp <- c(0, cumsum(y)); P <- sum(y); N <- length(y) - P
    sens <- (P - cp[k + 1]) / P; spec <- (k - cp[k + 1]) / N
    data.frame(cut = cuts, sens = sens, spec = spec, J = sens + spec - 1)
  }
  PLATEAU_BOOT <- 1000
  banc.plateau.threshold <- NA_real_; banc.plateau.se <- NA_real_; banc.plateau.jmax <- NA_real_
  banc.plateau.sens <- NA_real_; banc.plateau.spec <- NA_real_; banc.plateau.boot <- c(NA_real_, NA_real_)
  if (!is.null(b)) {
    bt_ <- b$celltypes; js <- .youden_scan(bt_$med, bt_$is_pep); banc.plateau.jmax <- max(js$J)
    set.seed(20261023)
    rs <- lapply(seq_len(PLATEAU_BOOT), function(i) sample.int(nrow(bt_), replace = TRUE))
    jb <- vapply(rs, function(k) if (sum(bt_$is_pep[k]) < 10) NA_real_ else max(.youden_scan(bt_$med[k], bt_$is_pep[k])$J), 0)
    banc.plateau.se <- stats::sd(jb, na.rm = TRUE)
    edge <- function(s, tol) s$cut[min(which(s$J >= max(s$J) - tol))]
    banc.plateau.threshold <- edge(js, banc.plateau.se)
    banc.plateau.sens <- mean(bt_$med[bt_$is_pep == 1] > banc.plateau.threshold)
    banc.plateau.spec <- mean(bt_$med[bt_$is_pep == 0] <= banc.plateau.threshold)
    # uncertainty of the rule itself: the same edge, re-derived in each resample, as % of BANC types called rich
    eb <- vapply(rs, function(k) if (sum(bt_$is_pep[k]) < 10) NA_real_ else
      100 * mean(bt_$med > edge(.youden_scan(bt_$med[k], bt_$is_pep[k]), banc.plateau.se)), 0)
    banc.plateau.boot <- unname(stats::quantile(eb, c(0.025, 0.975), na.rm = TRUE))
    cat(sprintf(paste0("\nBANC PLATEAU START: J max %.3f, bootstrap SE %.3f (%d resamples) -> cut %.4e, %.1f%% of types",
                       " (95%% bootstrap %.1f-%.1f%%), sens %.2f / spec %.2f. Youden point %.4e (%.1f%%).\n"),
                banc.plateau.jmax, banc.plateau.se, PLATEAU_BOOT, banc.plateau.threshold, 100 * mean(bt_$med > banc.plateau.threshold),
                banc.plateau.boot[1], banc.plateau.boot[2], banc.plateau.sens, banc.plateau.spec,
                banc.youden.threshold, 100 * mean(bt_$med > banc.youden.threshold)))
  }
  banc.reference.threshold <- if (!is.na(banc.plateau.threshold)) banc.plateau.threshold else banc.youden.threshold
  fafb.concord.threshold <- NA_real_; fafb.concord.kappa <- NA_real_; fafb.concord.agree <- NA_real_
  fafb.concord.sens <- NA_real_; fafb.concord.spec <- NA_real_
  if (!is.null(sh) && !is.null(b) && !is.na(banc.reference.threshold) && nrow(sh) >= 30) {
    bcall <- as.integer(sh$banc_med > banc.reference.threshold)
    if (!(all(bcall == 0L) || all(bcall == 1L))) {
      cand <- sort(unique(sh$fafb_med))
      cuts <- c(cand[1] * 0.5, (utils::head(cand, -1) + utils::tail(cand, -1)) / 2, cand[length(cand)] * 2)
      # kappa at every cut by cumulative counts (one sort, not one pass per cut)
      o <- order(sh$fafb_med); fm <- sh$fafb_med[o]; bo <- bcall[o]; n <- length(fm)
      k_below <- findInterval(cuts, fm)                       # types with fafb_med <= cut are called NOT rich
      cum_b <- c(0, cumsum(bo)); n_rich_f <- n - k_below
      b1_and_f1 <- sum(bo) - cum_b[k_below + 1]; b0_and_f0 <- k_below - cum_b[k_below + 1]
      po <- (b1_and_f1 + b0_and_f0) / n; pa <- mean(bcall); pb <- n_rich_f / n
      pe <- pa * pb + (1 - pa) * (1 - pb); ks <- ifelse(pe < 1, (po - pe) / (1 - pe), NA_real_)
      top <- which(!is.na(ks) & ks == max(ks, na.rm = TRUE))
      pick <- top[which.min(abs(cuts[top] - fafb.youden.threshold))]
      fafb.concord.threshold <- cuts[pick]; fafb.concord.kappa <- ks[pick]; fafb.concord.agree <- po[pick]
      fafb.concord.sens <- mean(f$celltypes$med[f$celltypes$is_pep == 1] > fafb.concord.threshold)
      fafb.concord.spec <- mean(f$celltypes$med[f$celltypes$is_pep == 0] <= fafb.concord.threshold)
      cat(sprintf(paste0("\nRULE (2026-10-23): BANC reference cut %.4e (plateau start, CNS-wide); FAFB type-concordance cut %.4e\n",
                         "  over %d shared types (kappa %.3f, raw agreement %.1f%%). FAFB's OWN Youden cut would be %.4e.\n",
                         "  On FAFB's own ground truth the concordance cut gives sens %.2f / spec %.2f (own Youden: %.2f / %.2f).\n"),
                  banc.reference.threshold, fafb.concord.threshold, nrow(sh), fafb.concord.kappa, 100 * fafb.concord.agree,
                  fafb.youden.threshold, fafb.concord.sens, fafb.concord.spec, f$sens, f$spec))
    }
  }
  if (is.na(fafb.concord.threshold))
    warning("compute_threshold: FAFB type-concordance with BANC could not be computed -- FALLING BACK to FAFB's own Youden cut.")
  threshold.roc <- if (!is.na(fafb.concord.threshold)) fafb.concord.threshold else fafb.youden.threshold
  banc.export.threshold <- banc.reference.threshold

  peptidergic.threshold <- list(
    method = paste("SINCE 2026-10-23: BANC = cell-type ROC on protein-level peptidergic types of brain AND nerve cord, cut at",
                   "the START OF THE J PLATEAU (most inclusive cut within one bootstrap SE of max J); FAFB = TYPE-CONCORDANCE with BANC's calls over types shared on fafb_cell_type (kappa), ties toward",
                   "FAFB's own Youden (fafb_threshold_youden, the check). Previous rule, kept in the audit fields below:",
                   "FAFB Youden; BANC: TYPE-CONCORDANCE with FAFB's calls over types shared on fafb_cell_type",
                   "(ASB 2026-09-15) -- the cut maximising Cohen's kappa against FAFB's DCV-rich",
                   "calls, replacing the 2026-08-11 specificity match, which coupled the two",
                   "datasets' positive-call RATES by construction. Youden and the old",
                   "specificity-matched value are retained as banc_threshold_youden and",
                   "banc_threshold_specmatched_audit; neither is used."),
    threshold = threshold.roc,
    log2_threshold = if (!is.na(threshold.roc)) log2(threshold.roc) else NA_real_,
    banc_threshold = banc.export.threshold,
    banc_threshold_youden = banc.youden.threshold,
    calibration_reference = "BANC",
    banc_cut_rule = "plateau start: most inclusive cut with J >= max J - 1 bootstrap SE",
    banc_plateau_jmax = banc.plateau.jmax,
    banc_plateau_se = banc.plateau.se,
    banc_plateau_sens = banc.plateau.sens,
    banc_plateau_spec = banc.plateau.spec,
    banc_plateau_boot_rich_pct_lo = banc.plateau.boot[1],
    banc_plateau_boot_rich_pct_hi = banc.plateau.boot[2],
    banc_youden_rich_pct = if (!is.null(b)) 100 * mean(b$celltypes$med > banc.youden.threshold) else NA_real_,
    fafb_youden_rich_pct = if (!is.null(f)) 100 * mean(f$celltypes$med > fafb.youden.threshold) else NA_real_,
    fafb_threshold_youden = fafb.youden.threshold,
    fafb_concordance_kappa = fafb.concord.kappa,
    fafb_concordance_agreement = fafb.concord.agree,
    fafb_concordance_sens = fafb.concord.sens,
    fafb_concordance_spec = fafb.concord.spec,
    banc_threshold_concordance_oldrule_audit = banc.concord.threshold,
    # Audit only -- the rule this replaced on 2026-09-15. Do NOT quote these as the threshold.
    banc_threshold_specmatched_audit = banc.matched.threshold,
    banc_matched_sens = banc.matched.sens,
    banc_matched_target_spec = if (!is.null(f)) f$spec else NA_real_,
    # The type-concordance calibration itself. `kappa` and `agree` are the OBJECTIVE, so they
    # are diagnostics and not evidence of cross-dataset replication; `sens`/`spec` are what
    # the chosen cut then scores on BANC's own ground truth, which is a genuine check.
    banc_concordance_kappa = banc.concord.kappa,
    banc_concordance_agreement = banc.concord.agree,
    banc_concordance_n_shared = banc.concord.n,
    banc_concordance_sens = banc.concord.sens,
    banc_concordance_spec = banc.concord.spec,
    banc_log2_threshold = if (!is.na(banc.export.threshold)) log2(banc.export.threshold) else NA_real_,
    fafb_auc = if (!is.null(f)) f$auc else NA_real_,
    banc_auc = if (!is.null(b)) b$auc else NA_real_,
    # CROSS-VALIDATED counterparts. The AUCs above are resubstitution; quote these as performance.
    fafb_cv_auc = if (!is.null(f)) f$cv_auc else NA_real_,
    banc_cv_auc = if (!is.null(b)) b$cv_auc else NA_real_,
    fafb_cv_auc_sd = if (!is.null(f)) f$cv_auc_sd else NA_real_,
    banc_cv_auc_sd = if (!is.null(b)) b$cv_auc_sd else NA_real_,
    fafb_cv_sens = if (!is.null(f)) f$cv_sens else NA_real_,
    banc_cv_sens = if (!is.null(b)) b$cv_sens else NA_real_,
    fafb_sens = if (!is.null(f)) f$sens else NA_real_,
    banc_sens = if (!is.null(b)) b$sens else NA_real_,
    fafb_n_pos_types = if (!is.null(f)) f$n_pos else NA_integer_,
    banc_n_pos_types = if (!is.null(b)) b$n_pos else NA_integer_,
    # BANC trains CNS-wide (2026-10-23). The held-out fields come from the BRAIN-ONLY CHECK fit, which never sees a
    # nerve-cord type: how many nerve-cord positives clear a cut fitted without them.
    banc_calibration = "CNS-wide",
    banc_n_pos_types_all = if (!is.null(b)) b$n_pos_all else NA_integer_,
    banc_brainonly_threshold_youden = if (!is.null(b_brain)) b_brain$threshold else NA_real_,
    banc_brainonly_auc = if (!is.null(b_brain)) b_brain$auc else NA_real_,
    banc_brainonly_n_pos_types = if (!is.null(b_brain)) b_brain$n_pos else NA_integer_,
    banc_n_heldout_pos = if (!is.null(b_brain)) b_brain$n_heldout_pos else NA_integer_,
    banc_heldout_recall = if (!is.null(b_brain)) b_brain$heldout_recall else NA_real_,
    cross_dataset_celltype_spearman = xcor_sp,
    cross_dataset_celltype_n = xcor_n
  )
  if (!is.null(f) && !is.null(b)) {
    fp <- .rich_pct(f$celltypes, threshold.roc)
    bp <- .rich_pct(b$celltypes, banc.export.threshold)
    by <- .rich_pct(b$celltypes, banc.youden.threshold)
    bm <- .rich_pct(b$celltypes, banc.matched.threshold)
    cat(sprintf(paste0("\nDCV-rich cell types AT THE EXPORTED CUT: FAFB %.1f%% | BANC %.1f%%\n",
                       "  BANC at other cuts, for contrast: Youden %.1f%%, old spec-matched %.1f%%\n",
                       "  NB the two exported rates are NOT independent evidence -- the BANC cut is\n",
                       "  chosen to agree with FAFB's CALLS. The independent number is the Spearman\n",
                       "  %.3f between the continuous per-type medians over %d shared types.\n"),
                fp, bp, by, bm, xcor_sp, xcor_n))
    peptidergic.threshold$fafb_rich_pct_at_cut <- fp
    peptidergic.threshold$banc_rich_pct_at_cut <- bp
  }
  peptidergic.threshold$celltypes_fafb <- if (!is.null(f)) dplyr::mutate(f$celltypes, rich = med > threshold.roc) else NULL
  peptidergic.threshold$celltypes_banc <- if (!is.null(b)) dplyr::mutate(b$celltypes, rich = med > banc.export.threshold) else NULL
  peptidergic.threshold$density_col_fafb <- fcol
  peptidergic.threshold$density_col_banc <- bcol
  peptidergic.threshold
}
# ==== FIT: NP-DCV (exported) and all-DCV (comparison) =================================================================
if (all(is.na(fafb.meta$soma_np_dcv_density)) || all(is.na(banc.dcv$banc_soma_np_dcv_density)))
  stop("compute_threshold: soma NP-DCV density is all NA in a loader (data/derived/dcv_calls/np_dcv_soma_density_<ds>.csv.gz absent?). ",
       "Refusing to write a threshold fitted on nothing.")
np_fit  <- fit_threshold_rule("soma_np_dcv_density", "banc_soma_np_dcv_density", "[NP-DCV]")
all_fit <- fit_threshold_rule("soma_dcv_density", "banc_soma_dcv_density", "[all-DCV, comparison]")
peptidergic.threshold <- np_fit
peptidergic.threshold$density_metric <- paste(
  "soma NP-DCV density (ASB 2026-11-28): soma DCV density x the neuron's triage NP share (NP-called / called",
  "among its sampled whole-cell DCVs; soma-compartment share when >= 10 sampled soma DCVs, else whole-neuron; triage",
  "training-type neurons scored out-of-fold). Columns fafb.meta$soma_np_dcv_density, banc.dcv$banc_soma_np_dcv_density.")
peptidergic.threshold$method <- paste("Metric: soma NP-DCV density since 2026-11-28 (all-DCV fit kept as `all_dcv`).",
                                      np_fit$method)
# the all-DCV fit of the same rule, for the Methods comparison (never the call)
peptidergic.threshold$all_dcv <- all_fit
peptidergic.threshold$all_dcv_threshold_fafb <- all_fit$threshold
peptidergic.threshold$all_dcv_threshold_banc <- all_fit$banc_threshold
# STAY / LEAVE / JOIN: each type's call on NP-DCV vs all-DCV density (types present in both tables)
.call_changes <- function(np_ct, all_ct) {
  x <- dplyr::full_join(dplyr::select(np_ct, cell_type, med_np = med, rich_np = rich, is_pep, n_np = n),
                        dplyr::select(all_ct, cell_type, med_all = med, rich_all = rich, is_pep_all = is_pep, n_all = n),
                        by = "cell_type")
  x %>% dplyr::mutate(is_pep = dplyr::coalesce(is_pep, is_pep_all), rich_np = dplyr::coalesce(rich_np, FALSE),
                      rich_all = dplyr::coalesce(rich_all, FALSE),
                      change = dplyr::case_when(rich_np & rich_all ~ "stay", !rich_np & rich_all ~ "leave",
                                                rich_np & !rich_all ~ "join", TRUE ~ "never")) %>%
    dplyr::select(-is_pep_all)
}
peptidergic.threshold$call_changes_fafb <- .call_changes(np_fit$celltypes_fafb, all_fit$celltypes_fafb)
peptidergic.threshold$call_changes_banc <- .call_changes(np_fit$celltypes_banc, all_fit$celltypes_banc)
for (.ds in c("banc", "fafb")) {
  .cc <- peptidergic.threshold[[paste0("call_changes_", .ds)]]
  .tab <- table(factor(.cc$change, c("stay", "leave", "join", "never")))
  .jac <- .tab[["stay"]] / (.tab[["stay"]] + .tab[["leave"]] + .tab[["join"]])
  .cut_all <- if (.ds == "banc") all_fit$banc_threshold else all_fit$threshold
  .ch <- .cc[.cc$change %in% c("leave", "join") & !is.na(.cc$med_all), ]
  .near <- 100 * mean(abs(log(.ch$med_all / .cut_all)) <= log(1.25))
  peptidergic.threshold[[paste0("all_dcv_comparison_", .ds)]] <- list(
    stay = .tab[["stay"]], leave = .tab[["leave"]], join = .tab[["join"]], jaccard = .jac,
    changed_near_cut_pct = .near,           # % of changed types whose all-DCV type median is within 1.25-fold of the all-DCV cut
    n_rich_np = sum(.cc$rich_np), n_rich_all = sum(.cc$rich_all))
  cat(sprintf("\n%s: NP-DCV call vs all-DCV call: stay %d, leave %d, join %d (Jaccard %.3f); %.0f%% of changed types within 1.25-fold of the all-DCV cut\n",
              toupper(.ds), .tab[["stay"]], .tab[["leave"]], .tab[["join"]], .jac, .near))
}
rm(.ds, .cc, .tab, .jac, .cut_all, .ch, .near)
# the per-type table, for the rebuild lanes and the Methods comparison (types whose call differs are the ones to name)
readr::write_csv(dplyr::bind_rows(dplyr::mutate(peptidergic.threshold$call_changes_banc, dataset = "banc"),
                                  dplyr::mutate(peptidergic.threshold$call_changes_fafb, dataset = "fafb")) %>%
                   dplyr::relocate(dataset) %>% dplyr::arrange(dataset, change, cell_type),
                 "data/derived/dcv_calls/dcv_rich_call_changes_np_vs_all.csv")
cat(sprintf(paste0("\nEXPORTED (NP-DCV): BANC %.4e (%.1f%% of types, AUC %.3f, recall %.2f) | FAFB %.4e (%.1f%%, AUC %.3f, recall %.2f)\n",
                   "all-DCV comparison: BANC %.4e (%.1f%%) | FAFB %.4e (%.1f%%)\n"),
            np_fit$banc_threshold, np_fit$banc_rich_pct_at_cut, np_fit$banc_auc, np_fit$banc_plateau_sens,
            np_fit$threshold, np_fit$fafb_rich_pct_at_cut, np_fit$fafb_auc, np_fit$fafb_concordance_sens,
            all_fit$banc_threshold, all_fit$banc_rich_pct_at_cut, all_fit$threshold, all_fit$fafb_rich_pct_at_cut))

# VINTAGE STAMP. The soma exports can be overwritten IN PLACE under one name, so the file NAME cannot say which export the cut was fitted on. Record each file's md5, the
# resolved path and the carve-out state; panel_utils.dcv_rich_threshold() warns loudly when today's files differ.
.md5_of <- function(p) if (file.exists(p)) unname(tools::md5sum(normalizePath(p))) else NA_character_
peptidergic.threshold$soma_md5 <- c(banc = .md5_of(banc.dcv.cache), fafb = .md5_of(.fafb_dcv_cache))
peptidergic.threshold$soma_file <- c(banc = normalizePath(banc.dcv.cache, mustWork = FALSE),
                                     fafb = normalizePath(.fafb_dcv_cache, mustWork = FALSE))
peptidergic.threshold$np_carveout <- np_carveout_on()
peptidergic.threshold$np_share_md5 <- c(banc = .md5_of("data/derived/dcv_calls/np_dcv_soma_density_banc.csv.gz"),
                                         fafb = .md5_of("data/derived/dcv_calls/np_dcv_soma_density_fafb.csv.gz"))
saveRDS(peptidergic.threshold, "data/thresholds/peptidergic_threshold.rds")
cat("\nThreshold saved to data/thresholds/peptidergic_threshold.rds\n")

# AND AS JSON, for the python side of the build: the .rds is unreadable from python, and a
# threshold typed as a literal drifts from the scale of the scores it is applied to.
# `panel_utils` reads this file; nothing on that side may carry the number as a literal.
jsonlite::write_json(
  list(fafb = peptidergic.threshold$threshold,
       banc = peptidergic.threshold$banc_threshold,
       density_metric = "soma_np_dcv_density",
       all_dcv_fafb = peptidergic.threshold$all_dcv_threshold_fafb,
       all_dcv_banc = peptidergic.threshold$all_dcv_threshold_banc,
       fafb_youden_check = peptidergic.threshold$fafb_threshold_youden,
       calibration_reference = "BANC",
       banc_youden_audit = peptidergic.threshold$banc_threshold_youden,
       banc_specmatched_audit = peptidergic.threshold$banc_threshold_specmatched_audit,
       banc_concordance_kappa = peptidergic.threshold$banc_concordance_kappa,
       banc_calibration = peptidergic.threshold$banc_calibration,
       source = "R/process/compute_threshold.R",
       soma_dcv_score = paste0("dcv/", banc.dcv.name, " (dcv_density_score)"),
       soma_md5_banc = peptidergic.threshold$soma_md5[["banc"]],
       soma_md5_fafb = peptidergic.threshold$soma_md5[["fafb"]],
       soma_file_banc = peptidergic.threshold$soma_file[["banc"]],
       soma_file_fafb = peptidergic.threshold$soma_file[["fafb"]],
       np_carveout = peptidergic.threshold$np_carveout,
       np_share_md5_banc = peptidergic.threshold$np_share_md5[["banc"]],
       np_share_md5_fafb = peptidergic.threshold$np_share_md5[["fafb"]]),
  "data/thresholds/peptidergic_threshold.json", auto_unbox = TRUE, digits = 12, pretty = TRUE)
cat("Threshold also saved to data/thresholds/peptidergic_threshold.json (python side)\n")
cat(sprintf("  NP-DCV: FAFB %.4e | BANC %.4e; all-DCV comparison: FAFB %.4e | BANC %.4e\n",
            peptidergic.threshold$threshold, peptidergic.threshold$banc_threshold,
            peptidergic.threshold$all_dcv_threshold_fafb, peptidergic.threshold$all_dcv_threshold_banc))
