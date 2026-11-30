#!/usr/bin/env Rscript
# Does the DCV-rich threshold look too strict, and what changes if RNA-level evidence is
# allowed into the calibration? (ASB, 2026-08-21, prompted by the transcriptome prevalences.)
#
# This is a VARIANT run of compute_threshold.R's machinery. It writes NOTHING the paper reads:
# data/thresholds/peptidergic_threshold.rds is untouched. It reports, for FAFB and BANC:
#   (1) the current calibration (protein-level positives, KCs excluded) -- the reference;
#   (2) the same with positives = ANY literature peptide evidence (protein OR RNA), KCs excluded;
#   (3) what the CURRENT threshold does to the RNA-only types: how many sit above it.
# Output: data/derived/single_cell/threshold_evidence_variant.csv (small) and a console table.
suppressMessages({ source("R/startup/load_light.R"); library(dplyr); library(pROC) })

# per cell type (KCs excluded): median soma DCV density, size, and whether it is a positive
# under the given evidence set
ct_table <- function(d, density_col, evidence_set) {
  d %>%
    dplyr::filter(!is.na(.data[[density_col]]), !is.na(cell_type), cell_type != "",
                  !grepl("^KC", cell_type)) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(med = median(.data[[density_col]]), n = dplyr::n(),
                     is_pep = as.integer(any(known_peptides_evidence %in% evidence_set &
                                               !is.na(known_peptides) & known_peptides != "")),
                     evid = paste(sort(unique(na.omit(known_peptides_evidence))), collapse = "|"),
                     region = if ("banc_region" %in% names(d)) names(sort(table(banc_region), decreasing = TRUE))[1] else "central_brain",
                     .groups = "drop")
}

# Youden-optimal ROC cut on cell-type medians (trained on train_region if given), with AUC
# and the fraction of ALL types above the cut
fit <- function(ct, label, train_region = NULL) {
  tr <- if (!is.null(train_region)) ct[ct$region %in% train_region, ] else ct
  r <- pROC::roc(tr$is_pep, tr$med, quiet = TRUE, direction = "<")
  y <- pROC::coords(r, "best", best.method = "youden", ret = c("threshold", "sensitivity", "specificity"))
  thr <- y$threshold[1]
  data.frame(label = label, n_pos = sum(tr$is_pep), n_types = nrow(tr), threshold = thr,
             auc = as.numeric(pROC::auc(r)), sens = y$sensitivity[1], spec = y$specificity[1],
             frac_types_rich = mean(ct$med > thr), n_types_rich = sum(ct$med > thr))
}

out <- list()
for (ds in c("FAFB", "BANC")) {
  d <- if (ds == "FAFB") fafb.meta else banc.dcv
  dc <- dcv_rich_density_col(tolower(ds))   # soma NP-DCV density, the paper's metric
  tr <- if (ds == "FAFB") NULL else setdiff(unique(na.omit(d$banc_region)), "ventral_nerve_cord")   # BANC calibrates on the brain, applied CNS-wide
  ev_all <- unique(na.omit(d$known_peptides_evidence))
  cat(sprintf("\n%s evidence vocabulary: %s\n", ds, paste(ev_all, collapse = ", ")))
  ct_prot <- ct_table(d, dc, "protein_expression")
  ct_any  <- ct_table(d, dc, ev_all)
  a <- fit(ct_prot, sprintf("%s protein-only (current)", ds), tr)
  b <- fit(ct_any,  sprintf("%s protein OR RNA", ds), tr)
  # RNA-only types against the CURRENT threshold
  rna_only <- ct_any$is_pep == 1 & ct_prot$is_pep[match(ct_any$cell_type, ct_prot$cell_type)] == 0
  above <- ct_any$med[rna_only] > a$threshold
  cat(sprintf("%s: %d RNA-only positive types; %d (%.0f%%) sit ABOVE the current protein-calibrated threshold; median density %.2e vs protein-positive %.2e vs all %.2e\n",
              ds, sum(rna_only), sum(above), 100 * mean(above), median(ct_any$med[rna_only]),
              median(ct_prot$med[ct_prot$is_pep == 1]), median(ct_any$med)))
  a$rna_only_types <- sum(rna_only); a$rna_only_above_current <- sum(above)
  b$rna_only_types <- sum(rna_only); b$rna_only_above_current <- sum(above)
  out[[ds]] <- rbind(a, b)
}
res <- do.call(rbind, out)
print(res, row.names = FALSE)
dir.create("data/single_cell", showWarnings = FALSE)
readr::write_csv(res, "data/derived/single_cell/threshold_evidence_variant.csv")
cat("wrote data/derived/single_cell/threshold_evidence_variant.csv\n")
