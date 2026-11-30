# --- Figure S15 (antennal lobe), 2026-10-25 review and re-cut -------------------------------------------------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df`), right after numbers_afferent.R. The rows the S13 legend
# and the antennal lobe Results paragraph quote that numbers_antennal_lobe.R (2026-10-24, al_*) does not already
# carry. Prefix s15al_. From data/derived/al/* (R/analysis/al_dcv_questions.R, R/analysis/al_dcv_reference.R); the
# receptor-neuron fold and its interval come from the panel's own helper (al_rn_fold(), panels_al_dcv_questions.R),
# so the legend and panel (f) cannot disagree. Review: data/derived/al_s15_review.md. A missing table SKIPS the rows.
local({
  fs <- c(d = "data/derived/al/al_dcv_neuron_density.csv", r = "data/derived/al/al_pn_rn_dcv_synapse.csv", g = "data/derived/al/al_ln_glomerulus_dcv.csv",
          ref = "data/derived/al/al_dcv_free_reference.csv", any = "data/derived/al/al_dcv_any_detection.csv")
  if (!all(file.exists(fs))) { warning("numbers_al_neuromodulation: missing ", paste(fs[!file.exists(fs)], collapse = ", "), " -- rows skipped"); return(invisible()) }
  rd <- function(k) utils::read.csv(fs[[k]], stringsAsFactors = FALSE, colClasses = c(id = "character"))
  d <- rd("d"); r <- rd("r"); g <- rd("g"); ref <- rd("ref"); an <- utils::read.csv(fs[["any"]], stringsAsFactors = FALSE)
  put <- function(n, v, desc) df <<- add_row(df, n, v, desc = desc)
  f2 <- function(v) sprintf("%.2f", v); fp <- function(v) formatC(v, format = "g", digits = 2)
  big <- function(v) format(v, big.mark = ",", trim = TRUE)

  # (b) presence is the detector's; the DCV-free reference
  for (ds in c("FAFB", "BANC")) {
    a <- an[an$dataset == ds & an$group == "all neurons", ]; stopifnot(nrow(a) == 1)
    put(sprintf("s15al_no_dcv_%s_n", tolower(ds)), big(round(a$n * (1 - a$share_any))),
        sprintf("%s neurons with no neuropeptidergic whole-cell DCV detection, of s15al_neurons_%s_n (every proofread neuron with a cable length). Presence of DCVs therefore says nothing; classes are compared by density. data/derived/al/al_dcv_any_detection.csv. S13 legend / Results ('almost every neuron').", ds, tolower(ds)))
    put(sprintf("s15al_neurons_%s_n", tolower(ds)), big(a$n), sprintf("%s neurons scored for s15al_no_dcv_%s_n.", ds, tolower(ds)))
    x <- ref$density[ref$dataset == ds]
    put(sprintf("s15al_dcvfree_ref_%s", tolower(ds)), f2(stats::median(x)),
        sprintf("Median NP whole-cell DCVs per micrometre of cable in %s neurons whose SOMATA a reviewer judged DCV-free (%d neurons; the manual soma review behind *_nodcv_review_*). The dashed reference in S13b; an upper bound on the detector floor, since an arbour may hold DCVs its soma lacks. data/derived/al/al_dcv_free_reference.csv.", ds, length(x)))
  }
  # (c) spread: local neurons most variable, n-matched
  for (ds in c("BANC", "FAFB")) {
    x <- d[d$dataset == ds & d$density > 0, ]; x$grp <- ifelse(x$class %in% c("ORN", "HRN", "TRN"), "RN", x$class)
    s <- tapply(log10(x$density), x$grp, stats::sd)
    put(sprintf("s15al_ln_sd_%s", tolower(ds)), f2(s[["LN"]]), sprintf("SD of log10 DCV density over antennal lobe local neurons, %s.", ds))
    put(sprintf("s15al_rn_sd_%s", tolower(ds)), f2(s[["RN"]]), sprintf("The same over receptor neurons (pooled olfactory, hygro-, thermosensory), %s.", ds))
  }
  # (d) LN types
  # CELL types: connectivity types (`_` + lower-case letter) pooled, as in panel_al_ln_types (ASB 2026-11-02)
  dl <- d[d$class == "LN" & d$density > 0, ]; dl$cell_type <- sub("_[a-z]$", "", dl$cell_type)
  t <- stats::aggregate(density ~ dataset + cell_type, dl, function(v) if (length(v) >= 2) stats::median(v) else NA)
  w <- stats::reshape(t, idvar = "cell_type", timevar = "dataset", direction = "wide"); w <- w[stats::complete.cases(w), ]
  # (e) dendrite vs axon, paired over neurons
  b <- r[!is.na(r$f_outside_al) & !is.na(r$pn_sub), ]
  put("dcv_presence_pn_dend_axon_p", fp(stats::wilcox.test(b$f, b$f_outside_al, paired = TRUE)$p.value),
      "Paired Wilcoxon P, per projection neuron, DCV-loaded share of dendritic (antennal lobe) against axonal presynapses.")
  # (f) receptor-neuron fold, neurons resampled
  e <- new.env(); sys.source("R/figures/panels_al_dcv_questions.R", envir = e)
  fz <- e$al_rn_fold(tibble::as_tibble(r))
  put("dcv_presence_rn_fold_lo", sprintf("%.1f", fz$lo), "FAFB antennal lobe: lower bound of the 95% interval (2,000 resamples of projection neurons) of the fold by which receptor neurons' share of DCV-loaded projection-neuron dendritic presynapses exceeds their share of all such presynapses. Legend.")
  put("dcv_presence_rn_fold_hi", sprintf("%.1f", fz$hi), "FAFB antennal lobe: upper bound of the 95% interval (2,000 resamples of projection neurons) of the fold by which receptor neurons' share of DCV-loaded projection-neuron dendritic presynapses exceeds their share of all such presynapses. Legend.")
  # (g, h) per-PN enrichment at BH q < 0.05
  tt <- r[!is.na(r$E), ]
  put("dcv_presence_pn_enriched_q_n", sum(tt$q_hi < 0.05), "FAFB antennal lobe: testable projection neurons (at least 10 dendritic presynapses onto receptor neurons and onto others) whose receptor-neuron enrichment of DCV-loaded presynapses exceeds a windowed spatial null at BH q < 0.05. Legend.")
  gg <- tt[!is.na(tt$glomerulus) & tt$q_hi < 0.05, ]
  m6 <- tt[tt$glomerulus %in% "DM6", ]
  # (i) LN DCV-poor glomeruli, BH over every test
  u <- unique(g[, c("id", "n_al", "n_placed")])
})
