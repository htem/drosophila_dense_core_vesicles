# --- DCVs in the antennal lobe: the numbers the Results paragraph quotes (ASB, 2026-10-24). Sourced by
# R/text/numbers.R (local = TRUE). From data/derived/al/* (R/analysis/al_dcv_questions.R); supplement
# figure_3_supplement_al() (provisional S26, cited in the Doc as "Figure S[AL]"). Receptor neurons are the
# olfactory, hygrosensory and thermosensory receptor neurons, pooled. A missing table SKIPS the rows.
local({
  fs <- c(d = "data/derived/al/al_dcv_neuron_density.csv", r = "data/derived/al/al_pn_rn_dcv_synapse.csv", g = "data/derived/al/al_ln_glomerulus_dcv.csv")
  if (!all(file.exists(fs))) { warning("numbers_antennal_lobe: missing ", paste(fs[!file.exists(fs)], collapse = ", "), " -- rows skipped"); return(invisible()) }
  d <- utils::read.csv(fs[["d"]], stringsAsFactors = FALSE); r <- utils::read.csv(fs[["r"]], stringsAsFactors = FALSE)
  g <- utils::read.csv(fs[["g"]], stringsAsFactors = FALSE)
  d$grp <- ifelse(d$class %in% c("ORN", "HRN", "TRN"), "RN", d$class)
  nm <- c(RN = "receptor", PN = "projection", LN = "local")
  for (ds in c("BANC", "FAFB")) for (k in names(nm))
    df <<- add_row(df, sprintf("al_%s_density_%s", tolower(k), tolower(ds)),
                   sprintf("%.2f", stats::median(d$density[d$dataset == ds & d$grp == k])), "auto",
                   sprintf("Median neuropeptidergic whole-cell DCVs per micrometre of cable, antennal lobe %s neurons, %s. Results, antennal lobe paragraph; S[AL]a.", nm[[k]], ds))
  b <- r[!is.na(r$f_outside_al), ]
  df <<- add_row(df, "al_pn_n", as.character(nrow(r)), "auto", "FAFB projection neurons with >= 30 antennal-lobe presynapses. Results; S[AL]d.")
  tab <- colSums(r[, c("n_syn_al", "n_to_rn", "n_dcvpos", "n_dcvpos_rn")])
  t <- r[!is.na(r$E), ]
  df <<- add_row(df, "al_pn_testable_n", as.character(nrow(t)), "auto",
                 "FAFB antennal-lobe projection neurons testable for receptor-neuron enrichment: at least 10 dendritic presynapses onto receptor neurons and at least 10 onto other partners, with a DCV-loaded presynapse share above 0 and below 1. Results; antennal lobe supplementary figure, panel f.")
  m6 <- t[t$glomerulus %in% "DM6", ]
})
