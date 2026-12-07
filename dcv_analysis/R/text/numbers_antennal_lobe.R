# --- DCVs in the antennal lobe: the numbers the Results paragraph quotes. Sourced by
# R/text/numbers.R (local = TRUE). Receptor neurons are the olfactory, hygrosensory and thermosensory receptor neurons,
# pooled. A missing table SKIPS the rows.
# The class densities are the medians of the table the density panel draws (cell_dcv_s13v3_al_density_combined):
# data/derived/al_tbar_load/al_tbar_load_density_neurons.csv (R/analysis/al_tbar_load_density.R: NP-DCVs on the active call
# over cable). data/derived/al/al_dcv_neuron_density.csv gives that table its class membership only; its own `density`
# column is another count and is not read here.
local({
  fn <- "data/derived/al_tbar_load/al_tbar_load_density_neurons.csv"
  if (!file.exists(fn)) warning("numbers_antennal_lobe: ", fn, " missing -- al_*_density rows SKIPPED (run R/analysis/al_tbar_load_density.R)", call. = FALSE) else {
    dn <- utils::read.csv(fn, stringsAsFactors = FALSE, colClasses = c(id = "character"))
    dn$grp <- c(RN = "RN", uPN = "PN", mPN = "PN", LN = "LN")[dn$class5]      # centrifugal neurons have no row here
    nm <- c(RN = "receptor", PN = "projection", LN = "local")
    for (ds in c("BANC", "FAFB")) for (k in names(nm)) {
      x <- dn$density[dn$dataset == ds & dn$grp %in% k]
      if (!length(x)) stop("numbers_antennal_lobe: no ", ds, " ", k, " neurons in ", fn)
      df <<- add_row(df, sprintf("al_%s_density_%s", tolower(k), tolower(ds)), sprintf("%.2f", stats::median(x)), "auto",
                     sprintf("Median NP-DCVs per micrometer of cable over the %s antennal lobe %s neurons with cable, %s (cable and NP-DCVs outside the cell-body zone; the neurons of the antennal lobe density panel, cell_dcv_s13v3_al_density_combined). %s.", format(length(x), big.mark = ","), nm[[k]], ds, fn))
    }
  }
  fs <- c(d = "data/derived/al/al_dcv_neuron_density.csv", r = "data/derived/al/al_pn_rn_dcv_synapse.csv", g = "data/derived/al/al_ln_glomerulus_dcv.csv")
  if (!all(file.exists(fs))) { warning("numbers_antennal_lobe: missing ", paste(fs[!file.exists(fs)], collapse = ", "), " -- rows skipped"); return(invisible()) }
  d <- utils::read.csv(fs[["d"]], stringsAsFactors = FALSE); r <- utils::read.csv(fs[["r"]], stringsAsFactors = FALSE)
  g <- utils::read.csv(fs[["g"]], stringsAsFactors = FALSE)
  b <- r[!is.na(r$f_outside_al), ]
  df <<- add_row(df, "al_pn_n", as.character(nrow(r)), "auto", "FAFB projection neurons with >= 30 antennal-lobe presynapses. Results; S[AL]d.")
  tab <- colSums(r[, c("n_syn_al", "n_to_rn", "n_dcvpos", "n_dcvpos_rn")])
  t <- r[!is.na(r$E), ]
  df <<- add_row(df, "al_pn_testable_n", as.character(nrow(t)), "auto",
                 "FAFB antennal-lobe projection neurons testable for receptor-neuron enrichment: at least 10 dendritic presynapses onto receptor neurons and at least 10 onto other partners, with a DCV-loaded presynapse share above 0 and below 1. Results; antennal lobe supplementary figure, panel f.")
  m6 <- t[t$glomerulus %in% "DM6", ]
})
# --- Projection neurons: cell types in the connectome and neuropeptide transcripts in two single-cell atlases (Results, antennal lobe).
# Until 4 December 2026 these six rows had no code and were carried forward from the Sheet (their block, numbers_f3r_pn_np.R, left in
# the release cut of 24 November). The type count is made from the metadata; the atlas rows from the two summary tables of
# 10 November 2026, restored to data/derived/single_cell/al_pn_np_{allen,xie}.csv (PROVENANCE.tsv: external atlases, the producer
# python/f3r_pn_np_expression.py is in history at 9a0b31daf3^). Each restored row reproduced the carried value.
local({
  pool <- function(x) sub("_[a-z]$", "", x)
  u <- fafb.meta[fafb.meta$cell_class %in% "antennal_lobe_projection_neuron" & fafb.meta$cell_sub_class %in% "uniglomerular_projection_neuron" &
                   !is.na(fafb.meta$cell_type) & nzchar(as.character(fafb.meta$cell_type)), ]
  ty <- pool(as.character(u$cell_type)); sc <- tapply(!is.na(u$soma_dcv_density) & u$soma_dcv_density > 0, ty, any)
  if (!length(sc)) stop("numbers_antennal_lobe: no FAFB uniglomerular projection neuron in fafb.meta")
  df <<- add_row(df, "al_pn_types_upn_fafb", as.character(length(sc)), "auto", sprintf(
    "FAFB: uniglomerular antennal-lobe projection neuron cell types (connectivity types pooled); %d of them have a neuron with a cell-body DCV score. Results, antennal lobe paragraph.", sum(sc)))
  fs <- c(allen = "data/derived/single_cell/al_pn_np_allen.csv", xie = "data/derived/single_cell/al_pn_np_xie.csv")
  if (!all(file.exists(fs))) { warning("numbers_antennal_lobe: missing ", paste(fs[!file.exists(fs)], collapse = ", "), " -- al_pn_allen_* / al_pn_xie_* rows SKIPPED", call. = FALSE); return(invisible()) }
  AL <- utils::read.csv(fs[["allen"]], stringsAsFactors = FALSE); XI <- utils::read.csv(fs[["xie"]], stringsAsFactors = FALSE)
  one <- function(d, k) { stopifnot(sum(k) == 1); d[which(k), ] }
  pc <- function(x) sprintf("%.0f", 100 * x); big <- function(v) format(v, big.mark = ",", trim = TRUE)
  p <- one(AL, AL$gene == "Proc"); a <- one(AL, AL$gene == "amon"); x <- one(XI, XI$group == "all adult PNs" & XI$gene == "Proc")
  df <<- add_row(df, "al_pn_allen_pn_cells", big(p$n_pn), "auto", "Allen et al. 2026 central-brain single-cell atlas (Kenyon cells excluded): cells inferred from markers to be antennal-lobe projection neurons, the Oaz-expressing subcluster minus its marker-negative sub-clusters; names are inferred, not given by the atlas. Results, antennal lobe paragraph.")
  df <<- add_row(df, "al_pn_allen_n_clusters", as.character(p$n_clusters), "auto", "Allen et al. 2026 central-brain single-cell atlas: subclusters with at least 50 cells (inferred projection neurons counted as one) against which projection-neuron gene expression is ranked. Results, antennal lobe paragraph.")
  df <<- add_row(df, "al_pn_allen_proc_pct", pc(p$frac_pn), "auto", "Allen et al. 2026 central-brain single-cell atlas: percentage of cells inferred to be antennal-lobe projection neurons with at least 1 Proc read. Results, antennal lobe paragraph.")
  df <<- add_row(df, "al_pn_allen_amon_rank_mean", as.character(a$rank_mean), "auto", "Allen et al. 2026 central-brain single-cell atlas: rank of the inferred antennal-lobe projection neurons' mean amon expression (CP10K) among subclusters with at least 50 cells (1 = highest). Results, antennal lobe paragraph.")
  df <<- add_row(df, "al_pn_xie_proc_pct", pc(x$frac), "auto", sprintf("Xie et al. single-cell transcriptomes of adult antennal-lobe projection neurons (%s cells): percentage of cells with Proc detected (log2 CPM above 0). Results, antennal lobe paragraph.", big(x$n_cells)))
})
