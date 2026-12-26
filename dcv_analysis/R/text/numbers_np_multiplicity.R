# --- Neuropeptide precursor genes per neuropeptidergic neuron, Allen adult central brain ---------------------------
# Backs the Figure 2 Results sentence "most neuropeptidergic neurons probably express several neuropeptides" and its Methods.
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row).
# Isolated run (writes the rows it would append, touches nothing else):
#   Rscript -e 'source("R/text/numbers_np_multiplicity.R")'   -> data/derived/np_multiplicity/numbers_np_multiplicity_rows.csv
# Input: data/derived/np_multiplicity/np_multiplicity_summary.csv (python/single_cell/np_multiplicity_allen.py). Skips with a warning when absent.
.npm_isolated <- !exists("df") || !exists("add_row")
if (.npm_isolated) {
  df <- data.frame(name = character(), value = character(), type = character(), description = character())
  add_row <- function(df, name, val, type = "auto", desc = "") rbind(df, data.frame(name = name, value = as.character(val), type = type, description = desc))
}
local({
  f <- "data/derived/np_multiplicity/np_multiplicity_summary.csv"
  if (!file.exists(f)) { warning("numbers_np_multiplicity: ", f, " ABSENT -- rows SKIPPED", call. = FALSE); return(invisible()) }
  S <- utils::read.csv(f, stringsAsFactors = FALSE)
  g <- function(arm, col) { v <- S[[col]][S$arm == arm]; stopifnot(length(v) == 1); v }
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  big <- function(v) format(round(as.numeric(v)), big.mark = ",", trim = TRUE); pc <- function(v) sprintf("%.0f%%", 100 * as.numeric(v))
  put("np_multi_panel_genes", g("main", "n_genes_panel"), "Neuropeptide precursor genes of data/reference/np_gene_panel.csv present in the Allen per-cell cache. Allen et al. 2026 adult central brain; data/derived/np_multiplicity/np_multiplicity_summary.csv (python/single_cell/np_multiplicity_allen.py). Results; Methods.")
  put("np_multi_neurons", big(g("main", "n_neurons")), "Neurons in the atlas cache (Kenyon cells excluded). Allen et al. 2026 adult central brain; data/derived/np_multiplicity/np_multiplicity_summary.csv (python/single_cell/np_multiplicity_allen.py). Results; Methods.")
  put("np_any_ge2_adult_brain_frac", pc(g("main", "n_np") / g("main", "n_neurons")), "Percentage of neurons in the Allen et al. 2026 adult central-brain atlas (Kenyon cells excluded) with at least 2 reads of at least 1 of the 52 curated neuropeptide precursor genes. Allen et al. 2026 adult central brain; data/derived/np_multiplicity/np_multiplicity_summary.csv (python/single_cell/np_multiplicity_allen.py). Results.")
  # Stricter read cutoff for the same neurons (python/single_cell/np_read_cutoff_allen.py); its 2-read row equals the 63% row above.
  fr <- "data/derived/np_multiplicity/np_any_by_read_cutoff.csv"
  if (!file.exists(fr)) warning("numbers_np_multiplicity: ", fr, " ABSENT -- np_any_ge5_adult_brain_frac SKIPPED", call. = FALSE) else {
    R <- utils::read.csv(fr)
    stopifnot(abs(R$all_genes[R$min_reads == 2] - g("main", "n_np") / g("main", "n_neurons")) < 1e-6)
    put("np_any_ge5_adult_brain_frac", pc(R$all_genes[R$min_reads == 5]), "Percentage of neurons in the Allen et al. 2026 adult central-brain atlas (Kenyon cells excluded) with at least 5 reads of at least 1 of the 52 curated neuropeptide precursor genes, the stricter cutoff beside np_any_ge2_adult_brain_frac. data/derived/np_multiplicity/np_any_by_read_cutoff.csv (python/single_cell/np_read_cutoff_allen.py). Results.")
  }
  put("np_multi_np_neurons", big(g("main", "n_np")), "Neurons with >= 1 precursor gene at >= 2 reads. Allen et al. 2026 adult central brain; data/derived/np_multiplicity/np_multiplicity_summary.csv (python/single_cell/np_multiplicity_allen.py). Results; Methods.")
  put("np_multi_frac", pc(g("main", "frac_multi_of_np")), "Of neurons with >= 1 precursor gene at >= 2 reads, the share with >= 2 different precursor genes at >= 2 reads. Allen et al. 2026 adult central brain; data/derived/np_multiplicity/np_multiplicity_summary.csv (python/single_cell/np_multiplicity_allen.py). Results; Methods.")
  put("np_multi_three_frac", pc(g("main", "frac_three_of_np")), "Percentage neurons with at least 1 neuropeptide precursor gene detected at 2 or more reads, the percentage with 3 or more different precursor genes at 2 or more reads, in the Allen et al. 2026 adult central brain single-cell atlas, Kenyon cells excluded. Results; Methods.")
  put("np_multi_frac_shallow_quarter", pc(g("depth_q1", "frac_multi_of_np")), "Percentage, among the quarter of neurons with the fewest UMIs, neurons with at least 1 neuropeptide precursor gene detected at 2 or more reads, the percentage with 2 or more different precursor genes at 2 or more reads, in the Allen et al. 2026 adult central brain single-cell atlas, Kenyon cells excluded. Results; Methods.")
  put("np_multi_frac_deep_quarter", pc(g("depth_q4", "frac_multi_of_np")), "Percentage, among the quarter of neurons with the most UMIs, neurons with at least 1 neuropeptide precursor gene detected at 2 or more reads, the percentage with 2 or more different precursor genes at 2 or more reads, in the Allen et al. 2026 adult central brain single-cell atlas, Kenyon cells excluded. Results; Methods.")
  put("np_multi_frac_rule", pc(g("rule", "frac_multi_of_np")), "Percentage, among neurons that also detect amon, svr and Cadps, neurons with at least 1 neuropeptide precursor gene detected at 2 or more reads, the percentage with 2 or more different precursor genes at 2 or more reads, in the Allen et al. 2026 adult central brain single-cell atlas, Kenyon cells excluded. Results; Methods.")
  put("np_multi_frac_no_nplp1", pc(g("no_Nplp1", "frac_multi_of_np")), "Percentage neurons with at least 1 neuropeptide precursor gene detected at 2 or more reads, the percentage with 2 or more different precursor genes at 2 or more reads, with Nplp1 left out of the gene panel, in the Allen et al. 2026 adult central brain single-cell atlas, Kenyon cells excluded. Results; Methods.")
  put("np_multi_frac_one_read", pc(g("one_read", "frac_multi_of_np")), "Percentage of neurons with at least 1 neuropeptide precursor gene detected at 1 or more reads that have 2 or more different precursor genes at 1 or more reads (an upper bound inflated by ambient RNA), in the Allen et al. 2026 adult central brain single-cell atlas, Kenyon cells excluded. Results; Methods.")
  put("np_multi_frac_depth_matched", pc(g("depth_matched", "frac_multi_of_np")), "Percentage neurons with at least 1 neuropeptide precursor gene detected at 2 or more reads, the percentage with 2 or more different precursor genes at 2 or more reads, after downsampling every cell to a common sequencing depth, in the Allen et al. 2026 adult central brain single-cell atlas, Kenyon cells excluded. Results; Methods.")
  put("np_multi_frac_independent", pc(g("main", "frac_multi_expected_independent")), "Percentage neurons with at least 1 neuropeptide precursor gene detected at 2 or more reads, the percentage with 2 or more different precursor genes at 2 or more reads expected if precursor genes were detected independently at a given depth (permutation within UMI-count deciles), in the Allen et al. 2026 adult central brain single-cell atlas, Kenyon cells excluded. Results; Methods.")
})
if (.npm_isolated) {
  utils::write.csv(df, "data/derived/np_multiplicity/numbers_np_multiplicity_rows.csv", row.names = FALSE)
  print(df[, 1:2], row.names = FALSE)
}
