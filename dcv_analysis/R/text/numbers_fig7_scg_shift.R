# --- Which senses each shared connectivity group (SCG) moves drive toward (Figure 7e, f; ASB 2026-11-22) ---------------------------
# Backs the Results section "DCV-rich groups could turn their targets toward the senses that drive them", the Figure 7 legend and
# the Methods sentences on the alignment test.
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row).
# Isolated run (writes the rows it would append, touches nothing else):
#   Rscript -e 'source("R/text/numbers_fig7_scg_shift.R")'   -> data/derived/numbers_fig7_scg_shift_rows.csv
# Inputs: data/derived/fig7_scg_shift_stats.csv, fig7_scg_shift_examples.csv (python/influence/fig7_scg_shift_summary.py). Skips with a warning
# when absent.
.f7s_isolated <- !exists("df") || !exists("add_row")
if (.f7s_isolated) {
  df <- data.frame(name = character(), value = character(), type = character(), description = character())
  add_row <- function(df, name, val, type = "auto", desc = "") rbind(df, data.frame(name = name, value = as.character(val), type = type, description = desc))
}
local({
  fs <- "data/derived/fig7_scg_shift_stats.csv"; fe <- "data/derived/fig7_scg_shift_examples.csv"
  if (!file.exists(fs) || !file.exists(fe)) { warning("numbers_fig7_scg_shift: ", fs, " or ", fe, " ABSENT -- rows SKIPPED", call. = FALSE); return(invisible()) }
  S <- utils::read.csv(fs, stringsAsFactors = FALSE); E <- utils::read.csv(fe, stringsAsFactors = FALSE)
  g <- function(k) { v <- S$value[S$key == k]; stopifnot(length(v) == 1); as.numeric(v) }
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  int <- function(v) format(round(v), big.mark = ",", trim = TRUE); pc <- function(v) sprintf("%.0f%%", v)
  put("scg_shift_targets_n", int(g("n_targets")), "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), with the synaptic partners of each shared connectivity group (SCG) of DCV-rich cell types gained by a factor of 1.34: number of target groups (effector and central readout groups) whose sensory drive is followed. Results; Methods.")
  put("scg_shift_senses_n", int(g("n_senses")), "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), with the synaptic partners of each shared connectivity group (SCG) of DCV-rich cell types gained by a factor of 1.34: number of sensory channels (body parts) in the analysis. Results; Methods.")
  put("scg_shift_aligned_n", int(g("alignment_n_positive")), "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), with the synaptic partners of each shared connectivity group (SCG) of DCV-rich cell types gained by a factor of 1.34: number of SCGs whose mean shift in drive per sense correlates positively with the specificity of their own sensory input (both centered over SCGs). Results; Methods.")
  put("scg_shift_alignment_rho", sprintf("%.2f", g("alignment_matched_median")), "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), with the synaptic partners of each shared connectivity group (SCG) of DCV-rich cell types gained by a factor of 1.34: median over senses of the Spearman correlation between an SCG's sensory input specificity and its own mean shift in drive. Results; Methods.")
  put("scg_shift_alignment_mismatched_rho", sprintf("%.2f", g("alignment_mismatched_median")), "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), with the synaptic partners of each shared connectivity group (SCG) of DCV-rich cell types gained by a factor of 1.34: median, over ordered pairs of different SCGs, of the Spearman correlation between one SCG's sensory input specificity and another SCG's mean shift in drive. Results; Methods.")
  put("scg_shift_alignment_p", format(signif(g("alignment_perm_p"), 1), scientific = FALSE), "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), with the synaptic partners of each shared connectivity group (SCG) of DCV-rich cell types gained by a factor of 1.34: permutation P (10,000 shuffles of which SCG's inputs pair with which SCG's shifts) for the mean correlation between an SCG's input specificity and its own shift. Results; Methods.")
  put("scg_shift_pairs_under_1pp_pct", pc(g("pairs_under_1pp_pct")), "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), with the synaptic partners of each shared connectivity group (SCG) of DCV-rich cell types gained by a factor of 1.34: percentage of SCG-target pairs in which less than 1% of the target's sensory drive moves. Results; Methods.")
  put("scg_shift_cx_largest_n", int(g("n_scg_largest_at_cx")), "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), with the synaptic partners of each shared connectivity group (SCG) of DCV-rich cell types gained by a factor of 1.34: number of SCGs whose largest effect is on central complex input or output neurons. Results; Methods.")
  put("scg_shift_target_mix_rho", sprintf("%.2f", g("target_effective_senses_rho")), "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), with the synaptic partners of each shared connectivity group (SCG) of DCV-rich cell types gained by a factor of 1.34: Spearman correlation across target groups between the effective number of senses driving a target at baseline and the mean drive moved at that target. Results; Methods.")
  put("screen_types_solved", int(g("screen_types_solved")), "DCV-rich BANC cell types solved in the per-cell-type screen: screened, with partners, stable.")
  put("screen_types_under_0p1_pct", pc(g("screen_types_under_0p1_pct")), "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), among DCV-rich cell types solved in the per-cell-type screen (screened, with partners, stable), the percentage whose partners, gained by a factor of 1.34, move less than 0.1% of central-brain sensory drive. Results; Methods.")
  slug <- c("CX output" = "cxout", "CX input" = "cxin", "circadian neurons" = "clock", "corpus_allatum (visceral)" = "ca", "crop (motor)" = "crop", "PAM DANs" = "pam",
            "retrocerebral_complex (visceral)" = "rcc", "reproductive_tract (visceral)" = "repro")
  target <- c("CX output" = "central complex output neurons", "CX input" = "central complex input neurons", "circadian neurons" = "circadian clock neurons",
              "corpus_allatum (visceral)" = "visceral neurons of the corpus allatum", "crop (motor)" = "crop motor neurons", "PAM DANs" = "PAM dopaminergic neurons",
              "retrocerebral_complex (visceral)" = "visceral neurons of the retrocerebral complex", "reproductive_tract (visceral)" = "visceral neurons of the reproductive tract")
  sens <- c(antenna = "antenna", retina = "retina", middle_leg = "midleg", anterior_digestive_tract = "enteric", pharynx = "pharynx", abdomen = "abdomen")
  for (i in seq_len(nrow(E))) {
    stopifnot(E$effector[i] %in% names(slug), E$sensory[i] %in% names(sens))
    nm <- sprintf("scg_shift_%s_%s_%s", tolower(E$cluster[i]), sens[[E$sensory[i]]], slug[[E$effector[i]]])
    d <- function(when) sprintf(paste(
      "In a BANC influence model (unsigned, all sensory channels silenced except the one stimulated), percentage of the sensory drive",
      "to %s that comes from the %s, %s the synaptic partners of shared connectivity group %s (%s) are gained by a factor of 1.34.",
      "Results; legend."), target[[E$effector[i]]], gsub("_", " ", E$sensory[i]), when, E$cluster[i], E$cluster_name[i])
    df <<- add_row(df, paste0(nm, "_before"), pc(E$before_pct[i]), "auto", d("before"))
    df <<- add_row(df, paste0(nm, "_after"), pc(E$after_pct[i]), "auto", d("after"))
  }
})
if (.f7s_isolated) {
  utils::write.csv(df, "data/derived/numbers_fig7_scg_shift_rows.csv", row.names = FALSE)
  print(df[, 1:2], row.names = FALSE)
}
