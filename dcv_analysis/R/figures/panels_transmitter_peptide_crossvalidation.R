# =============================================================================
# Transmitter class x peptidergic capacity, transcriptome arm: COMPUTE HELPERS ONLY
# -----------------------------------------------------------------------------
# Kept for R/text/numbers.R (np_<transmitter>_frac, via .tx_np_fractions in
# R/text/numbers_orphan_panels.R) and R/analysis/transmitter_np_enrichment.R (removed in aeac5733bf), which both call
# .tx_transmitter_fractions(): the fraction of each transmitter class expressing amon in the Allen
# et al. 2026 adult brain, depth-matched.
#
#   source("R/figures/panels_transmitter_peptide_crossvalidation.R"); .tx_transmitter_fractions()
# =============================================================================
source("R/startup/load_light.R")
suppressMessages({ library(dplyr); library(readr) })

# Allen per-cell caches, written by R/analysis/allen_brain_peptides.R. DET_CACHE: detection
# (det_*) and depth-matched detection (ds_*); EXPR_CACHE: log1p counts-per-10k (expr_*).
# Do not use allen_transmitter_peptide_brain.csv: it encodes the retired one-marker amine call.
DET_CACHE  <- dcv_ext("allen_et_al_2026", "allen_percell_brain.csv.gz")
EXPR_CACHE <- dcv_ext("allen_et_al_2026", "allen_percell_expr_brain.csv.gz")

# ---------------------------------------------------------------------------
# Transcriptome arm, computed from the per-cell caches
# ---------------------------------------------------------------------------
# Aminergic identity needs TWO markers (review by Meet, 2026-08-30): Vmat plus the synthesis gene
# (ple DA, Trh 5-HT, Tbh OA; Tdc2 alone marks tyramine), each at >= 2 observed reads, above the
# ambient-RNA range. Fast classes keep the published one-marker rule (>= 1 read). The Vmat+Tdc2
# variant and the retired one-marker calls are returned as `variants`.
# Thresholds are on observed READS, recovered from the log1p CP10K cache as expm1(x)*nUMI/1e4
# (asserted near-integer). Amine membership uses raw reads (a 2-read call cannot survive
# depth-thinning); only the peptide-detection fraction is depth-matched.
TX_FAST_MARKERS  <- c(acetylcholine = "VAChT", gaba = "Gad1", glutamate = "VGlut")
TX_AMINE_SYNTH   <- c(dopamine = "ple", serotonin = "Trh", octopamine = "Tbh")
TX_AMBIENT_READS <- 2

.tx_transmitter_fractions <- function() {
  # Returns list(classes, variants, n_peptide_genes). No fallback to the retired CSV.
  for (f in c(DET_CACHE, EXPR_CACHE)) if (!file.exists(f))
    stop("transmitter cross-validation: ", f, " is ABSENT and there is no acceptable ",
         "fallback -- the pre-aggregated allen_transmitter_peptide_brain.csv uses the ",
         "retired one-marker aminergic call. Regenerate the cache with ",
         "Rscript R/analysis/allen_brain_peptides.R.")
  det <- readr::read_csv(DET_CACHE, show_col_types = FALSE, progress = FALSE)
  mk  <- unique(c(unname(TX_FAST_MARKERS), unname(TX_AMINE_SYNTH), "Vmat", "Tdc2"))
  ex  <- readr::read_csv(EXPR_CACHE, show_col_types = FALSE, progress = FALSE,
                         col_select = dplyr::all_of(c("cell_id", "nUMI", paste0("expr_", mk))))
  stopifnot(identical(det$cell_id, ex$cell_id))   # same producer, same pass, same order

  # Peptidergic = amon detected (ASB, 2026-09-15): the convertase every precursor needs, the same
  # rule figure 2(b) calibrates on, rather than >= 1 read of any of the 52 panel genes.
  TX_RULE_GENE <- "amon"
  .hit <- intersect(paste0("det_", TX_RULE_GENE), names(det))
  pep_det <- .hit
  pep_ds  <- intersect(paste0("ds_",  TX_RULE_GENE), names(det))
  if (!length(pep_det))
    stop("transmitter cross-validation: no `det_", TX_RULE_GENE, "` column in ", DET_CACHE,
         " -- the amon rule (ASB, 2026-09-15) cannot be applied. Rebuild the detection cache ",
         "with amon in the gene set rather than falling back to the 52-gene permissive rule, ",
         "which answers a different question and would not announce itself in the output.")
  if (!length(pep_ds))
    stop("transmitter cross-validation: `ds_", TX_RULE_GENE, "` (depth-matched) missing in ",
         DET_CACHE, "; the panel's single-cell fractions must be depth-matched.")
  any_pep    <- Reduce(`|`, lapply(pep_det, function(cc) det[[cc]]))
  any_pep_ds <- Reduce(`|`, lapply(pep_ds,  function(cc) det[[cc]]))

  # Observed read counts from the normalised cache; stop if not near-integer (wrong units).
  cnt <- function(g) {
    k <- expm1(ex[[paste0("expr_", g)]]) * ex$nUMI / 1e4
    if (max(abs(k - round(k)), na.rm = TRUE) >= 0.5)
      stop("count recovery from ", EXPR_CACHE, " is not near-integer for ", g,
           " -- the cache's units are not the expected log1p CP10K; refusing to threshold.")
    round(k)
  }
  vmat <- cnt("Vmat")

  row_of <- function(transmitter, marker_lab, in_class, in_class_ds) data.frame(
    transmitter = transmitter, marker = marker_lab,
    n_cells = sum(in_class),
    frac_any_peptide = mean(any_pep[in_class]),
    n_cells_ds = sum(in_class_ds),
    frac_any_peptide_ds = if (sum(in_class_ds)) mean(any_pep_ds[in_class_ds]) else NA_real_)

  fast <- dplyr::bind_rows(lapply(names(TX_FAST_MARKERS), function(cl) {
    g <- TX_FAST_MARKERS[[cl]]
    row_of(cl, sprintf("%s (>=1 read)", g),
           cnt(g) >= 1, det[[paste0("ds_", g)]] & det$depth_matched)
  }))
  amine_row <- function(cl, g) {
    in_class <- vmat >= TX_AMBIENT_READS & cnt(g) >= TX_AMBIENT_READS
    row_of(cl, sprintf("%s+Vmat (>=%d reads each)", g, TX_AMBIENT_READS),
           in_class, in_class & det$depth_matched)
  }
  amines <- dplyr::bind_rows(lapply(names(TX_AMINE_SYNTH), function(cl)
    amine_row(cl, TX_AMINE_SYNTH[[cl]])))

  # Cross-checks, returned as `variants`: the Vmat+Tdc2 (tyramine/octopamine)
  # variant, and the retired one-marker >=1-read calls for all three amines.
  variants <- dplyr::bind_rows(
    amine_row("octopamine (Tdc2 variant)", "Tdc2"),
    lapply(names(TX_AMINE_SYNTH), function(cl) {
      g <- TX_AMINE_SYNTH[[cl]]; g1 <- if (cl == "octopamine") "Tdc2" else g
      in_class <- cnt(g1) >= 1
      row_of(paste0(cl, " (retired 1-marker rule)"), sprintf("%s (>=1 read)", g1),
             in_class, det[[paste0("ds_", g1)]] & det$depth_matched)
    }))
  list(classes = dplyr::bind_rows(fast, amines), variants = variants,
       n_peptide_genes = length(pep_det))
}
