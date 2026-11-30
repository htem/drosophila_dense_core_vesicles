# functions.R -- shared helpers for the full start-up (startup.R): mesh transforms, peptide-string
# cleaning, single-cell enrichment against the atlas background, and the cell-type name rule.
# Not sourced by load_light.R.

# Transform a mesh / list of meshes through a registration (S3 methods for nat::xform)
xform.mesh3d <- function(mesh3d, reg = reg){
  points = t(mesh3d$vb)[,1:3]
  nat::xyzmatrix(mesh3d)  = nat::xformpoints(reg = reg,
                                             points = points, transformtype = c("warp"), direction = NULL, FallBackToAffine = FALSE)
  mesh3d
}
xform.shapelist <- function(shapelist, reg = reg){
  shapelist.transformed = lapply(shapelist,xform.mesh3d, reg = reg)
  class(shapelist.transformed) = c("shape3d","shapelist3d")
  shapelist.transformed
}

# hemibrainr's majority-transmitter helper, kept on the full start-up path
top_nt <- hemibrainr:::top_nt

# Peptide string ("a, b; c") in -> sorted, de-duplicated peptide names out, with fast
# transmitters, "-negative" labels and NA removed
clean_peptides <- function(x) {
  fast_nts <- c("acetylcholine", "gaba", "glutamate",
                "dopamine", "serotonin", "octopamine",
                "nitric oxide", "histamine", "tyramine", "glycine",
                "acetylcholine-negative", "gaba-negative", "glutamate-negative",
                "dopamine-negative", "serotonin-negative", "octopamine-negative",
                "nitric oxide-negative", "histamine-negative", "tyramine-negative",
                "glycine-negative", "no small-molecule transmitters", "negative",
                "bursicon-negative", "neuropeptides-negative", "neuropeptide-negative", "NA")
  words <- unlist(strsplit(x, ",|;"))
  words <- trimws(words)
  words <- words[!words %in% c("", " ", "NA")]
  words <- words[!words %in% fast_nts]
  # Spab and Nplp1 are out of the ground truth (ASB, 2026-08-31). This is the ground-truth
  # annotation only: Nplp1 stays in the scRNA-seq gene panel. (dcv-segmentation still uses them.)
  words <- words[!tolower(words) %in% c("spab", "nplp1")]
  paste(sort(unique(words)), collapse = ", ")
}

# --- FCA prevalence -> enrichment against the whole atlas
# Prevalence (% of cells expressing) mostly reflects how detectable a transcript is, so panels show
# fold enrichment over the whole-atlas rate as the primary encoding. The background comes from the
# SAME atlas (body or head) as the foreground: the join is on (atlas, gene).
# fca_np_background.csv is written by python/single_cell/fca_np_background.py.
FCA_BG <- "data/derived/single_cell/fca_np_background.csv"

#' Attach whole-atlas background prevalence and fold enrichment.
#'
#' @param d the panel's long table; needs `gene`, `frac_pos` and an atlas column.
#' @param atlas_col name of the column naming the atlas ("tissue" in both current tables).
#' @return `d` with `frac_pos_background`, `fold_enrichment` and `log2_enrichment`.
fca_add_enrichment <- function(d, atlas_col = "tissue") {
  if (!file.exists(FCA_BG))
    stop("fca_add_enrichment: ", FCA_BG, " ABSENT. Run python/single_cell/fca_np_background.py. ",
         "Refusing to fall back to raw prevalence: that is the metric this function exists ",
         "to replace, and a panel that silently drew it would look exactly like one that ",
         "did not.")
  bg <- readr::read_csv(FCA_BG, show_col_types = FALSE)
  out <- d %>%
    dplyr::mutate(.atlas = as.character(.data[[atlas_col]])) %>%
    dplyr::left_join(bg %>% dplyr::select(.atlas = atlas, gene, frac_pos_background),
                     by = c(".atlas", "gene"))

  miss <- unique(out$gene[is.na(out$frac_pos_background)])
  if (length(miss))
    warning("fca_add_enrichment: no whole-atlas background for ", length(miss), " gene(s): ",
            paste(miss, collapse = ", "), ". They carry NA enrichment and must draw as an ",
            "explicit gap, never as zero -- a missing denominator is not an absence of signal.")

  out %>%
    dplyr::mutate(
      # No background detection -> NA, not Inf (Inf would plot as the strongest enrichment)
      fold_enrichment = ifelse(frac_pos_background > 0, frac_pos / frac_pos_background, NA_real_),
      log2_enrichment = log2(fold_enrichment)) %>%
    dplyr::select(-.atlas)
}

#' Colour-bar breaks for a log2 enrichment fill, from the data: list(brk, lab).
#' Breaks outside the fill limits are dropped silently by ggplot, so the outer breaks are placed
#' symmetric at a round fold about 70% of the way out (also keeps one outlier from setting them).
.fca_bar_breaks <- function(x) {
  r <- max(abs(range(x, na.rm = TRUE, finite = TRUE)))
  if (!is.finite(r) || r <= 0) return(list(brk = 0, lab = "1x"))
  e <- max(2, 2 * floor(0.7 * r / 2))
  list(brk = c(-e, 0, e), lab = paste0(c(signif(2^-e, 2), 1, signif(2^e, 2)), "x"))
}

#' Cell type from a connectivity type: strip a trailing `_` + ONE lower-case letter (ASB,
#' 2026-09-28: vignettes use cell types). `ANXXX202_b` -> `ANXXX202`. Upper-case suffixes
#' (`EN00B008_T2`, `m_NSC_DMS`) and letters without an underscore (`SMP361b`) are kept.
#' Pooling changes counts, so apply it before counting, not just for labels.
dcv_cell_type <- function(x) sub("_[a-z]$", "", x)
