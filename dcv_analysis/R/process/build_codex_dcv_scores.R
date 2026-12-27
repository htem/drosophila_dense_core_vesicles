#!/usr/bin/env Rscript
# Per-neuron DCV scores for FlyWire Codex: one file per dataset, keyed on the snapshot root id
# (FAFB v783 `root_783`, BANC v888 `root_888`), with whole-cell and soma DCV count, density and the
# within-dataset density percentile. Copied from Table S1 (BANC) and 2 (FAFB), so the
# values match the paper exactly; built by R/process/build_supplemental_data.R.
#   cell_dcv_density = DCV volume / cell volume; soma_dcv_density = DCV volume / soma volume, over
#   the cell-body subset of the whole-cell detections (one detector, one run).
#   soma_np_share = share of the neuron's sampled DCVs the triage network calls neuropeptidergic;
#   soma_np_dcv_density = soma_dcv_density x soma_np_share, the density the DCV-rich threshold is set on;
#   axon_dcv_density = axonal DCVs per cubic micrometre of axon (the basis of the afferent DCV-rich call, as afferent somata
#   lie outside the volume); blank where the neuron has no split skeleton.
#   cell_type_dcv_rich = the neuron's cell type is DCV-rich: cell-type median soma NP-DCV density above the cut, or for
#   afferents the axonal DCV density cut.
#   *_pct = percent of the dataset's scored neurons at or below this density (0-100, 2 decimals).
#   Blank = not measured: soma scores are blank for afferent neurons (and FAFB ascending neurons),
#   whose somata lie outside the volume, and for neurons with no soma score; cell density is blank
#   where the cell volume is missing.
# Output: data/derived/codex/codex_{fafb,banc}_dcv_scores.csv (tracked), copied to
#   gs://brain-and-nerve-cord_exports/dcv/ for Codex.
#   Rscript R/process/build_codex_dcv_scores.R
SD <- c(banc = "manuscript/supplemental_data/table_s1_banc_888_neuron_dcv.csv",
        fafb = "manuscript/supplemental_data/table_s2_fafb_783_neuron_dcv.csv")
ROOT <- c(banc = "root_888", fafb = "root_783")
AXON <- c(banc = "data/banc/banc_888_axonal_dcv_density.csv", fafb = "data/fafb/fafb_783_axonal_dcv_density.csv")
OUT <- "data/derived/codex"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

#' Percent of non-missing values at or below each value; NA stays NA.
pct <- function(x) {
  ok <- !is.na(x)
  out <- rep(NA_real_, length(x))
  out[ok] <- round(100 * stats::ecdf(x[ok])(x[ok]), 2)
  out
}

for (ds in names(SD)) {
  if (!file.exists(SD[[ds]])) stop("build_codex_dcv_scores: ", SD[[ds]], " is absent; run R/process/build_supplemental_data.R first.")
  x <- readr::read_csv(SD[[ds]], show_col_types = FALSE,
                       col_types = readr::cols(root_id = "c", nucleus_id = "c", .default = readr::col_guess()))
  stopifnot(!anyDuplicated(x$root_id), all(grepl("^[0-9]{18}$", x$root_id)))
  ax <- readr::read_csv(AXON[[ds]], col_select = c("id", "dcv_per_um3_axon"), col_types = readr::cols(id = "c", .default = "d"))
  axd <- ax$dcv_per_um3_axon[match(x$root_id, ax$id)]
  out <- data.frame(root = x$root_id,
                    cell_dcv_count = x$dcv_count,
                    cell_dcv_density = signif(x$dcv_density, 6),
                    cell_dcv_density_pct = pct(x$dcv_density),
                    soma_dcv_count = x$soma_dcv_count,
                    soma_dcv_density = signif(x$soma_dcv_density, 6),
                    soma_dcv_density_pct = pct(x$soma_dcv_density),
                    soma_np_share = signif(x$soma_np_share, 4),
                    soma_np_dcv_density = signif(x$soma_np_dcv_density, 6),
                    soma_np_dcv_density_pct = pct(x$soma_np_dcv_density),
                    axon_dcv_density = signif(axd, 6),
                    axon_dcv_density_pct = pct(axd),
                    cell_type_dcv_rich = x$dcv_rich,
                    stringsAsFactors = FALSE)
  names(out)[1] <- ROOT[[ds]]
  f <- file.path(OUT, sprintf("codex_%s_dcv_scores.csv", ds))
  readr::write_csv(out, f, na = "")
  message(ds, ": ", nrow(out), " neurons -> ", f, "; cell density for ", sum(!is.na(out$cell_dcv_density)),
          ", soma density for ", sum(!is.na(out$soma_dcv_density)))
}
