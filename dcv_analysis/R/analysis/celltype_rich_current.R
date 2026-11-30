#### Current DCV-rich cell-type lists (for the Figure 7h screen) ####
# Per-cell-type DCV-rich call under the current threshold, for FAFB or BANC (ASB 2026-10-20/21).
# Rule = the paper's (R/text/numbers.R ct_rich_frac; R/analysis/threshold_propagation_sets.R): a type is DCV-rich
# when its MEDIAN soma DCV density over scored neurons (density > 0) exceeds that dataset's threshold in
# data/thresholds/peptidergic_threshold.rds ($threshold for FAFB, $banc_threshold for BANC), on soma NP-DCV density (thr$density_col_*).
# Types are CELL types in both datasets: a connectivity suffix `_[a-z]` is pooled (a cell type is the unit).
# python/influence/neuromod_screen_banc_sil.py pools the graph's labels with the same regex; FAFB's screen reads the pooled labels written here.
#   Rscript R/analysis/celltype_rich_current.R fafb  ->  data/derived/dcv_appearance/fafb_celltype_rich_current.csv (+ labels,
#                                                       + fafb_celltype_rich.csv from thr$celltypes_fafb)
#   Rscript R/analysis/celltype_rich_current.R banc  ->  data/derived/dcv_appearance/banc_celltype_rich_current.csv
suppressMessages({ source("R/startup/load_light.R"); library(dplyr) })
ds <- commandArgs(TRUE)[1]
if (!ds %in% c("fafb", "banc")) stop("celltype_rich_current.R: pass fafb or banc")
thr <- readRDS("data/thresholds/peptidergic_threshold.rds")
# The cut is on soma NP-DCV density; dcv_rich_cut() stops on an RDS fitted on all-DCV density.
.rc <- dcv_rich_cut(ds, thr)
th <- .rc$cut
stopifnot(is.numeric(th), length(th) == 1, th > 0)

# `rich` is called on the NP-DCV column (.rc$col); the all-DCV median is kept beside it for reference.
rich_current <- function(d, dens, out_csv) {
  np <- .rc$col
  if (!np %in% names(d)) stop("celltype_rich_current.R: no `", np, "` column (NP-DCV soma density) in the ", ds, " table.")
  out <- d %>%
    dplyr::filter(!is.na(.data[[np]]), .data[[np]] > 0, !is.na(cell_type), cell_type != "") %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(median_soma_dcv_density = stats::median(.data[[dens]]),
                     median_soma_np_dcv_density = stats::median(.data[[np]]), n_scored = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(rich = as.integer(median_soma_np_dcv_density > th), threshold = th) %>%
    dplyr::arrange(cell_type)
  utils::write.csv(out, out_csv, row.names = FALSE)
  cat(sprintf("%s: threshold %.6f | types %d | DCV-rich %d (%.1f%%)\n", ds, th, nrow(out), sum(out$rich), 100 * mean(out$rich)))
}

if (ds == "fafb") {
  # POOLED like BANC (a cell type is the unit, and both datasets use the same population): list and labels
  # both carry the cell type, so the FAFB screen perturbs cell types exactly as neuromod_screen_banc_sil.py does. fafb_dcv_rich_celltypes
  # (numbers.R) stays unpooled, as banc_dcv_rich_celltypes does; influence_model_screen_rich_types_fafb names this list.
  fafb.meta <- fafb.meta %>% dplyr::mutate(cell_type = sub("_[a-z]$", "", as.character(cell_type)))
  rich_current(fafb.meta, "soma_dcv_density", "data/derived/dcv_appearance/fafb_celltype_rich_current.csv")
  # Also write the paper's per-neuron cell-type labels, so the screen uses the same types as the paper
  # (fafb_783_meta_np.csv carries an older nomenclature for ~6% of neurons).
  lab <- data.frame(root_783 = as.character(fafb.meta$root_783), cell_type = fafb.meta$cell_type, stringsAsFactors = FALSE)
  lab <- lab[!is.na(lab$root_783) & !duplicated(lab$root_783), ]
  utils::write.csv(lab, "data/derived/dcv_appearance/fafb_neuron_celltype_paper.csv", row.names = FALSE)
  # fafb_celltype_rich.csv (cell_type, rich): the threshold fit's OWN per-type call (thr$celltypes_fafb, unpooled, KCs out),
  # read by python/dcv_appearance/* as f"{ds}_celltype_rich.csv". Written here so a refit of the RDS regenerates it.
  ctf <- thr$celltypes_fafb
  if (is.null(ctf) || !all(c("cell_type", "rich") %in% names(ctf))) stop("celltype_rich_current.R: thr$celltypes_fafb absent.")
  utils::write.csv(data.frame(cell_type = ctf$cell_type, rich = as.integer(ctf$rich)),
                   "data/derived/dcv_appearance/fafb_celltype_rich.csv", row.names = FALSE)
  cat(sprintf("fafb_celltype_rich.csv: %d types, %d DCV-rich (thr$celltypes_fafb)\n", nrow(ctf), sum(ctf$rich)))
} else {
  # banc.dcv.all, not banc.dcv: the type median needs every scored neuron of the type, annotated or not.
  d <- banc.dcv.all %>% dplyr::mutate(cell_type = sub("_[a-z]$", "", as.character(cell_type)))
  rich_current(d, "banc_soma_dcv_density", "data/derived/dcv_appearance/banc_celltype_rich_current.csv")
}
