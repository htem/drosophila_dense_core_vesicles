#!/usr/bin/env Rscript
########################################################################
#### Subject tables for the optic-lobe DCV supplement                ####
########################################################################
# Writes the two subject tables read by R/figures/panels_optic_dcv_supplement.R (removed in aeac5733bf):
#   data/derived/optic_lobe/optic_dcv_rich_subjects.csv        panel (a): DCV-rich in both connectomes
#   data/derived/optic_lobe/optic_known_peptide_dcv_status.csv panel (b): known peptide, DCV-poor in both
# Inputs: fafb.meta, banc.dcv (from load_meta.R) and data/peptidergic_threshold.rds.
# The `email_peptide` column (Ozel/Kurmangaliyev correspondence) is hand-authored in its own file,
# not here.
# Defaults to COMPARE, not write: BANC annotation is refreshed upstream, so first compare the
# per-table cell-type sets with the committed files; if they differ, report it rather than tune.
#
#   source("R/startup/startup.R"); source("R/startup/load_meta.R")
#   source("R/process/compute_optic_dcv_subjects.R")
#   compute_optic_dcv_subjects()            # compare against the committed tables
#   compute_optic_dcv_subjects(write = TRUE)
suppressMessages({ library(dplyr) })
# dcv_cell_type() lives in functions.R, which load_light.R does not source.
if (!exists("dcv_cell_type")) source("R/startup/functions.R")

# Optic lobe intrinsic types only (ASB, 2026-10-05). Projection/centrifugal types have somata or
# arbours outside the optic lobe, so they answer a different question.
OPTIC_SUPER <- c("optic_lobe_intrinsic")

ODS_A_OUT <- "data/derived/optic_lobe/optic_dcv_rich_subjects.csv"
ODS_B_OUT <- "data/derived/optic_lobe/optic_known_peptide_dcv_status.csv"

#' Pool a connectivity type (`_` + one lower-case letter, e.g. `s-LNv_a`) to its cell type
#' (ASB, 2026-09-28). Upper-case suffixes (`EN00B008_T2`) and bare trailing letters (`SMP361b`)
#' are kept.
.ods_pool_ct <- function(x) dcv_cell_type(x)   # the house helper; R/startup/functions.R

# Read the FAFB and BANC DCV-rich thresholds; stop if either is missing or not finite.
.ods_thresholds <- function() {
  p <- "data/peptidergic_threshold.rds"
  if (!file.exists(p))
    stop("optic subjects: ", p, " is absent. The DCV-rich call is defined by that file and ",
         "a threshold is never recomputed in a figure or its inputs.")
  th <- readRDS(p)
  # cuts on soma NP-DCV density (ROADMAP §790); .ods_dataset_medians() is passed the matching columns
  out <- list(fafb = dcv_rich_cut("fafb", th)$cut, banc = dcv_rich_cut("banc", th)$cut,
              fafb_col = dcv_rich_cut("fafb", th)$col, banc_col = dcv_rich_cut("banc", th)$col)
  if (!is.numeric(out$fafb) || !is.finite(out$fafb) ||
      !is.numeric(out$banc) || !is.finite(out$banc))
    stop("optic subjects: ", p, " gave fafb = ", format(out$fafb), " and banc = ",
         format(out$banc), ". Both must be finite -- a NA threshold would make every `rich` ",
         "call NA and the subject lists would come back empty while the script exited 0.")
  out
}

#' Per-cell-type median soma NP-DCV density (the DCV-rich metric, ROADMAP §790), n and DCV-rich call (median > threshold) for one
#' dataset. Returns NULL with a warning if the dataset is not loaded.
.ods_dataset_medians <- function(d, ct_col, dens_col, thr, what) {
  if (is.null(d)) {
    warning("optic subjects: ", what, " is not loaded, so every ", what,
            " column comes back NA -- the lists are then built on ONE connectome and the ",
            "reproducibility filter this panel rests on is not applied.", call. = FALSE)
    return(NULL)
  }
  miss <- setdiff(c(ct_col, dens_col), names(d))
  if (length(miss))
    stop("optic subjects: ", what, " carries neither ", paste(miss, collapse = " nor "),
         ". Columns present: ", paste(head(names(d), 40), collapse = ", "))
  d %>%
    dplyr::transmute(cell_type = .ods_pool_ct(.data[[ct_col]]), dens = .data[[dens_col]]) %>%
    dplyr::filter(!is.na(cell_type), cell_type != "", !is.na(dens)) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(med = stats::median(dens), n = dplyr::n(), .groups = "drop") %>%
    dplyr::mutate(rich = med > thr)
}

# Build both subject tables; compare with the committed copies, and write them if `write`.
compute_optic_dcv_subjects <- function(write = FALSE, min_n = 10L) {
  th <- .ods_thresholds()
  fm <- if (exists("fafb.meta")) fafb.meta else NULL
  bm <- if (exists("banc.dcv")) banc.dcv else NULL
  if (is.null(fm))
    stop("optic subjects: fafb.meta is not loaded. Run source(\"R/startup/load_meta.R\") first.")

  # Optic restriction is taken from FAFB and BANC is joined to it on `fafb_cell_type`; BANC's own
  # `cell_type` disagrees with FAFB nomenclature ~9% of the time, much of it in the optic lobe.
  optic <- fm %>%
    dplyr::filter(.data$super_class %in% OPTIC_SUPER, !is.na(.data$cell_type),
                  .data$cell_type != "") %>%
    dplyr::transmute(cell_type = .ods_pool_ct(.data$cell_type),
                     super_class = .data$super_class,
                     known_peptides = if ("known_peptides" %in% names(fm)) .data$known_peptides else NA_character_,
                     evidence = if ("known_peptides_evidence" %in% names(fm)) .data$known_peptides_evidence else NA_character_) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(super_class = super_class[1],
                     known_peptides = {
                       v <- unique(stats::na.omit(known_peptides)); v <- v[nzchar(v)]
                       if (!length(v)) NA_character_ else paste(sort(v), collapse = ", ")
                     },
                     known_peptides_evidence = {
                       v <- unique(stats::na.omit(evidence)); v <- v[nzchar(v)]
                       if (!length(v)) NA_character_ else paste(sort(v), collapse = ", ")
                     },
                     .groups = "drop")
  message(sprintf("optic subjects: %d optic/visual cell types in FAFB (%s)",
                  nrow(optic), paste(OPTIC_SUPER, collapse = ", ")))

  fa <- .ods_dataset_medians(fm, "cell_type", th$fafb_col, th$fafb, "fafb.meta")
  bkey <- if (is.null(bm)) NA_character_ else
    intersect(c("fafb_cell_type", "cell_type"), names(bm))[1]
  if (!is.null(bm) && !identical(bkey, "fafb_cell_type"))
    warning("optic subjects: banc.dcv has no `fafb_cell_type`, so the BANC join falls back to ",
            "`", bkey, "`. `fafb_cell_type` was measured as 100% consistent with the ",
            "per-neuron ground truth against 91.3% for `cell_type`, and the optic lobe is where ",
            "the name clashes are -- so these BANC numbers are WEAKER than the committed ones, ",
            "not equivalent.", call. = FALSE)
  ba <- if (is.null(bm)) NULL else
    .ods_dataset_medians(bm, bkey, th$banc_col, th$banc, "banc.dcv")

  tab <- optic %>%
    dplyr::left_join(dplyr::rename(fa, fafb_med = med, fafb_n = n, fafb_rich = rich),
                     by = "cell_type")
  tab <- if (is.null(ba))
    dplyr::mutate(tab, banc_med = NA_real_, banc_n = NA_integer_, banc_rich = NA)
  else dplyr::left_join(tab, dplyr::rename(ba, banc_med = med, banc_n = n, banc_rich = rich),
                        by = "cell_type")

  # Panel (a): DCV-rich in BOTH connectomes (cross-dataset reproducibility is the filter).
  a <- tab %>%
    dplyr::filter(!is.na(fafb_rich), fafb_rich, !is.na(banc_rich), banc_rich) %>%
    dplyr::arrange(dplyr::desc(banc_med))
  # PANEL (b): a known peptide, and DCV-POOR in both.
  b <- tab %>%
    dplyr::filter(!is.na(known_peptides), nzchar(known_peptides),
                  !(!is.na(fafb_rich) & fafb_rich), !(!is.na(banc_rich) & banc_rich)) %>%
    dplyr::arrange(cell_type)

  message(sprintf("optic subjects: (a) %d DCV-rich in both (%d at n >= %d in both); (b) %d known-peptide, DCV-poor in both",
                  nrow(a), sum(a$fafb_n >= min_n & !is.na(a$banc_n) & a$banc_n >= min_n), min_n,
                  nrow(b)))

  # Compare the cell-type sets with the committed tables (and the older data/derived/ copies).
  .cmp <- function(new, path, key = "cell_type") {
    if (!file.exists(path)) { message("  no committed ", path, " to compare against"); return(invisible()) }
    old <- utils::read.csv(path, stringsAsFactors = FALSE)
    on <- sort(unique(old[[key]])); nn <- sort(unique(new[[key]]))
    message(sprintf("  %s: committed %d types, recomputed %d; %d shared, %d only committed, %d only new",
                    basename(path), length(on), length(nn), length(intersect(on, nn)),
                    length(setdiff(on, nn)), length(setdiff(nn, on))))
    if (length(setdiff(on, nn))) message("    only committed: ", paste(setdiff(on, nn), collapse = ", "))
    if (length(setdiff(nn, on))) message("    only new:       ", paste(setdiff(nn, on), collapse = ", "))
  }
  .cmp(a, ODS_A_OUT); .cmp(a, "data/derived/optic_panel_a_subjects.csv")
  .cmp(b, ODS_B_OUT); .cmp(b, "data/derived/optic_known_peptide_dcv_status.csv")

  if (write) {
    dir.create(dirname(ODS_A_OUT), showWarnings = FALSE, recursive = TRUE)
    utils::write.csv(a, ODS_A_OUT, row.names = FALSE, na = "")
    utils::write.csv(b, ODS_B_OUT, row.names = FALSE, na = "")
    message("wrote ", ODS_A_OUT, " (", nrow(a), " rows) and ", ODS_B_OUT, " (", nrow(b), " rows)")
    message("REMEMBER: a tracked figure input needs a data/PROVENANCE.tsv row in the SAME commit, ",
            "or check_provenance.py (stage 0) fails for everyone.")
  } else message("compare only -- pass write = TRUE to write the tables")
  invisible(list(a = a, b = b, all = tab, thresholds = th))
}
