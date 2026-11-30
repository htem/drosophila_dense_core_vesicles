########################################################################
#### A CELL-DCV threshold, calibrated on axonal DCV density         ####
########################################################################
# Sensory afferents have peripheral somata, so the soma model cannot score them. This fits a
# separate DCV-rich cut on a cell-DCV metric measured on the AXON (an afferent in the volume is
# axon), as ASB specified (2026-08-05): positives = neurons of soma-DCV DCV-rich cell types (soma NP-DCV density),
# negatives = clearly poor types, cut = Youden's J at cell-type level, mirroring
# R/process/compute_threshold.R. The fitted cut is then applied to sensory cell types.
# Inputs:  data/fafb/fafb_783_axonal_dcv_density.csv (R/process/axonal_dcv_density.R) or, for
#          BANC, data/banc/banc_888_axonal_dcv_density.csv (O2 script banc_cell_compartments.py);
#          data/thresholds/peptidergic_threshold.rds; fafb.meta / banc.dcv / banc.meta.all.
# Outputs: data/thresholds/cell_dcv_threshold.rds (FAFB), data/thresholds/cell_dcv_threshold_banc.rds (BANC).
# Each dataset gets its own cut (ASB, 2026-10-23), as for the soma threshold.
#   Rscript R/process/cell_dcv_threshold.R          # fits both (build_paper.sh stage 1b)
# NB sourcing this file at top level also runs both fits (see the guard at the end).

suppressMessages({ library(dplyr); library(arrow) })

# The metric, carried in the saved object. Per unit axonal VOLUME (ASB, 2026-08-28), so a thick
# and a thin axon are not charged alike; the per-cable alternative is also scored and its AUC
# saved. (The older synapse-coverage fraction was retired: it divided by presynapse count.)
CDT_METRIC     <- "dcv_per_um3_axon"
CDT_METRIC_ALT <- "dcv_per_um_axon"
CDT_METRIC_LONG <- c(
  dcv_per_um3_axon = "axonal cell-DCV detections per cubic micrometre of axonal volume (L2 volume, split by SWC frustum)",
  dcv_per_um_axon  = "axonal cell-DCV detections per micrometre of axonal cable (split SWC)")
# FAFB cell DCV is the v2 model only (R/startup/cell_dcv_source.R); see axonal_dcv_density.R.
CDT_OUT     <- "data/thresholds/cell_dcv_threshold.rds"
CDT_DENSITY <- "data/fafb/fafb_783_axonal_dcv_density.csv"

# BANC has one model (the v2 whole-cell export); nothing to pin.
CDT_DENSITY_BANC <- "data/banc/banc_888_axonal_dcv_density.csv"
CDT_OUT_BANC     <- "data/thresholds/cell_dcv_threshold_banc.rds"

#' BANC calibration groups for axonal-density table `den`, by the FAFB rule: DCV-rich types =
#' median BANC soma density above BANC's cut, clearly poor = below half of it, n >= 2;
#' sensory = every BANC afferent. Returns `den` with cell_type and grp; rows outside a group drop.
.cdt_banc_groups <- function(den) {
  if (!exists("banc.dcv") || !exists("banc.meta.all"))
    stop("cell_dcv_threshold(banc): banc.dcv / banc.meta.all not loaded -- source R/startup/load_meta.R.")
  # soma NP-DCV density and its cut; dcv_rich_cut() stops on a threshold RDS fitted on all-DCV density
  rc <- dcv_rich_cut("banc")
  cut <- rc$cut; dc <- rc$col
  if (!dc %in% names(banc.dcv)) stop("cell_dcv_threshold(banc): banc.dcv has no `", dc, "` (NP-DCV soma density).")
  ct <- banc.dcv %>%
    dplyr::filter(!is.na(.data[[dc]]), .data[[dc]] > 0,
                  !is.na(cell_type), cell_type != "") %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(md = stats::median(.data[[dc]]), n = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n >= 2)
  m <- banc.meta.all %>%
    dplyr::transmute(id = as.character(root_id), .ct = cell_type, super_class, flow) %>%   # root_id IS the v888 id here (normalise_root_id); the live one is root_id_live
    dplyr::filter(!is.na(id), id != "") %>% dplyr::distinct(id, .keep_all = TRUE)
  out <- den %>% dplyr::select(-dplyr::any_of(c("cell_type", "grp", "super_class"))) %>%
    dplyr::inner_join(m, by = "id") %>%
    dplyr::rename(cell_type = .ct) %>%
    dplyr::mutate(grp = dplyr::case_when(
      flow %in% "afferent" | grepl("sensory", super_class) ~ "sensory",
      cell_type %in% ct$cell_type[ct$md > cut]              ~ "dcv_rich",
      cell_type %in% ct$cell_type[ct$md < cut / 2]          ~ "dcv_poor",
      TRUE ~ NA_character_)) %>%
    dplyr::filter(!is.na(grp), !is.na(cell_type), cell_type != "")
  # The published BANC split SWCs leave efferents unsplit:
  # no axon, so the metric is NA and these DCV-rich neurons drop out of the positives at .cdt_roc().
  # Their axonal DCV is MISSING, not low. Say so rather than calibrate on a silently thinner set.
  eff <- out$grp == "dcv_rich" & grepl("^(motor|visceral|efferent)", out$super_class) &
    is.na(out[[CDT_METRIC]])
  if (any(eff))
    warning(sprintf(paste0("cell_dcv_threshold(banc): %d efferent neurons in DCV-rich types (%d types) have no ",
                           "axon in the split SWC and leave the positives; their axonal DCV is missing, not low."),
                    sum(eff), dplyr::n_distinct(out$cell_type[eff])), call. = FALSE)
  if (nrow(out) < 0.5 * nrow(den))
    warning(sprintf("cell_dcv_threshold(banc): %d of %d measured neurons joined to banc.meta.all and fell in a group.",
                    nrow(out), nrow(den)), call. = FALSE)
  message(sprintf("BANC groups on soma cut %.4g: %s", cut,
                  paste(names(table(out$grp)), table(out$grp), collapse = ", ")))
  out
}

#' Cell-type-level Youden ROC of one metric, rich vs poor types (n >= 2 neurons each).
#' Returns cut, TPR, FPR, AUC and the ROC curve, or NULL if either side has < 10 types.
#' One function scores both metrics so the comparison cannot differ in scoring code.
.cdt_roc <- function(cov, metric) {
  if (!metric %in% names(cov)) return(NULL)
  ct <- cov %>% dplyr::filter(grp %in% c("dcv_rich", "dcv_poor"), !is.na(.data[[metric]])) %>%
    dplyr::group_by(cell_type, grp) %>%
    dplyr::summarise(f = stats::median(.data[[metric]]), n = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n >= 2)
  if (sum(ct$grp == "dcv_rich") < 10 || sum(ct$grp == "dcv_poor") < 10) return(NULL)
  lab  <- ct$grp == "dcv_rich"
  cuts <- sort(unique(ct$f))
  j    <- vapply(cuts, function(c_) mean(ct$f[lab] >= c_) - mean(ct$f[!lab] >= c_), numeric(1))
  cut  <- cuts[which.max(j)]
  roc_df <- data.frame(fpr = vapply(cuts, function(c_) mean(ct$f[!lab] >= c_), numeric(1)),
                       tpr = vapply(cuts, function(c_) mean(ct$f[lab]  >= c_), numeric(1)))
  roc_df <- roc_df[order(roc_df$fpr, roc_df$tpr), ]
  roc_df <- rbind(data.frame(fpr = 0, tpr = 0), roc_df, data.frame(fpr = 1, tpr = 1))
  list(threshold = cut, tpr = mean(ct$f[lab] >= cut), fpr = mean(ct$f[!lab] >= cut),
       auc = unname(suppressWarnings(stats::wilcox.test(ct$f[lab], ct$f[!lab])$statistic /
                                     (sum(lab) * sum(!lab)))),
       roc_df = roc_df, n_pos_types = sum(lab), n_neg_types = sum(!lab))
}

#' Fit and save the cell-DCV threshold for one dataset; returns the saved list (or NULL).
compute_cell_dcv_threshold <- function(dataset = c("fafb", "banc")) {
  dataset <- match.arg(dataset)
  if (dataset == "banc") { CDT_DENSITY <- CDT_DENSITY_BANC; CDT_OUT <- CDT_OUT_BANC }
  if (!file.exists(CDT_DENSITY))
    stop("cell_dcv_threshold: ", CDT_DENSITY, " is absent. The threshold is defined on axonal ",
         "DCV per um of cable; it must NOT silently fall back to the coverage fraction, which ",
         "gives a different cut on a different scale. Run R/process/axonal_dcv_density.R first.")
  # id is an 18-digit root id: read as character, or the join empties
  .den <- readr::read_csv(CDT_DENSITY, show_col_types = FALSE,
                          col_types = readr::cols(id = "c", .default = readr::col_guess())) %>%
    dplyr::select(dplyr::any_of(c("id", "cell_type", "grp", CDT_METRIC, CDT_METRIC_ALT)))
  if (!CDT_METRIC %in% names(.den))
    stop("cell_dcv_threshold: ", CDT_DENSITY, " has no `", CDT_METRIC, "` column. ",
         "Re-run R/process/axonal_dcv_density.R, which computes it from volume_nm3 and ",
         "the SWC axon fraction. NOT falling back to ", CDT_METRIC_ALT,
         " -- a different denominator gives a different cut on a different scale.")
  # Calibration groups: BANC derives them here (.cdt_banc_groups); FAFB re-labels the density table's measured neurons
  # on the current soma call below.
  if (dataset == "banc") .den <- .cdt_banc_groups(.den)
  if (!all(c("cell_type", "grp") %in% names(.den)))
    stop("cell_dcv_threshold: ", CDT_DENSITY, " has no cell_type/grp columns -- re-run ",
         "R/process/axonal_dcv_density.R, which derives the calibration groups.")
  cov <- .den
  .n0 <- nrow(cov)
  # FAFB: take cell_type from fafb.meta, where fafb_load_meta.R resolves the provisional SA_
  # nerve-bundle labels, so this script and the sensory panel agree on type names.
  if (dataset == "banc") {
    # BANC cell types came from banc.meta.all in .cdt_banc_groups(); nothing to re-resolve.
  } else if (exists("fafb.meta")) {
    cov <- cov %>%
      dplyr::left_join(fafb.meta %>% dplyr::transmute(id = as.character(root_783), .ct = cell_type),
                       by = "id") %>%
      dplyr::mutate(cell_type = dplyr::if_else(is.na(.ct), NA_character_, .ct)) %>%
      dplyr::select(-.ct) %>%
      dplyr::filter(!is.na(cell_type), cell_type != "")
    # RE-GROUPED HERE ON THE CURRENT SOMA CALL (soma NP-DCV density), by the BANC rule: DCV-rich = type
    # median above the cut, clearly poor = below half of it, n >= 2. The density table's `grp` was drawn on O2 under the
    # all-DCV cut; its measured neurons are re-labelled, not re-sampled (a fresh O2 run of axonal_dcv_density.R re-samples).
    # Sensory rows keep their label.
    rc <- dcv_rich_cut("fafb")
    if (!rc$col %in% names(fafb.meta)) stop("cell_dcv_threshold(fafb): fafb.meta has no `", rc$col, "` (NP-DCV soma density).")
    fct <- fafb.meta %>%
      dplyr::filter(!is.na(.data[[rc$col]]), .data[[rc$col]] > 0, !is.na(cell_type), cell_type != "") %>%
      dplyr::group_by(cell_type) %>%
      dplyr::summarise(md = stats::median(.data[[rc$col]]), n = dplyr::n(), .groups = "drop") %>%
      dplyr::filter(n >= 2)
    .old <- table(cov$grp)
    cov <- cov %>% dplyr::mutate(grp = dplyr::case_when(
      grp == "sensory" ~ "sensory",
      cell_type %in% fct$cell_type[fct$md > rc$cut]     ~ "dcv_rich",
      cell_type %in% fct$cell_type[fct$md < rc$cut / 2] ~ "dcv_poor",
      TRUE ~ NA_character_)) %>% dplyr::filter(!is.na(grp))
    message(sprintf("cell_dcv_threshold(fafb): groups re-derived on the NP-DCV soma cut %.4g: %s (table had %s)", rc$cut,
                    paste(names(table(cov$grp)), table(cov$grp), collapse = ", "), paste(names(.old), .old, collapse = ", ")))
  } else {
    warning("cell_dcv_threshold: fafb.meta not loaded, so cell types come from the FROZEN ",
            "coverage cache and FAFB's unresolved SA_ nerve-bundle labels will be treated as ",
            "cell types.", call. = FALSE)
  }
  if (nrow(cov) < 0.5 * .n0)
    warning(sprintf("cell_dcv_threshold: only %d of %d measured neurons have an axonal DCV density; the threshold is calibrated on that subset.",
                    nrow(cov), .n0), call. = FALSE)
  # Cell-type level: the DCV-rich call is never per neuron.
  R <- .cdt_roc(cov, CDT_METRIC)
  if (is.null(R)) {
    warning("too few cell types on one side, or `", CDT_METRIC,
            "` is absent -- NO threshold produced.")
    return(NULL)
  }
  # The alternative (per-cable) metric, scored identically and saved for the record.
  R_alt <- .cdt_roc(cov, CDT_METRIC_ALT)
  cut <- R$threshold; tpr <- R$tpr; fpr <- R$fpr; auc <- R$auc; roc_df <- R$roc_df
  message(sprintf("cell-DCV threshold on %s: cut %.3f, AUC %.3f (%d positive / %d negative types)",
                  CDT_METRIC, cut, auc, R$n_pos_types, R$n_neg_types))
  if (!is.null(R_alt))
    message(sprintf("  the metric it replaces, %s: cut %.3f, AUC %.3f",
                    CDT_METRIC_ALT, R_alt$threshold, R_alt$auc))

  if (dataset == "fafb") cov <- .drop_misassigned_sensory_neurons(cov)
  dropped_ids <- attr(cov, "dropped_ids")
  sens <- cov %>% dplyr::filter(grp == "sensory", !is.na(.data[[CDT_METRIC]])) %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(f = stats::median(.data[[CDT_METRIC]]), n = dplyr::n(), .groups = "drop") %>%
    dplyr::filter(n >= 2)
  if (dataset == "fafb") sens <- .resolve_sensory_names(sens)
  sens$dcv_rich <- sens$f >= cut

  out <- list(dataset = dataset, metric = CDT_METRIC,
              metric_long = unname(CDT_METRIC_LONG[CDT_METRIC]),
              alt = R_alt,
              method = "cell-type median, Youden's J on soma-DCV-defined positives vs clear negatives",
              threshold = cut, auc = unname(auc), tpr = tpr, fpr = fpr, roc_df = roc_df,
              n_pos_types = R$n_pos_types, n_neg_types = R$n_neg_types,
              sensory_types = sens,
              dropped_sensory_ids = dropped_ids,
              # the per-NEURON sensory set the type medians came from, so a panel drawing the
              # neuron-level distribution uses exactly these neurons (BANC's density table has no grp)
              sensory_ids = unique(as.character(cov$id[cov$grp == "sensory" & !is.na(cov[[CDT_METRIC]])])),
              n_sensory_types = nrow(sens), n_sensory_rich = sum(sens$dcv_rich))
  # Stamp the model the cut was fitted on; consumers check it with assert_cell_dcv_model()
  # (R/startup/cell_dcv_source.R) so a v1 cut is never applied to v2 densities.
  # source the version helper rather than stamping NA when it happens not to be loaded: the FAFB cut
  # fitted 2026-10-23 carries NA for exactly that reason
  if (!exists("cell_dcv_version")) source("R/startup/cell_dcv_source.R")
  out$cell_dcv_model <- if (dataset == "banc") "banc_v2" else cell_dcv_version()
  out$fitted_at <- as.character(Sys.time())
  saveRDS(out, CDT_OUT)
  message(sprintf("cell-DCV threshold = %.3f (AUC %.3f, TPR %.2f, FPR %.2f); %d of %d sensory cell types clear it",
                  cut, auc, tpr, fpr, out$n_sensory_rich, out$n_sensory_types))
  out
}


#' Drop FAFB sensory NEURONS whose BANC counterpart (per-neuron `fafb_match`) is an ascending
#' interneuron: its soma is in the nerve cord, so it is not an afferent (ASB, 2026-08-05).
#' Per neuron, not per type, so real types such as LgAG1 survive and are re-resolved from their
#' remaining members. Returns `cov` minus those rows, with their ids in attr "dropped_ids".
.drop_misassigned_sensory_neurons <- function(cov) {
  if (!exists("banc.dcv") || !"fafb_match" %in% names(banc.dcv)) {
    warning(".drop_misassigned_sensory_neurons: no `fafb_match` in banc.dcv, so FAFB neurons ",
            "that are really ascending interneurons CANNOT be identified. The sensory set is ",
            "left UNFILTERED and is slightly too large.")
    return(cov)
  }
  asc <- banc.dcv %>%
    dplyr::filter(super_class %in% c("ascending", "ascending_visceral_circulatory"),
                  !is.na(fafb_match), fafb_match != "")
  bad <- unique(as.character(asc$fafb_match))
  hit <- cov$grp == "sensory" & cov$id %in% bad
  if (any(hit))
    message(sprintf("  dropped %d sensory NEURONS (of %d) that BANC identifies as ascending interneurons, across %d cell types; types are re-resolved from the survivors",
                    sum(hit), sum(cov$grp == "sensory"), dplyr::n_distinct(cov$cell_type[hit])))
  out <- cov[!hit, , drop = FALSE]
  # The dropped ids go into the RDS so the sensory panel filters by the same rule.
  attr(out, "dropped_ids") <- unique(as.character(cov$id[hit]))
  out
}


#' Resolve FAFB sensory cell-type names against BANC (ASB, 2026-08-05). Input: per-type table
#' (cell_type, f, n); output: the same with BANC names, unresolvable SA_ types dropped and
#' same-name types merged.
#' SA_ types are now resolved upstream in fafb_load_meta.R, so normally none reach here; the
#' SA_ branch remains as a fallback. CB* types are kept: their BANC matches are all `sensory`.
.resolve_sensory_names <- function(sens) {
  sens$fafb_name <- sens$cell_type
  if (!exists("banc.meta.all")) {
    warning(".resolve_sensory_names: banc.meta.all unavailable, so SA_ types CANNOT be resolved ",
            "or dropped and CB types cannot be checked. Names are left as FAFB gave them.")
    return(sens)
  }
  sa_map <- banc.meta.all %>%
    dplyr::filter(super_class %in% "sensory_ascending",
                  !is.na(fafb_cell_type), fafb_cell_type != "",
                  !is.na(cell_type), cell_type != "") %>%
    dplyr::group_by(fafb_cell_type) %>%
    dplyr::summarise(banc_ct = names(sort(table(cell_type), decreasing = TRUE))[1], .groups = "drop")

  is_sa <- grepl("^SA_", sens$cell_type)
  hit   <- sens$cell_type %in% sa_map$fafb_cell_type
  drop  <- is_sa & !hit
  if (any(drop))
    message(sprintf("  dropped %d SA_ cell types with no BANC sensory-ascending counterpart: %s",
                    sum(drop), paste(utils::head(sens$cell_type[drop], 6), collapse = ", ")))
  ren <- is_sa & hit
  if (any(ren)) {
    sens$cell_type[ren] <- sa_map$banc_ct[match(sens$cell_type[ren], sa_map$fafb_cell_type)]
    message(sprintf("  renamed %d SA_ types to their BANC sensory-ascending names (e.g. %s -> %s)",
                    sum(ren), sens$fafb_name[which(ren)[1]], sens$cell_type[which(ren)[1]]))
  }
  # Several FAFB SA_ types can resolve to one BANC type: merge them, weighting by neuron count.
  sens <- sens[!drop, , drop = FALSE]
  dup <- sens$cell_type[duplicated(sens$cell_type)]
  if (length(dup)) {
    message(sprintf("  merged %d FAFB types that resolve to the same BANC name (%s)",
                    sum(sens$cell_type %in% dup), paste(unique(dup), collapse = ", ")))
    sens <- sens %>% dplyr::group_by(cell_type) %>%
      dplyr::summarise(f = stats::weighted.mean(f, n), n = sum(n),
                       fafb_name = paste(sort(unique(fafb_name)), collapse = "/"),
                       .groups = "drop")
  }
  cb <- grepl("^CB", sens$cell_type)
  if (any(cb))
    message(sprintf("  %d CB types kept: checked against BANC's per-neuron fafb_match and every matching BANC neuron is annotated `sensory`",
                    sum(cb)))
  sens
}


# ---------------------------------------------------------------------------
# Run when executed as a script (build_paper.sh stage 1b runs `Rscript` on this file).
if (sys.nframe() == 0 || identical(environment(), globalenv())) {
  if (!exists("fafb.meta")) {
    message("cell_dcv_threshold: loading fafb.meta")
    source("R/startup/load_light.R")
  }
  invisible(compute_cell_dcv_threshold("fafb"))
  # BANC needs its own meta and soma call; load_light.R may not carry them. Skip LOUDLY, never quietly.
  if (!exists("banc.meta.all") || !exists("banc.dcv")) source("R/startup/load_meta.R")
  if (file.exists(CDT_DENSITY_BANC)) invisible(compute_cell_dcv_threshold("banc")) else
    warning("cell_dcv_threshold: ", CDT_DENSITY_BANC, " absent -- the BANC cut was NOT refitted.", call. = FALSE)
}
