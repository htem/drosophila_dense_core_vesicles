########################################################################
#### The three peptidergic classes -- ONE definition for the paper    ####
########################################################################
# ASB (2026-08-05): split the DCV-rich set into intrinsic, efferent and sensory classes early
# and apply it consistently, so every panel calls `peptidergic_class()` rather than combining
# `flow` and `super_class` its own way.
#   1. SENSORY   -- afferents. Somata are peripheral, so soma DCV is NA; scored on FAFB axonal
#                   cell DCV against data/cell_dcv_threshold.rds (R/process/cell_dcv_threshold.R).
#   2. INTRINSIC -- flow == "intrinsic".
#   3. EFFERENT  -- motor and visceral/circulatory neurons that leave the CNS.
# Each rule takes the union of `flow` and `super_class` (neither is complete in both datasets);
# afferent is decided first, efferent second, intrinsic last, so no neuron lands in two classes.
# BANC DCV frames (banc.dcv, banc.dcv.all, banc.meta) are nucleus-keyed and so hold almost no
# afferents; use `banc.meta.all` for BANC sensory neurons.
# Also here: per-region DCV-rich rates, an efferent-vs-intrinsic region-matched null, and a port
# of the FAFB sensory calls onto BANC.
#   source("R/process/peptidergic_classes.R")
#   fafb.meta$pep_class <- peptidergic_class(fafb.meta, "fafb")
suppressMessages({ library(dplyr); library(readr) })

PEP_CLASS_LEVELS <- c("sensory peptidergic", "intrinsic peptidergic", "efferent peptidergic")

#' Named colours for the three classes (and "other"), from settings/paper_colours.csv.
pep_class_cols <- function(include_other = TRUE) {
  need <- c("peptidergic_sensory", "peptidergic_intrinsic", "peptidergic_efferent")
  if (!exists("paper.cols")) stop("peptidergic_classes.R needs the palette: source R/startup/get_colours.R")
  miss <- setdiff(c(need, if (include_other) "peptidergic_other"), names(paper.cols))
  if (length(miss)) stop("settings/paper_colours.csv is missing: ", paste(miss, collapse = ", "))
  out <- stats::setNames(unname(paper.cols[need]), PEP_CLASS_LEVELS)
  if (include_other) out <- c(out, other = unname(paper.cols[["peptidergic_other"]]))
  out
}

#' Anatomical class (sensory / intrinsic / efferent) of every neuron, independent of DCV.
#' Returns a factor; NA where neither `flow` nor `super_class` decides it.
neuron_flow_class <- function(data) {
  fl <- if ("flow" %in% names(data)) as.character(data$flow) else rep(NA_character_, nrow(data))
  sc <- if ("super_class" %in% names(data)) as.character(data$super_class) else rep(NA_character_, nrow(data))
  if (all(is.na(fl)) && all(is.na(sc)))
    stop("neuron_flow_class: data has neither `flow` nor `super_class` -- cannot classify.")

  is_sens <- (fl %in% "afferent") | grepl("sensory", sc, ignore.case = TRUE)
  is_eff  <- (fl %in% "efferent") |
             sc %in% c("motor", "visceral_circulatory", "ascending_visceral_circulatory")
  is_intr <- (fl %in% "intrinsic")

  # Nested ifelse resolves top-down, so a row cannot get two classes.
  out <- ifelse(is_sens, "sensory",
         ifelse(is_eff,  "efferent",
         ifelse(is_intr, "intrinsic", NA_character_)))
  factor(out, levels = c("sensory", "intrinsic", "efferent"))
}

#' The paper's peptidergic class for each neuron.
#'
#' @param data     fafb.meta or banc.dcv (or any frame carrying flow/super_class, cell_type and
#'                 the relevant density column).
#' @param dataset  "fafb" or "banc". Chooses the soma-DCV column and threshold.
#' @param cell_threshold  cell-DCV density above which a SENSORY cell type counts as DCV-rich.
#'                 NULL (default) takes cell_dcv_sensory_threshold()$threshold if available.
#' @param thr      the threshold object; defaults to data/peptidergic_threshold.rds.
#' @return factor with levels PEP_CLASS_LEVELS; NA for neurons that are not DCV-rich, or whose
#'         class cannot be decided.
peptidergic_class <- function(data, dataset = c("fafb", "banc"),
                              cell_threshold = NULL, thr = NULL) {
  dataset <- match.arg(dataset)
  # Sensory-arm threshold: data/cell_dcv_threshold.rds via cell_dcv_sensory_threshold()
  # (R/startup/cell_dcv_source.R). Its metric is read from the RDS, never typed here.
  if (is.null(cell_threshold) && exists("cell_dcv_sensory_threshold"))
    cell_threshold <- cell_dcv_sensory_threshold()$threshold
  if (is.null(thr)) {
    p <- "data/peptidergic_threshold.rds"
    if (!file.exists(p)) stop("peptidergic_class: ", p, " absent -- run R/process/compute_threshold.R")
    thr <- readRDS(p)
  }
  # The DCV-rich call is on soma NP-DCV density (ROADMAP §790); dcv_rich_cut() stops if the RDS predates it.
  .rc <- dcv_rich_cut(dataset, thr)
  soma_col <- .rc$col
  soma_thr <- .rc$cut
  if (!soma_col %in% names(data))
    stop("peptidergic_class: `", soma_col, "` (NP-DCV soma density) not in data -- wrong dataset argument, or a frame ",
         "not built by the meta loaders (attach it with attach_np_dcv_density(), R/startup/np_dcv_density.R).")
  if (!"cell_type" %in% names(data)) stop("peptidergic_class: data has no `cell_type`.")

  cls <- neuron_flow_class(data)
  ct  <- as.character(data$cell_type)
  out <- rep(NA_character_, nrow(data))

  # --- intrinsic and efferent: soma DCV, DCV-rich called at CELL-TYPE level ---------------
  # A type is DCV-rich if the median density of its neurons exceeds the soma threshold.
  d <- data.frame(ct = ct, v = as.numeric(data[[soma_col]]), stringsAsFactors = FALSE)
  med <- d %>% dplyr::filter(!is.na(ct), ct != "", !is.na(v), v > 0) %>%
    dplyr::group_by(ct) %>% dplyr::summarise(md = stats::median(v), .groups = "drop")
  rich_ct <- med$ct[med$md > soma_thr]
  soma_rich <- ct %in% rich_ct

  out[cls %in% "intrinsic" & soma_rich] <- "intrinsic peptidergic"
  out[cls %in% "efferent"  & soma_rich] <- "efferent peptidergic"

  # --- sensory ----------------------------------------------------------------------------
  n_sens <- sum(cls %in% "sensory", na.rm = TRUE)
  # A nucleus-keyed BANC frame legitimately has ~0 afferents; say so rather than stay silent.
  if (dataset == "banc" && n_sens < 100)
    warning("peptidergic_class: this BANC frame carries ", n_sens, " sensory neurons, which is ",
            "the EXPECTED result for a nucleus-keyed DCV frame, not a join failure. banc_888 ",
            "annotates 17,085; they live in banc.meta.all and have no soma DCV by construction.")
  if (n_sens > 0) {
    if (dataset != "fafb") {
      # BANC: brain sensory types inherit the FAFB call via `fafb_cell_type` (agrees 100% with
      # per-neuron `fafb_match`). Nerve-cord sensory types have no FAFB counterpart and stay NA.
      .rich_fafb <- NULL
      .st_path <- "data/cell_dcv_threshold.rds"
      if (file.exists(.st_path)) {
        .st <- readRDS(.st_path)$sensory_types
        if (!is.null(.st) && all(c("fafb_name", "dcv_rich") %in% names(.st)))
          .rich_fafb <- unique(as.character(.st$fafb_name[.st$dcv_rich]))
      }
      fc <- if ("fafb_cell_type" %in% names(data)) as.character(data$fafb_cell_type) else NULL
      if (!is.null(.rich_fafb) && !is.null(fc)) {
        inh <- cls %in% "sensory" & !is.na(fc) & fc %in% .rich_fafb
        out[inh] <- "sensory peptidergic"
        n_cord <- sum(cls %in% "sensory" & (is.na(fc) | !nzchar(fc)))
        message("  peptidergic_class: ", sum(inh), " BANC sensory neuron(s) inherit a ",
                "sensory-peptidergic call from FAFB by fafb_cell_type; ", n_cord,
                " have no fafb_cell_type (nerve cord -- FAFB is a brain volume) and stay NA.")
      } else if (is.null(fc)) {
        warning("peptidergic_class: this BANC frame has no `fafb_cell_type` column, so its ",
                n_sens, " sensory neurons cannot inherit the FAFB call and stay NA. Join it on ",
                "from the SeaTable (bancr::banc_meta()) if you need the sensory class.")
      }
      warning("peptidergic_class: only ", n_sens, " sensory neurons found in this BANC frame. ",
              "DO NOT read that as BANC's sensory count -- banc_888 annotates 17,085. Every ",
              "BANC DCV frame (banc.dcv AND banc.dcv.all) is keyed on nucleus_id and the DCV ",
              "table is per-nucleus, so afferents, whose somata are outside the volume, are ",
              "absent BY CONSTRUCTION and no join will ever recover them. Use banc.meta.all ",
              "for BANC sensory annotation. The BRAIN ones now inherit the FAFB call by ",
              "fafb_cell_type where that column is present (see above); nerve-cord sensory ",
              "types have no FAFB counterpart and stay NA, because FAFB is a brain volume.")
    } else if (is.null(cell_threshold)) {
      warning("peptidergic_class: ", n_sens, " sensory neurons left UNCLASSIFIED because no ",
              "`cell_threshold` was supplied. The SOMA threshold is deliberately NOT reused ",
              "here -- it is a different metric on a different denominator, and applying it ",
              "would yield a plausible but meaningless sensory class. Calibrate the cell-DCV ",
              "threshold (axonal cell-DCV density of soma-DCV-rich neurons) and pass it in.")
    } else {
      # Measure on the threshold's own metric from the axonal density table, never on the
      # whole-neuron `dcv_density` (different denominator).
      cov_path <- "data/fafb/fafb_783_axonal_dcv_density.csv"
      if (!file.exists(cov_path)) {
        warning("peptidergic_class: ", cov_path, " ABSENT, so the ", n_sens, " sensory neurons ",
                "cannot be measured on the metric the threshold was calibrated on. Sensory arm ",
                "SKIPPED -- rebuild it with R/process/cell_dcv_threshold.R.")
      } else {
        cov <- readr::read_csv(cov_path, show_col_types = FALSE,
                               col_types = readr::cols(id = "c", .default = readr::col_guess()))
        .met <- cell_dcv_sensory_threshold()$metric %||% "dcv_per_um_axon"
        if (!.met %in% names(cov))
          stop("peptidergic_classes: the cell-DCV threshold is on `", .met, "` but the axonal ",
               "density table has no such column -- re-run R/process/axonal_dcv_density.R.")
        medc <- cov %>% dplyr::filter(!is.na(.data[[.met]]), !is.na(cell_type), cell_type != "") %>%
          dplyr::group_by(ct = cell_type) %>%
          dplyr::summarise(md = stats::median(.data[[.met]]), n = dplyr::n(), .groups = "drop") %>%
          dplyr::filter(n >= 2)
        rich_sens <- medc$ct[medc$md >= cell_threshold]
        out[cls %in% "sensory" & ct %in% rich_sens] <- "sensory peptidergic"
        # the unit comes from the metric name, not a typed string
        message(sprintf("  sensory arm: %d of %d measured sensory cell types clear %s >= %.3f",
                        length(intersect(rich_sens, unique(ct[cls %in% "sensory"]))),
                        length(intersect(medc$ct, unique(ct[cls %in% "sensory"]))),
                        .met, cell_threshold))
      }
    }
  }

  factor(out, levels = PEP_CLASS_LEVELS)
}

#' Print a census of flow classes and peptidergic classes; returns the classes invisibly.
pep_class_summary <- function(data, dataset = c("fafb", "banc"), ...) {
  dataset <- match.arg(dataset)
  cl <- peptidergic_class(data, dataset, ...)
  fc <- neuron_flow_class(data)
  message(sprintf("%s: %s neurons; flow classes %s",
                  toupper(dataset), format(nrow(data), big.mark = ","),
                  paste(sprintf("%s=%s", levels(fc), tabulate(fc, nlevels(fc))), collapse = " ")))
  print(table(cl, useNA = "ifany"))
  invisible(cl)
}


#' Per-region DCV-rich rates under the cell-type-median rule (ASB, 2026-09-16, figure 2).
#' FAFB `region` and BANC `banc_region` share the vocabulary optic_lobe / central_brain /
#' ventral_nerve_cord; `neck_connective` is returned too, so the caller decides whether to drop it.
#' @return data frame: dataset, region, n, n_rich, frac (one row per region).
pep_region_rates <- function(data, dataset = c("fafb", "banc"), region_col = NULL) {
  dataset <- match.arg(dataset)
  if (is.null(region_col))
    region_col <- if (dataset == "banc") "banc_region" else "region"
  if (!region_col %in% names(data))
    stop("pep_region_rates: no `", region_col, "` column on the ", dataset, " frame. ",
         "FAFB uses `region`, BANC uses `banc_region`; both carry optic_lobe / central_brain ",
         "/ ventral_nerve_cord.")
  cl <- suppressWarnings(peptidergic_class(data, dataset))
  rg <- as.character(data[[region_col]])
  ok <- !is.na(rg) & rg != ""
  if (!any(ok)) stop("pep_region_rates: `", region_col, "` is empty for every row.")
  cl <- cl[ok]; rg <- rg[ok]
  rich <- !is.na(cl) & grepl("peptidergic", as.character(cl))
  out <- do.call(rbind, lapply(sort(unique(rg)), function(k) {
    i <- rg == k
    data.frame(dataset = dataset, region = k, n = sum(i), n_rich = sum(i & rich),
               stringsAsFactors = FALSE)
  }))
  out$frac <- ifelse(out$n > 0, out$n_rich / out$n, NA_real_)
  n_na <- sum(!ok)
  if (n_na)
    message(sprintf("  pep_region_rates(%s): %d neuron(s) have no %s and are excluded from every rate",
                    dataset, n_na, region_col))
  out
}

#' Region-matched null for "efferent neurons are enriched for DCV-rich".
#' Efferents and intrinsics live in different regions (few efferents in the optic lobe), so the
#' expected efferent rate is the intrinsic DCV-rich rate reweighted to the efferents' regional mix:
#'   E = sum_k (n_efferent_in_k / n_efferent) * frac_intrinsic_rich_in_k
#' Effect size is observed / E; binomial test against E. Returns a list incl. per-region table.
pep_class_region_null <- function(data, dataset = c("fafb", "banc"), region_col = NULL) {
  dataset <- match.arg(dataset)
  if (is.null(region_col))
    region_col <- if (dataset == "banc") "banc_region" else "super_class"
  if (!region_col %in% names(data))
    stop("pep_class_region_null: no `", region_col, "` to match on.")

  cl <- suppressWarnings(peptidergic_class(data, dataset))
  fc <- neuron_flow_class(data)
  rg <- as.character(data[[region_col]])
  ok <- !is.na(rg) & rg != "" & !is.na(fc)
  cl <- cl[ok]; fc <- fc[ok]; rg <- rg[ok]

  per <- lapply(sort(unique(rg)), function(k) {
    ie <- fc %in% "efferent"  & rg == k
    ii <- fc %in% "intrinsic" & rg == k
    data.frame(region = k, n_eff = sum(ie), n_int = sum(ii),
               eff_rich = sum(ie & cl %in% "efferent peptidergic"),
               int_rich = sum(ii & cl %in% "intrinsic peptidergic"))
  })
  per <- do.call(rbind, per)
  per$eff_frac <- ifelse(per$n_eff > 0, per$eff_rich / per$n_eff, NA_real_)
  per$int_frac <- ifelse(per$n_int > 0, per$int_rich / per$n_int, NA_real_)

  # Regions with efferents but no intrinsics cannot give an expectation: excluded, with a warning.
  usable <- per$n_eff > 0 & per$n_int > 0
  dropped <- sum(per$n_eff[!usable])
  if (dropped > 0)
    warning("pep_class_region_null: ", dropped, " efferent neurons live in regions with no ",
            "intrinsic neurons to match against and are EXCLUDED from the expectation.")

  w   <- per$n_eff[usable] / sum(per$n_eff[usable])
  E   <- sum(w * per$int_frac[usable])
  obs <- sum(per$eff_rich[usable]) / sum(per$n_eff[usable])
  raw <- sum(per$int_rich) / sum(per$n_int)

  # Binomial test of the observed efferent count against the region-matched expectation.
  bt <- stats::binom.test(sum(per$eff_rich[usable]), sum(per$n_eff[usable]), p = min(max(E, 1e-9), 1))
  list(per_region = per, n_eff = sum(per$n_eff[usable]),
       obs = obs, expected_matched = E, raw_intrinsic = raw,
       enrichment_matched = obs / E, enrichment_raw = obs / raw,
       p = bt$p.value, ci = as.numeric(bt$conf.int))
}


#' Port the FAFB sensory DCV-rich calls onto BANC sensory neurons by `fafb_cell_type`.
#' This is INHERITANCE, not independent confirmation in BANC: it shows the type exists in both
#' connectomes and carries the FAFB call across. Reads `banc.meta.all` (DCV frames lack afferents).
#' Returns counts, types present and matched root ids, or NULL if an input is missing.
banc_sensory_peptidergic <- function(meta = NULL, thr_path = "data/cell_dcv_threshold.rds") {
  if (is.null(meta)) {
    if (!exists("banc.meta.all"))
      stop("banc_sensory_peptidergic needs `banc.meta.all` (the UNFILTERED annotations). ",
           "`banc.meta` is nucleus-filtered and contains almost no afferents.")
    meta <- banc.meta.all
  }
  if (!file.exists(thr_path)) {
    warning("banc_sensory_peptidergic: ", thr_path, " ABSENT -- returning NULL rather than an ",
            "unthresholded list. Build it with R/process/cell_dcv_threshold.R.")
    return(NULL)
  }
  if (!"fafb_cell_type" %in% names(meta)) {
    warning("banc_sensory_peptidergic: no `fafb_cell_type`, which is the ONLY safe key here -- ",
            "BANC's own `cell_type` agrees with the FAFB ground truth 91.3% of the time and ",
            "would mis-assign types. Returning NULL.")
    return(NULL)
  }
  t <- readRDS(thr_path)
  rich <- t$sensory_types$cell_type[t$sensory_types$dcv_rich]

  fc <- neuron_flow_class(meta)
  sens <- meta[fc %in% "sensory", , drop = FALSE]
  key  <- as.character(sens$fafb_cell_type)
  matched <- key %in% rich

  n_typed <- sum(!is.na(key) & key != "")
  present <- intersect(unique(key), rich)
  message(sprintf("BANC sensory: %s neurons, %s with a fafb_cell_type; %d of %d FAFB DCV-rich sensory types are present, covering %s neurons",
                  format(nrow(sens), big.mark = ","), format(n_typed, big.mark = ","),
                  length(present), length(rich), format(sum(matched, na.rm = TRUE), big.mark = ",")))
  if (n_typed < 0.3 * nrow(sens))
    warning("only ", round(100 * n_typed / nrow(sens)), "% of BANC sensory neurons carry a ",
            "fafb_cell_type, so most cannot be assigned either way -- do not read the matched ",
            "count as a total.")
  list(n_sensory = nrow(sens), n_typed = n_typed,
       types_present = present, n_types_present = length(present), n_types_fafb = length(rich),
       n_neurons = sum(matched, na.rm = TRUE),
       ids = if ("root_id" %in% names(sens)) as.character(sens$root_id)[matched] else NULL)
}
