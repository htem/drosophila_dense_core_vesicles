#!/usr/bin/env Rscript
###########################################################################################
####  Afferent axonal DCV density on neuropeptidergic DCVs (NP-DCVs) only              ####
###########################################################################################
# The afferent panels (asset stems
# cell_dcv_sensory_peptidergic_types_*, afferent_wiring_*) measure axonal DCV density on ALL whole-cell
# detections, while the rest of the paper uses NP-DCVs. This recomputes the measure on NP-DCVs beside the
# all-detection value: same neurons, same axon assignment (the axonal tables' own counts and volumes), and
# the SAME threshold code (R/process/cell_dcv_threshold.R is sourced into a private environment and pointed
# at the NP table, so the Youden fit, the calibration groups and the sensory-type governance are one code
# path for every variant and both connectomes).
#
# NP-DCV axonal density = axonal DCV density x the neuron's NP share (the construction of soma NP-DCV density,
# R/startup/np_dcv_density.R). Two NP calls exist per detection, and neither is on this machine per axonal
# detection (both live on O2; O2 script afferent_np_dcv/axon_np_counts.py counts them there), so the share is taken per neuron:
#   np_class   the class call of Figure 3 (fig3final flags), counted over EVERY detection of the neuron
#              (data/derived/supplemental_data/supplemental_data_np_<ds>.csv.gz; its dcv_count equals the axonal
#              table's n_dcv_total for every neuron, asserted below). Sensory neurons: all detections (the axonal
#              tables place 97% BANC / 99% FAFB of an afferent's detections on the axon). Calibration neurons
#              (DCV-rich / DCV-poor central types): detections outside the soma compartment, the nearest thing to
#              the axon these counts allow.
#   np_class_whole   sensitivity: the whole-neuron share for calibration neurons too.
#   np_triage  the triage network's call on the capped sample (up to 256 DCVs per neuron). Uses
#              data/derived/afferent_np_dcv/np_share_per_neuron_<ds>.csv.gz when that O2 aggregate has been copied
#              here (whole-neuron counts; same sensory / non-soma rule as np_class). Otherwise FALLS BACK, with a
#              warning, to the share the loaders carry (data/derived/dcv_calls/np_dcv_soma_density_<ds>.csv.gz:
#              soma-compartment share when >= 10 sampled soma DCVs, else whole neuron), which covers FAFB
#              afferents but only a handful of BANC afferents; a variant with < 50% of sensory neurons covered
#              is not fitted.
#   np_class_axon / np_triage_axon   exact per-detection axonal counts, fitted only when
#              data/derived/afferent_np_dcv/axon_np_counts_<ds>.csv.gz (O2 script afferent_np_dcv/axon_np_counts.py) exists.
#
#   /Library/Frameworks/R.framework/Resources/bin/Rscript R/analysis/afferent_np_dcv_density.R
#   then: python3 python/connectivity/afferent_connectivity_np.py ; Rscript R/figures/panels_afferent_np_dcv.R
# Outputs (data/derived/afferent_np_dcv/): afferent_np_dcv_neurons_<ds>.csv.gz, afferent_np_dcv_types.csv,
#   afferent_np_dcv_threshold_fits.csv, afferent_np_dcv_rich_changes.csv, afferent_np_dcv_share_by_group.csv,
#   afferent_np_dcv_seed_channel_stats.csv, afferent_np_dcv_summary.csv, afferent_np_dcv_stats.txt.
# Regenerable intermediates (data/cache/afferent_np_dcv/, gitignored): per-variant density tables and threshold
#   RDS in the production format (read by R/figures/panels_afferent_np_dcv.R), and the neuron tables the python step reads.
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ library(dplyr) })

ANP_DIR   <- "data/derived/afferent_np_dcv"
ANP_CACHE <- "data/cache/afferent_np_dcv"
ANP_DEN   <- c(banc = "data/banc/banc_888_axonal_dcv_density.csv", fafb = "data/fafb/fafb_783_axonal_dcv_density.csv")
ANP_THR   <- c(banc = "data/thresholds/cell_dcv_threshold_banc.rds", fafb = "data/thresholds/cell_dcv_threshold.rds")
ANP_CLASS         <- "data/derived/supplemental_data/supplemental_data_np_%s.csv.gz"
ANP_TRIAGE_LOADER <- "data/derived/dcv_calls/np_dcv_soma_density_%s.csv.gz"
ANP_TRIAGE_WHOLE  <- file.path(ANP_DIR, "np_share_per_neuron_%s.csv.gz")   # copy of $DCV_SSL_DATA1/fig2_final3/np_soma_density/agg/
ANP_AXON_COUNTS   <- file.path(ANP_DIR, "axon_np_counts_%s.csv.gz")        # O2 script afferent_np_dcv/axon_np_counts.py
ANP_MIN_COVER     <- 0.5    # a variant is fitted only if at least this share of sensory neurons has its NP share
# The per-neuron NP counts this analysis was written against carry the CLASS call. Branch npdcv (O2 script npdcv/run_all.sh stage
# `dataverse`, collected by laptop_fetch.py) rewrites the same two files on the TRIAGE call over every detection. The variant
# labels below say "class call", so a changed file stops the run until ANP_NP_COUNTS_CALL names the call it now carries.
ANP_CLASS_MD5 <- c(banc = "e1708bbe275eb41386dd91fc72a71820", fafb = "2973cc3e24cfb6c3c46151e276b86d5e")

.anp_ratio <- function(a, b) ifelse(is.finite(b) & b > 0, a / b, NA_real_)

#' Per-neuron table: the axonal table's own counts, volumes and all-detection densities, plus the NP shares and the
#' NP-DCV densities of each variant. One function for both connectomes.
anp_neuron_table <- function(ds) {
  den <- readr::read_csv(ANP_DEN[[ds]], show_col_types = FALSE, progress = FALSE,
                         col_types = readr::cols(id = "c", .default = readr::col_guess()))
  if (ds == "banc") {
    m <- banc.meta.all %>% dplyr::transmute(id = as.character(root_id), flow, super_class) %>%
      dplyr::filter(!is.na(id), id != "") %>% dplyr::distinct(id, .keep_all = TRUE)
    k <- match(den$id, m$id)
    den$is_sensory <- (m$flow[k] %in% "afferent") | grepl("sensory", m$super_class[k])   # the rule of .cdt_banc_groups()
  } else den$is_sensory <- den$grp %in% "sensory"
  # ---- class call, every detection ----
  if (!identical(unname(tools::md5sum(sprintf(ANP_CLASS, ds))), ANP_CLASS_MD5[[ds]]) && !nzchar(Sys.getenv("ANP_NP_COUNTS_CALL")))
    stop("anp_neuron_table(", ds, "): ", sprintf(ANP_CLASS, ds), " is not the file this analysis was written against (the class call of ",
         "Figure 3, 2026-11-30). If it now carries the triage call on every detection (branch npdcv), rerun with ANP_NP_COUNTS_CALL=triage ",
         "and read every 'np_class' / 'class call' label in the outputs as that call; set ANP_NP_COUNTS_CALL=class to override.", call. = FALSE)
  if (nzchar(Sys.getenv("ANP_NP_COUNTS_CALL")))
    warning("afferent_np_dcv(", ds, "): ANP_NP_COUNTS_CALL=", Sys.getenv("ANP_NP_COUNTS_CALL"), " -- the variant named np_class counts NP-DCVs by the ",
            Sys.getenv("ANP_NP_COUNTS_CALL"), " call in this run, whatever the labels in the tables and sidecars say.", call. = FALSE)
  cls <- utils::read.csv(sprintf(ANP_CLASS, ds), colClasses = c(root_id = "character"))
  k <- match(den$id, cls$root_id)
  if (anyNA(k)) stop("anp_neuron_table(", ds, "): ", sum(is.na(k)), " neurons of the axonal table are absent from ", sprintf(ANP_CLASS, ds))
  if (!all(den$n_dcv_total == cls$dcv_count[k]))
    stop("anp_neuron_table(", ds, "): the class-call table counts different detections from the axonal table for ",
         sum(den$n_dcv_total != cls$dcv_count[k]), " neurons -- the two were cut from different exports.")
  whole   <- .anp_ratio(cls$np_dcv_count[k], cls$dcv_count[k])
  nonsoma <- .anp_ratio(cls$np_dcv_count[k] - cls$np_soma_dcv_count[k], cls$dcv_count[k] - cls$whole_cell_soma_dcv_count[k])
  den$np_share_class_whole <- whole
  den$np_share_class <- ifelse(den$is_sensory, whole, nonsoma)
  den$np_share_class_rule <- ifelse(den$is_sensory, "all detections", "outside the soma compartment")
  # ---- triage call, capped sample ----
  fw <- sprintf(ANP_TRIAGE_WHOLE, ds)
  if (file.exists(fw)) {
    tw <- utils::read.csv(fw, colClasses = c(root_id = "character"))
    k <- match(den$id, tw$root_id)
    den$np_share_triage <- ifelse(den$is_sensory, .anp_ratio(tw$n_np[k], tw$n[k]),
                                  .anp_ratio(tw$n_np[k] - tw$n_np_soma[k], tw$n[k] - tw$n_soma[k]))
    den$n_triage_sampled <- ifelse(den$is_sensory, tw$n[k], tw$n[k] - tw$n_soma[k])
    den$np_share_triage_rule <- ifelse(den$is_sensory, "sampled DCVs, whole neuron", "sampled DCVs outside the soma compartment")
    attr(den, "triage_source") <- fw
  } else {
    fl <- sprintf(ANP_TRIAGE_LOADER, ds)
    warning("afferent_np_dcv(", ds, "): ", fw, " is ABSENT (it lives on O2: $DCV_SSL_DATA1/fig2_final3/np_soma_density/agg/) -- ",
            "FALLING BACK to the loader's NP share in ", fl, " (soma-compartment share when >= 10 sampled soma DCVs, else whole ",
            "neuron). The triage variant is PROVISIONAL on this share.", call. = FALSE)
    tl <- utils::read.csv(fl, colClasses = "character", na.strings = c("", "NA"))
    tl <- tl[!duplicated(tl$root_id), ]
    k <- match(den$id, tl$root_id)
    den$np_share_triage <- as.numeric(tl$np_share[k])
    den$n_triage_sampled <- as.numeric(tl$n_sampled[k])
    den$np_share_triage_rule <- ifelse(is.na(k), NA_character_, paste0("loader share (", tl$np_share_source[k], ")"))
    attr(den, "triage_source") <- fl
  }
  # ---- exact axonal counts from O2, when present ----
  fa <- sprintf(ANP_AXON_COUNTS, ds)
  if (file.exists(fa)) {
    ac <- utils::read.csv(fa, colClasses = c(root_id = "character"))
    k <- match(den$id, ac$root_id)
    # same axon assignment? the O2 count of axonal detections must equal the axonal table's n_dcv_axon (rule 27)
    differ <- mean(ac$n_axon[k][den$is_sensory] != den$n_dcv_axon[den$is_sensory], na.rm = TRUE)
    if (!is.finite(differ) || differ > 0.01) {
      warning(sprintf(paste("afferent_np_dcv(%s): %s counts a different number of axonal detections from the axonal table for %.1f%% of",
                            "sensory neurons -- NOT the same axon assignment, so the per-detection axonal variants are NOT fitted."), ds, fa, 100 * differ), call. = FALSE)
    } else {
      den$np_share_class_axon  <- .anp_ratio(ac$n_axon_np_class[k], ac$n_axon[k])
      den$np_share_triage_axon <- .anp_ratio(ac$n_axon_sampled_np[k], ac$n_axon_sampled[k])
      den$n_axon_o2 <- ac$n_axon[k]
    }
  }
  # NP-DCV density per variant: the all-detection density x the share; a neuron with no axonal detection stays 0 and one
  # with no measured axon volume stays NA (it leaves the fit exactly as it does on all detections)
  for (v in intersect(c("class", "class_whole", "triage", "class_axon", "triage_axon"), sub("^np_share_", "", names(den)))) {
    sh <- den[[paste0("np_share_", v)]]
    den[[paste0("np_dcv_per_um3_axon_", v)]] <- ifelse(is.na(den$dcv_per_um3_axon), NA_real_, ifelse(den$dcv_per_um3_axon == 0, 0, den$dcv_per_um3_axon * sh))
  }
  den$dataset <- ds
  den
}

#' Fit the afferent cut on one variant with the production code. `col` = the density column; NULL = the committed
#' all-detection table itself (the reproduction arm).
anp_fit <- function(ds, variant, tab, cdt) {
  rds <- file.path(ANP_CACHE, sprintf("cell_dcv_threshold_%s_%s.rds", ds, variant))
  if (variant == "all") src <- ANP_DEN[[ds]] else {
    col <- paste0("np_dcv_per_um3_axon_", sub("^np_", "", variant)); sh <- tab[[paste0("np_share_", sub("^np_", "", variant))]]
    d <- tab %>% dplyr::transmute(id, cell_type, grp = if ("grp" %in% names(tab)) grp else NA_character_,
                                  dcv_per_um3_axon = .data[[col]],
                                  dcv_per_um_axon = ifelse(is.na(dcv_per_um_axon), NA_real_, ifelse(dcv_per_um_axon == 0, 0, dcv_per_um_axon * sh)))
    src <- file.path(ANP_CACHE, sprintf("axonal_dcv_density_%s_%s.csv", ds, variant))
    readr::write_csv(d, src)
  }
  cdt$CDT_DENSITY <- cdt$CDT_DENSITY_BANC <- src
  cdt$CDT_OUT <- cdt$CDT_OUT_BANC <- rds
  t <- cdt$compute_cell_dcv_threshold(ds)
  if (is.null(t)) stop("anp_fit(", ds, ", ", variant, "): the production fit returned no threshold")
  t$variant <- variant; t$density_table <- src
  if (variant != "all") t$metric_long <- sub("cell-DCV detections", sprintf("NP-DCVs (%s)", variant), t$metric_long, fixed = TRUE)
  saveRDS(t, rds)
  t
}

afferent_np_dcv_density <- function() {
  dir.create(ANP_DIR, showWarnings = FALSE, recursive = TRUE); dir.create(ANP_CACHE, showWarnings = FALSE, recursive = TRUE)
  if (!exists("fafb.meta") || !exists("banc.meta.all") || !exists("banc.dcv")) stop("source R/startup/load_light.R first")
  if (!exists(".sensory_function")) source("R/figures/panels_peptidergic_classes.R")
  if (!exists(".aw_group")) source("R/figures/panels_afferent_wiring.R")
  cdt <- new.env(parent = globalenv()); sys.source("R/process/cell_dcv_threshold.R", envir = cdt)   # the run guard does not fire here
  ann <- readr::read_csv("data/derived/connectivity/afferent_connectivity_targets.csv", show_col_types = FALSE, progress = FALSE) %>%
    dplyr::select(dataset, cell_type, cell_function, body_part, body_region)
  internal_parts <- utils::read.csv("data/reference/sensory_body_region.csv", stringsAsFactors = FALSE)
  internal_parts <- internal_parts$body_part_sensory[internal_parts$internal %in% c(TRUE, "TRUE")]

  FITS <- list(); TYPES <- list(); CHG <- list(); SHARE <- list(); SUM <- list(); TABS <- list()
  put <- function(ds, variant, key, value) SUM[[length(SUM) + 1]] <<- data.frame(dataset = ds, variant = variant, key = key, value = as.character(value))
  for (ds in c("banc", "fafb")) {
    tab <- anp_neuron_table(ds); TABS[[ds]] <- tab
    variants <- c("all", "np_class", "np_class_whole", "np_triage", if ("np_share_class_axon" %in% names(tab)) c("np_class_axon", "np_triage_axon"))
    sens <- which(tab$is_sensory & !is.na(tab$n_dcv_axon) & tab$n_dcv_axon > 0)   # sensory neurons with a measured axon and a detection on it
    cover <- vapply(setdiff(variants, "all"), function(v) mean(!is.na(tab[[paste0("np_share_", sub("^np_", "", v))]][sens])), 0)
    for (v in names(cover)) put(ds, v, "sensory_neurons_with_np_share_frac", signif(cover[[v]], 4))
    skip <- names(cover)[cover < ANP_MIN_COVER]
    if (length(skip))
      warning(sprintf("afferent_np_dcv(%s): variant(s) %s NOT fitted: the NP share covers %s of sensory neurons (floor %.0f%%).", ds,
                      paste(skip, collapse = ", "), paste(sprintf("%.1f%%", 100 * cover[skip]), collapse = ", "), 100 * ANP_MIN_COVER), call. = FALSE)
    variants <- setdiff(variants, skip)
    put(ds, "np_triage", "triage_share_source", attr(tab, "triage_source"))
    fits <- lapply(stats::setNames(variants, variants), function(v) anp_fit(ds, v, tab, cdt))
    # the reproduction arm must give the committed threshold object (same code, same table, today's meta)
    ref <- readRDS(ANP_THR[[ds]])
    same <- isTRUE(all.equal(fits$all$threshold, ref$threshold)) && identical(sort(fits$all$sensory_types$cell_type[fits$all$sensory_types$dcv_rich]),
                                                                              sort(ref$sensory_types$cell_type[ref$sensory_types$dcv_rich]))
    put(ds, "all", "reproduces_committed_threshold_rds", same)
    if (!same)
      warning(sprintf(paste("afferent_np_dcv(%s): the all-detection refit does NOT reproduce %s (cut %.4f vs %.4f; DCV-rich %d vs %d of %d vs %d",
                            "types): the meta moved since the RDS was fitted. NP-vs-all comparisons below use today's refit of both."),
                      ds, ANP_THR[[ds]], fits$all$threshold, ref$threshold, fits$all$n_sensory_rich, ref$n_sensory_rich,
                      fits$all$n_sensory_types, ref$n_sensory_types), call. = FALSE)
    for (v in variants) {
      t <- fits[[v]]
      FITS[[length(FITS) + 1]] <- data.frame(dataset = ds, variant = v, threshold = t$threshold, auc = t$auc, tpr = t$tpr, fpr = t$fpr,
                                             n_pos_types = t$n_pos_types, n_neg_types = t$n_neg_types, n_sensory_neurons = length(t$sensory_ids),
                                             n_sensory_types = t$n_sensory_types, n_sensory_rich = t$n_sensory_rich,
                                             pct_sensory_rich = 100 * t$n_sensory_rich / t$n_sensory_types)
    }
    # ---- per sensory type: every variant side by side ----
    base <- fits$all$sensory_types
    ty <- base %>% dplyr::transmute(dataset = ds, cell_type, fafb_name = if ("fafb_name" %in% names(base)) fafb_name else NA_character_,
                                    n_neurons = n, f_all = f, rich_all = dcv_rich)
    for (v in setdiff(variants, "all")) {
      s <- fits[[v]]$sensory_types
      if (!setequal(s$cell_type, base$cell_type))
        warning(sprintf("afferent_np_dcv(%s): variant %s measures %d sensory types, the all-detection fit %d; %d differ.", ds, v, nrow(s),
                        nrow(base), length(union(setdiff(s$cell_type, base$cell_type), setdiff(base$cell_type, s$cell_type)))), call. = FALSE)
      k <- match(ty$cell_type, s$cell_type)
      ty[[paste0("f_", v)]] <- s$f[k]; ty[[paste0("rich_", v)]] <- s$dcv_rich[k]
    }
    # NP share of the type's axonal detections: pooled over its sensory neurons (detection-weighted) and the neuron median
    ids <- setdiff(fits$all$sensory_ids, fits$all$dropped_sensory_ids)
    ct <- if (ds == "banc") (banc.meta.all %>% dplyr::transmute(id = as.character(root_id), ct = cell_type) %>% dplyr::distinct(id, .keep_all = TRUE)) else
      (fafb.meta %>% dplyr::transmute(id = as.character(root_783), ct = cell_type) %>% dplyr::distinct(id, .keep_all = TRUE))
    neu <- tab %>% dplyr::filter(id %in% ids) %>% dplyr::mutate(ct = ct$ct[match(id, ct$id)])
    if (ds == "fafb" && any(!is.na(ty$fafb_name))) {       # the fit renames / merges SA_ types: map each FAFB name to its resolved type
      mp <- do.call(rbind, lapply(seq_len(nrow(ty)), function(i) data.frame(from = strsplit(ty$fafb_name[i], "/", fixed = TRUE)[[1]], to = ty$cell_type[i])))
      neu$ct <- ifelse(neu$ct %in% mp$from, mp$to[match(neu$ct, mp$from)], neu$ct)
    }
    neu <- neu %>% dplyr::filter(ct %in% ty$cell_type)
    agg <- function(d, by) d %>% dplyr::group_by(dplyr::across(dplyr::all_of(by))) %>%
      dplyr::summarise(n_neurons = dplyr::n(), n_axonal_detections = sum(n_dcv_axon),
                       np_share_class_pooled = sum(n_dcv_axon * np_share_class, na.rm = TRUE) / sum(n_dcv_axon[!is.na(np_share_class)]),
                       np_share_class_neuron_median = stats::median(np_share_class, na.rm = TRUE),
                       n_neurons_triage = sum(!is.na(np_share_triage)),
                       np_share_triage_pooled = sum(n_dcv_axon * np_share_triage, na.rm = TRUE) / sum(n_dcv_axon[!is.na(np_share_triage)]),
                       np_share_triage_neuron_median = stats::median(np_share_triage, na.rm = TRUE), .groups = "drop")
    tsh <- agg(neu, "ct")
    k <- match(ty$cell_type, tsh$ct)
    ty$n_neurons_measured <- tsh$n_neurons[k]; ty$n_axonal_detections <- tsh$n_axonal_detections[k]
    ty$np_share_class <- tsh$np_share_class_pooled[k]; ty$np_share_triage <- tsh$np_share_triage_pooled[k]; ty$n_neurons_triage <- tsh$n_neurons_triage[k]
    a <- ann[ann$dataset == ds, ]; k <- match(ty$cell_type, a$cell_type)
    ty$cell_function <- a$cell_function[k]; ty$body_part <- a$body_part[k]; ty$body_region <- a$body_region[k]
    ty$modality <- .aw_group(ty$cell_function)
    ty$site <- ifelse(is.na(ty$body_part) | ty$body_part %in% "antenna_or_head", ifelse(ty$body_part %in% "antenna_or_head", "external", NA),
                      ifelse(ty$body_part %in% internal_parts, "internal", "external"))
    TYPES[[ds]] <- ty
    # ---- NP share of axonal detections by group (neurons of the measured sensory types), and over every sensory neuron ----
    neu$modality <- ty$modality[match(neu$ct, ty$cell_type)]; neu$site <- ty$site[match(neu$ct, ty$cell_type)]
    neu$body_region <- ty$body_region[match(neu$ct, ty$cell_type)]
    allsens <- tab %>% dplyr::filter(id %in% ids) %>% dplyr::mutate(all = "all sensory neurons")
    SHARE[[ds]] <- dplyr::bind_rows(
      agg(allsens, "all") %>% dplyr::transmute(grouping = "dataset", group = all, dplyr::across(-all)),
      agg(neu, "modality") %>% dplyr::transmute(grouping = "modality", group = modality, dplyr::across(-modality)),
      agg(neu, "site") %>% dplyr::transmute(grouping = "site", group = site, dplyr::across(-site)),
      agg(neu, "body_region") %>% dplyr::transmute(grouping = "body_region", group = body_region, dplyr::across(-body_region))) %>%
      dplyr::mutate(dataset = ds, .before = 1)
    # ---- which types enter or leave, and what happens to the pattern ----
    for (v in setdiff(variants, "all")) {
      r <- ty[[paste0("rich_", v)]]; f <- ty[[paste0("f_", v)]]; cut <- fits[[v]]$threshold
      ch <- ty[!is.na(r) & r != ty$rich_all, , drop = FALSE]
      if (nrow(ch))
        CHG[[length(CHG) + 1]] <- data.frame(dataset = ds, variant = v, cell_type = ch$cell_type,
          change = ifelse(ch$rich_all, "leaves DCV-rich", "enters DCV-rich"), n_neurons = ch$n_neurons, modality = ch$modality,
          body_part = ch$body_part, site = ch$site, density_all = ch$f_all, cut_all = fits$all$threshold, ratio_to_cut_all = ch$f_all / fits$all$threshold,
          density_np = ch[[paste0("f_", v)]], cut_np = cut, ratio_to_cut_np = ch[[paste0("f_", v)]] / cut,
          np_share = if (grepl("triage", v)) ch$np_share_triage else ch$np_share_class)
      put(ds, v, "types_entering", sum(r & !ty$rich_all, na.rm = TRUE)); put(ds, v, "types_leaving", sum(!r & ty$rich_all, na.rm = TRUE))
      put(ds, v, "types_rich_both", sum(r & ty$rich_all, na.rm = TRUE))
      put(ds, v, "type_density_spearman_all_vs_np", signif(stats::cor(ty$f_all, f, method = "spearman", use = "complete.obs"), 4))
      n_top <- fits$all$n_sensory_rich     # rank view, free of the cut: how many of the top-N all-detection types stay in the NP top N
      put(ds, v, "top_n_rank_overlap", sprintf("%d of %d", length(intersect(ty$cell_type[rank(-ty$f_all, ties.method = "first") <= n_top],
                                                                           ty$cell_type[rank(-f, ties.method = "first") <= n_top])), n_top))
      for (g in c("internal", "external")) {
        w <- ty$site %in% g
        put(ds, v, paste0("rich_types_", g), sprintf("%d of %d", sum(r[w], na.rm = TRUE), sum(w)))
        put(ds, v, paste0("rich_pct_", g), signif(100 * mean(r[w], na.rm = TRUE), 4))
        put(ds, v, paste0("median_type_density_", g), signif(stats::median(f[w], na.rm = TRUE), 4))
      }
      for (g in sort(unique(ty$modality))) { w <- ty$modality %in% g; put(ds, v, paste0("rich_types_modality_", g), sprintf("%d of %d", sum(r[w], na.rm = TRUE), sum(w))) }
    }
    for (g in c("internal", "external")) { w <- ty$site %in% g
      put(ds, "all", paste0("rich_types_", g), sprintf("%d of %d", sum(ty$rich_all[w]), sum(w))); put(ds, "all", paste0("rich_pct_", g), signif(100 * mean(ty$rich_all[w]), 4))
      put(ds, "all", paste0("median_type_density_", g), signif(stats::median(ty$f_all[w]), 4)) }
    for (g in sort(unique(ty$modality))) { w <- ty$modality %in% g; put(ds, "all", paste0("rich_types_modality_", g), sprintf("%d of %d", sum(ty$rich_all[w]), sum(w))) }
    # ---- per-neuron table (tracked) and the neuron table the python step reads (cache) ----
    keep <- c("dataset", "id", "is_sensory", "n_dcv_total", "n_dcv_axon", "axon_um3", "dcv_per_um3_axon",
              grep("^np_share_|^n_triage_sampled$|^np_dcv_per_um3_axon_|^n_axon_o2$", names(tab), value = TRUE))
    out <- tab[tab$id %in% union(ids, unlist(lapply(fits, function(t) t$sensory_ids))) |
                 tab$id %in% .anp_calibration_ids(fits$all$density_table, ds, cdt), keep]
    num <- vapply(out, is.numeric, TRUE); out[num] <- lapply(out[num], signif, 6)
    readr::write_csv(out, file.path(ANP_DIR, sprintf("afferent_np_dcv_neurons_%s.csv.gz", ds)))
  }
  types <- dplyr::bind_rows(TYPES)
  readr::write_csv(types, file.path(ANP_DIR, "afferent_np_dcv_types.csv"))
  fits <- dplyr::bind_rows(FITS); readr::write_csv(fits, file.path(ANP_DIR, "afferent_np_dcv_threshold_fits.csv"))
  chg <- dplyr::bind_rows(CHG);   readr::write_csv(chg, file.path(ANP_DIR, "afferent_np_dcv_rich_changes.csv"))
  share <- dplyr::bind_rows(SHARE); readr::write_csv(share, file.path(ANP_DIR, "afferent_np_dcv_share_by_group.csv"))
  .anp_neuron_tables_for_python()
  seed <- .anp_seed_channels(TABS$banc); readr::write_csv(seed, file.path(ANP_DIR, "afferent_np_dcv_seed_channel_stats.csv"))
  summ <- dplyr::bind_rows(SUM); readr::write_csv(summ, file.path(ANP_DIR, "afferent_np_dcv_summary.csv"))
  .anp_sidecar(fits, share, chg, summ, seed)
  invisible(list(types = types, fits = fits, changes = chg, share = share, summary = summ, seed = seed))
}

#' Ids of the calibration neurons the production fit uses (DCV-rich / DCV-poor groups), so the tracked per-neuron table
#' holds the sensory and calibration neurons and not all 190,000 BANC rows.
.anp_calibration_ids <- function(src, ds, cdt) {
  d <- readr::read_csv(src, show_col_types = FALSE, progress = FALSE, col_types = readr::cols(id = "c", .default = readr::col_guess()))
  if (ds == "banc") return(suppressWarnings(suppressMessages(cdt$.cdt_banc_groups(d)))$id)
  d$id[d$grp %in% c("dcv_rich", "dcv_poor")]
}

#' The neuron tables python/connectivity/afferent_connectivity.py reads, written to the cache by the code of
#' R/process/afferent_wiring_export.R (that script also rewrites tracked inputs of the page panels, so it is not run here).
.anp_neuron_tables_for_python <- function() {
  .rb <- dcv_rich_cut("banc"); .rf <- dcv_rich_cut("fafb")
  b <- banc.meta.all %>%
    dplyr::transmute(id = as.character(root_id), cell_type, super_class, flow, cell_class, cell_function, body_part_sensory, nerve, region,
                     fafb_cell_type = as.character(fafb_cell_type)) %>%
    dplyr::filter(!is.na(id), id != "") %>% dplyr::distinct(id, .keep_all = TRUE)
  bd <- banc.dcv %>% dplyr::transmute(id = as.character(banc_888_id), soma_dcv = .data[[.rb$col]], soma_dcv_all = banc_soma_dcv_density) %>%
    dplyr::filter(!is.na(id)) %>% dplyr::distinct(id, .keep_all = TRUE)
  arrow::write_parquet(b %>% dplyr::left_join(bd, by = "id"), file.path(ANP_CACHE, "afferent_wiring_neurons_banc.parquet"))
  f <- fafb.meta %>%
    dplyr::transmute(id = as.character(root_783), cell_type, super_class, flow, cell_class,
                     nerve = if ("nerve" %in% names(fafb.meta)) nerve else NA_character_, fafb_function = .sensory_function(cell_class),
                     soma_dcv = as.numeric(.data[[.rf$col]]), soma_dcv_all = as.numeric(soma_dcv_density)) %>%
    dplyr::filter(!is.na(id), id != "") %>% dplyr::distinct(id, .keep_all = TRUE)
  arrow::write_parquet(f, file.path(ANP_CACHE, "afferent_wiring_neurons_fafb.parquet"))
}

#' Does a sensory channel's influence rho still follow the DCV density of its seed afferents on NP-DCVs? The sensory half
#' of R/analysis/seed_dcv_vs_channel_rho.R (same seeds, same tests), once per variant; BANC only, as there.
.anp_seed_channels <- function(tab) {
  calc_ids <- as.character(readRDS(pinned_input("data/banc/banc_influence_calculator.rds"))$index_to_id)
  ann <- arrow::read_feather("data/banc/banc_888_annotations_cache.feather") %>% dplyr::mutate(root_id = as.character(.data$root_id))
  reg <- utils::read.csv("data/reference/sensory_body_region.csv", stringsAsFactors = FALSE) %>% dplyr::rename(body_region = "region")
  lab <- ann %>% dplyr::filter(grepl("sensory", .data$super_class), .data$root_id %in% calc_ids, !is.na(.data$cell_function), .data$cell_function != "") %>%
    dplyr::inner_join(reg, by = "body_part_sensory") %>% dplyr::filter(.data$cell_function != "unknown_sensory") %>%
    dplyr::mutate(modality = paste0(.data$cell_function, " | ", .data$body_region, " | ", ifelse(.data$internal, "internal", "external")))
  ss <- utils::read.csv("data/derived/influence/sensory_rank_dcv_region_summary.csv", stringsAsFactors = FALSE) %>% dplyr::filter(!is.na(.data$rho_type))
  ref <- utils::read.csv("data/derived/influence/seed_dcv_vs_channel_rho_stats.csv", stringsAsFactors = FALSE)
  cols <- c(all = "dcv_per_um3_axon", np_class = "np_dcv_per_um3_axon_class", np_triage = "np_dcv_per_um3_axon_triage")
  rows <- list()
  for (v in names(cols)) {
    ax <- data.frame(root_id = tab$id, ax = tab[[cols[[v]]]])
    sd <- lab %>% dplyr::left_join(ax, by = "root_id") %>% dplyr::group_by(.data$modality) %>%
      dplyr::summarise(n_seed = dplyr::n(), n_ax = sum(!is.na(.data$ax)), seed_dcv = stats::median(.data$ax, na.rm = TRUE), .groups = "drop") %>%
      dplyr::inner_join(ss %>% dplyr::select("modality", "site", "rho_type", "rho_type_spec", n_seed_summary = "n_seed"), by = "modality")
    if (mean(sd$n_ax / sd$n_seed) < ANP_MIN_COVER) {
      warning(sprintf("afferent_np_dcv seed channels: variant %s covers %.0f%% of seed afferents -- NOT tested.", v, 100 * mean(sd$n_ax / sd$n_seed)), call. = FALSE)
      next
    }
    ok <- is.finite(sd$seed_dcv)
    for (y in c("rho_type", "rho_type_spec")) {
      ct <- suppressWarnings(stats::cor.test(sd$seed_dcv[ok], sd[[y]][ok], method = "spearman", exact = FALSE))
      d <- sd[ok & is.finite(sd[[y]]), ]; ry <- rank(d[[y]]); rx <- rank(d$seed_dcv); gg <- d$site == "internal"
      b <- function(gv) unname(stats::coef(stats::lm(ry ~ gv + rx))[2])
      obs <- b(gg); set.seed(1); null <- replicate(10000, b(sample(gg)))
      rows[[length(rows) + 1]] <- data.frame(variant = v, y = y, n_channels = sum(ok), seeds_matching_committed_channels = all(sd$n_seed == sd$n_seed_summary),
                                             rho_seed_density = unname(ct$estimate), p_seed_density = ct$p.value,
                                             internal_vs_external_coef_rank = obs, internal_vs_external_p_perm = (1 + sum(abs(null) >= abs(obs))) / 10001)
    }
  }
  out <- dplyr::bind_rows(rows)
  r0 <- ref$rho[ref$set == "6d sensory channels" & ref$y == "rho_type" & ref$x == "seed axonal DCV density"]
  out$committed_rho_all_detections <- ifelse(out$y == "rho_type", r0, ref$rho[ref$set == "6d sensory channels" & ref$y == "rho_type_spec"])
  if (abs(out$rho_seed_density[out$variant == "all" & out$y == "rho_type"] - r0) > 1e-6)
    warning(sprintf(paste("afferent_np_dcv seed channels: the all-detection arm gives rho %.4f, the committed",
                          "data/derived/influence/seed_dcv_vs_channel_rho_stats.csv %.4f -- that table predates its inputs (the channel rho in",
                          "sensory_rank_dcv_region_summary.csv, or the annotations, moved). Compare variants against today's all-detection arm."),
                    out$rho_seed_density[out$variant == "all" & out$y == "rho_type"], r0), call. = FALSE)
  out
}

.anp_sidecar <- function(fits, share, chg, summ, seed) {
  f <- function(x, d = 3) formatC(x, format = "fg", digits = d)
  L <- c("Afferent axonal DCV density on NP-DCVs only, beside all detections", paste("Date:", Sys.Date()),
         "Producer: R/analysis/afferent_np_dcv_density.R (threshold code: R/process/cell_dcv_threshold.R, one path for every variant)",
         "NP-DCV density = the axonal table's density x the neuron's NP share. np_class: class call of Figure 3, every detection",
         "(sensory neurons: all detections; calibration neurons: outside the soma compartment). np_triage: triage call on the capped sample.",
         "Efferent neurons: the afferent measure is taken on afferent axons only; efferents with no axon in the split skeleton leave the",
         "calibration positives inside the production fit, which warns with their count.", "",
         "Threshold fits (DCVs per um^3 of axon; DCV-rich sensory types of types with >= 2 measured neurons):")
  for (i in seq_len(nrow(fits))) L <- c(L, sprintf("  %s %-15s cut %s  AUC %.3f  positives %d / negatives %d types  DCV-rich %d of %d (%.1f%%)", toupper(fits$dataset[i]),
                                                 fits$variant[i], f(fits$threshold[i], 4), fits$auc[i], fits$n_pos_types[i], fits$n_neg_types[i],
                                                 fits$n_sensory_rich[i], fits$n_sensory_types[i], fits$pct_sensory_rich[i]))
  L <- c(L, "", "NP share of axonal detections, pooled over sensory neurons (class call / triage call):")
  s <- share[share$grouping %in% c("dataset", "site", "modality"), ]
  for (i in seq_len(nrow(s))) L <- c(L, sprintf("  %s %-9s %-22s neurons %6d  detections %9s  class %.3f  triage %s (n %d)", toupper(s$dataset[i]), s$grouping[i],
                                               ifelse(is.na(s$group[i]), "(no body part)", s$group[i]), s$n_neurons[i], format(s$n_axonal_detections[i], big.mark = ","),
                                               s$np_share_class_pooled[i], ifelse(is.finite(s$np_share_triage_pooled[i]), sprintf("%.3f", s$np_share_triage_pooled[i]), "NA"),
                                               s$n_neurons_triage[i]))
  L <- c(L, "", "Types whose DCV-rich call changes (variant: type, density / cut):")
  if (nrow(chg)) for (i in seq_len(nrow(chg))) L <- c(L, sprintf("  %s %-15s %-16s %-28s all %s / %s -> NP %s / %s  (modality %s, NP share %.2f, n %d)", toupper(chg$dataset[i]),
                                                               chg$variant[i], chg$change[i], chg$cell_type[i], f(chg$density_all[i]), f(chg$cut_all[i]), f(chg$density_np[i]),
                                                               f(chg$cut_np[i]), chg$modality[i], chg$np_share[i], chg$n_neurons[i])) else L <- c(L, "  none")
  L <- c(L, "", "Seed-channel check (BANC; rho between a channel's influence rho and its seeds' median axonal density):")
  for (i in seq_len(nrow(seed))) L <- c(L, sprintf("  %-10s %-14s rho %.3f (P %s; n %d channels)  internal-vs-external adjusted for seed density: P %s", seed$variant[i], seed$y[i],
                                                  seed$rho_seed_density[i], f(seed$p_seed_density[i], 2), seed$n_channels[i], f(seed$internal_vs_external_p_perm[i], 2)))
  L <- c(L, "", "Key / value summary: data/derived/afferent_np_dcv/afferent_np_dcv_summary.csv")
  writeLines(L, file.path(ANP_DIR, "afferent_np_dcv_stats.txt"))
}

if (!interactive() && sys.nframe() == 0L) {
  suppressMessages(source("R/startup/load_light.R"))
  r <- afferent_np_dcv_density()
  print(as.data.frame(r$fits), row.names = FALSE)
  cat(readLines(file.path(ANP_DIR, "afferent_np_dcv_stats.txt")), sep = "\n")
}
