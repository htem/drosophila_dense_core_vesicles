###########################################################################################
####  DRAFT afferent panels on NP-DCVs only (not on any page)                          ####
###########################################################################################
# NP-DCV versions of the afferent panels, written as
# SEPARATE draft assets under figures/exploratory/afferent_np_dcv/links/ so the page assets, the legends and
# assemble_manuscript.R are untouched until ASB decides whether the pages switch:
#   afferent_np_dcv_sensory_types_{banc,fafb}        the page panel cell_dcv_sensory_peptidergic_types_* on NP-DCVs
#   afferent_np_dcv_wiring_{targets,inputs}_{banc,fafb}   the page panels afferent_wiring_* on NP-DCVs
#   afferent_np_dcv_all_vs_np_types_{banc,fafb}      new: each sensory type, all-detection against NP-DCV axonal density
#   afferent_np_dcv_share_by_modality_{banc,fafb}    new: NP share of a type's axonal detections, by modality
# The first two are drawn by the PAGE PANELS' OWN CODE (panel_sensory_peptidergic(), .aw_scatter()): the function body is
# taken as it stands and only its string constants (input paths, asset stem, axis wording) are swapped, so a draft cannot
# drift from the page panel's drawing code and no parallel copy of either panel exists. If the pages switch, the change is
# to the production inputs (the axonal tables and data/thresholds/cell_dcv_threshold*.rds), not to this file.
# Inputs: R/analysis/afferent_np_dcv_density.R (data/derived/afferent_np_dcv/, data/cache/afferent_np_dcv/) and
#         python/connectivity/afferent_connectivity_np.py (afferent_np_dcv_connectivity_*.csv).
#   Rscript R/figures/panels_afferent_np_dcv.R            # variant np_class; ANP_PANEL_VARIANT=np_triage for the triage call
suppressMessages({ library(dplyr); library(ggplot2) })

ANPF_FIG <- "exploratory/afferent_np_dcv"
ANPF_DIR <- "data/derived/afferent_np_dcv"
ANPF_CACHE <- "data/cache/afferent_np_dcv"
ANPF_VARIANT_LABEL <- c(np_class = "class call, every detection", np_class_whole = "class call, whole-neuron share throughout",
                        np_triage = "triage call, capped sample", np_class_axon = "class call, axonal detections",
                        np_triage_axon = "triage call, sampled axonal detections")

#' Replace string constants inside a function body (fixed matches), leaving the code itself untouched.
.anpf_swap <- function(x, map) {
  if (is.character(x)) { for (k in names(map)) x <- gsub(k, map[[k]], x, fixed = TRUE); return(x) }
  if (is.call(x) || is.pairlist(x)) for (i in seq_along(x)) {
    if (identical(x[[i]], quote(expr = )) || is.null(x[[i]])) next
    x[[i]] <- .anpf_swap(x[[i]], map)
  }
  x
}
.anpf_inputs <- function(ds, variant) {
  f <- c(rds = file.path(ANPF_CACHE, sprintf("cell_dcv_threshold_%s_%s.rds", ds, variant)),
         den = file.path(ANPF_CACHE, sprintf("axonal_dcv_density_%s_%s.csv", ds, variant)))
  if (!all(file.exists(f))) stop("panels_afferent_np_dcv: ", paste(f[!file.exists(f)], collapse = ", "),
                                 " absent -- run Rscript R/analysis/afferent_np_dcv_density.R (variant ", variant, " is not fitted for ", ds, "?)")
  f
}

#' The page panel cell_dcv_sensory_peptidergic_types_<ds>, drawn by its own code on the NP-DCV table and cut.
anpf_sensory_types <- function(ds, variant = "np_class") {
  if (!exists("panel_sensory_peptidergic")) source("R/figures/panels_peptidergic_classes.R")
  inp <- .anpf_inputs(ds, variant)
  f <- panel_sensory_peptidergic
  map <- c("data/thresholds/cell_dcv_threshold_banc.rds" = inp[["rds"]], "data/thresholds/cell_dcv_threshold.rds" = inp[["rds"]],
           "data/banc/banc_888_axonal_dcv_density.csv" = inp[["den"]], "data/fafb/fafb_783_axonal_dcv_density.csv" = inp[["den"]],
           "axonal DCV density (DCVs per" = "axonal NP-DCV density (NP-DCVs per",
           "DCV-rich sensory cell types in %s:" = paste0("NP-DCVs only (", ANPF_VARIANT_LABEL[[variant]], "). DCV-rich sensory cell types in %s:"),
           "of axonal DCV density --" = "of axonal NP-DCV density --")
  body(f) <- .anpf_swap(body(f), map)
  env <- new.env(parent = environment(panel_sensory_peptidergic))
  env$cell_dcv_sensory_threshold <- function(dataset) readRDS(inp[["rds"]])   # the NP cut and its sensory_types, not the page RDS
  environment(f) <- env
  slot <- if (ds == "banc") SENSORY_TYPES_BANC_SLOT else PAGE_W
  p <- f(ds, slot_in = slot)
  nm <- sprintf("afferent_np_dcv_sensory_types_%s", ds)
  if (ds == "banc") save_panel(p, nm, .hx_w(slot), SENSORY_TYPES_BANC_H + 1, fig = ANPF_FIG, h_main = SENSORY_TYPES_BANC_H) else
    save_panel(p, nm, .hx_w(PAGE_W), 4.0, fig = ANPF_FIG, h_main = 2.5)
  st <- attr(p, "stats")
  write_stat_sidecar(file.path("figures", ANPF_FIG, "links", nm), sub("cell_dcv_sensory_peptidergic_types_", "afferent_np_dcv_sensory_types_", st$title),
                     c(sprintf("NP-DCV variant: %s (%s). DRAFT, on no page.", variant, ANPF_VARIANT_LABEL[[variant]]), st$lines), st$table)
  invisible(p)
}

#' The page panels afferent_wiring_{targets,inputs}_<ds>, drawn by .aw_scatter() on the NP-DCV afferent axis.
anpf_wiring <- function(datasets = c("banc", "fafb"), variant = "np_class") {
  aw <- new.env(parent = globalenv()); sys.source("R/figures/panels_afferent_wiring.R", envir = aw)
  rd <- function(k) readr::read_csv(file.path(ANPF_DIR, sprintf("afferent_np_dcv_connectivity_%s.csv", k)), show_col_types = FALSE, progress = FALSE)
  tmp <- file.path(tempdir(), paste0("anpf_", c("targets", "inputs", "stats"), "_", variant, ".csv"))
  for (i in 1:3) { d <- rd(c("targets", "inputs", "stats")[i]); d <- d[d$variant == variant, ]
    if (!nrow(d)) stop("panels_afferent_np_dcv: no rows for variant ", variant, " -- run python3 python/connectivity/afferent_connectivity_np.py")
    readr::write_csv(d, tmp[i]) }
  aw$AW_SRC <- c(targets = tmp[1], inputs = tmp[2], wiring = NA, stats = tmp[3], tests = NA)
  aw$AW_FIG <- ANPF_FIG
  aw$AW_H_MAIN <- stats::setNames(aw$AW_H_MAIN, sub("^afferent_wiring_", "afferent_np_dcv_wiring_", names(aw$AW_H_MAIN)))
  for (ds in datasets) {
    if (!any(rd("stats")$dataset == ds & rd("stats")$variant == variant)) { warning("anpf_wiring: variant ", variant, " has no ", ds, " rows -- SKIPPED", call. = FALSE); next }
    inp <- .anpf_inputs(ds, variant)
    f <- aw$.aw_scatter
    body(f) <- .anpf_swap(body(f), c("data/thresholds/cell_dcv_threshold_banc.rds" = inp[["rds"]], "data/thresholds/cell_dcv_threshold.rds" = inp[["rds"]],
                                     "afferent_wiring_%s_%s" = "afferent_np_dcv_wiring_%s_%s",
                                     "afferent axonal DCV density (DCVs per" = "afferent axonal NP-DCV density (NP-DCVs per",
                                     "Afferent DCV vs %s' DCV (%s)" = paste0("NP-DCVs only (", ANPF_VARIANT_LABEL[[variant]], "). Afferent NP-DCV vs %s' DCV (%s)"),
                                     "data/derived/connectivity/afferent_connectivity_stats.csv" = file.path(ANPF_DIR, "afferent_np_dcv_connectivity_stats.csv")))
    environment(f) <- aw
    for (side in c("targets", "inputs")) f(ds, side)
  }
  invisible(TRUE)
}

#' New: each sensory cell type, axonal density on all detections against NP-DCVs, with both cuts. A type above the
#' horizontal line and left of the vertical one enters the DCV-rich set on NP-DCVs; below and right, it leaves.
anpf_all_vs_np <- function(ds, variant = "np_class") {
  if (!exists(".aw_group")) source("R/figures/panels_afferent_wiring.R")
  ty <- readr::read_csv(file.path(ANPF_DIR, "afferent_np_dcv_types.csv"), show_col_types = FALSE, progress = FALSE) %>% dplyr::filter(.data$dataset == ds)
  fits <- readr::read_csv(file.path(ANPF_DIR, "afferent_np_dcv_threshold_fits.csv"), show_col_types = FALSE, progress = FALSE) %>% dplyr::filter(.data$dataset == ds)
  fc <- paste0("f_", variant); rc <- paste0("rich_", variant)
  if (!fc %in% names(ty) || all(is.na(ty[[fc]]))) { warning("anpf_all_vs_np: variant ", variant, " not fitted for ", ds, " -- SKIPPED", call. = FALSE); return(invisible(NULL)) }
  d <- ty %>% dplyr::transmute(cell_type, f_all, f_np = .data[[fc]], rich_all, rich_np = .data[[rc]],
                               group = factor(.aw_group(cell_function), levels = names(AW_GROUPS))) %>%
    dplyr::filter(is.finite(f_all), is.finite(f_np))
  n_zero <- sum(d$f_all <= 0 | d$f_np <= 0); d <- d[d$f_all > 0 & d$f_np > 0, ]
  cut_all <- fits$threshold[fits$variant == "all"]; cut_np <- fits$threshold[fits$variant == variant]
  share <- stats::median(d$f_np / d$f_all)     # the typical type's NP share: the dotted diagonal
  chg <- d[d$rich_all != d$rich_np, ]
  xr <- range(d$f_all)
  p <- house_scatter(d, f_all, f_np, colour = group, log_x = TRUE, log_y = TRUE, point_size = 0.9, alpha = 0.8)
  p$layers <- c(list(annotate("segment", x = xr[1], xend = xr[2], y = xr[1] * share, yend = xr[2] * share, linetype = "dotted",
                              colour = paper_col("mid_grey"), linewidth = 0.3),
                     threshold_vline(cut_all), threshold_hline(cut_np)), p$layers)
  p <- p + house_labels(data = chg, aes(f_all, f_np, label = cell_type), colour = house_col("ink"), inherit.aes = FALSE, box.padding = 0.6, force = 4) +
    scale_colour_manual(values = .aw_cols(), drop = TRUE, name = NULL, labels = function(b) sub("^proprioception$", "proprio.", b)) +
    guides(colour = guide_house_keys(nrow = 2, override.aes = list(size = 1.4, alpha = 1))) +
    theme(legend.location = "plot", legend.justification = "left") + logticks_paper() +
    labs(title = sprintf("Afferent axonal density, all detections vs NP-DCVs (%s; %s)", toupper(ds), ANPF_VARIANT_LABEL[[variant]]),
         subtitle = paste0("One point per sensory cell type (median over its neurons). Dashed: the DCV-rich cut fitted on each measure by the same code ",
                           "(vertical, all detections; horizontal, NP-DCVs). Dotted: the median type's NP share. Named: types whose call changes."),
         x = "axonal DCV density, all detections (DCVs per \u03bcm\u00b3)", y = "axonal NP-DCV density (NP-DCVs per \u03bcm\u00b3)")
  nm <- sprintf("afferent_np_dcv_all_vs_np_types_%s", ds); w <- house_w(PAGE_W / 2); h <- 3.3
  save_panel(p, nm, w, h + label_block_height(plot_label_text(p), w), fig = ANPF_FIG, h_main = h)
  write_stat_sidecar(file.path("figures", ANPF_FIG, "links", nm), sprintf("Afferent axonal density, all detections vs NP-DCVs (%s)", toupper(ds)), c(
    sprintf("NP-DCV variant: %s (%s). DRAFT, on no page.", variant, ANPF_VARIANT_LABEL[[variant]]),
    sprintf("Sensory cell types plotted: %d (%d with a zero density are off the log axes)", nrow(d), n_zero),
    sprintf("Cut, all detections: %.2f; cut, NP-DCVs: %.2f DCVs per um^3 of axon (R/process/cell_dcv_threshold.R, one code path)", cut_all, cut_np),
    sprintf("DCV-rich on all detections: %d; on NP-DCVs: %d; on both: %d; entering: %d; leaving: %d", sum(d$rich_all), sum(d$rich_np),
            sum(d$rich_all & d$rich_np), sum(!d$rich_all & d$rich_np), sum(d$rich_all & !d$rich_np)),
    sprintf("Spearman rho across types, all detections vs NP-DCVs: %.3f; median type NP share %.3f", stats::cor(d$f_all, d$f_np, method = "spearman"), share),
    "Source: data/derived/afferent_np_dcv/afferent_np_dcv_types.csv, afferent_np_dcv_threshold_fits.csv"),
    table = as.data.frame(chg %>% dplyr::transmute(cell_type, change = ifelse(rich_np, "enters", "leaves"), modality = as.character(group),
                                                  all = signif(f_all, 3), np = signif(f_np, 3))))
  invisible(p)
}

#' New: the NP share of a sensory type's axonal detections, by modality. One box per modality and NP call.
anpf_share_by_modality <- function(ds) {
  if (!exists(".aw_group")) source("R/figures/panels_afferent_wiring.R")
  ty <- readr::read_csv(file.path(ANPF_DIR, "afferent_np_dcv_types.csv"), show_col_types = FALSE, progress = FALSE) %>% dplyr::filter(.data$dataset == ds)
  d <- dplyr::bind_rows(
    ty %>% dplyr::transmute(cell_type, modality, call = "class call", share = np_share_class, n_cov = n_neurons_measured, n = n_neurons_measured),
    ty %>% dplyr::transmute(cell_type, modality, call = "triage call", share = np_share_triage, n_cov = n_neurons_triage, n = n_neurons_measured)) %>%
    dplyr::filter(is.finite(share), n_cov >= 0.5 * n)     # a type's triage share needs at least half its neurons covered
  # the triage facet is drawn only when the triage share covers at least half the dataset's sensory types
  n_tri <- sum(d$call == "triage call"); n_cls <- sum(d$call == "class call")
  if (n_tri < 0.5 * n_cls) {
    warning(sprintf(paste("anpf_share_by_modality(%s): the triage NP share covers %d of %d sensory types -- the triage facet is NOT drawn",
                          "(the per-neuron triage aggregate for afferents is on O2: $DCV_SSL_DATA1/fig2_final3/np_soma_density/agg/)."), ds, n_tri, n_cls), call. = FALSE)
    d <- d[d$call == "class call", ]
  }
  calls <- unique(d$call)
  ord <- names(sort(tapply(d$share[d$call == "class call"], d$modality[d$call == "class call"], stats::median)))
  d$modality <- factor(d$modality, levels = ord)
  p <- house_box(d, modality, share, points_below = 400) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1)) +
    scale_x_discrete(labels = function(b) sub("^proprioception$", "proprio.", b)) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
    labs(title = sprintf("NP share of afferent axonal detections by modality (%s)", toupper(ds)),
         subtitle = paste0("One point per sensory cell type: the share of its neurons' axonal detections called neuropeptidergic ",
                           "(detection-weighted over the type's neurons). Modalities ordered by the class-call median."),
         x = NULL, y = "NP share of axonal detections")
  if (length(calls) > 1) p <- p + facet_wrap(~call, nrow = 1)
  nm <- sprintf("afferent_np_dcv_share_by_modality_%s", ds); w <- house_w(PAGE_W * if (length(calls) > 1) 0.6 else 0.4); h <- 3.0
  save_panel(p, nm, w, h + label_block_height(plot_label_text(p), w), fig = ANPF_FIG, h_main = h)
  tb <- d %>% dplyr::group_by(call, modality) %>%
    dplyr::summarise(types = dplyr::n(), median_share = signif(stats::median(share), 3), q25 = signif(stats::quantile(share, 0.25), 3),
                     q75 = signif(stats::quantile(share, 0.75), 3), .groups = "drop")
  write_stat_sidecar(file.path("figures", ANPF_FIG, "links", nm), sprintf("NP share of afferent axonal detections by modality (%s)", toupper(ds)), c(
    "DRAFT, on no page. Class call: every detection of the type's sensory neurons. Triage call: capped sample (up to 256 DCVs per neuron).",
    sprintf("Sensory cell types: %d (class call)%s", sum(d$call == "class call"),
            if ("triage call" %in% calls) sprintf(", %d (triage call)", sum(d$call == "triage call")) else "; triage call not available for this dataset on this machine"),
    "Source: data/derived/afferent_np_dcv/afferent_np_dcv_types.csv"), table = as.data.frame(tb))
  invisible(p)
}

build_afferent_np_dcv_panels <- function(variant = Sys.getenv("ANP_PANEL_VARIANT", "np_class")) {
  for (ds in c("banc", "fafb")) { anpf_sensory_types(ds, variant); anpf_all_vs_np(ds, variant); anpf_share_by_modality(ds) }
  anpf_wiring(variant = variant)
  cat("wrote figures/", ANPF_FIG, "/links/afferent_np_dcv_* -- OPEN THE PNGs\n", sep = "")
}

if (!interactive() && sys.nframe() == 0L) {
  suppressMessages(source("R/startup/load_light.R"))
  build_afferent_np_dcv_panels()
}
