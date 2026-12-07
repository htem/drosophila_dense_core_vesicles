# Diagonal ratios of the DCV-percentile wiring matrix by stratification arm (review plot, not a page panel).
#
# For the top (> 99th percentile) and bottom (< 1st) brackets of BANC intrinsic neurons: observed / expected synapses
# among neurons of the bracket, with the expectation formed within neuropil alone (the published matrix) and within
# neuropil x super-class pair, x hemilineage pair and x cell-class pair. Point and bar: observed over the mean and the
# 2.5-97.5% range of 1,000 degree-preserving rewirings within stratum. Open diamond: the composition expectation with
# the lineage or class labels permuted, i.e. what strata of that size cost on their own. Arms with fewer than 100
# observed synapses in the cell are left out and listed in the caption.
#
# In : data/derived/connectivity/assortativity_stratified_summary.csv (python/connectivity/dcv_assortativity_stratified.py)
# Out: data/derived/connectivity/assortativity_stratified_diagonal.{png,pdf}
#   DCV_ASSEMBLY_ONLY=1 Rscript R/analysis/assortativity_stratified_plot.R

suppressMessages({ library(dplyr); library(ggplot2) })
Sys.setenv(DCV_ASSEMBLY_ONLY = "1")            # colours and theme only; no metadata is read
source("R/startup/load_light.R")

ASP_IN <- "data/derived/connectivity/assortativity_stratified_summary.csv"
ASP_OUT <- "data/derived/connectivity/assortativity_stratified_diagonal"
ASP_MIN_SYN <- 100
ASP_ARMS <- c(published = "neuropil (published)",
              super_class_pair = "+ super-class pair",
              same_super_class = "same super class only",
              hemilineage_annotated = "neuropil, hemilineage-annotated pairs",
              hemilineage_source = "+ source hemilineage",
              hemilineage_target = "+ target hemilineage",
              hemilineage_pair = "+ hemilineage pair",
              cell_class_annotated = "neuropil, cell-class-annotated pairs",
              cell_class_pair = "+ cell-class pair")

build_assortativity_stratified_plot <- function() {
  if (!file.exists(ASP_IN)) stop(ASP_IN, " ABSENT: run python/connectivity/dcv_assortativity_stratified.py")
  S <- readr::read_csv(ASP_IN, show_col_types = FALSE)
  long <- function(tag, lab) S %>% dplyr::transmute(
    arm, bracket = lab, observed = .data[[paste0(tag, "_observed")]], oe = .data[[paste0(tag, "_oe_edge_w")]],
    lo = .data[[paste0(tag, "_oe_edge_w_lo")]], hi = .data[[paste0(tag, "_oe_edge_w_hi")]],
    published = .data[[paste0(tag, "_oe_published_edge_neuropil")]])
  d <- dplyr::bind_rows(long("top", "top 1% (DCV-rich)"), long("bottom", "bottom 1% (DCV-poor)"))
  d <- d %>% dplyr::filter(arm %in% names(ASP_ARMS))
  dropped <- d %>% dplyr::filter(observed < ASP_MIN_SYN)
  d <- d %>% dplyr::filter(observed >= ASP_MIN_SYN) %>%
    dplyr::mutate(arm_label = factor(ASP_ARMS[arm], levels = rev(unname(ASP_ARMS))),
                  bracket = factor(bracket, levels = c("top 1% (DCV-rich)", "bottom 1% (DCV-poor)")))
  # the calibration: same strata, labels permuted (composition expectation)
  cal <- dplyr::bind_rows(lapply(c("top", "bottom"), function(tag) {
    S %>% dplyr::filter(grepl("_labels_permuted$", arm)) %>%
      dplyr::transmute(arm = sub("_labels_permuted$", "", arm), observed = .data[[paste0(tag, "_observed")]],
                       oe = .data[[paste0(tag, "_oe_analytic")]],
                       bracket = c(top = "top 1% (DCV-rich)", bottom = "bottom 1% (DCV-poor)")[[tag]])
  })) %>% dplyr::filter(observed >= ASP_MIN_SYN, is.finite(oe)) %>%
    dplyr::mutate(arm_label = factor(ASP_ARMS[arm], levels = rev(unname(ASP_ARMS))), bracket = factor(bracket, levels = levels(d$bracket)))
  ref <- d %>% dplyr::distinct(bracket, published)
  set <- unique(S$synapse_set)
  cap <- paste0(
    "Synapse set: ", set, if (set != "gcs") " (not the set the published matrix is drawn from; dotted line: published value on that set)" else "",
    ". Point and bar: observed / mean and 2.5-97.5% of ", unique(S$n_draws), " rewirings within stratum. ",
    "Open diamond: labels permuted (the cost of strata this small). ",
    if (nrow(dropped)) paste0("Not drawn (fewer than ", ASP_MIN_SYN, " synapses): ",
                              paste(sprintf("%s, %s (%d)", ASP_ARMS[dropped$arm], sub(" \\(.*", "", dropped$bracket), as.integer(dropped$observed)), collapse = "; "), ".") else "")
  p <- ggplot(d, aes(x = oe, y = arm_label)) +
    geom_vline(xintercept = 1, colour = "grey60", linewidth = 0.3) +
    geom_vline(data = ref, aes(xintercept = published), linetype = "dotted", colour = paper.cols[["banc"]], linewidth = 0.4) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0, colour = paper.cols[["banc"]], linewidth = 0.5) +
    geom_point(colour = paper.cols[["banc"]], size = 1.8) +
    geom_point(data = cal, shape = 5, colour = "black", size = 1.8, stroke = 0.4) +
    facet_wrap(~ bracket, nrow = 1) +
    scale_x_continuous(trans = "log2", breaks = c(1, 1.5, 2, 3, 4), limits = c(0.9, 4.2)) +
    annotation_logticks(sides = "b", base = 2, short = grid::unit(0, "pt"), mid = grid::unit(0, "pt"), long = grid::unit(2, "pt"), linewidth = 0.2) +
    labs(x = "observed / expected synapses within the bracket", y = "expectation formed within",
         title = "DCV-percentile wiring by stratification arm", caption = wrap_sub(cap, 150)) +
    theme_paper() + theme(plot.caption = element_text(hjust = 0, size = rel(0.7)), plot.caption.position = "plot", plot.title.position = "plot", panel.spacing.x = grid::unit(14, "pt"))
  ggsave(paste0(ASP_OUT, ".png"), p, width = 8, height = 4.2, dpi = 300, bg = "white")
  ggsave(paste0(ASP_OUT, ".pdf"), p, width = 8, height = 4.2, device = cairo_pdf, bg = "white")
  message("wrote ", ASP_OUT, ".png/.pdf")
  invisible(d)
}

if (sys.nframe() == 0) build_assortativity_stratified_plot()
