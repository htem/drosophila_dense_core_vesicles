########################################################################
#### DCV-rich counts (binarised analysis)                           ####
########################################################################
# Counts DCV-rich cell types per super class, cell class, sub-class and hemilineage, FAFB and BANC.
# DCV-rich is a CELL-TYPE call: the type's median soma DCV density exceeds the dataset threshold
# (median, not mean, because density is right-skewed). A "majority of neurons above threshold"
# rule is reported alongside as a cross-check.
# Provides dcv_rich_celltypes(), used by numbers.R and the cns_network scripts. The eight
# soma_dcv_rich_fraction_by_* panels this file drew were on no page and were retired on 2026-10-24.
#   source("R/figures/panels_dcv_rich_counts.R"); dcv_rich_celltypes(...)

suppressMessages({ library(ggplot2); library(dplyr); library(tidyr); library(scales) })

# Most frequent non-empty value of x (NA if none).
.modal <- function(x) {
  x <- x[!is.na(x) & x != ""]
  if (!length(x)) return(NA_character_)
  names(sort(table(x), decreasing = TRUE))[1]
}

#' One row per cell type: median density, DCV-rich flag, and the type's grouping labels.
dcv_rich_celltypes <- function(data, density_col, threshold, group_cols) {
  gc <- intersect(group_cols, colnames(data))
  d <- data %>%
    dplyr::filter(!is.na(.data[[density_col]]), .data[[density_col]] > 0,
                  !is.na(cell_type), cell_type != "")
  ct <- d %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(
      med = median(.data[[density_col]]),
      frac_neurons_rich = mean(.data[[density_col]] > threshold),
      n = dplyr::n(),
      dplyr::across(dplyr::all_of(gc), .modal),
      .groups = "drop") %>%
    dplyr::mutate(dcv_rich = med > threshold,
                  dcv_rich_majority = frac_neurons_rich > 0.5)
  ct
}


