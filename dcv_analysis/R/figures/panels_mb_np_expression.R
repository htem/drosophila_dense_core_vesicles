########################################################################
#### Mushroom-body cell types: Aso 2019 expression vs somatic DCV     ####
########################################################################
# COMPUTE HELPERS ONLY, kept for R/text/numbers.R (.mb_arm in R/text/numbers_orphan_panels.R loads
# these definitions: mb_np_expression_data(), MB_EXPR). No panel is drawn from this file.
# Mushroom-body cell types from Aso et al. 2019 (eLife 49257, GSE139889; bulk RNA-seq of FACS-sorted
# split-GAL4 types) against FAFB soma DCV density. Each sample is already one MB type, mapped to
# connectome names via the vault synonym table. Kenyon cells are kept on purpose: they express sNPF
# yet hold few somatic DCVs (the KC exclusion applies to threshold calibration, not here).
# Inputs : data/derived/single_cell/mb_aso2019_{np_expression,type_map}.csv (python/single_cell/mb_aso_np_expression.py);
#          fafb.meta via R/startup/load_meta.R
########################################################################

MB_EXPR <- "data/single_cell/mb_aso2019_np_expression.csv"
MB_MAP  <- "data/derived/single_cell/mb_aso2019_type_map.csv"

#' MB class of a connectome cell type, for colour: Kenyon cell, MBON, dopaminergic, or other.
.mb_class <- function(x) {
  dplyr::case_when(grepl("^KC", x) ~ "Kenyon cell",
                   grepl("^MBON", x) ~ "MBON",
                   grepl("^(PAM|PPL1)", x) ~ "dopaminergic",
                   TRUE ~ "other")
}

# One row per Aso type: summed panel expression and neuron-weighted median soma DCV density.
mb_np_expression_data <- function() {
  for (p in c(MB_EXPR, MB_MAP)) if (!file.exists(p)) {
    warning("panels_mb_np_expression: ", p, " ABSENT -- run python3 python/single_cell/mb_aso_np_expression.py. ",
            "SKIPPED rather than computed from part of its inputs.", call. = FALSE)
    return(NULL)
  }
  if (!exists("fafb.meta")) stop("needs fafb.meta")
  ex  <- readr::read_csv(MB_EXPR, show_col_types = FALSE)
  map <- readr::read_csv(MB_MAP,  show_col_types = FALSE) %>%
    dplyr::filter(!is.na(connectome_cell_type), connectome_cell_type != "")

  n_unres <- dplyr::n_distinct(ex$aso_type) - dplyr::n_distinct(map$aso_type)
  if (n_unres > 0)
    warning("panels_mb_np_expression: ", n_unres, " Aso cell type(s) resolve to no connectome ",
            "name and are absent from the arm; they are listed in ", MB_MAP, call. = FALSE)

  # per connectome type: the median somatic DCV density and how many neurons carry it
  ct <- fafb.meta %>%
    dplyr::filter(!is.na(soma_dcv_density), soma_dcv_density > 0,
                  !is.na(cell_type), cell_type != "") %>%
    dplyr::group_by(cell_type) %>%
    dplyr::summarise(dcv = stats::median(soma_dcv_density), n = dplyr::n(), .groups = "drop")

  d <- map %>%
    dplyr::left_join(ct, by = c("connectome_cell_type" = "cell_type")) %>%
    dplyr::group_by(aso_type) %>%
    dplyr::summarise(
      # a broad class (KC-gamma, alpha'3) covers several connectome types: weight their medians
      # by how many neurons each holds, which is what the sorted sample actually pooled
      dcv = if (all(is.na(dcv))) NA_real_ else stats::weighted.mean(dcv, n, na.rm = TRUE),
      n_neurons = sum(n, na.rm = TRUE),
      n_types = dplyr::n(),
      types = paste(connectome_cell_type, collapse = ", "),
      cls = .mb_class(connectome_cell_type[1]),
      .groups = "drop") %>%
    dplyr::inner_join(ex %>% dplyr::select(aso_type, n_samples, np = panel_expr_mean),
                      by = "aso_type") %>%
    dplyr::filter(is.finite(dcv), dcv > 0, is.finite(np), np > 0)

  n_no_dcv <- dplyr::n_distinct(map$aso_type) - nrow(d)
  if (n_no_dcv > 0)
    message(sprintf("  MB arm: %d mapped Aso type(s) have no FAFB somatic DCV measurement and are dropped",
                    n_no_dcv))
  d
}
