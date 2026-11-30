###########################################################################
####  Efferent cell types: vesicle CARGO against in-volume output      ####
###########################################################################
# COMPUTE HELPER ONLY, kept for R/text/numbers.R (fig5_count_output_* rows), which sys.sources this
# file and calls .ecvo_data(). It draws no panel.
# Per BANC efferent CELL TYPE: median soma DCV COUNT and median output synapses made inside the volume.
# Input: data/derived/influence/efferent_cns_output.csv (python/influence/efferent_cns_output.py), banc.dcv.all.
# dplyr verbs are namespace-qualified: startup.R attaches MASS and plyr after dplyr, which mask
# select() and count().
suppressMessages({ library(dplyr) })

ECVO_SRC  <- "data/derived/influence/efferent_cns_output.csv"
ECVO_MIN_N <- 1L

#' Per-cell-type medians of DCV count and in-volume output (root ids joined as character).
.ecvo_data <- function() {
  if (!file.exists(ECVO_SRC))
    stop("panels_efferent_count_vs_output: ", ECVO_SRC, " ABSENT. Build it with\n",
         "  python3 python/influence/efferent_cns_output.py")
  o <- readr::read_csv(ECVO_SRC, show_col_types = FALSE, progress = FALSE,
                       col_types = readr::cols(root_id = readr::col_character(),
                                               nucleus_id = readr::col_character(),
                                               .default = readr::col_guess()))
  # DCV count comes from the loader; efferent_cns_output.csv carries density only.
  cnt <- banc.dcv.all %>%
    dplyr::filter(!is.na(.data$banc_root_id), !is.na(.data$banc_soma_dcv_count)) %>%
    transmute(root_id = as.character(.data$banc_root_id),
              dcv_count = .data$banc_soma_dcv_count,
              super_class = .data$super_class) %>%
    distinct(.data$root_id, .keep_all = TRUE)
  j <- o %>% dplyr::select(root_id, cell_type, cns_output_syn) %>% inner_join(cnt, by = "root_id")
  hit <- nrow(j)
  if (hit < 0.5 * nrow(o)) warning(
    "panels_efferent_count_vs_output: the DCV-count join reached only ", hit, " of ", nrow(o),
    " efferent neurons -- check that root_id was read as CHARACTER on BOTH sides (18-digit ids ",
    "read as double stringify to 7.2e+17 and every join misses while the figure still draws).",
    call. = FALSE)
  j %>% dplyr::filter(!is.na(.data$cell_type), .data$cell_type != "") %>%
    dplyr::group_by(.data$cell_type) %>%
    dplyr::summarise(n = dplyr::n(),
              dcv = stats::median(.data$dcv_count, na.rm = TRUE),
              out = stats::median(.data$cns_output_syn, na.rm = TRUE),
              super_class = names(sort(table(.data$super_class[!is.na(.data$super_class)]),
                                       decreasing = TRUE))[1],
              .groups = "drop") %>%
    dplyr::filter(.data$n >= ECVO_MIN_N, is.finite(.data$dcv), .data$dcv > 0)
}
