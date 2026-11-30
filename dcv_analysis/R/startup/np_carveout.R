# np_carveout.R -- OPTIONAL restriction of DCV density and count to neuropeptidergic (NP) vesicle kinds.
# OFF BY DEFAULT: the paper's soma density -- figure 1, both DCV-rich thresholds and every DCV-rich call --
# uses ALL detections. NP-specificity comes from the vision arm (whole-cell primary neurite / linker), not from
# a hand-metric kind carve-out of the density. The kinds themselves are still used: figure 2's metrics-only
# embedding draws them. The carve-out buys nothing on figure 1 (known-peptide AUC unchanged, L/R unchanged,
# cross-dataset per-neuron and soma-vs-arbour slightly worse with it).
# Both loaders call np_carveout() once; with the carve-out off it only copies `<col>` to `<col>_all`
# (identical values), so readers of `*_all` keep working. DCV_NP_CARVEOUT=1 re-applies the NP-only carve
# (input: data/derived/dcv_appearance/kind_filtered_density_<cohort>.csv.gz, O2 script kind_filtered_density.py), and WARNS:
# the thresholds are fitted on all-detection density, so every DCV-rich call made that way is on the wrong scale.
# The python port (O2 script panel_utils.py np_carve_on / paper_soma_density) reads the same variable.

# FALSE unless DCV_NP_CARVEOUT=1 (which warns)
np_carveout_on <- function() {
  on <- Sys.getenv("DCV_NP_CARVEOUT", "0") == "1"
  if (on) warning("DCV_NP_CARVEOUT=1: soma and cell DCV metrics are carved to NP kinds ONLY. The ",
                  "paper's density uses ALL detections and both DCV-rich ",
                  "thresholds are fitted on it, so every DCV-rich call made in this session is on the ",
                  "WRONG scale. Use it for comparison only.", call. = FALSE)
  on
}

#' Per-neuron NP-only table for one cohort, one row per key.
np_kind_table <- function(cohort, key) {
  f <- file.path("data", "derived", "dcv_appearance", sprintf("kind_filtered_density_%s.csv.gz", cohort))
  if (!file.exists(f)) stop("np_carveout: ", f, " is missing, so the non-NP kinds cannot be ",
                            "removed. It is tracked; restore it from git.")
  # ids as CHARACTER: 18-digit ids lose precision as doubles and every join then misses
  # readr 2.1.6 on O2 dies on .csv.gz ("cannot create std::vector larger than max_size()").
  # Fall back LOUDLY to base R with every column character, so the ids stay exact.
  k <- tryCatch(readr::read_csv(f, show_col_types = FALSE, col_types = readr::cols(.default = "c")),
                error = function(e) {
                  warning("np_kind_table: readr::read_csv failed on ", f, " (", conditionMessage(e),
                          ") -- FELL BACK to utils::read.csv, all columns character.", call. = FALSE)
                  tibble::as_tibble(utils::read.csv(gzfile(f), colClasses = "character",
                                                    check.names = FALSE, na.strings = c("", "NA")))
                })
  k <- k[!is.na(k[[key]]) & nzchar(k[[key]]), ]
  for (v in c("vol_um3", "n_det_all", "n_det_np", "np_vox_share")) k[[v]] <- as.numeric(k[[v]])
  # several somata can share a root id; keep the largest, as fafb_load_meta does
  k <- k %>% dplyr::group_by(.data[[key]]) %>%
    dplyr::slice_max(.data$vol_um3, n = 1, with_ties = FALSE) %>% dplyr::ungroup()
  k %>% dplyr::select(dplyr::all_of(key), "n_det_all", "n_det_np", "np_vox_share")
}

#' With DCV_NP_CARVEOUT=1 only: replace a table's soma (or cell) DCV density and count by their NP-only values.
#' `dens`/`count` are the column names in `df`; the originals are kept as `<name>_all`.
#' mode "soma": density x np_vox_share. mode "cell": density x n_det_np / n_det_all.
np_carveout <- function(df, cohort, by, key, dens, count, mode = c("soma", "cell")) {
  mode <- match.arg(mode)
  df[[paste0(dens, "_all")]] <- df[[dens]]
  df[[paste0(count, "_all")]] <- df[[count]]
  if (!np_carveout_on()) {
    message(sprintf("np_carveout(%s): OFF (default) -- %s uses ALL detections", cohort, dens))
    return(df)
  }
  k <- np_kind_table(cohort, key)
  names(k)[names(k) == key] <- by
  df <- df %>% dplyr::select(-dplyr::any_of(c("n_det_all", "n_det_np", "np_vox_share"))) %>%
    dplyr::left_join(k, by = by)
  scored <- !is.na(df[[dens]])
  # A neuron with no detections has no kind row and needs none: its NP-only value is 0.
  empty <- scored & is.na(df$n_det_np) & df[[dens]] == 0
  df$n_det_np[empty] <- 0; df$n_det_all[empty] <- 0; df$np_vox_share[empty] <- 1
  miss <- scored & is.na(df$n_det_np)
  # Double-carve guard: an input rebuilt from NP-only detections (python/process/np_filter_detections.py)
  # has count ~ n_det_np rather than ~ n_det_all; carving it again would remove the non-NP share twice.
  r <- stats::median(df[[paste0(count, "_all")]] / df$n_det_all, na.rm = TRUE)
  r_np <- stats::median(df[[paste0(count, "_all")]] / df$n_det_np, na.rm = TRUE)
  if (is.finite(r) && r < 0.9 && is.finite(r_np) && abs(r_np - 1) < 0.05)
    stop(sprintf("np_carveout(%s): %s / n_det_all has median %.2f, so %s already looks NP-only ",
                 cohort, count, r, count),
         "(rebuilt from the filtered detections?). Removing the non-NP kinds again would ",
         "double-count the cut. Rebuild it from the *_all detection table.", call. = FALSE)
  # Vintage guard: the kind table classifies one detection run, whose counts match n_det_all
  # (median ratio ~1). If the loader's counts come from a different run (e.g. FAFB reannot_v2), do
  # not copy n_det_np across; apply the NP shares to the loader's own values instead (an
  # approximation, since the kind table classifies another detection run).
  vintage_mismatch <- is.finite(r) && abs(r - 1) > 0.05
  if (vintage_mismatch)
    warning(sprintf("np_carveout(%s): %s / n_det_all has median %.2f (about 1.00 when both come from ", cohort, count, r),
            "one detection run), so the kind table classifies a DIFFERENT run from this loader's. ",
            "NP SHARES from that run are applied to the new density and count -- an approximation, ",
            "not a carve-out. See O2 note REQUEST_fafb_reannot_v2_2026-10-21.md.", call. = FALSE)
  if (any(miss))
    warning(sprintf("np_carveout(%s): %s of %s scored neurons with detections have no kind row, ",
                    cohort, format(sum(miss), big.mark = ","), format(sum(scored), big.mark = ",")),
            "so their NP-only metrics are set to NA (they cannot be carved out).", call. = FALSE)
  # Apply the share to this loader's own value, not O2's `score_np_vox`: a root id can map to a
  # different soma in the two tables, and copying the score made some neurons denser after carving.
  sh <- if (mode == "soma") df$np_vox_share
        else dplyr::if_else(df$n_det_all > 0, df$n_det_np / df$n_det_all, 1)
  df[[dens]] <- df[[dens]] * sh
  df[[count]] <- if (vintage_mismatch)
    dplyr::if_else(scored, df[[count]] * dplyr::if_else(df$n_det_all > 0, df$n_det_np / df$n_det_all, 1), NA_real_)
  else dplyr::if_else(scored, df$n_det_np, NA_real_)
  message(sprintf("np_carveout(%s): %s = NP kinds only for %s neurons (median NP/all density %.3f)",
                  cohort, dens, format(sum(!is.na(df[[dens]])), big.mark = ","),
                  stats::median(df[[dens]] / df[[paste0(dens, "_all")]], na.rm = TRUE)))
  df %>% dplyr::select(-"n_det_all", -"n_det_np", -"np_vox_share")
}
