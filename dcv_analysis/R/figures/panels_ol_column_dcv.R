# =============================================================================
# FAFB visual-column DCV load: COMPUTE HELPERS ONLY, kept for R/text/numbers.R (s1l_ol_column_*).
# -----------------------------------------------------------------------------
# No panel is drawn from this file. numbers.R (.ol_column_lr in R/text/numbers_orphan_panels.R) loads this
# file's definitions and calls ol_column_dcv_table(write = FALSE) and .ol_lr_rho().
# Per visual column (Codex retinotopic assignment): summed DCV counts of the neurons assigned to
# it / number of those neurons. The denominator is a count of cells, not of
# reconstruction (a synapse-cloud denominator produces a false bright rim).
# Two models: `cell` = whole-arbour cell-DCV detections (data/cache/dcv_counts.rds; a neuron
# missing from it has ZERO detections); `soma` = somatic 3D vesicle count
# (fafb.meta$new_csv_dcv_3d_count; NA = never scored, so excluded).
# Input: data/fafb/column_assignment.csv.gz. write = TRUE also writes OL_COL_OUT (untracked).
# =============================================================================
suppressMessages({ library(dplyr); library(readr) })

OL_COL_CSV   <- "data/fafb/column_assignment.csv.gz"   # Codex per-neuron column assignment
OL_CNT_CACHE <- "data/cache/dcv_counts.rds"            # per-neuron CELL-model detection counts
OL_COL_OUT   <- "data/fafb/cell_dcv_ol_column_per_neuron.csv"

#' Per-column mean DCVs per neuron, both detection models, from the Codex assignment.
#' Returns a long data frame: optic_columnid, hemisphere, p, q, model, n_neurons, dcv_sum, per_neuron.
ol_column_dcv_table <- function(write = FALSE) {
  if (!file.exists(OL_COL_CSV)) {
    warning("panels_ol_column_dcv: ", OL_COL_CSV, " ABSENT -- it is the Codex per-neuron ",
            "visual-column export (also in flyconnectome/fafbpipeline data/). Map SKIPPED, ",
            "nothing faked.", call. = FALSE)
    return(NULL)
  }
  # 18-digit root ids as CHARACTER (doubles lose precision); short ids get the 720575940 prefix
  # read_csv_robust (R/startup/theme.R): readr 2.1.6 on O2 dies on this file with "cannot create std::vector
  # larger than max_size()" and took numbers.R down with it (2026-10-28); the fallback is warned and keeps ids as text
  .rd <- if (exists("read_csv_robust")) read_csv_robust else readr::read_csv
  ca <- .rd(OL_COL_CSV, show_col_types = FALSE,
                        col_types = readr::cols(root_id = readr::col_character(),
                                                .default = readr::col_guess())) %>%
    dplyr::mutate(root_783 = as.character(root_id),
                  # hemisphere-prefixed: Codex column ids are unique only within a hemisphere
                  optic_columnid = paste0(hemisphere, "_", column_id))
  short <- nchar(ca$root_783) < 15
  if (any(short)) ca$root_783[short] <- paste0("720575940", ca$root_783[short])

  out <- list()

  # ---- CELL model: whole-arbour detections. Missing from the cache = zero detections.
  if (file.exists(OL_CNT_CACHE)) {
    cnt <- readRDS(OL_CNT_CACHE) %>% dplyr::mutate(root_783 = as.character(root_783))
    d <- ca %>% dplyr::left_join(cnt, by = "root_783") %>%
      dplyr::mutate(n = dplyr::coalesce(as.numeric(n), 0))
    hit <- mean(d$n > 0)
    if (hit < 0.2)
      warning("ol column map: only ", round(100 * hit), "% of column-assigned neurons carry a ",
              "cell-DCV count -- suspect the root-id join before reading the map.", call. = FALSE)
    out$cell <- d %>% dplyr::group_by(optic_columnid, hemisphere, p, q) %>%
      dplyr::summarise(n_neurons = dplyr::n(), dcv_sum = sum(n),
                       per_neuron = dcv_sum / n_neurons, .groups = "drop") %>%
      dplyr::mutate(model = "cell model (whole arbor)")
  } else {
    warning("ol column map: ", OL_CNT_CACHE, " ABSENT -- the CELL-model map is SKIPPED (it is ",
            "written by panels_within_neuron_dcv.R).", call. = FALSE)
  }

  # ---- SOMA model: per-neuron 3D vesicle count. NA = never scored, so excluded.
  if (exists("fafb.meta") && "new_csv_dcv_3d_count" %in% names(fafb.meta)) {
    sm <- fafb.meta %>%
      dplyr::transmute(root_783 = as.character(root_783),
                       soma_n = as.numeric(new_csv_dcv_3d_count)) %>%
      dplyr::filter(!is.na(soma_n))
    ds <- ca %>% dplyr::inner_join(sm, by = "root_783")
    if (nrow(ds) < 0.05 * nrow(ca))
      warning("ol column map: only ", nrow(ds), " of ", nrow(ca), " column-assigned neurons ",
              "carry a somatic DCV count -- the soma map rests on a small subset; it is drawn ",
              "with its own n stated.", call. = FALSE)
    out$soma <- ds %>% dplyr::group_by(optic_columnid, hemisphere, p, q) %>%
      dplyr::summarise(n_neurons = dplyr::n(), dcv_sum = sum(soma_n),
                       per_neuron = dcv_sum / n_neurons, .groups = "drop") %>%
      dplyr::mutate(model = "soma model (cell body)")
  } else {
    warning("ol column map: fafb.meta or new_csv_dcv_3d_count unavailable -- the SOMA-model ",
            "map is SKIPPED. Source R/startup/load_meta.R first.", call. = FALSE)
  }

  if (!length(out)) return(NULL)
  tab <- dplyr::bind_rows(out)
  if (write) readr::write_csv(tab, OL_COL_OUT)
  tab
}

#' Left/right Spearman of a per-column measure over columns present in BOTH eyes, plus the
#' reliability-restricted values. Warns and returns NA if too few columns.
.ol_lr_rho <- function(d) {
  L <- d[d$hemisphere == "left",  c("p", "q", "per_neuron")]
  R <- d[d$hemisphere == "right", c("p", "q", "per_neuron")]
  w <- merge(L, R, by = c("p", "q"), suffixes = c(".l", ".r"))
  w <- w[stats::complete.cases(w), , drop = FALSE]
  if (nrow(w) < 20) {
    warning("ol column map: only ", nrow(w), " columns in BOTH eyes -- the left/right ",
            "statistic is NOT computed and is omitted rather than printed as NA.", call. = FALSE)
    return(c(rho = NA_real_, n = nrow(w)))
  }
  # Reliability-restricted reproducibility (O2 note REQUEST_optic_column_maps.md): a pooled rho can be
  # carried by the worst-sampled columns, so also report rho on the best-sampled 75% and 50% of
  # columns, and the denominator's (neurons per column) own L/R rho as the bar to clear.
  if (!"n_neurons" %in% names(d)) {
    warning("ol column map: no `n_neurons` column -- the reliability-restricted L-R statistic ",
            "is SKIPPED. Do not read the pooled rho as reproducibility without it.", call. = FALSE)
    return(c(rho = suppressWarnings(stats::cor(w$per_neuron.l, w$per_neuron.r,
                                               method = "spearman")), n = nrow(w),
             rho75 = NA_real_, rho50 = NA_real_, rho_den = NA_real_))
  }
  L2 <- d[d$hemisphere == "left",  c("p", "q", "per_neuron", "n_neurons")]
  R2 <- d[d$hemisphere == "right", c("p", "q", "per_neuron", "n_neurons")]
  w2 <- merge(L2, R2, by = c("p", "q"), suffixes = c(".l", ".r"))
  w2 <- w2[stats::complete.cases(w2), , drop = FALSE]
  w2$minn <- pmin(w2$n_neurons.l, w2$n_neurons.r)
  .r <- function(k) if (nrow(k) < 20) NA_real_ else
    suppressWarnings(stats::cor(k$per_neuron.l, k$per_neuron.r, method = "spearman"))
  c(rho = suppressWarnings(stats::cor(w$per_neuron.l, w$per_neuron.r, method = "spearman")),
    n = nrow(w),
    rho75 = .r(w2[w2$minn >= stats::quantile(w2$minn, 0.25), , drop = FALSE]),
    rho50 = .r(w2[w2$minn >= stats::quantile(w2$minn, 0.50), , drop = FALSE]),
    rho_den = suppressWarnings(stats::cor(w2$n_neurons.l, w2$n_neurons.r, method = "spearman")))
}
