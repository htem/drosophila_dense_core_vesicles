# =============================================================================
# Which transcriptomic readout best tracks BANC soma DCV density, per VNC hemilineage?
# Screens 16 Cachero et al. 2026 readouts (peptide expression, per-cell top peptide,
# processing/DCV machinery genes) and also tests distribution shape (d), set-level
# DCV-rich fractions (e) and developmental stage (f). Being a screen, every rho carries
# BH q, a bootstrap 95% CI (~+/-0.25 at n = 32, so only the coarse ordering is
# resolvable), a sequencing-depth control (partial on median nUMI, and recomputed on
# depth-matched `*_ds` columns), and a lineage-cluster permutation p (A/B sibling
# hemilineages share a neuroblast, so are not independent).
# Inputs: banc.dcv; dcv_ext("cachero_et_al_2026") tables from cachero_percell_scores.py.
# Outputs: cachero_metric_league.csv (read by panels_np_machinery_landscape.R),
#   cachero_correspondence_fractions.csv, cachero_stage_rho.csv and the joined table in the
#   Cachero directory. The six-panel figure drawn from them (cachero_metric_comparison_banc)
#   was on no page and was retired on 2026-10-24.
#   source("R/startup/load_light.R"); source("R/figures/panels_cachero_metric_comparison.R")
#   build_cachero_metric_comparison()
# =============================================================================
source("R/startup/load_light.R")
suppressMessages({ library(ggplot2); library(dplyr); library(tidyr); library(readr)
                   library(forcats); library(patchwork); library(ggrepel) })

CACH_DIR <- dcv_ext("cachero_et_al_2026")

# Per VNC hemilineage (>= min_n scored neurons): BANC soma DCV median, q90, CV, skew of
# log density, and fraction above the DCV-rich threshold.
banc_hemilineage_dcv <- function(min_n = 10) {
  .rc <- dcv_rich_cut("banc"); thr <- .rc$cut   # cut on soma NP-DCV density (ROADMAP §790)
  VNC_SC <- c("ascending", "ventral_nerve_cord_intrinsic", "motor", "visceral_circulatory",
              "ascending_visceral_circulatory")
  bc <- banc.dcv %>% mutate(super_class = ifelse(super_class == "ascending_visceral_circulatory",
                                                 "visceral_circulatory", super_class))
  is_vnc <- grepl("nerve_cord|vnc|ventral", bc$banc_region, ignore.case = TRUE) | bc$super_class %in% VNC_SC
  .skew <- function(v) { s <- sd(v); if (is.na(s) || s == 0) NA_real_ else mean((v - mean(v))^3) / s^3 }
  bc %>% filter(is_vnc, !grepl("sensory|glia|trachea", super_class),
                !is.na(banc_soma_dcv_density), banc_soma_dcv_density > 0,
                !is.na(hemilineage), !hemilineage %in% c("", "TBD", "NA")) %>%
    group_by(hemilineage) %>%
    summarise(banc_n = dplyr::n(),
              dcv_med = median(banc_soma_dcv_density),
              dcv_q90 = quantile(banc_soma_dcv_density, 0.90),
              dcv_cv = sd(banc_soma_dcv_density) / mean(banc_soma_dcv_density),
              dcv_skew_log = .skew(log10(banc_soma_dcv_density)),
              dcv_frac_rich = mean(.data[[.rc$col]] > thr, na.rm = TRUE), .groups = "drop") %>%
    filter(banc_n >= min_n)
}

# Hemilineage name as a join key: upper case, punctuation removed.
norm_h <- function(x) toupper(gsub("[^0-9A-Za-z]", "", x))

# the readouts under test, and (where one exists) the depth-matched counterpart column
CACH_METRICS <- tibble::tribble(
  ~label,                                         ~col,            ~ds,
  "Nplp1 prevalence (a single broad DCV cargo)",  "nplp1_prev",    NA,
  "Arc1 prevalence",                              "arc1_prev",     NA,
  "fraction of cells expressing ANY neuropeptide",     "frac_any_pep",  "frac_any_pep_ds",
  "mean no. neuropeptides per cell",                   "mean_n_pep",    "mean_n_pep_ds",
  "median summed neuropeptide expression",             "med_pep_sum",   "med_pep_sum_ds",
  "90th pct summed neuropeptide expression",           "q90_pep_sum",   "q90_pep_sum_ds",
  "mean per-cell TOP neuropeptide",                    "mean_pep_max",  "mean_pep_max_ds",
  "dimm (neuropeptidergic master regulator)",          "mean_dimm",     "mean_dimm_ds",
  "amon / PC2 (prohormone convertase)",           "mean_amon",     "mean_amon_ds",
  "Phm (amidation)",                              "mean_Phm",      "mean_Phm_ds",
  "svr / CPD",                                    "mean_svr",      "mean_svr_ds",
  "7B2 (PC2 chaperone)",                          "mean_7B2",      "mean_7B2_ds",
  "Pal1",                                         "mean_Pal1",     "mean_Pal1_ds",
  "Pal2",                                         "mean_Pal2",     "mean_Pal2_ds",
  "Cadps (DCV exocytosis)",                       "mean_Cadps",    "mean_Cadps_ds",
  "IA-2 (DCV biogenesis)",                        "mean_IA-2",     "mean_IA-2_ds")

# One row per hemilineage present in both BANC and Cachero (>= min_n_mature cells).
cachero_banc_join <- function(min_n_mature = 20) {
  cm <- readr::read_csv(file.path(CACH_DIR, "cachero_hemilineage_metrics.csv"), show_col_types = FALSE) %>%
    filter(n_mature >= min_n_mature) %>% mutate(h = norm_h(hemilineage))
  npx <- readr::read_csv(file.path(CACH_DIR, "cachero_hemilineage_np_expression.csv"), show_col_types = FALSE) %>%
    filter(n_cells >= min_n_mature) %>% mutate(h = norm_h(hemilineage))
  bd <- banc_hemilineage_dcv() %>% mutate(h = norm_h(hemilineage))
  inner_join(bd, cm %>% dplyr::select(-hemilineage), by = "h") %>%
    left_join(npx %>% filter(peptide_gene == "nplp1") %>% transmute(h, nplp1_prev = frac_expr), by = "h") %>%
    left_join(npx %>% filter(peptide_gene == "arc1")  %>% transmute(h, arc1_prev  = frac_expr), by = "h") %>%
    # sibling A/B hemilineages are the two halves of one neuroblast's progeny: not independent
    mutate(lineage = sub("[A-Z]$", "", hemilineage))
}

build_cachero_metric_comparison <- function(min_n_mature = 20, B = 5000) {
  if (!file.exists(file.path(CACH_DIR, "cachero_hemilineage_metrics.csv"))) {
    message("run python/single_cell/cachero_percell_scores.py first"); return(invisible()) }
  m <- cachero_banc_join(min_n_mature)
  message(sprintf("matched %d hemilineages in %d lineage clusters", nrow(m), dplyr::n_distinct(m$lineage)))
  top3 <- m %>% arrange(desc(dcv_med)) %>% slice_head(n = 3) %>% pull(hemilineage)

  # ---- (a) metric league: Spearman vs BANC median DCV, BH-FDR, bootstrap CI, 3 robustness overlays ----
  # Nplp1 prevalence is its own row: the "most-prevalent peptide" is Nplp1 in 33/34
  # hemilineages, so that metric is really Nplp1 prevalence and is named as such.
  mets <- CACH_METRICS %>% filter(col %in% names(m))
  lg <- purrr::pmap_dfr(mets, function(label, col, ds) {
    x <- m[[col]]; ok <- is.finite(x) & is.finite(m$dcv_med)
    ct <- suppressWarnings(cor.test(m$dcv_med[ok], x[ok], method = "spearman"))
    ci <- boot_rho_ci(m$dcv_med, x, B = B)
    no <- m[ok & m$hemilineage != "27X", ]; nt <- m[ok & !m$hemilineage %in% top3, ]
    loo <- vapply(which(ok), function(i) suppressWarnings(cor(m$dcv_med[-i], x[-i], method = "spearman")), 0)
    data.frame(metric = label, col = col, n = sum(ok),
               rho = unname(ct$estimate), p = ct$p.value,
               ci_lo = unname(ci["lo"]), ci_hi = unname(ci["hi"]),
               rho_no27X = suppressWarnings(cor(no$dcv_med, no[[col]], method = "spearman")),
               rho_drop_top3 = suppressWarnings(cor(nt$dcv_med, nt[[col]], method = "spearman")),
               loo_min = min(loo), loo_max = max(loo),
               rho_partial_depth = partial_rho(m$dcv_med, x, m$med_nUMI),
               rho_depth_matched = if (is.na(ds) || !ds %in% names(m)) NA_real_ else
                 suppressWarnings(cor(m$dcv_med, m[[ds]], method = "spearman", use = "complete.obs")),
               rho_vs_depth = suppressWarnings(cor(x, m$med_nUMI, method = "spearman", use = "complete.obs")),
               p_cluster_perm = cluster_perm_p(m$dcv_med, x, m$lineage, B = B))
  }) %>%
    mutate(q_BH = p.adjust(p, "BH"),
           q_cluster_BH = p.adjust(p_cluster_perm, "BH"),
           kind = ifelse(grepl("dimm|amon|Phm|svr|7B2|Pal|Cadps|IA-2", metric),
                         "machinery / fate gene", "neuropeptide expression")) %>%
    arrange(desc(rho))
  readr::write_csv(lg, file.path(CACH_DIR, "cachero_metric_league.csv"))

  # ---- (d) DISTRIBUTION SHAPE: does spread/skew correspond, not just the median? ----
  shape <- tibble::tibble(
    comparison = c("median\n(level)", "spread\n(CV)", "skew\n(log)", "upper tail\n(90th pct)"),
    rho = c(suppressWarnings(cor(m$dcv_med,      m$med_pep_sum,  method = "spearman")),
            suppressWarnings(cor(m$dcv_cv,       m$cv_pep_sum,   method = "spearman")),
            suppressWarnings(cor(m$dcv_skew_log, m$skew_pep_sum, method = "spearman")),
            suppressWarnings(cor(m$dcv_q90,      m$q90_pep_sum,  method = "spearman"))),
    lo = NA_real_, hi = NA_real_)
  for (i in seq_len(nrow(shape))) {
    pair <- list(c("dcv_med", "med_pep_sum"), c("dcv_cv", "cv_pep_sum"),
                 c("dcv_skew_log", "skew_pep_sum"), c("dcv_q90", "q90_pep_sum"))[[i]]
    ci <- boot_rho_ci(m[[pair[1]]], m[[pair[2]]], B = B)
    shape$lo[i] <- ci["lo"]; shape$hi[i] <- ci["hi"]
  }
  shape <- shape %>% mutate(comparison = factor(comparison, levels = comparison))
  # ---- (e) SET-level correspondence, with the cutoff made comparable. The two "fractions" are not
  # natively comparable: BANC uses an ROC-derived DCV threshold, the transcriptome originally used the
  # global top decile of pep_sum, which forces the average hemilineage to ~10% by construction. We
  # therefore rate-match the transcriptomic cutoff to BANC's pooled DCV-rich rate before comparing, and
  # report the partial correlation given the level metrics — because if that is ~0, this panel is a
  # restatement of panel a, not new evidence.
  pc <- readr::read_csv(file.path(CACH_DIR, "cachero_percell_scores.csv.gz"), show_col_types = FALSE) %>%
    mutate(h = norm_h(hemilineage))
  base <- m %>% dplyr::select(h, hemilineage, banc_n, dcv_frac_rich, dcv_med, med_pep_sum, nplp1_prev)
  rate <- weighted.mean(base$dcv_frac_rich, base$banc_n)      # BANC pooled DCV-rich rate
  cut_matched <- quantile(pc$pep_sum, 1 - rate, na.rm = TRUE)
  cut_decile  <- quantile(pc$pep_sum, 0.90, na.rm = TRUE)
  corr <- pc %>% group_by(h) %>%
    summarise(cach_n = dplyr::n(),
              cach_frac_strong = mean(pep_sum > cut_matched),
              cach_frac_decile = mean(pep_sum > cut_decile), .groups = "drop") %>%
    filter(cach_n >= min_n_mature) %>% inner_join(base, by = "h")
  ct_corr <- suppressWarnings(cor.test(corr$dcv_frac_rich, corr$cach_frac_strong, method = "spearman"))
  ci_corr <- boot_rho_ci(corr$dcv_frac_rich, corr$cach_frac_strong, B = B)
  par_lvl <- partial_rho(corr$dcv_frac_rich, corr$cach_frac_strong, corr$dcv_med)
  par_pep <- partial_rho(corr$dcv_frac_rich, corr$cach_frac_strong, corr$med_pep_sum)
  readr::write_csv(corr %>% arrange(desc(dcv_frac_rich)), file.path(CACH_DIR, "cachero_correspondence_fractions.csv"))
  # ---- (f) PUPAL vs ADULT internal validity: Cachero spans 6-48 h APF, BANC is adult. If the
  # correspondence is developmental biology rather than a batch coincidence, it should not decay
  # towards the adult-adjacent 48 h stage.
  bys_path <- file.path(CACH_DIR, "cachero_hemilineage_metrics_by_stage.csv")
  stg <- NULL
  if (file.exists(bys_path)) {
    bd <- m %>% dplyr::select(h, dcv_med)
    bys <- readr::read_csv(bys_path, show_col_types = FALSE) %>% filter(n_mature >= min_n_mature) %>%
      mutate(h = norm_h(hemilineage)) %>% inner_join(bd, by = "h")
    keep <- c(`fraction expressing any peptide` = "frac_any_pep", `median neuropeptide level` = "med_pep_sum",
              Pal2 = "mean_Pal2", `7B2` = "mean_7B2", dimm = "mean_dimm")
    stg <- purrr::imap_dfr(keep, function(col, lab) {
      bys %>% group_by(Stage) %>%
        summarise(n = dplyr::n(), rho = suppressWarnings(cor(dcv_med, .data[[col]], method = "spearman")),
                  .groups = "drop") %>% mutate(metric = lab)
    })
    readr::write_csv(stg, file.path(CACH_DIR, "cachero_stage_rho.csv"))
  }

  # ---- head-to-head tests (returned; the panel's stats sidecar was retired with it) ----
  hh <- rbind(
    c("Pal2 vs median neuropeptide level", boot_rho_diff(m$dcv_med, m$mean_Pal2, m$med_pep_sum, B = B)),
    c("Pal2 vs fraction expressing any neuropeptide", boot_rho_diff(m$dcv_med, m$mean_Pal2, m$frac_any_pep, B = B)),
    c("7B2 vs median neuropeptide level", boot_rho_diff(m$dcv_med, m$mean_7B2, m$med_pep_sum, B = B)),
    c("amon vs median neuropeptide level", boot_rho_diff(m$dcv_med, m$mean_amon, m$med_pep_sum, B = B)),
    c("Nplp1 prevalence vs Pal2", boot_rho_diff(m$dcv_med, m$nplp1_prev, m$mean_Pal2, B = B)))
  hh <- data.frame(comparison = hh[, 1], delta_rho = round(as.numeric(hh[, 2]), 3),
                   ci_lo = round(as.numeric(hh[, 3]), 3), ci_hi = round(as.numeric(hh[, 4]), 3),
                   p = signif(as.numeric(hh[, 5]), 3))
  readr::write_csv(m, file.path(CACH_DIR, "cachero_banc_hemilineage_metrics_join.csv"))
  message("wrote the league, correspondence, stage and join CSVs")
  print(lg %>% dplyr::select(metric, rho, ci_lo, ci_hi, q_BH, p_cluster_perm, rho_drop_top3, rho_depth_matched) %>%
          as.data.frame(), digits = 2)
  invisible(list(join = m, league = lg, shape = shape, stage = stg, corr = corr, headhead = hh))
}

if (identical(environment(), globalenv()) && !interactive()) build_cachero_metric_comparison()
