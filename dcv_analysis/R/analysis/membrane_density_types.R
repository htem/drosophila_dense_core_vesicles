# =============================================================================
# membrane_density_types.R -- membrane-apposed NP-DCVs against whole-cell NP-DCV density, one row per cell type
# (Figure 3, ASB 2026-11-19 via the Figure 3 coordinator; the coordinator's python draft is a check, not an input).
#
#   Rscript R/analysis/membrane_density_types.R        (repo root; system R; ~20 s)
#
# INPUTS (repo only)
#   data/derived/dcv_membrane/dmc_{banc,fafb}_neurons.csv.gz   per neuron, the frozen membrane-apposition call on the
#        weighted NP-DCV sample (python/presynapse/dcv_membrane_contact_stats.py): r_all = apposed share, r_all_n = sampled NP-DCVs.
#        Apposed count k = r_all * r_all_n (a weighted count, so not always an integer).
#   data/derived/neurite_trunk/trunk_neurons_all_{banc,fafb}.csv.gz  per neuron n_np (whole-cell NP-DCVs) and total_cable_um,
#        joined on root == id.
#   data/derived/presynapse/presyn_pools_cohort.csv      BANC fafb_cell_type per neuron (the FAFB-BANC join key)
# RULES
#   per type: N = sum r_all_n, k = sum k, rate = k / N; kept when N >= 20 sampled NP-DCVs.
#   x = log10(sum n_np / sum total_cable_um) (NP-DCVs per um of cable).
#   trend = lowess(x, rate, f = 0.3) across types (R lowess, iter 3), read at each type's x.
#   enrichment = binomial z = (k - N p) / sqrt(N p (1 - p)), p = trend; overdispersion phi = mean z^2 over types with
#        N >= 50; z_od = z / sqrt(phi); two-sided normal P; BH q over all types of the dataset; enriched = q < 0.05 and
#        z_od > 0 (depleted = q < 0.05, z_od < 0).
#   neurosecretory / visceral = super_class containing "visceral" (their BANC excess is a
#        split-soma segmentation artefact). Clock neurons: s-LNv, l-LNv, DN1a, DN1pA, DN1pB, LNd.
#   left-right: types with >= MIN_SIDE sampled NP-DCVs on each side; Spearman rho of the per-side rates, against a
#        sampling-only ceiling: one true rate per type (the pooled rate), both sides drawn binomial(N_side, p) / N_side,
#        Spearman rho, NSIM draws (mean and 2.5-97.5%).
#   FAFB-BANC: BANC neurons pooled by fafb_cell_type, joined to FAFB cell_type; Spearman rho of the rates.
#   clock pooled ratio = sum k / sum (N x trend) over the clock types present (also against the dataset pooled rate).
# OUTPUTS
#   data/derived/dcv_membrane/membrane_density_types.csv   type x dataset table (every column above)
#   data/derived/dcv_membrane/membrane_density_stats.json  the numbers the panels, sidecars and numbers block quote
# =============================================================================
suppressPackageStartupMessages({ library(dplyr) })

MD_DIR <- "data/derived/dcv_membrane"
MD_TYPES <- file.path(MD_DIR, "membrane_density_types.csv")
MD_STATS <- file.path(MD_DIR, "membrane_density_stats.json")
MD_MIN_N <- 20; MD_PHI_N <- 50; MD_FRAC <- 0.3; MD_Q <- 0.05
MD_CLOCK <- c("s-LNv", "l-LNv", "DN1a", "DN1pA", "DN1pB", "LNd")
MD_SEED <- 20261119; MD_NSIM <- 1000

.md_neurons <- function(ds) {
  d <- utils::read.csv(file.path(MD_DIR, sprintf("dmc_%s_neurons.csv.gz", ds)), colClasses = c(root = "character"))
  t <- utils::read.csv(sprintf("data/derived/neurite_trunk/trunk_neurons_all_%s.csv.gz", ds), colClasses = c(id = "character"))
  m <- d |> select(root, cell_type, side, super_class, r_all, r_all_n) |>
    inner_join(t |> select(id, n_np, total_cable_um), by = c(root = "id"))
  if (nrow(m) < nrow(d)) warning(sprintf("membrane_density_types: %s %d of %d membrane neurons have no trunk row (dropped)",
                                         ds, nrow(d) - nrow(m), nrow(d)), call. = FALSE)
  m$k <- m$r_all * m$r_all_n
  m$dataset <- ds
  m[!is.na(m$cell_type) & m$cell_type != "" & is.finite(m$k), ]
}

.md_pool <- function(m, by = "cell_type") m |> group_by(cell_type = .data[[by]]) |>
  summarise(n = n(), N = sum(r_all_n), k = sum(k), np = sum(n_np), cable_um = sum(total_cable_um),
            nsc = any(grepl("visceral", super_class)), .groups = "drop") |>
  mutate(rate = k / N, x = log10(np / cable_um))

.md_test <- function(g) {
  g <- g |> filter(N >= MD_MIN_N, is.finite(x))
  lw <- stats::lowess(g$x, g$rate, f = MD_FRAC, iter = 3)
  g$trend <- stats::approx(lw$x, lw$y, xout = g$x, ties = mean, rule = 2)$y
  stopifnot(all(g$trend > 0 & g$trend < 1))
  g$z <- (g$k - g$N * g$trend) / sqrt(g$N * g$trend * (1 - g$trend))
  phi <- mean(g$z[g$N >= MD_PHI_N]^2)
  g$z_od <- g$z / sqrt(phi)
  g$p <- 2 * stats::pnorm(-abs(g$z_od))
  g$q <- stats::p.adjust(g$p, "BH")
  g$call <- ifelse(g$q < MD_Q & g$z_od > 0, "enriched", ifelse(g$q < MD_Q & g$z_od < 0, "depleted", "ns"))
  g$log2_oe <- log2(g$rate / g$trend)
  g$clock <- g$cell_type %in% MD_CLOCK
  attr(g, "phi") <- phi; attr(g, "lowess") <- lw
  g
}

.md_lr <- function(m, g, min_side) {
  s <- m |> filter(side %in% c("left", "right")) |> group_by(cell_type, side) |>
    summarise(N = sum(r_all_n), k = sum(k), .groups = "drop") |>
    tidyr::pivot_wider(names_from = side, values_from = c(N, k)) |>
    filter(N_left >= min_side, N_right >= min_side, cell_type %in% g$cell_type)
  s$p <- g$rate[match(s$cell_type, g$cell_type)]
  r <- suppressWarnings(stats::cor(s$k_left / s$N_left, s$k_right / s$N_right, method = "spearman"))
  set.seed(MD_SEED)
  nl <- round(s$N_left); nr <- round(s$N_right)
  sim <- replicate(MD_NSIM, suppressWarnings(stats::cor(stats::rbinom(nrow(s), nl, s$p) / nl,
                                                        stats::rbinom(nrow(s), nr, s$p) / nr, method = "spearman")))
  list(min_side = min_side, n_types = nrow(s), rho = r, ceiling = mean(sim),
       ceiling_lo = unname(stats::quantile(sim, 0.025)), ceiling_hi = unname(stats::quantile(sim, 0.975)))
}

build_membrane_density_types <- function(write = TRUE) {
  M <- lapply(c(banc = "banc", fafb = "fafb"), .md_neurons)
  G <- lapply(M, function(m) .md_test(.md_pool(m)))
  sp <- function(a, b) { ct <- suppressWarnings(stats::cor.test(a, b, method = "spearman", exact = FALSE)); c(rho = unname(ct$estimate), p = ct$p.value) }
  S <- list(rule = list(min_N = MD_MIN_N, phi_N = MD_PHI_N, lowess_f = MD_FRAC, q = MD_Q, clock = MD_CLOCK,
                        nsc = "super_class contains 'visceral'", seed = MD_SEED, nsim = MD_NSIM))
  for (ds in names(G)) {
    g <- G[[ds]]; m <- M[[ds]]
    ck <- g[g$clock, ]
    S[[ds]] <- list(
      neurons = sum(g$n), types = nrow(g), sampled = sum(g$N), apposed = sum(g$k), pooled_rate = sum(g$k) / sum(g$N),
      rho_density_rate = as.list(sp(g$x, g$rate)), phi = attr(g, "phi"),
      n_enriched = sum(g$call == "enriched"), n_depleted = sum(g$call == "depleted"),
      n_enriched_nsc = sum(g$call == "enriched" & g$nsc), n_nsc = sum(g$nsc),
      enriched = g$cell_type[g$call == "enriched"],
      clock_present = ck$cell_type, clock_ratio = sum(ck$k) / sum(ck$N * ck$trend),
      clock_ratio_pooled = (sum(ck$k) / sum(ck$N)) / (sum(g$k) / sum(g$N)),   # against the dataset pooled rate, not the trend
      clock = lapply(split(ck, ck$cell_type), function(r) list(n = r$n, N = r$N, rate = r$rate, trend = r$trend, z_od = r$z_od, q = r$q)),
      EPG = { r <- g[g$cell_type == "EPG", ]; if (nrow(r)) list(n = r$n, N = r$N, rate = r$rate, trend = r$trend, z_od = r$z_od, q = r$q, call = r$call) else NULL },
      lr_100 = .md_lr(m, g, 100), lr_20 = .md_lr(m, g, 20))
  }
  # FAFB-BANC: BANC pooled on fafb_cell_type (the FAFB-BANC join key)
  co <- utils::read.csv("data/derived/presynapse/presyn_pools_cohort.csv", colClasses = c(id = "character"))
  co <- co[co$dataset == "banc" & !is.na(co$fafb_cell_type) & co$fafb_cell_type != "", c("id", "fafb_cell_type")]
  mb <- M$banc |> inner_join(co, by = c(root = "id"))
  gb <- .md_pool(mb, "fafb_cell_type") |> filter(N >= MD_MIN_N)
  j <- inner_join(G$fafb |> select(cell_type, N, rate), gb |> select(cell_type, N, rate), by = "cell_type", suffix = c("_fafb", "_banc"))
  j3 <- j[j$N_fafb >= 300 & j$N_banc >= 300, ]
  S$fafb_banc <- list(banc_neurons_with_fafb_type = nrow(mb), n_types = nrow(j), rho = as.list(sp(j$rate_fafb, j$rate_banc)),
                      n_types_300 = nrow(j3), rho_300 = as.list(sp(j3$rate_fafb, j3$rate_banc)),
                      enriched_both = intersect(S$fafb$enriched, gb$cell_type[gb$cell_type %in% S$banc$enriched]),
                      enriched_both_same_name = intersect(S$fafb$enriched, S$banc$enriched))
  out <- bind_rows(lapply(names(G), function(ds) { g <- G[[ds]]; attr(g, "phi") <- NULL; attr(g, "lowess") <- NULL; g$dataset <- ds; g }))
  if (write) {
    utils::write.csv(out |> mutate(across(where(is.double), ~ signif(.x, 6))), MD_TYPES, row.names = FALSE)
    jsonlite::write_json(S, MD_STATS, auto_unbox = TRUE, digits = 6, pretty = TRUE)
    message("membrane_density_types: wrote ", MD_TYPES, " (", nrow(out), " rows) and ", MD_STATS)
  }
  invisible(list(types = out, stats = S, lowess = lapply(G, attr, "lowess")))
}

if (sys.nframe() == 0) build_membrane_density_types()
