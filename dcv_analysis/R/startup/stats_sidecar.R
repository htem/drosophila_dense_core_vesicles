# stats_sidecar.R -- statistics helpers and the `<panel>_stats.txt` sidecar writer.
# Every statistical panel writes a sidecar next to its PDF/PNG with n, test, effect size and CI, so
# the numbers are auditable without re-running. Plot error bounds are median + IQR or lm CI.
# Panels attach stats as attr(p, "stats") (list: $title, $lines, optional $table) and call
# write_stat_sidecar() with the figure's file stub.

#' Nature-ish p-value formatting.
fmt_p_value <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 2.2e-16) return("< 2.2e-16")
  if (p < 1e-3)   return(sprintf("%.2e", p))
  sprintf("%.3f", p)
}

#' Format a permutation / bootstrap p-value; p = 0 is printed as "< 1/B" (the null's resolution).
fmt_p_perm <- function(p, B) {
  if (is.na(p)) return("NA")
  if (p <= 0) return(sprintf("< %s", format(1 / B, scientific = TRUE, digits = 1)))
  sprintf("%.4f", p)
}

#' Wrap a long panel subtitle (patchwork lets an over-long one print across its neighbour).
wrap_sub <- function(x, width = 72) paste(strwrap(x, width = width), collapse = "\n")

#' Render a data.frame as a full pipe table (falls back if knitr absent).
format_table_txt <- function(x, digits = 4) {
  if (requireNamespace("knitr", quietly = TRUE) && inherits(x, "data.frame")) {
    paste(knitr::kable(x, format = "pipe", digits = digits), collapse = "\n")
  } else {
    paste(utils::capture.output(print(x)), collapse = "\n")
  }
}

#' 95% CI + p for a correlation, as ready-to-write lines.
#' method: "pearson" (on the given, usually log, values) or "spearman".
cor_ci_lines <- function(x, y, method = "pearson", label = "correlation") {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  ct <- suppressWarnings(stats::cor.test(x, y, method = method))
  ci <- if (!is.null(ct$conf.int)) sprintf("[%.4f, %.4f]", ct$conf.int[1], ct$conf.int[2]) else "n/a"
  est <- unname(ct$estimate)
  c(sprintf("%s (%s): estimate = %.4f, 95%% CI %s, P = %s, n = %d",
            label, method, est, ci, fmt_p_value(ct$p.value), length(x)))
}

# --- Helpers for small-n, many-metric correlation screens (e.g. 16 transcriptomic readouts vs
# DCV density over 32 hemilineages): coefficient CIs, paired metric comparisons, partial
# correlations, and permutation p-values that respect related units.

#' Percentile-bootstrap CI for a correlation coefficient (rank statistics at small n have no
#' usable closed-form interval). Returns c(rho, lo, hi).
boot_rho_ci <- function(x, y, method = "spearman", B = 5000, conf = 0.95, seed = 1) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 4) return(c(rho = NA_real_, lo = NA_real_, hi = NA_real_))
  set.seed(seed)
  bs <- vapply(seq_len(B), function(b) {
    i <- sample.int(length(x), replace = TRUE)
    suppressWarnings(stats::cor(x[i], y[i], method = method))
  }, numeric(1))
  a <- (1 - conf) / 2
  c(rho = suppressWarnings(stats::cor(x, y, method = method)),
    lo = unname(stats::quantile(bs, a, na.rm = TRUE)),
    hi = unname(stats::quantile(bs, 1 - a, na.rm = TRUE)))
}

#' Paired-bootstrap comparison of two competing metrics against the same outcome.
#' Resamples units once and recomputes BOTH correlations, so the difference keeps
#' the (large) covariance between them. Returns c(delta, lo, hi, p_two_sided).
boot_rho_diff <- function(y, xa, xb, method = "spearman", B = 5000, seed = 1) {
  ok <- is.finite(y) & is.finite(xa) & is.finite(xb)
  y <- y[ok]; xa <- xa[ok]; xb <- xb[ok]
  set.seed(seed)
  d <- vapply(seq_len(B), function(b) {
    i <- sample.int(length(y), replace = TRUE)
    suppressWarnings(stats::cor(y[i], xa[i], method = method) -
                     stats::cor(y[i], xb[i], method = method))
  }, numeric(1))
  obs <- suppressWarnings(stats::cor(y, xa, method = method) - stats::cor(y, xb, method = method))
  c(delta = obs, lo = unname(stats::quantile(d, .025, na.rm = TRUE)),
    hi = unname(stats::quantile(d, .975, na.rm = TRUE)),
    p = 2 * min(mean(d <= 0, na.rm = TRUE), mean(d >= 0, na.rm = TRUE)))
}

#' Partial Spearman correlation of x and y controlling z (rank-then-residualise).
partial_rho <- function(x, y, z) {
  ok <- is.finite(x) & is.finite(y) & is.finite(z)
  if (sum(ok) < 5) return(NA_real_)
  rx <- rank(x[ok]); ry <- rank(y[ok]); rz <- rank(z[ok])
  unname(stats::cor(stats::resid(stats::lm(rx ~ rz)), stats::resid(stats::lm(ry ~ rz))))
}

#' Spearman permutation p-value that shuffles whole CLUSTERS of related units (e.g. sibling A/B
#' hemilineages of one neuroblast), so the null keeps within-cluster similarity. With one unit
#' per cluster this is a plain permutation test.
cluster_perm_p <- function(x, y, cluster, B = 5000, seed = 1) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]; cluster <- cluster[ok]
  obs <- suppressWarnings(stats::cor(x, y, method = "spearman"))
  cl <- split(seq_along(x), cluster)
  set.seed(seed)
  bs <- vapply(seq_len(B), function(b) {
    o <- unlist(cl[sample.int(length(cl))], use.names = FALSE)
    suppressWarnings(stats::cor(x[o], y, method = "spearman"))
  }, numeric(1))
  mean(abs(bs) >= abs(obs), na.rm = TRUE)
}

#' Power note for a small-n expression-vs-DCV correlation (e.g. n = 12 or 18 cell types), where a
#' null result is weak evidence rather than a negative one. The reference effect is the Cachero
#' hemilineage rho, read from its stats sidecar (falls back to 0.495 with a warning).
.np_power_rho_ref <- function() {
  f <- "figures/figure_2/links/cachero_dcv_vs_np_hemilineage_banc_stats.txt"
  if (!file.exists(f)) {
    warning("np_power_note: ", f, " absent -- the reference rho falls back to 0.495 (the last ",
            "measured Cachero hemilineage value). Rebuild panels_cachero_hemilineage.R.", call. = FALSE)
    return(0.495)
  }
  l <- grep("^Spearman rho = ", readLines(f, warn = FALSE), value = TRUE)[1]
  v <- suppressWarnings(as.numeric(sub("^Spearman rho = ([-0-9.]+).*$", "\\1", l)))
  if (!is.finite(v)) stop("np_power_note: could not parse the Cachero rho from ", f)
  v
}
#' n points in -> one-sentence subtitle giving the critical |rho| and simulated power at rho_ref.
np_power_note <- function(n, rho_ref = .np_power_rho_ref(), alpha = 0.05, B = 4000, seed = 1) {
  crit <- stats::uniroot(function(r) {
    tt <- r * sqrt((n - 2) / (1 - r^2))
    2 * stats::pt(-abs(tt), n - 2) - alpha
  }, c(1e-6, 0.999))$root
  set.seed(seed)
  sig <- vapply(seq_len(B), function(i) {
    z <- MASS::mvrnorm(n, c(0, 0), matrix(c(1, rho_ref, rho_ref, 1), 2))
    suppressWarnings(stats::cor.test(z[, 1], z[, 2], method = "spearman")$p.value) < alpha
  }, logical(1))
  sprintf(paste("UNDERPOWERED, NOT NEGATIVE: with %d points this test can only reach P < %.2f",
                "at |rho| >= %.2f, so it has about %.0f%% power against the rho = %.2f that the",
                "hemilineage-level version of this comparison measures (Cachero atlas vs BANC soma DCV, Figure S14). Read it as weak",
                "evidence either way."),
          n, alpha, crit, 100 * mean(sig), rho_ref)
}

#' Write a stats sidecar next to a figure. `stub` is the figure path WITHOUT
#' extension (e.g. "figures/figure_3/links/soma_dcv_assortativity_fafb"); the
#' sidecar is "<stub>_stats.txt".
#'
#' @param cluster_names TRUE for builders whose output prints cluster names: stamps the
#'   cluster-name state used (cluster_name_stamp(), theme.R), checked by
#'   R/process/check_cluster_name_stamp.R (removed in aeac5733bf). Opt-in so panels without names never report stale.
write_stat_sidecar <- function(stub, title, lines = character(), table = NULL,
                               cluster_names = FALSE) {
  out <- c(title, strrep("-", max(3, nchar(title))),
           paste0("Date: ", base::format(base::Sys.time(), "%Y-%m-%d %H:%M:%S")),
           if (isTRUE(cluster_names)) cluster_name_stamp(),
           "", lines)
  if (!is.null(table)) out <- c(out, "", format_table_txt(table))
  path <- paste0(stub, "_stats.txt")
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  writeLines(out, path)
  message("  wrote ", basename(path))
  invisible(path)
}
