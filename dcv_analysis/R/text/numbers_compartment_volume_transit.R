# --- Figure 3c (volume -> NP-DCV bars, BANC), 3g (primary neurite vs near-presynapse density, BANC), 3i SIFa percentiles --
# Sourced by R/text/numbers.R (local = TRUE; appends to `df` with add_row).
# Isolated run (writes the rows it would append, touches nothing else):
#   Rscript -e 'source("R/text/numbers_compartment_volume_transit.R")'   -> data/derived/compartment/numbers_fig3_cg_rows.csv
# Inputs: data/derived/compartment/compartment_volume.csv (R/analysis/compartment_volume.R);
#         data/derived/neurite_trunk/pn_presyn_density_types.csv (R/figures/panels_primary_neurite_vs_presyn.R; efferent neurons excluded).
.fcg_isolated <- !exists("df") || !exists("add_row")
if (.fcg_isolated) {
  df <- data.frame(name = character(), value = character(), type = character(), description = character())
  add_row <- function(df, name, val, type = "auto", desc = "") rbind(df, data.frame(name = name, value = as.character(val), type = type, description = desc))
}
local({
  put <- function(n, v, desc) df <<- add_row(df, n, v, "auto", desc)
  pc <- function(v) sprintf("%.1f%%", 100 * v); f2 <- function(v) sprintf("%.2f", v); big <- function(v) format(v, big.mark = ",", trim = TRUE)
  sg <- function(v, d) sub("\\.$", "", trimws(formatC(signif(v, d), format = "fg", digits = d, flag = "#")))   # d significant figures, trailing zero kept
  interval <- function(lo, hi) {   # "lo-hi" with an en dash at two significant figures; three when two would print both ends
    # alike, or would print an end as 1.0 (no enrichment) although the interval excludes 1
    d <- if (sg(lo, 2) == sg(hi, 2) || ((lo > 1 || hi < 1) && "1.0" %in% c(sg(lo, 2), sg(hi, 2)))) 3 else 2
    list(text = paste0(sg(lo, d), "\u2013", sg(hi, d)),
         digits_words = if (d == 2) "two significant figures" else "three significant figures, because at two the two ends are the same or an end of an interval that excludes 1 is printed as 1.0")
  }
  fv <- "data/derived/compartment/compartment_volume.csv"
  if (file.exists(fv)) {
    V <- utils::read.csv(fv, stringsAsFactors = FALSE); src <- sprintf("%s (R/analysis/compartment_volume.R).", fv)
    for (ds in c("banc", "fafb")) {
      v <- V[V$dataset == ds, ]; D <- toupper(ds)
      put(sprintf("f3c_vol_neurons_%s", ds), big(v$n_neurons[1]), paste0(D, ": neurons behind both bars (two-pools cohort with SWC radii and a soma volume).", src))
      for (cg in c("soma", "primary_neurite", "linker", "dendrite", "axon")) {
        r <- v[v$category == cg, ]
        put(sprintf("f3c_vol_%s_%s", cg, ds), pc(r$volume_share), paste0(D, ": ", cg, " share of cell volume (soma = soma-export cytoplasm; neurites = ", if (!is.null(r$volume_method) && grepl("^exact", r$volume_method)) "truncated-cone sum over the skeleton" else "cable x pi r_med^2, an estimate", "). Results. ", src))
        put(sprintf("f3c_np_%s_%s", cg, ds), pc(r$np_share), paste0(D, ": ", cg, " share of NP-DCVs, same neurons. Results.", src))
        enr_name <- sprintf("f3c_enr_%s_%s", cg, ds)
        enr_what <- paste0(D, ": ", gsub("_", " ", cg), " enrichment of NP-DCVs, the ", gsub("_", " ", cg), "'s share of whole-cell NP-DCVs divided by its share of cell volume, pooled over neurons with skeleton radii and a soma volume")
        put(enr_name, sg(r$enrichment, 2), paste0(enr_what, ", to two significant figures; its 95% bootstrap interval is in the row of the same name ending _ci (soma and axon). Results."))
        if (cg %in% c("soma", "axon")) {   # the two compartments the text reports; the interval goes in the legend, never in Results
          iv <- interval(r$enrichment_lo, r$enrichment_hi)
          put(paste0(if (exists(".rename_map") && !is.na(.rename_map[enr_name])) .rename_map[[enr_name]] else enr_name, "_ci"), iv$text,
              paste0(enr_what, ": 95% bootstrap interval over neurons (1,000 resamples of neurons, R/analysis/compartment_volume.R), as low\u2013high, to ", iv$digits_words, ". Figure legend."))
        }
      }
    }
  } else warning("numbers_compartment_volume_transit: ", fv, " ABSENT -- 3c rows SKIPPED", call. = FALSE)
  fg <- "data/derived/neurite_trunk/pn_presyn_density_types.csv"
  if (file.exists(fg)) {
    G <- utils::read.csv(fg, stringsAsFactors = FALSE); src <- sprintf("%s (R/figures/panels_primary_neurite_vs_presyn.R).", fg)
    for (ds in c("banc", "fafb")) {
      g <- G[G$dataset == ds & G$group == "core", ]; D <- toupper(ds)
      ct <- suppressWarnings(stats::cor.test(log10(g$x), log10(g$y), method = "spearman", exact = FALSE))
      put(sprintf("f3g_types_%s", ds), big(nrow(g)), paste0(D, " brain-intrinsic cell types in the panel comparing NP-DCV density on the primary neurite with NP-DCV density near presynapses, efferent neurons excluded."))
      put(sprintf("f3g_rho_%s", ds), f2(ct$estimate), paste0(D, ": Spearman rho across those types of log x (NP-DCVs per um of primary neurite) and log y (per um near own presynapses). Results. ", src))
      put(sprintf("f3g_slope_%s", ds), sprintf("%.2f", g$fit_b[1]), paste0(D, ": robust (lmrob KS2014, weights = neurons) log-log slope. Results. ", src))
      top <- g[order(-g$resid_std), ][1, ]; bot <- g[order(g$resid_std), ][1, ]
      put(sprintf("f3g_top_%s", ds), sprintf("%s (%+.2f)", top$cell_type, top$resid_std), paste0(D, ": largest standardised residual above the line. Results. ", src))
      put(sprintf("f3g_bottom_%s", ds), sprintf("%s (%+.2f)", bot$cell_type, bot$resid_std), paste0(D, ": largest standardised residual below the line. Results. ", src))
    }
  } else warning("numbers_compartment_volume_transit: ", fg, " ABSENT -- 3g rows SKIPPED", call. = FALSE)
  # 3i: SIFa only (DNc01, DNc02; flow intrinsic, so kept by the efferent rule). Replaces the combined neurosecretory + SIFa
  # percentile rows: every neurosecretory type is flow efferent and has left the presynapse-based panels (rule 17b).
  fp <- "data/derived/presynapse/presyn_pools_by_type.csv"
  if (file.exists(fp)) {
    po <- utils::read.csv(fp, stringsAsFactors = FALSE); src <- sprintf("%s (R/analysis/presyn_two_pools.R; efferent neurons excluded).", fp)
    for (ds in c("banc", "fafb")) {
      x <- po[po$dataset == ds & po$x_metric == "pre_um" & po$cell_type %in% c("DNc01", "DNc02"), ]; x <- x[order(x$cell_type), ]
      put(sprintf("f3i_sifa_resid_pct_%s", ds), if (nrow(x)) paste(sprintf("%s %.0f", x$cell_type, x$resid_pct), collapse = ", ") else NA,
          paste0(toupper(ds), ": SIFa neurons (DNc01, DNc02; not fitted) residual percentile against the core line, x_metric pre_um. Results.", src))
      put(sprintf("f3i_sifa_resid_pct_min_%s", ds), if (nrow(x)) sprintf("%.0f", min(x$resid_pct)) else NA,
          paste0(toupper(ds), ": the lower of the two SIFa percentiles. Results. ", src))
    }
  } else warning("numbers_compartment_volume_transit: ", fp, " ABSENT -- 3i SIFa rows SKIPPED", call. = FALSE)
})
if (.fcg_isolated) {
  utils::write.csv(df, "data/derived/compartment/numbers_fig3_cg_rows.csv", row.names = FALSE)
  message("numbers_compartment_volume_transit: ", nrow(df), " rows -> data/derived/compartment/numbers_fig3_cg_rows.csv")
}
