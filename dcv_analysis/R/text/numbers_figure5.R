# --- Figure 6 (afferent neurons, 2026-10-24) -------------------------------------------------------------------
# Sourced by R/text/numbers.R (local = TRUE; appends to `df`). The rows are computed by
# R/figures/afferent_figure_numbers_proposed.R from the producers' tables (data/derived/afferent_connectivity_*.csv,
# data/derived/{sensory,efferent}_rank_dcv*_summary.csv, the panels' stats sidecars, data/derived/aorta_seed_audit.csv); this block
# re-runs it and adds each row. Values at the permutation floor are the bound 0.0001 (text: "P <= " typed before the link).
# The fig6_* variable prefix elsewhere is the LEGACY name of Figure 7; this figure's rows are aff_*/srd_*/erd_*.
local({
  e <- new.env()
  ok <- tryCatch({ sys.source("R/figures/afferent_figure_numbers_proposed.R", envir = e); e$main(); TRUE },
                 error = function(x) { warning("numbers_figure5: producer failed -- ", conditionMessage(x)); FALSE })
  if (ok) {
    r <- utils::read.csv("data/derived/afferent_figure_numbers_proposed.csv", stringsAsFactors = FALSE, colClasses = "character")
    stopifnot(nrow(r) > 50, !anyDuplicated(r$variable_name))
    for (i in seq_len(nrow(r))) df <<- add_row(df, r$variable_name[i], r$value[i], desc = r$description[i])
  }
})

# Seed DCV load vs channel rho (ASB 2026-10-25: "rho ... in d and f [now e and f] would correlate with the DCV density of the
# afferent/efferent groups used, themselves"; "This point could just be for the legend, and a textual point in the main
# text"). From data/derived/seed_dcv_vs_channel_rho_stats.csv (R/analysis/seed_dcv_vs_channel_rho.R).
local({
  p <- "data/derived/seed_dcv_vs_channel_rho_stats.csv"
  if (!file.exists(p)) { warning("numbers_figure5: missing ", p, " -- seed-load rows skipped"); return(invisible()) }
  s <- utils::read.csv(p, stringsAsFactors = FALSE)
  g <- function(set, y, x = NA) { r <- s[s$set == set & s$y == y & (if (is.na(x)) is.na(s$x) else s$x %in% x), ]; stopifnot(nrow(r) == 1); r }
  f2 <- function(v) sprintf("%.2f", v); fp <- function(v) formatC(v, format = "g", digits = 2)
  d <- g("6d sensory channels", "rho_type", "seed axonal DCV density")
  e <- g("6f efferent classes", "rho_type", "seed soma DCV density")
  e4 <- g("6f efferent classes (>= 4 seeds)", "rho_type", "seed soma DCV density")
  dc <- g("6d internal vs external, adjusting seed DCV", "rho_type"); ec <- g("6f NSC vs skeletal motor, adjusting seed DCV", "rho_type")
  # The "6d ..."/"6f ..." set names are JOIN KEYS written by R/analysis/seed_dcv_vs_channel_rho.R, kept from before the
  # 2026-10-27 re-letter: the sensory-channel panel is now 6e (sensory_rank_dcv_rho_banc_region). Descriptions use the new letter.
  put <- function(n, v, desc) df <<- add_row(df, n, v, desc = desc)
  put("srd_seed_dcv_rho", f2(d$rho), "BANC: Spearman rho, across sensory channels, between each channel's type-level rho (influence from the channel vs somatic DCV density of intrinsic cell types) and the median axonal DCV density of the channel's seed afferent neurons. Results.")
  put("srd_seed_dcv_p", fp(d$p), "BANC: P for the Spearman rho, across sensory channels, between each channel's type-level influence rho and the median axonal DCV density of its seed afferent neurons. Legend.")
  put("srd_seed_dcv_n", d$n, "BANC: sensory channels in the Spearman correlation between each channel's type-level influence rho and the median axonal DCV density of its seed afferent neurons. Results.")
  put("erd_seed_dcv_rho", f2(e$rho), "BANC: Spearman rho, across efferent classes, between each class's type-level rho (backward influence onto the class vs somatic DCV density of intrinsic cell types) and the median somatic DCV density of the class's seed efferent neurons. Results.")
  put("erd_seed_dcv_p", fp(e$p), "BANC: P for the Spearman rho, across efferent classes, between each class's type-level backward-influence rho and the median somatic DCV density of its seed efferent neurons. Legend.")
  put("erd_seed_dcv_n", e$n, "BANC: efferent classes in the Spearman correlation between each class's type-level backward-influence rho and the median somatic DCV density of its seed efferent neurons. Results.")
  put("erd_seed_dcv_rho_min4", f2(e4$rho), "BANC: Spearman rho, across efferent classes with at least 4 neurons, between each class's type-level backward-influence rho and the median somatic DCV density of its seed efferent neurons. Results.")
  put("srd_site_adj_seed_p", fp(dc$p_perm), "BANC: permutation P for the internal-organ vs external-surface difference among sensory channels in a model of rank(channel rho) on site plus rank(median axonal DCV density of the channel's seed neurons). Legend.")
  put("erd_family_adj_seed_p", fp(ec$p_perm), "BANC: permutation P for the neurosecretory vs skeletal motor difference among efferent classes in a model of rank(class rho) on family plus rank(median somatic DCV density of the class's seed neurons). Legend.")
})
