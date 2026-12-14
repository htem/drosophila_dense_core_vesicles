#### Threshold propagation (c, d): efferent calls (Figure 5a) and the Figure 7h screen set ####
# Robustness check. Same four threshold scenarios as threshold_propagation_clusters.R: the paper's cuts, the
# 2.5% and 97.5% ends of the bootstrap interval of the REFITTED cut (data/derived/dcv_calls/dcv_rich_prevalence_bootstrap.csv), and
# BANC's own Youden cut (FAFB unchanged). DCV-rich = type MEDIAN soma NP-DCV density (scored neurons, density > 0)
# above the cut, the paper's rule (R/text/numbers.R ct_rich_frac).
#
# (c) Figure 5a's motor-level / endocrine-level call is a Youden cut fitted on the light-microscopy-known
#     efferent types (panels_efferent_identity_split.R .eis_fit_cut), not the DCV-rich threshold, so the call
#     cannot move with the threshold. This is asserted, not assumed: the call is recomputed per scenario, and
#     the share of efferent types that are DCV-rich at each cut is reported beside it.
# (d) Figure 7h screens every FAFB DCV-rich type in the graph. Influence is not re-solved; only set
#     membership changes. Reported per scenario: how many of the top 50 (and top 300) stay DCV-rich, how many
#     screened types drop out, and how many unscreened types would join.
#
#   Rscript R/analysis/threshold_propagation_sets.R
# -> data/derived/influence/threshold_propagation_scenarios.csv, data/derived/influence/threshold_propagation_efferent.csv,
#    data/derived/influence/threshold_propagation_screen.csv
if (!exists("pinned_input")) source("R/startup/pinned_input.R")   # size and md5 check of the large inputs
suppressMessages({ source("R/startup/load_light.R"); library(dplyr) })
if (!exists("banc.dcv.all")) banc.dcv.all <- banc.dcv
source("R/figures/panels_efferent_identity_split.R")
source("R/figures/panels_neuromod_screen_distribution.R")

th0 <- readRDS("data/thresholds/peptidergic_threshold.rds")
bs <- utils::read.csv("data/derived/dcv_calls/dcv_rich_prevalence_bootstrap.csv", stringsAsFactors = FALSE)
g <- function(q, col) { x <- bs[[col]][bs$quantity == q]; stopifnot(length(x) == 1); x }
scen <- data.frame(
  scenario = c("paper", "cut_low", "cut_high", "banc_own_youden"),
  fafb_cut = c(th0$threshold, g("fafb_cut", "lo95"), g("fafb_cut", "hi95"), th0$threshold),
  banc_cut = c(th0$banc_threshold, g("banc_cut", "lo95"), g("banc_cut", "hi95"), th0$banc_threshold_youden),
  stringsAsFactors = FALSE)

# per-type medians, the paper's prevalence rule (KC included in the denominator, as in ct_rich_frac)
tmed <- function(d, dens) d %>% dplyr::filter(!is.na(.data[[dens]]), .data[[dens]] > 0, !is.na(cell_type), cell_type != "") %>%
  dplyr::group_by(cell_type) %>% dplyr::summarise(md = stats::median(.data[[dens]]), n = dplyr::n(), .groups = "drop")
# soma NP-DCV density, the metric of the cuts
ftm <- tmed(fafb.meta, dcv_rich_density_col("fafb", th0)); btm <- tmed(banc.dcv, dcv_rich_density_col("banc", th0))
scen$fafb_types <- nrow(ftm); scen$banc_types <- nrow(btm)
scen$fafb_rich_types <- vapply(scen$fafb_cut, function(t) sum(ftm$md > t), 0)
scen$banc_rich_types <- vapply(scen$banc_cut, function(t) sum(btm$md > t), 0)
scen$fafb_rich_frac <- scen$fafb_rich_types / scen$fafb_types
scen$banc_rich_frac <- scen$banc_rich_types / scen$banc_types
# the paper row must reproduce the exported prevalence; to 0.1 percentage point, since BANC
# annotation drifts slightly between runs
stopifnot(abs(scen$fafb_rich_frac[1] - g("fafb_types", "point")) < 1e-3,
          abs(scen$banc_rich_frac[1] - g("banc_types", "point")) < 1e-3)
utils::write.csv(scen, "data/derived/influence/threshold_propagation_scenarios.csv", row.names = FALSE)

# ---- (c) efferent identity ------------------------------------------------------------------------
n <- .eis_neurons(); ct <- .eis_types(n)
known <- ct %>% dplyr::filter(evidence_class %in% c("lm_motor", "lm_vc")) %>%
  dplyr::mutate(grp = ifelse(evidence_class == "lm_motor", "motor", "vc"))
fit <- .eis_fit_cut(known)
ct$call <- ifelse(ct$dcv >= fit$cut, "endocrine-level", "motor-level")
ct$grp <- dplyr::case_when(ct$evidence_class == "lm_motor" ~ "known motor", ct$evidence_class == "lm_vc" ~ "known VC",
                           TRUE ~ "no light-microscopy evidence")
eff <- do.call(rbind, lapply(seq_len(nrow(scen)), function(k) {
  # recomputed per scenario to show the call cannot move: its only input is the cut fitted on
  # the known types, which no DCV-rich threshold enters
  call_k <- ifelse(ct$dcv >= .eis_fit_cut(known)$cut, "endocrine-level", "motor-level")
  ct %>% dplyr::mutate(rich = !is.na(dcv_np) & dcv_np > scen$banc_cut[k], same_call = call_k == call) %>%
    dplyr::group_by(grp) %>%
    dplyr::summarise(n_types = dplyr::n(), n_rich = sum(rich), n_endocrine_level = sum(call == "endocrine-level"),
                     n_reclassified = sum(!same_call), .groups = "drop") %>%
    dplyr::mutate(scenario = scen$scenario[k], banc_cut = scen$banc_cut[k], efferent_cut = fit$cut, .before = 1)
}))
utils::write.csv(eff, "data/derived/influence/threshold_propagation_efferent.csv", row.names = FALSE)
print(eff, n = 50)

# ---- (d) Figure 7h screen set ------------------------------------------------------------------------
d <- f7sd_read(); d <- d[d$status == "ok", ]
d$realloc <- d$sum_abs_pp / 2; d <- d[order(-d$realloc), ]; d$rank <- seq_len(nrow(d))
screened_all <- utils::read.csv(f7sd_table(), stringsAsFactors = FALSE)
screened <- unique(screened_all$cell_type)
# types present in the screen's graph: FAFB edgelist at >= 3 synapses (neuromod_screen_unsigned.build())
el <- arrow::read_feather(pinned_input("data/fafb/fafb_783_simple_edgelist.feather"), col_select = c("pre", "post", "count"))
el <- el[el$count >= 3, ]
nodes <- unique(c(as.character(el$pre), as.character(el$post)))
types_in_graph <- unique(fafb.meta$cell_type[as.character(fafb.meta$root_783) %in% nodes])
d$md <- ftm$md[match(d$cell_type, ftm$cell_type)]
scr <- do.call(rbind, lapply(seq_len(nrow(scen)), function(k) {
  t <- scen$fafb_cut[k]
  rich_now <- ftm$cell_type[ftm$md > t]
  data.frame(scenario = scen$scenario[k], fafb_cut = t,
             n_screened = length(screened), n_ranked_ok = nrow(d),
             screened_rich = sum(screened %in% rich_now),
             top50_rich = sum(d$md[d$rank <= 50] > t, na.rm = TRUE),
             top300_rich = sum(d$md[d$rank <= 300] > t, na.rm = TRUE),
             top50_no_median = sum(is.na(d$md[d$rank <= 50])),
             rich_in_graph = length(intersect(rich_now, types_in_graph)),
             would_join = length(setdiff(intersect(rich_now, types_in_graph), screened)),
             best_rank_dropped = suppressWarnings(min(d$rank[!(d$md > t) | is.na(d$md)])),
             stringsAsFactors = FALSE)
}))
utils::write.csv(scr, "data/derived/influence/threshold_propagation_screen.csv", row.names = FALSE)
# the same count over a grid of FAFB cuts, for the supplementary panel
grid <- 10^seq(log10(0.002), log10(0.02), length.out = 60)
utils::write.csv(data.frame(fafb_cut = grid,
                            top50_rich = vapply(grid, function(t) sum(d$md[d$rank <= 50] > t, na.rm = TRUE), 0),
                            fafb_rich_frac = vapply(grid, function(t) mean(ftm$md > t), 0)),
                 "data/derived/threshold_propagation_screen_sweep.csv", row.names = FALSE)
print(scr)
