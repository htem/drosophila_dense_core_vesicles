########################################################################
#### presyn_window_sweep.R -- does "near own presynapses" depend on  ####
#### the 1 um window?                                                ####
########################################################################
#
# The placement figure calls a DCV, and a piece of cable, "near" when it lies within 1 um (Euclidean) of one of the
# neuron's own presynaptic points, and reports no other cut-off. This script repeats the headline quantities at other
# windows:
#   AXON      share of axonal NP-DCVs within the window, against the share of axonal cable within it
#   NEAR / PN per cell type, NP-DCVs per um of near cable over NP-DCVs per um of primary neurite (the primary-neurite
#             panel's ratio): median over types, share of types above 1
#   NEAR / AWAY per cell type, NP-DCVs per um of near cable over NP-DCVs per um of cable beyond the window
#   TWO POOLS the extrasynaptic-against-presynaptic fit and its candidate call (types above the line), refitted at each
#             window with the functions of R/analysis/presyn_two_pools.R (evaluated from that file, not re-typed)
# Same neurons, same NP-DCVs, same rules as presyn_two_pools.R: neurons of soma DCV-rich cell types with >= 100 NP-DCVs;
# type analyses on the core (brain-intrinsic, >= 20 presynapse rows); efferent neurons excluded (R/startup/presyn_flow_rule.R).
#
# INPUTS
#   data/derived/presyn_window/presyn_window_sweep_measures_*.csv.gz   R/process/presyn_window_sweep_measure.R (O2 job
#       O2 script presyn_window/presyn_window_sweep.sh). A file whose `np_call` is not "final" was measured from a substituted
#       NP-DCV table and every row derived from it is written with status "provisional".
#   data/derived/presynapse/presyn_pools_measures_<ds>.csv.gz   the committed 1 um measurement (check: a "final" file's
#       1,000 nm rows must equal it; a provisional file is compared with it and the differences are reported)
#   data/derived/presynapse/presyn_pools_cohort.csv, data/derived/neurite_trunk/trunk_neurons_all_<ds>.csv.gz (primary-neurite density)
#   Committed tables that already hold other cut-offs on the FINAL NP call (read as they are, no new measurement):
#   data/derived/presynapse/presyn_pools_strata_<ds>.csv.gz   cable and NP-DCVs by cable class near (<= 1 um) / local (1-5 um) / far:
#       near + local is a 5 um window for every neuron of both datasets, run through the same code as the sweep
#   data/derived/tbar_bands/tbar_bands_{counts,meta}_<ds>.csv.gz   NP-DCVs within 0.1 / 0.2 / 0.3 / 1 um of the nearest own
#       presynaptic point, against points uniform by volume in the neuron's cable (windows BELOW 1 um, both datasets)
#   data/derived/presynapse/arbour_enrichment_decay.csv   FAFB axon, DCVs and cable by GEODESIC distance (0, 1, 2, 5 um)
#   data/derived/presynapse/offsyn_cutoff_sweep_somafix.csv   FAFB axon, share of NP-DCVs beyond 0.5 / 1 / 2 um (Euclidean)
# OUTPUTS data/derived/presyn_window/presyn_window_sweep_summary.csv   long: dataset, np_call, status, source, window_um, metric, value, n, note
#         data/derived/presyn_window/presyn_window_sweep_by_type.csv.gz   dataset x np_call x window x cell type
#         data/derived/presyn_window/presyn_window_sweep_stats.txt     every number of the report
#
#   Rscript R/analysis/presyn_window_sweep.R          (repo root; system R; about 25 min: 1,000 neuron resamples per type at each window; detach it)

suppressPackageStartupMessages({ library(dplyr); library(robustbase) })
source("R/startup/presyn_flow_rule.R")
source("R/startup/skeleton_source.R"); SKEL_USE_N <- 0L   # largest per-window count of the skeleton use rule (population())
set.seed(20261130)
DIR <- "data/derived/presyn_window"
PARENT <- "R/analysis/presyn_two_pools.R"
WANT <- c("B_BOOT", "MIN_PRE", "MIN_TYPE", "BRAIN", "lg", "type_fit", "boot_resid")
for (.e in parse(PARENT, keep.source = FALSE))
  if (is.call(.e) && as.character(.e[[1]])[1] == "<-" && is.name(.e[[2]]) && as.character(.e[[2]]) %in% WANT) eval(.e, globalenv())
stopifnot(all(vapply(WANT, exists, TRUE)))
PNP_MIN_TRUNK_UM <- 5; PNP_MIN_NP <- 5      # R/figures/panels_primary_neurite_vs_presyn.R
MIN_AXON_DCV <- 20L                         # per-neuron axon shares need this many axonal NP-DCVs
NARROW_NM <- 500                            # below this, cable classed by piece centre is not reliable (see the producer)
NAMED <- c("s-LNv", "l-LNv", "DN1a", "DN1pA", "EL", "EPG")
SIFA <- c("DNc01", "DNc02")
log_lines <- character(0)
say <- function(...) { s <- sprintf(...); log_lines <<- c(log_lines, s); message(s) }
rows <- list()
put <- function(dataset, np_call, source, window_um, metric, value, n = NA, note = "")
  rows[[length(rows) + 1L]] <<- data.frame(dataset = dataset, np_call = np_call,
    status = if (identical(np_call, "final")) "final" else "provisional", source = source, window_um = window_um,
    metric = metric, value = as.numeric(value), n = as.numeric(n), note = note, stringsAsFactors = FALSE)
say("presyn_window_sweep  Date: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

co <- utils::read.csv("data/derived/presynapse/presyn_pools_cohort.csv", colClasses = c(id = "character"), stringsAsFactors = FALSE)
cm <- co |> select(dataset, id, cell_type, fafb_cell_type, side, super_class, flow, dcv_rich_type, n_np)
# population and groups: presyn_two_pools.R, unchanged
population <- function(ms) {
  nd <- ms |> filter(status == "ok") |> inner_join(cm, by = c("dataset", "id")) |>
    filter(dcv_rich_type, n_np >= 100, n_pre_rows >= 1) |>
    mutate(group = case_when(super_class %in% BRAIN & flow == "intrinsic" & n_pre_rows >= MIN_PRE ~ "core",
                             super_class %in% BRAIN & flow == "intrinsic" ~ "core_few_presynapses",
                             super_class %in% c("visceral_circulatory", "ascending_visceral_circulatory") ~ "neurosecretory",
                             super_class == "descending" ~ "descending", super_class == "motor" ~ "motor",
                             super_class == "ventral_nerve_cord_intrinsic" ~ "vnc_intrinsic", TRUE ~ "other"),
           cable_near_um = cable_um - cable_elig_um,
           ext_um = ifelse(cable_elig_um > 0, n_off / cable_elig_um, NA_real_),
           pre_um = ifelse(cable_near_um > 0, n_syn / cable_near_um, NA_real_), side = tolower(side))
  nd <- nd[!presyn_is_efferent(nd$id, nd$dataset), ]
  # skeleton use rule, per-cable scope (R/startup/skeleton_source.R): BANC cell-body-only skeletons leave, after the efferent rule
  nd <- skeleton_use_drop(nd, "per_cable"); SKEL_USE_N <<- max(SKEL_USE_N, attr(nd, "skeleton_excluded")$n_neurons); nd
}
# primary-neurite NP-DCV density per type: build_pn_presyn_types() of R/figures/panels_primary_neurite_vs_presyn.R
pn_density <- function(ds) {
  t <- utils::read.csv(sprintf("data/derived/neurite_trunk/trunk_neurons_all_%s.csv.gz", ds), colClasses = c(id = "character"))
  t <- t[t$status == "ok" & is.finite(t$trunk_len_um) & t$trunk_len_um > PNP_MIN_TRUNK_UM, c("id", "n_np_trunk", "trunk_len_um")]
  t <- inner_join(t, co[co$dataset == ds, c("dataset", "id", "cell_type")], by = "id")
  t <- presyn_drop_efferent(t)
  t <- skeleton_use_drop(t, "per_cable")
  t |> group_by(cell_type) |> summarise(np_trunk = sum(n_np_trunk), trunk_um = sum(trunk_len_um), .groups = "drop") |>
    filter(np_trunk >= PNP_MIN_NP) |> transmute(cell_type, pn_density = np_trunk / trunk_um)
}

# One window of one measurement: every headline quantity. `nd` = population() rows of that window; `ref` = list(resid, cand)
# of the same source's 1 um window (NULL when this IS the 1 um window). Returns that list for the 1 um window.
by_type <- list()
window_block <- function(nd, ds, npc, source, w, ref = NULL, pn, note_w = "") {
  wu <- w / 1000
  P <- function(metric, value, n = NA, note = note_w) put(ds, npc, source, wu, metric, value, n, note)
  # ---- axon: DCV share against cable share (neurons of core types with an axon and >= MIN_AXON_DCV axonal NP-DCVs)
  ax <- nd[nd$comp == "axon" & nd$group == "core" & nd$cable_um > 0 & (nd$n_syn + nd$n_off) >= MIN_AXON_DCV, ]
  ax$dcv_share <- ax$n_syn / (ax$n_syn + ax$n_off); ax$cab_share <- ax$cable_near_um / ax$cable_um
  P("axon_dcv_share_near_pooled", sum(ax$n_syn) / sum(ax$n_syn + ax$n_off), nrow(ax))
  P("axon_cable_share_near_pooled", sum(ax$cable_near_um) / sum(ax$cable_um), nrow(ax))
  P("axon_dcv_share_near_median", median(ax$dcv_share), nrow(ax))
  P("axon_cable_share_near_median", median(ax$cab_share), nrow(ax))
  P("axon_frac_neurons_dcv_share_above_cable_share", mean(ax$dcv_share > ax$cab_share), nrow(ax))
  # ---- types: the two-pools fit and call, as presyn_two_pools.R (x = pre_um, arbour, core)
  a <- nd[nd$comp == "arbour" & nd$group == "core" & is.finite(nd$pre_um), ]
  n_core <- sum(nd$comp == "arbour" & nd$group == "core")
  P("core_neurons_without_near_cable_frac", 1 - nrow(a) / n_core, n_core)
  tf <- type_fit(a, "pre_um"); t <- tf$t
  ci <- boot_resid(a, "pre_um", tf$f, t$cell_type)
  t$resid_lo <- ci[t$cell_type, "lo"]; t$resid_hi <- ci[t$cell_type, "hi"]
  co_ <- coef(tf$f)
  wp <- a |> filter(ext_um > 0, pre_um > 0) |> mutate(r = lg(ext_um) - (co_[1] + co_[2] * lg(pre_um))) |>
    group_by(cell_type) |> summarise(frac_above = mean(r > 0), .groups = "drop")
  t <- t |> left_join(wp, by = "cell_type")
  t$resid_pct <- 100 * rank(t$resid) / nrow(t)
  # the candidate rule of presyn_two_pools.R: CI above 0, top decile, >= 2/3 of neurons above where n >= 3; n = 1 not called
  t$candidate <- t$n >= 2 & t$resid_lo > 0 & t$resid_pct >= 90 & (t$n < 3 | is.na(t$frac_above) | t$frac_above >= 2/3)
  t$candidate[is.na(t$candidate)] <- FALSE
  rho <- suppressWarnings(cor(lg(t$x), lg(t$ext), method = "spearman"))
  P("two_pools_types", nrow(t), nrow(t)); P("two_pools_spearman", rho, nrow(t)); P("two_pools_slope", co_[2], nrow(t))
  P("two_pools_candidates", sum(t$candidate), nrow(t), "types above the line: residual CI > 0, top decile, >= 2/3 of neurons above where n >= 3")
  shared <- NA
  if (!is.null(ref)) {
    k <- intersect(names(ref$resid), t$cell_type); shared <- length(intersect(ref$cand, t$cell_type[t$candidate]))
    P("two_pools_candidates_shared_with_1um", shared, length(ref$cand), "candidates at this window that are also candidates at 1 um (n = candidates at 1 um)")
    P("two_pools_residual_spearman_with_1um", cor(ref$resid[k], t$resid[match(k, t$cell_type)], method = "spearman"), length(k), "")
  }
  # SIFa (descending, never fitted): placed against the core line
  ex <- nd[nd$comp == "arbour" & nd$cell_type %in% SIFA & is.finite(nd$pre_um), ] |> group_by(cell_type) |>
    summarise(n = n(), ext = median(ext_um), x = median(pre_um), .groups = "drop") |> filter(ext > 0, x > 0) |>
    mutate(resid = lg(ext) - (co_[1] + co_[2] * lg(x)), resid_pct = 100 * vapply(resid, function(r) mean(t$resid <= r), 0), candidate = NA, group = "descending")
  t$group <- "core"
  tt <- bind_rows(t[, c("cell_type", "group", "n", "ext", "x", "resid", "resid_lo", "resid_hi", "resid_pct", "candidate")], ex)
  for (ct in c(NAMED, SIFA)) { r <- tt[tt$cell_type == ct, ]
    if (nrow(r) == 1) P(paste0("two_pools_residual_percentile_", ct), r$resid_pct, r$n, "percentile of the residual among core types") }
  # ---- near / away and near / primary neurite, per type
  tt$near_over_away <- tt$x / tt$ext
  tt <- tt |> left_join(pn, by = "cell_type") |> mutate(near_over_pn = x / pn_density)
  c0 <- tt[tt$group == "core", ]
  P("types_near_over_away_median", median(c0$near_over_away), nrow(c0)); P("types_near_over_away_frac_above1", mean(c0$near_over_away > 1), nrow(c0))
  c1 <- c0[is.finite(c0$near_over_pn), ]
  P("types_near_over_pn_median", median(c1$near_over_pn), nrow(c1)); P("types_near_over_pn_frac_above1", mean(c1$near_over_pn > 1), nrow(c1))
  pr <- stats::ecdf(c1$near_over_pn)
  for (ct in c(NAMED, SIFA)) { r <- tt[tt$cell_type == ct & is.finite(tt$near_over_pn), ]
    if (nrow(r) == 1) { P(paste0("near_over_pn_", ct), r$near_over_pn, r$n, ""); P(paste0("near_over_pn_percentile_", ct), 100 * pr(r$near_over_pn), r$n, "percentile among core types") } }
  by_type[[length(by_type) + 1L]] <<- tt |> transmute(dataset = ds, np_call = npc, source = source, window_nm = w, cell_type, group, n, ext_um = ext, pre_um = x,
    resid, resid_lo, resid_hi, resid_pct, candidate, pn_density, near_over_pn, near_over_away)
  say("  %4.2f um%s: axon %4.1f%% of NP-DCVs on %4.1f%% of cable (pooled, %d neurons; DCV share above cable share in %.1f%%) | %d types: near/away median %.1f, above 1 in %.1f%%; near/PN median %.1f, above 1 in %.1f%% (%d types) | two pools rho %+.2f, slope %.2f, %d candidates%s",
      wu, if (nzchar(note_w)) " (narrow)" else "", 100 * sum(ax$n_syn) / sum(ax$n_syn + ax$n_off), 100 * sum(ax$cable_near_um) / sum(ax$cable_um), nrow(ax),
      100 * mean(ax$dcv_share > ax$cab_share), nrow(c0), median(c0$near_over_away), 100 * mean(c0$near_over_away > 1),
      median(c1$near_over_pn), 100 * mean(c1$near_over_pn > 1), nrow(c1), rho, co_[2], sum(t$candidate),
      if (is.null(ref)) "" else sprintf(" (%d of the %d at 1 um)", shared, length(ref$cand)))
  say("           residual percentile: %s | near/PN: %s", paste(vapply(c(NAMED, SIFA), function(ct) { r <- tt[tt$cell_type == ct, ]
        if (nrow(r) == 1) sprintf("%s %.0f", ct, r$resid_pct) else sprintf("%s absent", ct) }, ""), collapse = ", "),
      paste(vapply(c(NAMED, SIFA), function(ct) { r <- tt[tt$cell_type == ct & is.finite(tt$near_over_pn), ]
        if (nrow(r) == 1) sprintf("%s %.1f", ct, r$near_over_pn) else sprintf("%s absent", ct) }, ""), collapse = ", "))
  invisible(list(resid = setNames(t$resid, t$cell_type), cand = t$cell_type[t$candidate]))
}
run_windows <- function(nd_all, ds, npc, source) {
  pn <- pn_density(ds)
  ref <- window_block(nd_all[nd_all$window_nm == 1000, ], ds, npc, source, 1000, NULL, pn)       # 1 um first: the reference
  for (w in setdiff(sort(unique(nd_all$window_nm)), 1000))
    window_block(nd_all[nd_all$window_nm == w, ], ds, npc, source, w, ref, pn,
                 if (w < NARROW_NM) "narrow window: cable is classed by 0.5 um piece centres, near cable per um is inflated by geometry" else "")
}

# ------------------------------------------------------------- 1 um against 5 um on the FINAL NP call, both datasets
# The committed strata tables (R/process/presyn_pools_measure.R merge) class every cable piece as near (<= 1 um from an own
# presynaptic point), local (1-5 um) or far (> 5 um), and count the NP-DCVs on each class. Near + local is therefore a
# 5 um window measured on the final NP call for every neuron of both datasets: cable within 5 um of an own presynaptic
# point, holding the NP-DCVs within 1 um of a presynaptic point plus those beyond 1 um whose cable piece is within 5 um.
# The 1 um window rebuilt from the same table must equal the committed measurement (checked).
say(""); say("==== 1 um and 5 um windows from the committed strata tables (final NP call, every neuron)")
for (ds in c("banc", "fafb")) {
  fs <- sprintf("data/derived/presynapse/presyn_pools_strata_%s.csv.gz", ds)
  if (!file.exists(fs)) { warning("presyn_window_sweep: ", fs, " ABSENT -- the 5 um window is NOT ASSESSED for ", ds, call. = FALSE); next }
  st <- utils::read.csv(gzfile(fs), colClasses = c(id = "character"), stringsAsFactors = FALSE)
  m <- utils::read.csv(gzfile(sprintf("data/derived/presynapse/presyn_pools_measures_%s.csv.gz", ds)), colClasses = c(id = "character"), stringsAsFactors = FALSE) |>
    filter(status == "ok") |> select(dataset, id, comp, status, n_pre_rows, n_pre, r_med_nm, cable_um, cable_elig_um, n_syn, n_off)
  ag <- st |> group_by(id, comp) |> summarise(across(c(cable_near, cable_local, cable_far, n_az, n_peri, n_local, n_far), sum), .groups = "drop")
  ag <- bind_rows(ag, ag |> group_by(id) |> summarise(across(c(cable_near, cable_local, cable_far, n_az, n_peri, n_local, n_far), sum), .groups = "drop") |> mutate(comp = "arbour"))
  j <- inner_join(ag, m, by = c("id", "comp"))
  stopifnot(n_distinct(j$id) == n_distinct(m$id), all(j$n_az + j$n_peri == j$n_syn), all(j$n_local + j$n_far == j$n_off),
            all(abs(j$cable_near - (j$cable_um - j$cable_elig_um)) < 1e-3))
  say("%s  CHECK: strata sums equal the committed 1 um measurement (near cable, NP-DCVs near and away) for all %d neurons", toupper(ds), n_distinct(j$id))
  base <- j |> select(dataset, id, comp, status, n_pre_rows, n_pre, r_med_nm, cable_um) |> mutate(r_med_elig_nm = NA_real_)
  w1 <- bind_cols(base, j |> transmute(window_nm = 1000, cable_elig_um = cable_local + cable_far, n_syn = n_az + n_peri, n_off = n_local + n_far))
  w5 <- bind_cols(base, j |> transmute(window_nm = 5000, cable_elig_um = cable_far, n_syn = n_az + n_peri + n_local, n_off = n_far))
  run_windows(population(bind_rows(w1, w5)), ds, "final", "presyn_pools_strata")
}

# ------------------------------------------------------------------------------------------- the window sweep itself
sweep_files <- Sys.glob(file.path(DIR, "presyn_window_sweep_measures_*.csv.gz"))
if (!length(sweep_files)) warning("presyn_window_sweep: no ", DIR, "/presyn_window_sweep_measures_*.csv.gz -- the WINDOW SWEEP IS NOT ASSESSED; ",
                                  "only the committed tables are summarised. Run O2 script presyn_window/presyn_window_sweep.sh on O2.", call. = FALSE)
for (f in sweep_files) {
  ms <- utils::read.csv(gzfile(f), colClasses = c(id = "character"), stringsAsFactors = FALSE)
  stopifnot(length(unique(ms$dataset)) == 1, length(unique(ms$np_call)) == 1, 1000 %in% ms$window_nm)
  ds <- ms$dataset[1]; npc <- ms$np_call[1]; final <- identical(npc, "final")
  say(""); say("==== WINDOW SWEEP %s  %s (np_call %s -> %s)", toupper(ds), basename(f), npc, if (final) "FINAL" else "PROVISIONAL")
  # ---- the 1,000 nm rows against the committed 1 um measurement
  ref <- utils::read.csv(gzfile(sprintf("data/derived/presynapse/presyn_pools_measures_%s.csv.gz", ds)), colClasses = c(id = "character"),
                         stringsAsFactors = FALSE) |> filter(status == "ok")
  m1 <- ms |> filter(status == "ok", window_nm == 1000) |> inner_join(ref, by = c("id", "comp"), suffix = c("", "_ref"))
  n_ref <- n_distinct(ref$id); n_here <- n_distinct(ms$id[ms$status == "ok"])
  say("  neurons measured ok: %d here, %d in the committed 1 um table, %d in both (%.1f%% of the committed table)",
      n_here, n_ref, n_distinct(m1$id), 100 * n_distinct(m1$id) / n_ref)
  same <- with(m1, n_all == n_all_ref & n_syn == n_syn_ref & n_off == n_off_ref & abs(cable_elig_um - cable_elig_um_ref) < 1e-6)
  if (final) {
    if (!all(same) || n_distinct(m1$id) != n_ref)
      stop("presyn_window_sweep: ", f, " is labelled final but its 1,000 nm rows are not the committed table's (",
           sum(!same), " of ", nrow(m1), " rows differ; ", n_distinct(m1$id), " of ", n_ref, " neurons). Check the inputs of the O2 job.")
    say("  CHECK: the 1,000 nm rows equal the committed table (n_all, n_syn, n_off, eligible cable) for all %d neuron x compartment rows", nrow(m1))
  } else {
    a <- m1[m1$comp == "arbour", ]
    say("  PROVISIONAL INPUT. 1,000 nm rows identical to the committed table in %.1f%% of neuron x compartment rows. Arbour, same neurons: NP-DCVs here / committed, median %.3f [IQR %.3f-%.3f]; cable identical in %.1f%%; near share n_syn / n_all, Spearman %.3f, median here %.3f vs committed %.3f",
        100 * mean(same), median(a$n_all / a$n_all_ref), quantile(a$n_all / a$n_all_ref, .25), quantile(a$n_all / a$n_all_ref, .75),
        100 * mean(abs(a$cable_um - a$cable_um_ref) < 1e-6), cor(a$n_syn / a$n_all, a$n_syn_ref / a$n_all_ref, method = "spearman", use = "complete.obs"),
        median(a$n_syn / a$n_all, na.rm = TRUE), median(a$n_syn_ref / a$n_all_ref, na.rm = TRUE))
    put(ds, npc, "window_sweep", NA, "neurons_measured_share_of_committed", n_distinct(m1$id) / n_ref, n_distinct(m1$id), "share of the committed 1 um table's neurons measured here")
    put(ds, npc, "window_sweep", NA, "np_dcv_count_ratio_to_final_median", median(a$n_all / a$n_all_ref), nrow(a), "arbour NP-DCVs per neuron, this NP call over the final call")
  }
  run_windows(population(ms), ds, npc, "window_sweep")
}

# ---------------------------------------------------------- committed tables with other cut-offs (final NP call)
say(""); say("==== Committed tables that already hold other cut-offs (final NP call; no new measurement)")
# (1) below 1 um, both datasets: NP-DCVs within c of the nearest own presynaptic point against points uniform by volume in the
#     neuron's own cable (R/process/tbar_bands_measure.R, ref = row: the nearest presynapse row point, the 1 um window's own rule)
pn0 <- utils::read.csv(gzfile("data/derived/presynapse/presyn_pools_per_neuron.csv.gz"), colClasses = c(id = "character"), stringsAsFactors = FALSE) |>
  filter(comp == "arbour", group == "core", !efferent) |> select(dataset, id, cell_type)
CUTS <- list("0.1" = "b0", "0.2" = c("b0", "b1"), "0.3" = c("b0", "b1", "b2"), "1" = c("b0", "b1", "b2", "b3"))
for (ds in c("banc", "fafb")) {
  fc <- sprintf("data/derived/tbar_bands/tbar_bands_counts_%s.csv.gz", ds)
  if (!file.exists(fc)) { warning("presyn_window_sweep: ", fc, " ABSENT -- sub-1-um cut-offs NOT ASSESSED for ", ds, call. = FALSE); next }
  cn <- utils::read.csv(gzfile(fc), colClasses = c(id = "character"), stringsAsFactors = FALSE) |> filter(ref == "row", src %in% c("obs", "vol", "len_axis"))
  me <- utils::read.csv(gzfile(sprintf("data/derived/tbar_bands/tbar_bands_meta_%s.csv.gz", ds)), colClasses = c(id = "character"), stringsAsFactors = FALSE)
  for (cmp in c("arbour", "axon")) for (cu in names(CUTS)) {
    cn$k <- rowSums(cn[, CUTS[[cu]], drop = FALSE])
    o <- cn[cn$comp == cmp & cn$src == "obs", c("id", "n", "k")]; v <- cn[cn$comp == cmp & cn$src == "vol", c("id", "n", "k")]
    l <- cn[cn$comp == cmp & cn$src == "len_axis", c("id", "n", "k")]
    d <- o |> inner_join(v, by = "id", suffix = c("_o", "_v")) |> inner_join(l |> rename(n_l = n, k_l = k), by = "id") |>
      inner_join(pn0[pn0$dataset == ds, ], by = "id") |> inner_join(me[me$comp == cmp, c("id", "n_sites")], by = "id") |>
      mutate(e = k_v / n_v, oe = (k_o / n_o) / e) |>
      # scored as R/analysis/tbar_bands_oe.R: >= 20 NP-DCVs, >= 5 own sites, >= 5 expected NP-DCVs inside and outside the cut
      filter(n_o >= 20, n_sites >= 5, n_o * e >= 5, n_o * (1 - e) >= 5)
    ty <- d |> group_by(cell_type) |> summarise(oe = median(oe), .groups = "drop")
    src <- "tbar_bands_counts"; wu <- as.numeric(cu)
    put(ds, "final", src, wu, paste0(cmp, "_dcv_share_within_pooled"), sum(d$k_o) / sum(d$n_o), nrow(d), "NP-DCVs within the cut of the nearest own presynaptic point")
    put(ds, "final", src, wu, paste0(cmp, "_volume_share_within_pooled"), sum(d$n_o * d$e) / sum(d$n_o), nrow(d), "share expected if NP-DCVs filled the cable volume uniformly (DCV-weighted over neurons)")
    put(ds, "final", src, wu, paste0(cmp, "_cable_length_share_within_pooled"), sum(d$n_o * d$k_l / d$n_l) / sum(d$n_o), nrow(d), "share of points uniform per um on the skeleton axis (DCV-weighted over neurons)")
    put(ds, "final", src, wu, paste0(cmp, "_types_oe_volume_median"), median(ty$oe), nrow(ty), "type median of observed over volume-expected share")
    put(ds, "final", src, wu, paste0(cmp, "_types_oe_volume_frac_above1"), mean(ty$oe > 1), nrow(ty), "")
    say("  %s %-6s <= %s um of an own presynaptic point: %4.1f%% of NP-DCVs against %4.1f%% of cable volume (%4.1f%% of cable length), %d neurons; %d types, observed / volume-expected median %.2f, above 1 in %.1f%%",
        toupper(ds), cmp, cu, 100 * sum(d$k_o) / sum(d$n_o), 100 * sum(d$n_o * d$e) / sum(d$n_o), 100 * sum(d$n_o * d$k_l / d$n_l) / sum(d$n_o), nrow(d), nrow(ty), median(ty$oe), 100 * mean(ty$oe > 1))
  }
}
# (2) FAFB axon by geodesic distance from the nearest own presynaptic site (the decay panel's table), cumulated
fd <- "data/derived/presynapse/arbour_enrichment_decay.csv"
if (file.exists(fd)) {
  dc <- utils::read.csv(fd, stringsAsFactors = FALSE) |> filter(comp == "axon") |> arrange(bin)
  stopifnot(identical(dc$band[1:4], c("0", "0-1", "1-2", "2-5")))
  for (i in 1:4) { wu <- c(0, 1, 2, 5)[i]; o <- sum(dc$obs_pooled[1:i]); cb <- sum(dc$cab_pooled[1:i])
    put("fafb", "final", "arbour_enrichment_decay", wu, "axon_dcv_share_within_geodesic_pooled", o, dc$n_neurons[1], "geodesic distance along the cable; 0 = presynapse-bearing skeleton node")
    put("fafb", "final", "arbour_enrichment_decay", wu, "axon_cable_share_within_geodesic_pooled", cb, dc$n_neurons[1], "")
    put("fafb", "final", "arbour_enrichment_decay", wu, "axon_density_within_over_beyond_geodesic", (o / cb) / ((1 - o) / (1 - cb)), dc$n_neurons[1], "NP-DCVs per um within the distance over NP-DCVs per um beyond it")
    say("  FAFB axon, geodesic <= %g um: %4.1f%% of NP-DCVs on %4.1f%% of cable (%d neurons); density within / beyond %.1f", wu, 100 * o, 100 * cb, dc$n_neurons[1], (o / cb) / ((1 - o) / (1 - cb))) }
} else warning("presyn_window_sweep: ", fd, " ABSENT -- geodesic cut-offs NOT ASSESSED", call. = FALSE)
# (3) FAFB axon, Euclidean cut-offs 0.5 / 1 / 2 um: share of NP-DCVs within (no cable split in this table)
fo <- "data/derived/presynapse/offsyn_cutoff_sweep_somafix.csv"
if (file.exists(fo)) {
  sw <- utils::read.csv(fo, stringsAsFactors = FALSE) |> filter(metric == "euclidean", compartment == "axon_np", purity == "all")
  for (i in seq_len(nrow(sw))) {
    put("fafb", "final", "offsyn_cutoff_sweep", sw$cutoff_um[i], "axon_dcv_share_within_pooled", 1 - sw$pooled[i], sw$n_neurons[i], "Euclidean; DCV share only, this table has no cable split")
    put("fafb", "final", "offsyn_cutoff_sweep", sw$cutoff_um[i], "axon_dcv_share_within_median", 1 - sw$median[i], sw$n_neurons[i], "per-neuron median")
    say("  FAFB axon, Euclidean <= %g um: %4.1f%% of NP-DCVs pooled, %4.1f%% in the median neuron (%d neurons; no cable share in this table)", sw$cutoff_um[i], 100 * (1 - sw$pooled[i]), 100 * (1 - sw$median[i]), sw$n_neurons[i]) }
} else warning("presyn_window_sweep: ", fo, " ABSENT -- Euclidean DCV-share cut-offs NOT ASSESSED", call. = FALSE)

# ------------------------------------------------------------------------------------------------------------ coverage
S <- bind_rows(rows)
cov <- S |> filter(source == "window_sweep", !is.na(window_um)) |> distinct(dataset, status, window_um)
say(""); say("COVERAGE of the per-DCV window sweep (R/process/presyn_window_sweep_measure.R); the 1 um and 5 um windows above are final for both datasets:")
for (ds in c("banc", "fafb")) for (st in c("final", "provisional")) {
  w <- sort(cov$window_um[cov$dataset == ds & cov$status == st])
  say("  %s %-11s %s", toupper(ds), st, if (length(w)) paste(w, collapse = ", ") else "NOT MEASURED")
}
if (!any(cov$status == "final")) say("  No window was measured on the final NP call: the O2 job (O2 script presyn_window/presyn_window_sweep.sh) has not run. Rows with status provisional are a first look, not the paper's numbers.")
utils::write.csv(S |> mutate(value = signif(value, 6)), file.path(DIR, "presyn_window_sweep_summary.csv"), row.names = FALSE)
if (length(by_type)) utils::write.csv(bind_rows(by_type) |> mutate(across(where(is.double), ~ signif(.x, 6))),
                                      gzfile(file.path(DIR, "presyn_window_sweep_by_type.csv.gz")), row.names = FALSE)
say("%s", skeleton_use_line(list(scope = "per_cable", n_neurons = SKEL_USE_N, types = character(0))))
writeLines(log_lines, file.path(DIR, "presyn_window_sweep_stats.txt"))
message("presyn_window_sweep: wrote ", file.path(DIR, "presyn_window_sweep_summary.csv"), " (", nrow(S), " rows)")
