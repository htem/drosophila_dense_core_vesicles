# =============================================================================
# panels_membrane_density.R -- membrane-apposed NP-DCVs against whole-cell NP-DCV density, one dot per cell type
# (every number computed in R/analysis/membrane_density_types.R).
#
#   Rscript R/figures/panels_membrane_density.R        (repo root; system R; ~30 s)
#
#   cell_dcv_v4_membrane_density_combined     Figure 3, row 3 (11/28 of PAGE_W, 2.1 in printed): BANC | FAFB facets
#   cell_dcv_s11_extrasyn_apposition_combined  Figure S11 (membrane + fusion page): Figure 3i's extrasynaptic residual
#        against the membrane-apposed observed / trend ratio, one dot per type, BANC | FAFB
#
# Facets, not an inset: at 11/28 two facets leave each ~1.1 in of plot; an inset of FAFB inside BANC would sit on BANC's
# enriched types and carry no readable labels. BANC first (BANC is the main-figure dataset).
# The FAFB call is the frozen rule without its EM-gap test; the call's precision against
# blind EM (BANC, 53%, 95% CI 37-69%) is in the legend (numbers row dmc_sheet2_precision).
# The x of the S11 panel is Figure 3i's own residual: x_metric "pre_um" (per um of the near cable, what 3i plots), not
# "pre_syn" (per presynapse); the sidecar gives both rhos.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(ggrepel); library(patchwork) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
source("R/startup/stats_sidecar.R")
source("R/figures/helpers_n_key.R")
source("R/analysis/membrane_density_types.R")

if (!exists("%||%")) `%||%` <- function(a, b) if (is.null(a)) b else a
MDP_FIG <- "figure_3"; MDP_OUT <- file.path("figures", MDP_FIG, "links")
# 3k shows BANC only, widened to the slot; FAFB's numbers are in the sidecar (S11 has no room beside i).
# The two-facet asset cell_dcv_v4_membrane_density_combined is not placed.
MDP_MAIN <- "cell_dcv_v4_membrane_density_banc"; MDP_SLOT <- 11 / 28 * PAGE_W; MDP_H <- 2.1
MDP_SUPP <- "cell_dcv_s11_extrasyn_apposition_combined"; MDP_SUPP_SLOT <- 14 / 28 * PAGE_W; MDP_SUPP_H <- 2.45
MDP_X_POOLS <- "pre_um"
MDP_OE_FLOOR <- -4                       # log2(observed / trend) drawn at the floor when no NP-DCV was apposed
.mdp_ds <- c(banc = "BANC", fafb = "FAFB")

source("R/figures/helpers_placement_callouts.R")
# the Figure 3 call-out set (helpers_placement_callouts.R); SIFa = DNc01 + DNc02 drawn as two rings with one label at their centre
.mdp_lab <- function(g) {
  core <- g |> filter(cell_type %in% FIG3_CALLOUT_CORE)
  sf <- g |> filter(cell_type %in% FIG3_SIFA)
  list(rings = bind_rows(core, sf),
       labs = bind_rows(core |> mutate(lab = cell_type),
                        if (nrow(sf)) sf |> group_by(ds) |> summarise(dens = 10^mean(log10(dens)), pct = mean(pct), x = mean(x), log2_oe = mean(log2_oe),
                                                                      resid = if ("resid" %in% names(sf)) mean(resid) else NA_real_, .groups = "drop") |>
                          mutate(cell_type = "SIFa", lab = FIG3_SIFA_LAB)))
}
# Labels, main panel (the call-out list, data/derived/kind_placement/placement_callout_types.csv): ggrepel with every point passed (empty labels), so
# names avoid the data, each group confined to an empty region (xlim in log10 units: the scale is log10; ylim in %). Regions read off membrane_density_types.csv (BANC):
# the call-out types sit in the 10-18% cloud at 1-25 NP-DCVs per um; the right of the panel above 13% and the left below
# 0.9 per um are empty. Free repelling piles the clock names together.
MDP_LAB_REGION <- list(
  right = list(types = c("DN1a", "DN1pA", "SIFa"), x = c(log10(10), NA), y = c(13, 40), pad = 0.3, force = 10),
  cb1537 = list(types = "CB1537", x = c(log10(13), log10(23)), y = c(0.5, 4.5)),
  cb1026 = list(types = "CB1026", x = c(log10(24), NA), y = c(13.5, 17.5)),
  # one region each for the three right-edge types (in a shared right region their names overprint or their
  # leaders cross DN1pA's): CB1537 and l-LNv below their points, CB1026 to the right of its own
  llnv  = list(types = "l-LNv", x = c(log10(24), NA), y = c(0.5, 4.5)),
  # s-LNv (the lowest of the clock types, ~11%) below the trend, so its leader does not cross DN1pA's and DN1a's
  slnv  = list(types = "s-LNv", x = c(log10(7), log10(14)), y = c(1, 5)),
  left  = list(types = c("EPG", "EL"), x = c(NA, log10(0.85)), y = c(12, 30), pad = 0.2, force = 6),
  low   = list(types = "Lat", x = c(NA, log10(0.9)), y = c(1, 8)))
# 3k extra outliers (a k-specific exception to the
# shared-list rule, recorded in data/derived/kind_placement/placement_callout_types.csv): every BANC type above the trend at BH q < 0.05, every other
# type above MDP_VIS_PCT % apposed (visibly apart from the cloud at print size), and the MDP_N_BELOW lowest by overdispersed z among types with >= 3 neurons; neutral dark grey,
# dagger = soma split in the segmentation (>= half the type's neurons with soma capture < 0.6, dmc_banc_capture.csv).
# Regions do not overlap the call-out regions (labels of different regions are repelled separately): top = above 31% left of
# 9 per um; types right of 10 per um in right_x, above the call-outs' right region (13-40%); bottom = between Lat's and s-LNv's regions. Below the
# trend no type is separated (none at q < 0.05): the two lowest are named (Pm09 reproduces in FAFB).
MDP_N_BELOW <- 2; MDP_MIN_N_BELOW <- 3; MDP_XCOL <- "grey35"; MDP_VIS_PCT <- 22; MDP_NO_DAGGER_LAB <- "SEZ_NSC_CAPA"
MDP_X_REGION <- list(top = list(x = c(NA, log10(9)), y = c(31, 56), pad = 0.1, force = 5, dense = TRUE),
                     right_x = list(x = c(log10(10), NA), y = c(41, 48), pad = 0.1, force = 3, dense = TRUE),
                     bottom = list(x = c(log10(0.95), log10(6.5)), y = c(0, 6), pad = 0.1, force = 3, dense = TRUE))
.mdp_region_labels <- function(T, L, reg, seed = 11) {
  if (!"col" %in% names(L)) L$col <- house_col("ink")
  if (!"region" %in% names(L)) L$region <- NA_character_
  # extra-outlier labels name their region in L$region; call-out labels are placed by MDP_LAB_REGION's type lists
  for (gp in setdiff(unique(stats::na.omit(L$region)), names(reg))) reg[[gp]] <- MDP_X_REGION[[gp]]
  for (gp in names(reg)) reg[[gp]]$types <- c(reg[[gp]]$types, L$lab[L$region %in% gp])
  free <- setdiff(L$lab, unlist(lapply(reg, `[[`, "types")))
  if (length(free)) { warning("panels_membrane_density: call-out types with no label region, repelled freely: ", paste(free, collapse = ", "), call. = FALSE)
    reg$free <- list(types = free, x = c(NA, NA), y = c(NA, NA)) }
  lapply(names(reg), function(gp) {
    r <- reg[[gp]]; d <- T; d$lab <- ""; d$col <- house_col("ink")
    d <- bind_rows(d, L |> filter(lab %in% r$types))
    house_labels(data = d, aes(dens, pct, label = lab, colour = col), dense = isTRUE(r$dense), xlim = r$x, ylim = r$y, box.padding = r$pad %||% 0.12,
                 point.padding = 0.04, force = r$force %||% 3, force_pull = 0.3, seed = seed, min.segment.length = 0, segment.colour = "grey45",
                 max.time = 4, max.iter = 5e4)
  })
}

# Staircase labels (S11 panel): each name on its own row, right-aligned at its point's x, joined by a vertical leader;
# rows rise with x, so no leader crosses a name. ymin = first row, step = row pitch (data units).
MDP_SUPP_STAIR <- list(BANC = c(ymin = 1.5, step = 0.42), FAFB = c(ymin = 3.1, step = 0.52))  # log2 O / T (S11)
.mdp_stair <- function(L, stair, x = "dens", y = "pct", log_x = TRUE) {
  S <- bind_rows(lapply(names(stair), function(f) {
    d <- L[L$ds == f, ]; d <- d[order(d[[x]]), ]
    d$ly <- stair[[f]][["ymin"]] + (seq_len(nrow(d)) - 1) * stair[[f]][["step"]]
    d$ly <- pmax(d$ly, d[[y]] + stair[[f]][["step"]])                  # a row is never below its own point
    d$lx <- if (log_x) d[[x]] * 1.04 else d[[x]] + 0.012
    d }))
  INK <- house_col("ink")
  list(geom_segment(data = S, aes(x = .data[[x]], xend = .data[[x]], y = .data[[y]], yend = ly), colour = "grey45", linewidth = 0.25,
                    inherit.aes = FALSE),
       geom_text(data = S, aes(x = lx, y = ly, label = cell_type), hjust = 1, vjust = 0, size = pt_size(HOUSE_PT$text),
                 family = "Helvetica", colour = INK, inherit.aes = FALSE))
}

# the extra outliers of 3k (see MDP_X_REGION): BANC q < 0.05 above the trend + the lowest MDP_N_BELOW by z_od (n >= 3);
# FAFB same direction = the FAFB type of the same name lies on the same side of its own trend (log2 O / T sign)
.mdp_extra <- function(T) {
  cap <- utils::read.csv(file.path(MD_DIR, "dmc_banc_capture.csv"), colClasses = c(root = "character"))[, c("root", "capture")]
  nn <- utils::read.csv(file.path(MD_DIR, "dmc_banc_neurons.csv.gz"), colClasses = c(root = "character"))[, c("root", "cell_type")]
  sp <- stats::aggregate(capture ~ cell_type, merge(nn, cap, by = "root"), function(v) mean(v < 0.6))
  F <- utils::read.csv(file.path(MD_DIR, "membrane_density_types.csv"), stringsAsFactors = FALSE)
  F <- F[F$dataset == "fafb", c("cell_type", "log2_oe", "q")]
  skip <- c(FIG3_CALLOUT_CORE, FIG3_SIFA)
  up <- T |> filter(q < MD_Q, z_od > 0, !cell_type %in% skip) |> mutate(region = "top")
  dn <- T |> filter(n >= MDP_MIN_N_BELOW, !cell_type %in% skip) |> arrange(z_od) |> head(MDP_N_BELOW) |> mutate(region = "bottom")
  # plus every type sitting visibly above the cloud at print size (apposed share > MDP_VIS_PCT; checked in the PNG)
  # (types with >= MDP_MIN_N_BELOW neurons: 1-2-neuron types are drawn as faint specks and do not stand out)
  vis <- T |> filter(pct > MDP_VIS_PCT, n >= MDP_MIN_N_BELOW, !cell_type %in% c(skip, up$cell_type)) |> mutate(region = "top")
  vis$region[vis$dens >= 10] <- "right_x"                       # grey names only in the grey regions (one font size)
  X <- bind_rows(up, vis, dn)
  X$region[X$region == "top" & X$dens >= 10] <- "right_x"        # right of 10 per um: above the call-outs' right region
  X$split <- sp$capture[match(X$cell_type, sp$cell_type)] >= 0.5
  X$lab <- ifelse(X$split %in% TRUE, paste0(X$cell_type, "\u2020"), X$cell_type)
  # SEZ_NSC_CAPA is named without the dagger (enriched in both connectomes; FAFB somata intact); its BANC
  # point, which is split-soma inflated, carries the dagger beside it instead (drawn in build_membrane_density_panel)
  X$lab[X$cell_type %in% MDP_NO_DAGGER_LAB] <- X$cell_type[X$cell_type %in% MDP_NO_DAGGER_LAB]
  X$fafb_log2_oe <- F$log2_oe[match(X$cell_type, F$cell_type)]; X$fafb_q <- F$q[match(X$cell_type, F$cell_type)]
  X$fafb_same <- ifelse(is.na(X$fafb_log2_oe), "no FAFB row", ifelse(sign(X$fafb_log2_oe) == sign(X$log2_oe), "yes", "no"))
  X
}

# This scatter is Figure S11 b (14/28 slot); same asset name, saved at the S11 slot by
# cytoneme_membrane_slot_resave.R membrane.
MDP_S11_SLOT <- 14 / 28 * PAGE_W; MDP_S11_H <- 2.05   # 2.05, so its x axis meets d's
build_membrane_density_panel <- function(R = build_membrane_density_types(write = TRUE), slot = MDP_S11_SLOT, h = MDP_S11_H) {
  T <- R$types |> filter(dataset == "banc") |> mutate(ds = "BANC", dens = 10^x, pct = 100 * rate,
                         kind = case_when(nsc ~ "nsc", call == "enriched" ~ "enriched", TRUE ~ "other"))
  TR <- data.frame(dens = 10^R$lowess$banc$x, pct = 100 * R$lowess$banc$y)
  LL <- .mdp_lab(T); L <- LL$labs |> mutate(col = house_col("ink"), region = NA_character_)
  X <- .mdp_extra(T); MDP_EXTRA <<- X
  # the extra outliers replace the neurosecretory group label: the separated diamonds are named one by one
  L <- bind_rows(L, X |> transmute(ds, dens, pct, cell_type, lab, col = MDP_XCOL, region))
  EN <- paper_col("enrich_high"); CM <- house_col("mark"); INK <- house_col("ink")
  p <- ggplot(T, aes(dens, pct)) + theme_house() +
    geom_point(data = filter(T, kind == "other") |> arrange(n), aes(size = n, alpha = n), colour = CM, shape = 16, stroke = 0) +
    geom_line(data = TR, colour = INK, linewidth = 0.4) +
    geom_point(data = filter(T, kind == "enriched") |> arrange(n), aes(size = n), colour = EN, shape = 16, stroke = 0, alpha = 0.95) +
    geom_point(data = filter(T, kind == "nsc"), shape = 23, size = 1.1, fill = "white", stroke = 0.35,
               colour = ifelse(filter(T, kind == "nsc")$call == "enriched", EN, INK)) +
    geom_point(data = LL$rings, shape = FIG3_RING$shape, size = FIG3_RING$size, colour = INK, fill = NA, stroke = FIG3_RING$stroke) +
    .mdp_region_labels(T, L, MDP_LAB_REGION) + scale_colour_identity() +
    # point dagger for a split-soma type named without it (SEZ_NSC_CAPA), just left of its BANC point
    geom_text(data = X |> filter(cell_type %in% MDP_NO_DAGGER_LAB, split %in% TRUE), aes(dens / 1.12, pct, label = "\u2020"),
              hjust = 1, vjust = 0.5, size = pt_size(HOUSE_PT$dense), family = "Helvetica", colour = MDP_XCOL) +
    # one-line key for the one colour that is not self-labelled
    annotate("point", x = I(0.74), y = I(0.96), shape = 16, size = 1.2, colour = EN) +
    annotate("text", x = I(0.77), y = I(0.96), label = "enriched", hjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica", colour = INK) +
    scale_x_log10(labels = log_labels_house, expand = expansion(mult = c(0.03, 0.10))) + logticks_paper(sides = "b") +
    scale_y_continuous(labels = house_minus, expand = expansion(mult = c(0.03, 0.06))) +
    scale_size_n() + scale_alpha_n() +
    labs(title = "Membrane-apposed NP-DCVs against whole-cell NP-DCV density, by cell type (BANC)",
         subtitle = paste("One dot per cell type with >= 20 sampled NP-DCVs; line, lowess trend across types (f = 0.3); orange, enriched against",
                          "the trend (overdispersed binomial, BH q < 0.05); diamonds, neurosecretory / visceral types (BANC excess = split-soma",
                          "segmentation artefact); rings, the Figure 3 call-out set; grey names, the other outliers (dagger: cell body split in",
                          "the segmentation, apposed share inflated). FAFB in the sidecar."),
         x = "NP-DCVs per \u00b5m of cable", y = "membrane-apposed NP-DCVs (%)") +
    theme(panel.grid = element_blank()) +
    n_key(where = "bottom")
  save_panel(p, MDP_MAIN, house_w(slot), h / 0.625 + 1.2, fig = MDP_FIG, h_main = h / 0.625)
  .mdp_sidecar(R)
  invisible(p)
}

.mdp_sidecar <- function(R) {
  S <- R$stats; f2 <- function(v) sprintf("%.2f", v); pc <- function(v) sprintf("%.1f%%", 100 * v)
  dsl <- function(ds) { s <- S[[ds]]; c(
    sprintf("%s: %s types (%s neurons, %s sampled NP-DCVs, pooled apposed %s); Spearman rho(density, apposed rate) %s (P = %.2g); overdispersion phi %s (types with N >= %d);",
            toupper(ds), s$types, format(s$neurons, big.mark = ","), format(round(s$sampled), big.mark = ","), pc(s$pooled_rate),
            f2(s$rho_density_rate$rho), s$rho_density_rate$p, f2(s$phi), MD_PHI_N),
    sprintf("  enriched (q < %.2f, above the trend) %d types, of which %d neurosecretory / visceral (of %d such types); depleted %d. Enriched: %s.",
            MD_Q, s$n_enriched, s$n_enriched_nsc, s$n_nsc, s$n_depleted, paste(s$enriched, collapse = ", ")),
    sprintf("  clock neurons present (%s): pooled observed / trend %s (sum k / sum N x trend; against the dataset pooled rate instead %s); per type %s.",
            paste(s$clock_present, collapse = ", "), sprintf("%.2fx", s$clock_ratio), sprintf("%.2fx", s$clock_ratio_pooled),
            paste(vapply(names(s$clock), function(n) { r <- s$clock[[n]]; sprintf("%s %s vs trend %s (n %d, z %.1f, q %.2g)", n, pc(r$rate), pc(r$trend), r$n, r$z_od, r$q) }, ""), collapse = "; ")),
    if (!is.null(s$EPG)) sprintf("  EPG: %s vs trend %s (n %d, N %.0f, z %.1f, q %.2g, %s).", pc(s$EPG$rate), pc(s$EPG$trend), s$EPG$n, s$EPG$N, s$EPG$z_od, s$EPG$q, s$EPG$call),
    sprintf("  left-right (types >= %d sampled per side): rho %s vs sampling-only ceiling %s [%s, %s], %d types; >= %d per side: rho %s vs %s [%s, %s], %d types.",
            s$lr_100$min_side, f2(s$lr_100$rho), f2(s$lr_100$ceiling), f2(s$lr_100$ceiling_lo), f2(s$lr_100$ceiling_hi), s$lr_100$n_types,
            s$lr_20$min_side, f2(s$lr_20$rho), f2(s$lr_20$ceiling), f2(s$lr_20$ceiling_lo), f2(s$lr_20$ceiling_hi), s$lr_20$n_types)) }
  fb <- S$fafb_banc
  write_stat_sidecar(file.path(MDP_OUT, MDP_MAIN), "Membrane-apposed NP-DCVs against whole-cell NP-DCV density, by cell type", c(
    "Producer: R/figures/panels_membrane_density.R (numbers: R/analysis/membrane_density_types.R -> data/derived/dcv_membrane/membrane_density_types.csv, membrane_density_stats.json)",
    sprintf("Figure S11 b (the near/away comparison is Figure 3k). Slot %.3f in (14/28 of PAGE_W), printed %.2f in. DRAWN: BANC only (ASB 2026-11-19); the FAFB lines below are not drawn.", MDP_S11_SLOT, MDP_S11_H),
    placement_callout_line(R$types$cell_type[R$types$dataset == "banc"]),
    "Inputs: dmc_{banc,fafb}_neurons.csv.gz (frozen membrane rule on the weighted NP-DCV sample; FAFB without the EM-gap test), joined on root == id to neurite_trunk/trunk_neurons_all_{banc,fafb}.csv.gz (n_np, total_cable_um).",
    sprintf("Per type: N = sum r_all_n, k = sum r_all x r_all_n (weighted), rate = k / N, kept at N >= %d; x = log10(sum n_np / sum cable). Trend = lowess across types (f = %.1f, iter 3). z = (k - N p) / sqrt(N p (1 - p)), p = trend; z / sqrt(phi), phi = mean z^2 over types with N >= %d; two-sided normal P, BH q; enriched = q < %.2f and above the trend.",
            MD_MIN_N, MD_FRAC, MD_PHI_N, MD_Q),
    "Neurosecretory / visceral (open diamonds) = super_class containing 'visceral'; their BANC excess is a split-soma segmentation artefact (within well-captured cell bodies NSC 7.8% vs control 6.8%). Labels: the Figure 3 call-out set (line above; SIFa = DNc01 + DNc02 under one label) and one neurosecretory group label.",
    sprintf("Left-right ceiling: one true rate per type (pooled), both sides binomial(round(N_side), p) / N_side, Spearman rho, %d draws (seed %d).", MD_NSIM, MD_SEED),
    dsl("banc"), dsl("fafb"),
    sprintf("FAFB-BANC (BANC pooled on fafb_cell_type, %s BANC neurons with one): %d types, rho %s (P = %.2g); types >= 300 sampled in both: %d, rho %s (P = %.2g). Enriched in both: %s.",
            format(fb$banc_neurons_with_fafb_type, big.mark = ","), fb$n_types, f2(fb$rho$rho), fb$rho$p, fb$n_types_300, f2(fb$rho_300$rho), fb$rho_300$p,
            paste(fb$enriched_both, collapse = ", ")),
    "Membrane call precision against blind EM (BANC): numbers row dmc_sheet2_precision (data/derived/dcv_membrane/validation_sheet2_banc.json).",
    if (exists("MDP_EXTRA")) c(
      sprintf(paste("EXTRA OUTLIERS named in grey (ASB 2026-11-20; k-specific exception to the call-out rule): every BANC type above the trend at",
                    "BH q < %.2f, every other type with >= 3 neurons above %d%% apposed (visibly apart from the cloud), and the %d lowest by overdispersed z among types with >= %d neurons. Dagger = >= half the type's neurons with cell body",
                    "capture < 0.6 (dmc_banc_capture.csv): cell body split in the segmentation, apposed share inflated."), MD_Q, MDP_VIS_PCT, MDP_N_BELOW, MDP_MIN_N_BELOW),
      with(MDP_EXTRA[order(-MDP_EXTRA$z_od), ], sprintf("  %-14s n %2d  apposed %.1f%% vs trend %.1f%%  log2 O/T %+.2f  z %+.2f  q %.2g  split-soma %s  FAFB same direction: %s%s",
        cell_type, n, 100 * rate, 100 * trend, log2_oe, z_od, q, ifelse(split %in% TRUE, "yes", "no"), fafb_same,
        ifelse(is.na(fafb_q), "", sprintf(" (FAFB log2 O/T %+.2f, q %.2g)", fafb_log2_oe, fafb_q))))),
    N_KEY_TXT))
}

build_extrasyn_apposition_panel <- function(R = build_membrane_density_types(write = FALSE)) {
  P <- utils::read.csv("data/derived/presynapse/presyn_pools_by_type.csv", stringsAsFactors = FALSE) |> filter(group == "core")
  M <- R$types |> select(dataset, cell_type, log2_oe, n_md = n, N, call, clock)
  mk <- function(xm) P |> filter(x_metric == xm) |> select(dataset, cell_type, n, resid, candidate) |> inner_join(M, by = c("dataset", "cell_type"))
  J <- mk(MDP_X_POOLS) |> mutate(ds = factor(.mdp_ds[dataset], levels = .mdp_ds), oe = pmax(log2_oe, MDP_OE_FLOOR),
                                 floor = log2_oe <= MDP_OE_FLOOR, cand = candidate %in% TRUE)
  # labels: the shared Figure 3 call-out list (data/derived/kind_placement/placement_callout_types.csv) present among these core types
  L <- J |> filter(cell_type %in% FIG3_CALLOUT_CORE)
  CAND <- house_col("accent"); CM <- house_col("mark"); INK <- house_col("ink")
  ky <- data.frame(ds = factor("BANC", levels = .mdp_ds), x = 0.03, y = 0.04, lab = "Figure 3i candidate")
  p <- ggplot(J, aes(resid, oe)) + theme_house() +
    ref_hline(0) + geom_vline(xintercept = 0, linetype = "dotted", colour = "grey60", linewidth = 0.3) +
    geom_point(data = filter(J, !cand) |> arrange(n), aes(size = n, alpha = n), colour = CM, shape = 16, stroke = 0) +
    geom_point(data = filter(J, cand) |> arrange(n), aes(size = n), colour = CAND, shape = 16, stroke = 0, alpha = 0.95) +
    geom_point(data = L, shape = 21, size = 1.7, colour = INK, fill = NA, stroke = 0.35) +
    .mdp_stair(L, MDP_SUPP_STAIR, x = "resid", y = "oe", log_x = FALSE) +
    geom_point(data = ky, aes(x = I(x), y = I(y)), shape = 16, size = 1.2, colour = CAND, inherit.aes = FALSE) +
    geom_text(data = ky, aes(x = I(x + 0.03), y = I(y), label = lab), hjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica",
              colour = INK, inherit.aes = FALSE) +
    facet_wrap(~ds, nrow = 1, scales = "free") +
    scale_x_continuous(labels = house_minus) +
    scale_y_continuous(breaks = seq(MDP_OE_FLOOR, 4, 2), labels = function(b) ifelse(b <= MDP_OE_FLOOR, paste0("\u2264 ", fmt_fold(2^b, 1)), fmt_fold(2^b)),
                       expand = expansion(mult = c(0.03, 0.06))) +
    scale_size_n() + scale_alpha_n() +
    labs(title = "Extrasynaptic NP-DCV excess against membrane apposition, by cell type (BANC, FAFB)",
         subtitle = paste("x, Figure 3i's residual above the robust line (log10, per um of cable, core types); y, membrane-apposed NP-DCVs,",
                          "observed / density trend (log2 axis; types with none at the floor); gold, Figure 3i candidates; rings, the Figure 3 call-out list; efferent neurons excluded."),
         x = "extrasynaptic excess (log10 residual)", y = "membrane-apposed, observed / trend") +
    theme(panel.grid = element_blank(), strip.text = element_text(hjust = 0), panel.spacing.x = unit(8, "pt")) +
    n_key(where = "bottom")
  save_panel(p, MDP_SUPP, house_w(MDP_SUPP_SLOT), MDP_SUPP_H / 0.625 + 1.2, fig = MDP_FIG, h_main = MDP_SUPP_H / 0.625)
  rh <- function(d) { ct <- suppressWarnings(stats::cor.test(d$resid, d$log2_oe, method = "spearman", exact = FALSE)); sprintf("rho %+.2f (P = %.2g, %d types)", ct$estimate, ct$p.value, nrow(d)) }
  J2 <- mk("pre_syn")
  lines <- c("Producer: R/figures/panels_membrane_density.R (build_extrasyn_apposition_panel); Figure S11.",
    sprintf("Slot %.3f in (14/28 of PAGE_W), printed %.1f in.", MDP_SUPP_SLOT, MDP_SUPP_H),
    sprintf("x: data/derived/presynapse/presyn_pools_by_type.csv, group core, x_metric %s (Figure 3i's residual: log10 NP-DCVs > 1 um from own presynapses per um, above the robust line on NP-DCVs <= 1 um per um of that cable).", MDP_X_POOLS),
    sprintf("y: log2(apposed rate / lowess trend) from data/derived/dcv_membrane/membrane_density_types.csv (types with >= %d sampled NP-DCVs); types with no apposed NP-DCV drawn at log2 = %d (%s BANC, %s FAFB).",
            MD_MIN_N, MDP_OE_FLOOR, sum(J$floor & J$dataset == "banc"), sum(J$floor & J$dataset == "fafb")),
    sprintf("BANC: %s; candidates %d (median log2 O/T %.2f vs %.2f for the rest).", rh(J[J$dataset == "banc", ]), sum(J$cand & J$dataset == "banc"),
            median(J$log2_oe[J$cand & J$dataset == "banc" & is.finite(J$log2_oe)]), median(J$log2_oe[!J$cand & J$dataset == "banc" & is.finite(J$log2_oe)])),
    sprintf("FAFB: %s; candidates %d (median log2 O/T %.2f vs %.2f for the rest).", rh(J[J$dataset == "fafb", ]), sum(J$cand & J$dataset == "fafb"),
            median(J$log2_oe[J$cand & J$dataset == "fafb" & is.finite(J$log2_oe)]), median(J$log2_oe[!J$cand & J$dataset == "fafb" & is.finite(J$log2_oe)])),
    sprintf("Same with x_metric pre_syn (per presynapse; the coordinator's brief): BANC %s; FAFB %s.", rh(J2[J2$dataset == "banc", ]), rh(J2[J2$dataset == "fafb", ])),
    "Spearman rho over every plotted type; a type with no apposed NP-DCV (log2 O/T = -Inf) ranks lowest, as drawn at the floor.",
    "Labels: the Figure 3 call-out list present (core types; SIFa is not core); gold = presyn_pools_by_type candidate (Figure 3i).",
    placement_callout_line(J$cell_type),
    grep("^Efferent rule", readLines("data/derived/presynapse/presyn_pools_stats.txt"), value = TRUE)[1],
    N_KEY_TXT)
  write_stat_sidecar(file.path(MDP_OUT, MDP_SUPP), "Extrasynaptic NP-DCV excess against membrane apposition, by cell type", lines)
  invisible(p)
}

# =============================================================================
# Figure 3k: the within-neuron
# contrast of membrane apposition near own presynapses (<= 1 um) against away (> 1 um), both connectomes, second sample.
#   left:  pooled apposed share per distance band and dataset (weighted NP-DCV sample; 95% CI, the producer's neuron bootstrap)
#   right: near / away rate ratio, raw (open) and calibre-matched (filled; Mantel-Haenszel over neuron x within-neuron radius
#          quintile strata, 95% CI) -- python/presynapse/dcv_membrane_contact_stats.py, dmc_<ds>_calmatch.csv "near vs away (arbour)"
# Efferent neurons excluded, because their axons leave the volume (r_near / r_away use pre_ok = flow != "efferent"). Per-type ratios are not
# drawn: FAFB's apposed rate (~2-4%) leaves many types with no apposed NP-DCV on one side (log ratio undefined), so the type
# strip would show sampling noise; per-type values for the call-out set are in the sidecar. Asset at 11/28, 2.1 in printed.
# =============================================================================
MDP_NA <- "cell_dcv_v4_membrane_near_away_combined"; MDP_NA_SLOT <- 11 / 28 * PAGE_W; MDP_NA_H <- 2.4   # 2.4 in (the row alignment drops 0.30 in at 2.1)
MDP_NA_MIN_N <- 20        # sidecar per-type ratios: types with >= 20 sampled NP-DCVs on each side
.mdp_na_data <- function() {
  P <- do.call(rbind, lapply(names(.mdp_ds), function(ds) {
    x <- utils::read.csv(file.path(MD_DIR, sprintf("dmc_%s_pooled.csv", ds)), stringsAsFactors = FALSE)
    x <- x[x$call == "adj" & x$group %in% c("arbour near (<=1 um)", "arbour away (>1 um)"), ]
    x$band <- ifelse(grepl("near", x$group), "near", "away"); x$ds <- .mdp_ds[[ds]]; x }))
  C <- do.call(rbind, lapply(names(.mdp_ds), function(ds) {
    x <- utils::read.csv(file.path(MD_DIR, sprintf("dmc_%s_calmatch.csv", ds)), stringsAsFactors = FALSE)
    x <- x[x$contrast %in% c("near vs away (arbour)", "near vs away (arbour), incl. efferent"), ]; x$ds <- .mdp_ds[[ds]]; x }))
  Ty <- do.call(rbind, lapply(names(.mdp_ds), function(ds) {
    n <- utils::read.csv(file.path(MD_DIR, sprintf("dmc_%s_neurons.csv.gz", ds)), colClasses = c(root = "character"))
    n <- n[!is.na(n$r_near) & !is.na(n$r_away), ]
    t <- n |> group_by(cell_type) |> summarise(n = n(), kn = sum(r_near * r_near_n), Nn = sum(r_near_n),
                                                ka = sum(r_away * r_away_n), Na = sum(r_away_n), .groups = "drop") |>
      filter(Nn >= MDP_NA_MIN_N, Na >= MDP_NA_MIN_N) |> mutate(ratio = (kn / Nn) / (ka / Na), ds = .mdp_ds[[ds]])
    attr(t, "neurons") <- nrow(n); t }))
  list(P = P, C = C, T = Ty)
}
build_membrane_near_away_panel <- function() {
  D <- .mdp_na_data(); P <- D$P; C <- D$C
  INK <- house_col("ink"); DSC <- c(BANC = paper_col("banc"), FAFB = paper_col("fafb"))
  P$band <- factor(P$band, c("near", "away")); P$ds <- factor(P$ds, c("BANC", "FAFB"))
  ends <- P |> filter(band == "away")
  pa <- ggplot(P, aes(band, 100 * rate, colour = ds, group = ds)) + theme_house() +
    geom_line(linewidth = 0.45) +
    geom_linerange(aes(ymin = 100 * lo, ymax = 100 * hi), linewidth = 0.45) +
    geom_point(size = 1.3, shape = 16) +
    geom_text(data = ends, aes(label = ds), nudge_x = 0.12, hjust = 0, size = pt_size(HOUSE_PT$text), family = "Helvetica") +
    scale_colour_manual(values = DSC, guide = "none") +
    scale_x_discrete(labels = c(near = "\u2264 1 \u00b5m", away = "> 1 \u00b5m"), expand = expansion(add = c(0.35, 0.75))) +
    scale_y_log10(breaks = c(1, 2, 5, 10, 20), labels = c("1", "2", "5", "10", "20"), limits = c(1.2, 25)) +
    logticks_paper(sides = "l") +
    labs(x = "from presynapse", y = "apposed NP-DCVs (%)") +
    theme(panel.grid = element_blank())
  Cm <- C |> filter(contrast == "near vs away (arbour)") |> mutate(ds = factor(ds, c("FAFB", "BANC")))
  Cm$lab <- sprintf("%.2f [%.2f, %.2f]", Cm$rr_cal, Cm$lo, Cm$hi)
  pb <- ggplot(Cm, aes(y = ds, colour = ds)) + theme_house() +
    geom_vline(xintercept = 1, linetype = "22", linewidth = 0.3, colour = "grey50") +
    geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.45, orientation = "y") +
    geom_point(aes(x = rr_raw), shape = 1, size = 1.3, stroke = 0.45) +
    geom_point(aes(x = rr_cal), shape = 16, size = 1.5) +
    geom_text(aes(x = rr_cal, label = lab), nudge_y = 0.32, size = pt_size(HOUSE_PT$dense), family = "Helvetica") +
    annotate("point", x = 0.34, y = 2.72, shape = 1, size = 1.1, stroke = 0.4, colour = INK) +
    annotate("text", x = 0.37, y = 2.72, label = "raw", hjust = 0, size = pt_size(HOUSE_PT$dense), family = "Helvetica", colour = INK) +
    annotate("point", x = 0.34, y = 2.47, shape = 16, size = 1.2, colour = INK) +
    annotate("text", x = 0.37, y = 2.47, label = "caliber-matched", hjust = 0, size = pt_size(HOUSE_PT$dense), family = "Helvetica", colour = INK) +
    scale_colour_manual(values = DSC, guide = "none") +
    scale_x_log10(breaks = c(0.5, 1), labels = c("0.5", "1"), limits = c(0.3, 1.25)) +
    logticks_paper(sides = "b") +
    scale_y_discrete(expand = expansion(add = c(0.5, 0.95))) +
    labs(x = "near / away", y = NULL) +
    theme(panel.grid = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(), axis.line.y = element_blank())
  p <- pa + pb + patchwork::plot_layout(widths = c(1, 1.15))
  save_panel(p, MDP_NA, house_w(MDP_NA_SLOT), MDP_NA_H / 0.625 + 0.9, fig = MDP_FIG, h_main = MDP_NA_H / 0.625)
  .mdp_na_sidecar(D)
  invisible(p)
}
.mdp_na_sidecar <- function(D) {
  P <- D$P; C <- D$C; Ty <- D$T; pc <- function(v) sprintf("%.1f%%", 100 * v)
  co <- c(FIG3_CALLOUT_CORE, FIG3_SIFA)
  dsl <- function(d) {
    p <- P[P$ds == d, ]; c1 <- C[C$ds == d & C$contrast == "near vs away (arbour)", ]; c2 <- C[C$ds == d & C$contrast != "near vs away (arbour)", ]
    t <- Ty[Ty$ds == d, ]; tc <- t[t$cell_type %in% co | t$cell_type %in% c("s-LNv_a", "s-LNv_b"), ]
    c(sprintf("%s: near (<= 1 um) %s [%s, %s] of %s sampled NP-DCVs (%s neurons); away (> 1 um) %s [%s, %s] of %s (%s neurons).", d,
              pc(p$rate[p$band == "near"]), pc(p$lo[p$band == "near"]), pc(p$hi[p$band == "near"]), format(p$n_samples[p$band == "near"], big.mark = ","), format(p$n_neurons[p$band == "near"], big.mark = ","),
              pc(p$rate[p$band == "away"]), pc(p$lo[p$band == "away"]), pc(p$hi[p$band == "away"]), format(p$n_samples[p$band == "away"], big.mark = ","), format(p$n_neurons[p$band == "away"], big.mark = ",")),
      sprintf("  near / away: raw %.2f; caliber-matched %.2f [%.2f, %.2f]; including efferent neurons, caliber-matched %.2f [%.2f, %.2f].",
              c1$rr_raw, c1$rr_cal, c1$lo, c1$hi, c2$rr_cal, c2$lo, c2$hi),
      sprintf("  per type (not drawn; >= %d sampled per side): %d types, median raw ratio %.2f, %.1f%% of types near > away, %d types with no apposed NP-DCV near.",
              MDP_NA_MIN_N, nrow(t), stats::median(t$ratio[t$ka > 0]), 100 * mean(t$kn / t$Nn > t$ka / t$Na), sum(t$kn == 0)),
      sprintf("  call-out types (raw near / away; n neurons): %s.", paste(sprintf("%s %.2f (%d)", tc$cell_type, tc$ratio, tc$n), collapse = "; ")))
  }
  write_stat_sidecar(file.path(MDP_OUT, MDP_NA), "Membrane apposition near own presynapses against away, within neurons, BANC and FAFB", c(
    "Producer: R/figures/panels_membrane_density.R build_membrane_near_away_panel() (numbers: python/presynapse/dcv_membrane_contact_stats.py -> data/derived/dcv_membrane/dmc_{banc,fafb}_{pooled,calmatch,neurons}.csv, second membrane sample)",
    sprintf("Figure 3k (the per-type scatter is Figure S11 b). Slot %.3f in (11/28 of PAGE_W), printed %.1f in. DRAWN: BANC and FAFB.", MDP_NA_SLOT, MDP_NA_H),
    "Left: pooled apposed share (frozen membrane rule; FAFB without the EM-gap test) of the weighted arbour NP-DCV sample, near (<= 1 um from an own presynapse) vs away (> 1 um); bars, 95% CI (producer's bootstrap over neurons). Log y.",
    "Right: near / away rate ratio; open = raw (pooled rates), filled = caliber-matched (Mantel-Haenszel over neuron x within-neuron radius-quintile strata, i.e. within neuron and caliber), 95% CI; dashed line = no difference.",
    "Efferent rule: neurons with flow == \"efferent\" are excluded (their axons leave the volume, so their own presynapses are incomplete); counts in dmc_<ds>_summary.json (presynapse_splits_excluded_samples).",
    dsl("BANC"), dsl("FAFB"),
    "Per-type ratios are not drawn: FAFB's apposed rate leaves many types with zero apposed NP-DCVs on one side; the call-out set is therefore not marked on the panel."))
}

if (sys.nframe() == 0) {
  R <- build_membrane_density_types(write = TRUE)
  build_membrane_density_panel(R)
  build_extrasyn_apposition_panel(R)
  build_membrane_near_away_panel()
}
