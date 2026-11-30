# =============================================================================
# panels_primary_neurite_vs_presyn.R -- Figure 3g: NP-DCVs per um of PRIMARY NEURITE against NP-DCVs per um near own
# presynapses, one dot per cell type, log-log (ASB 2026-11-19; the soma pile x
# clumping panel cell_dcv_v4_pn_pile_clump_fafb stays built, off the page). Re-made in ggplot from the
# coordinator's python draft; every number recomputed here.
#
#   Rscript R/figures/panels_primary_neurite_vs_presyn.R        (repo root; system R; ~20 s)
#
#   cell_dcv_v4_pn_presyn_density_banc   Figure 3 row 2, 9/28 of PAGE_W: BANC only, with the robust fit line (ASB 2026-11-19:
#        "BANC only ... line of best fit rather than unity"; the FAFB inset of the first draft is dropped). FAFB's fit, rho
#        and its agreement with BANC are in the sidecar.
#
# DATA
#   x  per type: sum n_np_trunk / sum trunk_len_um over the type's neurons in data/derived/neurite_trunk/
#      trunk_neurons_all_{banc,fafb}.csv.gz (status ok, trunk_len_um > 5), types with >= 5 primary-neurite NP-DCVs.
#      Cell type from data/derived/presynapse/presyn_pools_cohort.csv (joined on id): the trunk table carries CONNECTIVITY types
#      (s-LNv_a / s-LNv_b, SMP105_a ...: a trailing _ plus one lower-case letter), so a join on that name misses s-LNv.
#   y  per type: Figure 3i's near-synapse density, data/derived/presynapse/presyn_pools_by_type.csv x_metric "pre_um", column x (type
#      median NP-DCVs per um of cable <= 1 um from an own presynapse).
#   groups from presyn_pools_by_type.csv: core = dots (shared n key; n = neurons behind x), SIFa (DNc01, DNc02; group
#      descending; flow intrinsic) = rings with one label. Other groups are not drawn.
#   EFFERENT RULE (ASB 2026-11-19, R/startup/presyn_flow_rule.R): efferent neurons are excluded (their own presynapses are
#      incomplete); every neurosecretory type is flow efferent in both datasets, so the neurosecretory diamonds are gone.
# A static count is traffic x residence time (Little's law), so y / x is a relative pooling index, not a release rate; the
# residual from the fit line (not y / x) is what names a type in the transit family of the Figure 3 call-out list.
# Labels: exactly the shared call-out list (data/derived/kind_placement/placement_callout_types.csv via helpers_placement_callouts.R) present here.
# OUTPUT data/derived/neurite_trunk/pn_presyn_density_types.csv; the sidecar carries the statistics.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(patchwork) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
source("R/startup/stats_sidecar.R")
source("R/figures/helpers_n_key.R")
source("R/figures/helpers_placement_callouts.R")
source("R/startup/presyn_flow_rule.R")

PNP_STEM <- "cell_dcv_v4_pn_presyn_density_banc"; PNP_SLOT <- 9 / 28 * PAGE_W; PNP_H <- 2.1   # 9/28 (row 2 = f 11 | g 9 | h decay 8; 2026-11-28 re-letter)
PNP_OUT <- "data/derived/neurite_trunk/pn_presyn_density_types.csv"
PNP_MIN_TRUNK_UM <- 5; PNP_MIN_NP <- 5
PNP_XLIM <- c(0.025, 60); PNP_YLIM <- c(0.25, 200)       # BANC data 0.032-39 (x), 0.36-100 (y); stopifnot below guards drift

build_pn_presyn_types <- function(write = TRUE) {
  co <- utils::read.csv("data/derived/presynapse/presyn_pools_cohort.csv", colClasses = c(id = "character"))[, c("dataset", "id", "cell_type")]
  P <- utils::read.csv("data/derived/presynapse/presyn_pools_by_type.csv", stringsAsFactors = FALSE) |> filter(x_metric == "pre_um") |>
    select(dataset, cell_type, group, y = x, n_pools = n)
  T <- bind_rows(lapply(c("banc", "fafb"), function(ds) {
    t <- utils::read.csv(sprintf("data/derived/neurite_trunk/trunk_neurons_all_%s.csv.gz", ds), colClasses = c(id = "character"))
    t <- t[t$status == "ok" & is.finite(t$trunk_len_um) & t$trunk_len_um > PNP_MIN_TRUNK_UM, c("id", "n_np_trunk", "trunk_len_um")]
    inner_join(t, co[co$dataset == ds, ], by = "id")
  }))
  # EFFERENT RULE (ASB 2026-11-19): y is NP-DCVs near own presynapses, so efferent neurons (axons leave the dataset) are
  # excluded from both axes; presyn_pools_by_type.csv (y) already applies it. This removes every neurosecretory type.
  T <- presyn_drop_efferent(T, what = "3g"); PNP_EXCL <<- attr(T, "presyn_excluded")
  X <- T |> group_by(dataset, cell_type) |> summarise(n = n(), np_trunk = sum(n_np_trunk), trunk_um = sum(trunk_len_um), .groups = "drop") |>
    filter(np_trunk >= PNP_MIN_NP) |> mutate(x = np_trunk / trunk_um)
  D <- inner_join(X, P, by = c("dataset", "cell_type")) |> filter(is.finite(y), y > 0) |>
    mutate(log_ratio = log10(y / x), sifa = cell_type %in% FIG3_SIFA)
  # ASB 2026-11-19: "show line of best fit rather than unity" -- the same robust fit as 3i (lmrob KS2014, log10-log10, weights =
  # neurons per type) over CORE types, per dataset; every drawn type gets its residual from its dataset's line, and the
  # standardised residual (residual / the fit's robust scale) is the outlier measure (R/analysis/placement_callout_types.R).
  D <- bind_rows(lapply(split(D, D$dataset), function(d) {
    f <- robustbase::lmrob(log10(y) ~ log10(x), data = d[d$group == "core", ], weights = n, setting = "KS2014")
    d$fit <- stats::predict(f, newdata = d); d$resid <- log10(d$y) - d$fit; d$resid_std <- d$resid / f$scale
    d$fit_a <- unname(stats::coef(f)[1]); d$fit_b <- unname(stats::coef(f)[2]); d$fit_scale <- f$scale
    d }))
  if (write) { utils::write.csv(D |> mutate(across(where(is.double), ~ signif(.x, 6))), PNP_OUT, row.names = FALSE)
               message("panels_primary_neurite_vs_presyn: wrote ", PNP_OUT, " (", nrow(D), " rows)") }
  invisible(D)
}

PNP_N_X <- 5; PNP_MIN_N_X <- 3; PNP_XCOL <- "grey35"
PNP_KEY_XY <- c(0.74, 0.06)   # npc of the key for the BANC-only square (2026-11-20)
# the most extreme core types off the fit, both sides (standardised residual = residual / the fit's robust scale), excluding
# the call-out list; FAFB same direction = the FAFB core type of the same name lies on the same side of FAFB's own fit
.pnp_extra <- function(d, D = PNP_D) {
  c0 <- d |> filter(group == "core", n >= PNP_MIN_N_X, !cell_type %in% FIG3_CALLOUT_CORE)
  X <- bind_rows(c0 |> arrange(desc(resid_std)) |> head(PNP_N_X) |> mutate(side = "above"),
                 c0 |> arrange(resid_std) |> head(PNP_N_X) |> mutate(side = "below"))
  F <- D |> filter(dataset == "fafb", group == "core")
  X$fafb_resid_std <- F$resid_std[match(X$cell_type, F$cell_type)]
  X$fafb_same <- ifelse(is.na(X$fafb_resid_std), "no FAFB row", ifelse(sign(X$fafb_resid_std) == sign(X$resid_std), "yes", "no"))
  X
}

.pnp_plot <- function(d) {
  INK <- house_col("ink"); CM <- house_col("mark")
  core <- d |> filter(group == "core"); nsc <- d |> filter(group == "neurosecretory"); sf <- d |> filter(sifa)
  # SIFa (DNc01 + DNc02, one label): co-author review 2026-11-25 found DNc02's ring unlabelled, because the one repelled label sat at
  # the pair's geometric mean and its leader pointed between the rings. Now one FIXED label above the pair with a leader to EACH
  # ring; invisible empty-label points across the label's footprint keep the repelled names off it.
  L <- core |> filter(cell_type %in% FIG3_CALLOUT_CORE) |> transmute(x, y, lab = cell_type)
  sfl <- if (nrow(sf)) data.frame(x = 10^mean(log10(sf$x)), y = max(sf$y) * 1.75, lab = FIG3_SIFA_LAB) else NULL
  sfo <- if (nrow(sf)) data.frame(x = sfl$x * 10^seq(-0.16, 0.16, length.out = 7), y = sfl$y, lab = "") else NULL
  sfs <- if (nrow(sf)) data.frame(x = sfl$x, y = sfl$y / 1.12, xend = sf$x * (sfl$x / sf$x)^0.12, yend = sf$y * 1.12) else NULL
  rings <- bind_rows(core |> filter(cell_type %in% FIG3_CALLOUT_CORE), sf)
  # EXTRA OUTLIERS (ASB 2026-11-20: "Same with some of the more extreme outliers in g"; with 3k, the panels where outliers
  # outside the shared list are named, data/derived/kind_placement/placement_callout_types.csv): the PNP_N_X largest standardised residuals on
  # each side among core types with >= PNP_MIN_N_X neurons, neutral dark grey
  XO <- .pnp_extra(d); PNP_EXTRA <<- XO
  L <- L |> mutate(col = house_col("ink"))
  L <- bind_rows(L, XO |> transmute(x, y, lab = cell_type, col = PNP_XCOL))
  # fit line over the core types' x range (robust fit, see build_pn_presyn_types)
  xr <- range(log10(core$x)); fl <- data.frame(lx = seq(xr[1], xr[2], length.out = 50)); fl$x <- 10^fl$lx
  fl$y <- 10^(core$fit_a[1] + core$fit_b[1] * fl$lx)
  # every point with an empty label so names avoid the data (as 3k); the neurosecretory group label joins the repelled set
  nlab <- if (nrow(nsc)) data.frame(x = 10^stats::quantile(log10(nsc$x), 0.25), y = 10^stats::quantile(log10(nsc$y), 0.05), lab = FIG3_NSC_LAB) else NULL
  dd <- d; dd$lab <- ""; LL <- bind_rows(dd |> select(x, y, lab), fl |> transmute(x, y, lab = ""), sfo, L, nlab)
  LL$col[is.na(LL$col)] <- house_col("ink")
  # EPG's name starts up and left of its point (2026-11-28, 9/28 slot: repel alone left it on aMe1 and CB2238); log10 decades
  LL$nx <- ifelse(LL$lab %in% "EPG", -0.55, 0); LL$ny <- ifelse(LL$lab %in% "EPG", 0.12, 0)
  ggplot(d, aes(x, y)) + theme_house() +
    geom_point(data = arrange(core, n), aes(size = n, alpha = n), colour = CM, shape = 16, stroke = 0) +
    geom_line(data = fl, colour = INK, linewidth = 0.4) +
    geom_point(data = nsc, shape = 23, size = 1.1, colour = INK, fill = "white", stroke = 0.3) +
    geom_point(data = rings, shape = FIG3_RING$shape, size = FIG3_RING$size, stroke = FIG3_RING$stroke, colour = INK, fill = NA) +
    { if (!is.null(sfl)) list(
        geom_segment(data = sfs, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE, colour = "grey45", linewidth = 0.25),   # the house leader (house_labels)
        house_text(data = sfl, aes(x, y, label = lab), vjust = 0, colour = INK)) } +
    # grey outliers: ring = the FAFB type of the same name exists; open square = BANC only, no FAFB type (review 870d1c77b
    # 2.6, ASB via the coordinator 2026-11-20); key in the empty lower right
    geom_point(data = XO, aes(shape = ifelse(fafb_same == "no FAFB row", 22, 21)), size = 1.2, stroke = 0.3, colour = PNP_XCOL, fill = NA) +
    scale_shape_identity() +
    annotate("point", x = I(PNP_KEY_XY[1]), y = I(PNP_KEY_XY[2]), shape = 22, size = 1.2, stroke = 0.3, colour = PNP_XCOL) +
    annotate("text", x = I(PNP_KEY_XY[1] + 0.03), y = I(PNP_KEY_XY[2]), label = "BANC only", hjust = 0, vjust = 0.5,
             size = pt_size(HOUSE_PT$dense), family = "Helvetica", colour = PNP_XCOL) +
    house_labels(data = LL, aes(label = lab, colour = col), nudge_x = LL$nx, nudge_y = LL$ny, box.padding = 0.22, point.padding = 0.08, force = 6, seed = 2, min.segment.length = 0,
                 max.time = 12, max.iter = 1e6) + scale_colour_identity() +   # 1e5 / 6 s left EPG on aMe1 and CB2238 at 9/28 (2026-11-28)
    scale_x_log10(labels = log_labels_house, limits = PNP_XLIM, expand = c(0, 0)) +
    scale_y_log10(labels = log_labels_house, limits = PNP_YLIM, expand = c(0, 0)) +
    scale_size_n(range = N_KEY_SIZE) + scale_alpha_n() +
    annotation_logticks(sides = "bl", linewidth = 0.2, short = unit(1, "pt"), mid = unit(1.5, "pt"), long = unit(2, "pt"), colour = "grey30") +
    # x title as plotmath on two lines (save_panel's wrapper re-flows character titles to the narrow canvas: 4 lines)
    # ASB / text pass 2026-11-20: y = near own PRESYNAPSES, x = primary neurite, worded as such
    labs(x = quote("DCVs per " * mu * "m of primary neurite"), y = "DCVs per \u00b5m near own presynapses") +
    n_key(where = "bottom", tight = TRUE) + theme(panel.grid = element_blank())
}

build_pn_presyn_panel <- function(D = build_pn_presyn_types(write = TRUE)) {
  PNP_D <<- D
  b <- D |> filter(dataset == "banc", group %in% c("core", "neurosecretory") | sifa)
  stopifnot(all(b$x > PNP_XLIM[1] & b$x < PNP_XLIM[2]), all(b$y > PNP_YLIM[1] & b$y < PNP_YLIM[2]))
  p <- .pnp_plot(b) + labs(title = "DCVs near own presynapses against DCVs on the primary neurite, by cell type (BANC)",
    subtitle = paste("x: DCVs per um of primary neurite (type sum / sum); y: Figure 3k's DCVs per um <= 1 um from an own presynapse",
                     "(type median); line, robust fit over core types; rings, the Figure 3 call-out list; grey, the other most extreme types; efferent neurons excluded"))
  save_panel(p, PNP_STEM, house_w(PNP_SLOT), PNP_H / 0.625 + 1.2, fig = "figure_3", h_main = PNP_H / 0.625, p_main = p,
             axis_one_line = FALSE)
  .pnp_sidecar(D)
  invisible(p)
}

.pnp_sidecar <- function(D) {
  sp <- function(a, b) { ct <- suppressWarnings(stats::cor.test(a, b, method = "spearman", exact = FALSE)); sprintf("%+.2f (P = %.2g, n = %d)", ct$estimate, ct$p.value, length(a)) }
  ln <- function(ds) {
    d <- D[D$dataset == ds, ]; c0 <- d[d$group == "core", ]; ns <- d[d$group == "neurosecretory", ]
    pr <- stats::ecdf(c0$log_ratio)
    ck <- d[d$cell_type %in% c(FIG3_CALLOUT_CORE, FIG3_SIFA), ]
    c(sprintf("%s: core types %d (rho(x, y) %s); median log10(y / x) %.2f; neurosecretory types drawn: %d (efferent rule).",
              toupper(ds), nrow(c0), sp(log10(c0$x), log10(c0$y)), median(c0$log_ratio), nrow(ns)),
      sprintf("  robust fit (lmrob KS2014, log10 y ~ log10 x, weights = neurons, core types): log10 y = %.3f + %.3f log10 x; robust scale %.3f.",
              c0$fit_a[1], c0$fit_b[1], c0$fit_scale[1]),
      sprintf("  largest standardised residuals (core): above, %s; below, %s.",
              paste(sprintf("%s %+.2f", head(c0$cell_type[order(-c0$resid_std)], 6), head(sort(c0$resid_std, decreasing = TRUE), 6)), collapse = ", "),
              paste(sprintf("%s %+.2f", head(c0$cell_type[order(c0$resid_std)], 6), head(sort(c0$resid_std), 6)), collapse = ", ")),
      sprintf("  call-out types (x, y per um; log10 y/x; percentile of log10 y/x among core types): %s.",
              paste(sprintf("%s %.2g, %.2g; %.2f; %.0f%%", ck$cell_type, ck$x, ck$y, ck$log_ratio, 100 * pr(ck$log_ratio)), collapse = " | ")),
      paste0("  ", placement_callout_line(d$cell_type)))
  }
  dr <- D$group %in% c("core", "neurosecretory") | D$sifa
  b <- D[D$dataset == "banc" & dr, ]; f <- D[D$dataset == "fafb" & dr, ]
  j <- inner_join(b, f, by = "cell_type", suffix = c("_b", "_f"))
  write_stat_sidecar(file.path("figures", "figure_3", "links", PNP_STEM), "Primary-neurite against near-synapse NP-DCV density, by cell type", c(
    "Producer: R/figures/panels_primary_neurite_vs_presyn.R -> data/derived/neurite_trunk/pn_presyn_density_types.csv",
    sprintf("Slot %.3f in (9/28 of PAGE_W), printed %.2f in. BANC drawn (ASB 2026-11-19); FAFB numbers below only.", PNP_SLOT, PNP_H),
    sprintf(paste("x = sum n_np_trunk / sum trunk_len_um over the type's neurons (trunk_neurons_all_{ds}.csv.gz, status ok, trunk_len_um > %d um),",
                  "types with >= %d primary-neurite NP-DCVs; cell types from presyn_pools_cohort.csv (the trunk table holds connectivity types,",
                  "s-LNv_a / s-LNv_b: the draft's name join dropped s-LNv). y = presyn_pools_by_type.csv x_metric pre_um, column x (Figure 3k's",
                  "near-synapse density, type median). Dots: core types (n = neurons behind x); line: robust fit; rings: call-out list."),
            PNP_MIN_TRUNK_UM, PNP_MIN_NP),
    presyn_rule_line(PNP_EXCL),
    if (exists("PNP_EXTRA")) c(sprintf(paste("EXTRA OUTLIERS named in grey (ASB 2026-11-20; with 3k the panels that name outliers outside the call-out list): the %d largest",
        "standardised residuals above and below the BANC fit among core types with >= %d neurons. Above = pooled at presynapses relative to",
        "primary-neurite transit; below = transit-rich, presynapse-poor."), PNP_N_X, PNP_MIN_N_X),
      with(PNP_EXTRA, sprintf("  %-10s %-5s n %3d  x %.3g  y %.3g  residual %+.2f (std %+.2f)  FAFB same direction: %s%s", cell_type, side, n, x, y, resid,
                               resid_std, fafb_same, ifelse(is.na(fafb_resid_std), "", sprintf(" (FAFB std %+.2f)", fafb_resid_std))))),
    ln("banc"), ln("fafb"),
    sprintf("FAFB-BANC (same cell-type name, any group drawn in both): %d types; rho of log x %s, of log y %s, of log(y / x) %s, of fit residual %s.", nrow(j),
            sp(log10(j$x_b), log10(j$x_f)), sp(log10(j$y_b), log10(j$y_f)), sp(j$log_ratio_b, j$log_ratio_f), sp(j$resid_b, j$resid_f)),
    "Reading (legend): a static NP-DCV count is traffic x residence time (Little's law), so y / x is a relative pooling index, not a release rate.",
    N_KEY_TXT))
}

if (sys.nframe() == 0) build_pn_presyn_panel()
