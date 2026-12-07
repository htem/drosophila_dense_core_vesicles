# =============================================================================
# panels_two_pools_by_type.R -- Figure 3 (f): the two-pool scatter by cell type, FAFB, for the main figure.
# Same data and rule as the corresponding panel in R/figures/panels_presyn_loading.R, fitted to this slot and with
# self-explaining axis titles.
#
#   Rscript R/figures/panels_two_pools_by_type.R           (from the repo root; system R; ~10 s)
#
#   cell_dcv_v3_two_pools_by_type_fafb   slot 18/28 of PAGE_W (Figure 3i, row 3), printed height ~2.1 in
#
# Data: data/derived/presynapse/presyn_pools_by_type.csv (FAFB, x_metric pre_um, core types; robust line refitted here exactly as in
#   presyn_two_pools.R), data/derived/presynapse/presyn_pools_cross_dataset.csv (BANC reproducibility; FAFB-BANC
#   residual rho for the stats file). Producer of both: R/analysis/presyn_two_pools.R.
# Positional framing: "near own synapses" = NP-DCVs <= 1 um from an own presynaptic point per um of that cable;
# "away from synapses" = NP-DCVs > 1 um from every own presynaptic point per um of that cable. Soma excluded.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(ggrepel) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
source("R/startup/stats_sidecar.R")
source("R/figures/helpers_n_key.R")      # shared reliability key: size + alpha = neurons per type (no type floor)
FIG <- "figure_3"; OUTDIR <- file.path("figures", FIG, "links")
S <- 0.625
SLOT_IN <- 18 / 28 * PAGE_W  # row 3 is two pools 18 | omega 10
W <- house_w(SLOT_IN); H_MAIN <- 2.1 / S
TXT <- pt_size(HOUSE_PT$text)
CAND <- house_col("accent"); CM <- house_col("mark"); INK <- house_col("ink")
NOGRID <- theme(panel.grid = element_blank())
.fp <- function(p) if (p <= 0) "< 1e-300" else formatC(p, format = "g", digits = 2)
asc <- function(x) { for (k in list(c("\u2264", "<="), c("\u00b5", "u"), c("\u2013", "-"), c("\u2212", "-"), c("\u03c1", "rho")))
                       x <- gsub(k[1], k[2], x, fixed = TRUE); x }
# rho as plotmath (the minus sign is plotmath's own, see panels_presyn_loading.R on house_p)
.pm <- function(what, r) sprintf('"%s,"~rho == "%s"', what, sprintf("%.2f", r))

X <- "pre_um"
bt <- utils::read.csv("data/derived/presynapse/presyn_pools_by_type.csv", stringsAsFactors = FALSE)
cx_all <- utils::read.csv("data/derived/presynapse/presyn_pools_cross_dataset.csv", stringsAsFactors = FALSE)
repro <- cx_all$cell_type[cx_all$x_metric == X & cx_all$reproducible_candidate %in% TRUE]
# Figure 3 call-out set (R/figures/helpers_placement_callouts.R): clock neurons, EL, EPG, SIFa (one label),
# neurosecretory as a group; SIFa drawn as rings like the rest of the set, not fitted.
source("R/figures/helpers_placement_callouts.R")
NAMED <- setNames(FIG3_CALLOUT_CORE, FIG3_CALLOUT_CORE)
ta <- bt |> filter(dataset == "fafb", x_metric == X)
t <- ta |> filter(group == "core") |>
  mutate(grp = case_when(candidate %in% TRUE & cell_type %in% repro ~ "repro",
                         candidate %in% TRUE ~ "candidate", TRUE ~ "other"))
ex <- ta |> filter(group == "neurosecretory" | cell_type %in% c("DNc01", "DNc02")) |>
  mutate(kind = ifelse(group == "neurosecretory", "neurosecretory", "SIFa"))
f <- robustbase::lmrob(log10(ext) ~ log10(x), data = t, weights = n, setting = "KS2014")   # weighted by n, as presyn_two_pools.R
rho_a <- cor.test(log10(t$x), log10(t$ext), method = "spearman", exact = FALSE)
lab_a <- t |> filter(cell_type %in% names(NAMED)) |> mutate(lab = NAMED[cell_type])
sifa <- ex |> filter(kind == "SIFa")
sifa_lab <- data.frame(x = 10^mean(log10(sifa$x)), ext = 10^mean(log10(sifa$ext)), lab = "SIFa")
nsc <- ex |> filter(kind == "neurosecretory")
# Efferent rule (R/startup/presyn_flow_rule.R, applied upstream in R/analysis/presyn_two_pools.R): both axes
# are measured from own presynapses, so efferent neurons are excluded; every neurosecretory type is efferent, so none is drawn.
nsc_lab <- if (nrow(nsc)) data.frame(x = 10^mean(range(log10(nsc$x))), ext = max(nsc$ext) * 1.9, lab = "neurosecretory") else data.frame(x = numeric(0), ext = numeric(0), lab = character(0))
EFF_LINE <- grep("^Efferent rule", readLines("data/derived/presynapse/presyn_pools_stats.txt"), value = TRUE)
stopifnot(length(EFF_LINE) == 1)
# the fitted line's label: left of the line where it leaves the bottom of the data (empty corner; checked at print size)
y_fit <- min(t$ext) * 1.25; x_line <- 10^((log10(y_fit) - coef(f)[1]) / coef(f)[2])
fit_lab <- data.frame(x = x_line / 1.25, ext = y_fit, lab = "robust fit")
ncand <- sum(t$candidate %in% TRUE); nrep <- sum(t$grp == "repro")
nsc_above <- if (nrow(nsc)) sum(log10(nsc$ext) > predict(f, newdata = nsc)) else 0L

# Axis titles worded as Figure 3i's: near / away from own presynapses, with the 1 um cut in
# brackets. x is a plain string that fits one line. y (49 characters) does not fit the 2.1 in plot height, and the wrapper's
# bracket break leaves a 40-character first line that clips, so y is stacked by hand in plotmath (atop: two lines, which
# the wrapper leaves alone; mu is plotmath's own, a U+00B5 inside plotmath prints as "<U+00B5>").
X_TITLE <- "NP-DCVs per \u00b5m near own presynapses (\u2264 1 \u00b5m)"
Y_TITLE <- quote(atop("NP-DCVs per " * mu * "m away from", "own presynapses (> 1 " * mu * "m)"))
p <- ggplot(t, aes(x, ext)) + theme_house() +
  geom_abline(intercept = coef(f)[1], slope = coef(f)[2], colour = INK, linewidth = 0.4) +
  geom_point(data = filter(t, grp == "other") |> arrange(n), aes(size = n, alpha = n), colour = CM, stroke = 0, shape = 16) +
  geom_point(data = filter(t, grp == "candidate") |> arrange(n), aes(size = n, alpha = n), colour = CAND, stroke = 0, shape = 16) +
  geom_point(data = filter(t, grp == "repro"), aes(size = n), colour = CAND, stroke = 0, shape = 16) +
  geom_point(data = nsc, shape = 23, size = 1.3, colour = INK, fill = "white", stroke = 0.35) +
  geom_point(data = bind_rows(lab_a, sifa), shape = FIG3_RING$shape, size = FIG3_RING$size, colour = INK, fill = NA, stroke = FIG3_RING$stroke) +
  geom_text(data = nsc_lab, aes(label = lab), size = TXT, family = "Helvetica", colour = INK, vjust = 0) +
  geom_text(data = fit_lab, aes(label = lab), size = TXT, family = "Helvetica", colour = INK, hjust = 1, vjust = 0.5) +
  scale_x_log10(labels = log_labels_house) + scale_y_log10(labels = log_labels_house) + logticks_paper() +
  scale_size_n() + scale_alpha_n() +
  # n and rho go to the legend
  labs(title = "Extrasynaptic against presynaptic NP-DCV load, by cell type (FAFB)",
       subtitle = sprintf(paste("Type medians, %d cell body DCV-rich brain-intrinsic types (every type; size = neurons). x: NP-DCVs <= 1 um from an own",
         "presynapse per um of that cable; y: NP-DCVs > 1 um from every own presynapse per um of that cable; cell body excluded.",
         "Line: robust MM fit weighted by neurons, slope %.2f. Gold: %d types above the line (residual CI > 0, top decile); solid: %d also in",
         "BANC's top quartile. Rings: the Figure 3 call-out list (SIFa not fitted). Efferent neurons excluded (own presynapses incomplete)."),
         nrow(t), coef(f)[2], ncand, nrep),
       x = X_TITLE, y = Y_TITLE) + NOGRID +
  theme(legend.position = "bottom") + n_key(pos = c(0.98, 0.02), compact = TRUE)
# Names placed by rule (house_label_anchors, as Figure 3i): a name touches no other name and no ringed point and covers the
# fewest dots; the fitted line counts as dots, so no name sits on it. SIFa: one name at the pair's midpoint, a leader to
# each ring. (The repelled names left Lat between s-LNv and DN1pA and CB1037 on the line, 4 December 2026.)
local({
  pp <- ggplot_build(p)$layout$panel_params[[1]]; XL <- 10^pp$x.range; YL <- 10^pp$y.range
  M <- bind_rows(lab_a |> transmute(x, y = ext, lab), sifa_lab |> transmute(x, y = ext, lab), sifa |> transmute(x, y = ext, lab = ""))
  fx <- 10^seq(log10(XL[1]), log10(XL[2]), length.out = 200); fy <- 10^(coef(f)[1] + coef(f)[2] * log10(fx))
  # s-LNv, Lat and DN1pA are three rings in a row at one height: by rule the names stack above the row and none says which
  # ring it names. Hand-set: the left ring's name to its left, the right ring's to its right, the middle one's below it
  # (house_label_anchors warns and falls back to the rule if one leaves the panel with other data).
  at <- function(l) M[M$lab == l, ][1, ]
  fixed <- list()
  if (all(c("s-LNv", "Lat", "DN1pA") %in% M$lab)) {
    o <- c("s-LNv", "Lat", "DN1pA")[order(c(at("s-LNv")$x, at("Lat")$x, at("DN1pA")$x))]
    fixed[[o[1]]] <- c(at(o[1])$x / 1.10, at(o[1])$y, 1, 0.5); fixed[[o[3]]] <- c(at(o[3])$x * 1.10, at(o[3])$y, 0, 0.5)
    fixed[[o[2]]] <- c(at(o[2])$x, at(o[2])$y / 1.2, 0.5, 1)
  }
  A <- house_label_anchors(M$x, M$y, M$lab, c(t$x, nsc$x, fx), c(t$ext, nsc$ext, fy), XL, YL,
                           house_panel_inches(p, W, H_MAIN), log = c(TRUE, TRUE), fixed = fixed)
  A <- A[nzchar(A$lab), ]
  sg <- A[A$leader & A$lab != "SIFa", c("ex", "ey", "x", "y")]
  if (nrow(sifa)) { a <- A[A$lab == "SIFa", ]; sg <- rbind(sg, data.frame(ex = a$ex, ey = a$ey, x = sifa$x, y = sifa$ext)) }
  p <<- p + geom_segment(data = sg, aes(x = ex, y = ey, xend = x, yend = y), inherit.aes = FALSE, colour = "grey45", linewidth = 0.25) +
    geom_text(data = A, aes(x = lx, y = ly, label = lab, hjust = hj, vjust = vj), inherit.aes = FALSE, size = TXT, family = "Helvetica", colour = INK)
})
nm <- "cell_dcv_v3_two_pools_by_type_fafb"
# the one-line default (axis_one_line = TRUE) breaks a title that does not fit at its bracket: two lines at most
save_panel(p, nm, W, H_MAIN + 1.4, fig = FIG, h_main = H_MAIN)

# ---- stats: the panel's own numbers plus the two reproducibility numbers the legend quotes (S11 b, c) ---------
lr <- t |> filter(!is.na(resid_left), !is.na(resid_right))
rlr <- cor.test(lr$resid_left, lr$resid_right, method = "spearman", exact = FALSE)
cx <- cx_all |> filter(x_metric == X)
rcx <- cor.test(cx$resid, cx$resid_banc, method = "spearman", exact = FALSE)
pc <- function(d, ct) { r <- d[d$cell_type == ct, ]; if (nrow(r)) sprintf("%s %.1f", ct, r$resid_pct) else sprintf("%s absent", ct) }
write_stat_sidecar(file.path(OUTDIR, nm), "Figure 3 v3 (f): extrasynaptic vs presynaptic NP-DCV load by cell type, FAFB", asc(c(
  "Source: data/derived/presynapse/presyn_pools_by_type.csv (fafb, pre_um, core), data/derived/presynapse/presyn_pools_cross_dataset.csv; check against data/derived/presynapse/presyn_pools_stats.txt",
  sprintf("slot 10/28 of PAGE_W = %.3f in; saved %.3f x %.3f in (h_main)", SLOT_IN, W, H_MAIN),
  sprintf("core types plotted: %d; Spearman rho (log x, log y) = %+.3f, P = %s", nrow(t), rho_a$estimate, .fp(rho_a$p.value)),
  sprintf("robust MM fit (lmrob KS2014, weights = neurons per type): intercept %.3f, slope %.3f", coef(f)[1], coef(f)[2]),
  N_KEY_TXT,
  sprintf("types by n: %d with 1 neuron, %d with 2, %d with >= 3 (the old floor drew only these)", sum(t$n == 1), sum(t$n == 2), sum(t$n >= 3)),
  sprintf("candidates above the line (residual bootstrap CI > 0, top decile, >= 2/3 neurons above where n >= 3; n = 2 called on the CI alone; n = 1 not called): %d (%d with n = 2); also in BANC top quartile of residuals: %d", ncand, sum(t$candidate %in% TRUE & t$n == 2), nrep),
  sprintf("not fitted: %d neurosecretory types (%d above the line; 0 since the efferent rule); SIFa DNc01, DNc02", nrow(nsc), nsc_above),
  EFF_LINE,
  paste("residual percentile among core types:", paste(vapply(names(NAMED), function(ct) pc(t, ct), ""), collapse = "; ")),
  paste("not fitted, residual percentile placed against the line:", paste(vapply(c("DNc01", "DNc02"), function(ct) pc(ex, ct), ""), collapse = "; ")),
  sprintf("residual left vs right (types >= 1 neuron per side): Spearman rho = %+.3f, P = %s, %d types (S11 b); old floor >= 2 per side: see presyn_pools_stats.txt", rlr$estimate, .fp(rlr$p.value), nrow(lr)),
  sprintf("residual FAFB vs BANC (types DCV-rich, present in both, any n): Spearman rho = %+.3f, P = %s, %d types (S11 c); old floor >= 3 in both: see presyn_pools_stats.txt", rcx$estimate, .fp(rcx$p.value), nrow(cx)),
  {nt <- t |> filter(n < 3, cell_type %in% c("CRZ01,CRZ02", "DN1-l", "CB0060", "CB0108", "CB0602", "SMP001", "SMP202", "LHPV6q1", "cLM01", "SLP304b", "SLP374", "PV7c11", "LTe71", "NPFL1-I", "CB2123", "CB2993", "CB0153", "cM08b", "FB6D", "aMe13", "AVLP594"))
   paste("newly drawn peptidergic types (below the old n >= 3 floor): residual percentile (n):", paste(sprintf("%s %.0f (%d)", nt$cell_type, nt$resid_pct, nt$n), collapse = "; "))},
  placement_callout_line(c(t$cell_type, ex$cell_type)),
  "Labels: the Figure 3 call-out list present (data/derived/kind_placement/placement_callout_types.csv; SIFa one label for DNc01/DNc02); robust fit (the line). No neurosecretory group label: efferent rule.")))
message("panels_two_pools_by_type: wrote ", file.path(OUTDIR, nm))
