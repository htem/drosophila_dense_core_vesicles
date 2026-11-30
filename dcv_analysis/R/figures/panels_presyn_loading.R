# =============================================================================
# panels_presyn_loading.R -- Figure S11 (v2), "placement and loading relative to synapses": the f3r exploratory panels
# re-saved at their page slots into figures/figure_3/links/. ON NO PAGE YET: the page is
# assembled by R/figures/assemble_manuscript.R, which this file does not touch.
#
#   Rscript R/figures/panels_presyn_loading.R            (from the repo root; system R; ~2 min, j reads a 270 MB cache)
#
# PORTED FROM (plotting code copied and re-fitted to a slot) the off-page candidate builders for (a-c), (d), (f),
# (g, h) and (i, j), which were removed 2026-11-30 (recover from git history: R/figures/f3r_pools_panels.R,
# f3r_pools_er_panels.R, panels_f3r_slnv_fusion_bands.R, f3r_cns_panels.R, f3r_load_panels.R). Panel e is figures/figure_3/links/
# cell_dcv_omega_slnv_example_fafb (R/figures/panels_omega_slnv.R), reused as is, not rebuilt here.
#
# S11 GRID (12 columns over PAGE_W; saved width = house_w(cols / 12 * PAGE_W); printed height = h_main * PANEL_SCALE)
#   r1  a cell_dcv_s12v2_two_pools_by_type_fafb (6)   b cell_dcv_s12v2_two_pools_resid_lr_fafb (3)
#       c cell_dcv_s12v2_two_pools_resid_banc_fafb (3)
#   r2  d cell_dcv_s12v2_er_bands_combined (5)        e [cell_dcv_omega_slnv_example_fafb] (4)
#       f cell_dcv_s12v2_slnv_fusion_bands_fafb (3)
#   r3  g cell_dcv_s12v2_partner_load_bands_combined (6)   h cell_dcv_s12v2_partner_load_lr_combined (6)
#   r4  i cell_dcv_s12v2_load_fold_definitions_combined (6) j cell_dcv_s12v2_load_point_convention_combined (6)
#
# DATA (all already on disk; nothing is recomputed except the summary numbers each _stats.txt quotes)
#   a-c data/derived/presynapse/presyn_pools_by_type.csv, presyn_pools_cross_dataset.csv        (R/analysis/presyn_two_pools.R)
#   d   data/derived/presynapse/presyn_pools_er_per_neuron.csv.gz, presyn_pools_er_by_type.csv   (R/analysis/presyn_pools_enhancement.R)
#   f   data/derived/presynapse/slnv_fusion_bands_{pooled,per_neuron}.csv              (R/analysis/slnv_fusion_bands.R)
#   g,h data/derived/cns_partner_load/cns_partner_load_{neuron_dispersion,type_targeting}.csv     (R/analysis/cns_partner_load_partner_load.R)
#   i   data/derived/synapse_load/synapse_load_al_fold_variants.csv                     (R/analysis/synapse_load_audit.R)
#   j   data/cache/synapse_load/synapse_load_audit_{fafb,banc}_pn_al_synapses.csv.gz (gitignored; synapse_load_audit.R --stage
#       compute on O2) and data/derived/synapse_load/synapse_load_audit_{fafb,banc}_dnn_quantiles.csv
#
# HOUSE STYLE: theme_house(), printed 6 pt text via pt_size(HOUSE_PT$text), colours by name (paper_col / house_col),
# dataset colours FAFB vermillion / BANC slate, legends one row. Charts are ggplot2 + theme_house as in the originals
# (the house chart functions do not cover dodged violins, ECDFs or forest plots).
# Positional framing: three bands from the neuron's own presynaptic (T-bar) point -- active zone <= 0.2 um,
# perisynaptic 0.2-1 um, extrasynaptic > 1 um. NP-DCVs only (final cut033 call). FAFB synapse x,y,z is the
# presynaptic point (synapse_load). BANC has ~3-4x the presynapse rows per um: compare ranks across datasets.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr); library(ggrepel) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
source("R/startup/stats_sidecar.R")
FIG <- "figure_3"; OUTDIR <- file.path("figures", FIG, "links")
S <- 0.625                                        # PANEL_SCALE
sw <- function(cols) house_w(cols / 12 * PAGE_W)  # saved width of a cols/12 slot (tag gutter removed)
hm <- function(printed_in) printed_in / S         # saved height for a printed height
ROW_IN <- c(r1 = 2.0, r2 = 2.2, r3 = 1.9, r4 = 1.9)   # printed row heights (e, reused, prints 2.9 in; see report)
TXT <- pt_size(HOUSE_PT$text)
CF <- paper_col("fafb"); CB <- paper_col("banc"); DSCOL <- c(FAFB = CF, BANC = CB)
CAND <- house_col("accent"); CK <- house_col("mark_dark"); CL <- paper_col("line_grey"); CM <- house_col("mark")
INK <- house_col("ink"); REF <- house_col("ref")
NOGRID <- theme(panel.grid = element_blank())
DSL <- c(fafb = "FAFB", banc = "BANC")
set.seed(20261109)
stub <- function(name) file.path(OUTDIR, name)
.fp <- function(p) if (p <= 0) "< 1e-300" else formatC(p, format = "g", digits = 2)   # exact asymptotic P, no 2.2e-16 cap
# stats sidecars in ASCII: writeLines() under this machine's Rscript locale writes non-ASCII as <U+xxxx>
asc <- function(x) { for (k in list(c("\u2264", "<="), c("\u00b5", "u"), c("\u2013", "-"), c("\u2212", "-"),
                                     c("\u03a3", "sum"), c("\u03c1", "rho"), c("\u2192", "->"), c("\n", " ")))
                       x <- gsub(k[1], k[2], x, fixed = TRUE); x }
write_stat_sidecar_asc <- function(stub, title, lines = character(), ...) write_stat_sidecar(stub, asc(title), asc(lines), ...)
# rho and P as plotmath with a full-size exponent. house_p() writes the exponent's minus as U+2212 inside plotmath,
# which this machine's png device prints as "<U+2212>"; a plotmath unary minus is used instead (as in the removed off-page pools builder).
.pm <- function(what, r, p = NULL) {
  s <- sprintf('"%s,"~rho == "%s"', what, sub("-", "\u2212", sprintf("%+.2f", r)))
  if (is.null(p)) return(s)
  if (p >= 1e-3) return(sprintf('%s*","~italic(P) == "%s"', s, formatC(p, format = "fg", digits = 2)))
  e <- floor(log10(p)); m <- round(p / 10^e); if (m == 10) { m <- 1; e <- e + 1 }
  sprintf('%s*","~italic(P) == %d %%*%% 10^textstyle(%d)', s, m, e)
}

# ============================================================== r1: two pools (a, b, c) =========================
X <- "pre_um"
bt <- utils::read.csv("data/derived/presynapse/presyn_pools_by_type.csv", stringsAsFactors = FALSE)
cx_all <- utils::read.csv("data/derived/presynapse/presyn_pools_cross_dataset.csv", stringsAsFactors = FALSE)
repro <- cx_all$cell_type[cx_all$x_metric == X & cx_all$reproducible_candidate %in% TRUE]
CLOCK <- c(`s-LNv` = "s-LNv", `l-LNv` = "l-LNv", DN1a = "DN1a", DN1pA = "DN1pA")
NAMED <- c(CLOCK, EL = "EL")
ta <- bt |> filter(dataset == "fafb", x_metric == X)
t <- ta |> filter(group == "core") |>
  mutate(grp = case_when(candidate %in% TRUE & cell_type %in% repro ~ "repro",
                         candidate %in% TRUE ~ "candidate", TRUE ~ "other"))
ex <- ta |> filter(group == "neurosecretory" | cell_type %in% c("DNc01", "DNc02")) |>
  mutate(kind = ifelse(group == "neurosecretory", "neurosecretory", "SIFa"))
f <- robustbase::lmrob(log10(ext) ~ log10(x), data = t, setting = "KS2014")
rho_a <- cor.test(log10(t$x), log10(t$ext), method = "spearman", exact = FALSE)
lab_a <- t |> filter(cell_type %in% names(NAMED)) |> mutate(lab = NAMED[cell_type])
sifa <- ex |> filter(kind == "SIFa")
sifa_lab <- data.frame(x = 10^mean(log10(sifa$x)), ext = 10^mean(log10(sifa$ext)), lab = "SIFa")
nsc <- ex |> filter(kind == "neurosecretory")
nsc_lab <- data.frame(x = 10^mean(range(log10(nsc$x))), ext = max(nsc$ext) * 1.9, lab = "neurosecretory")
ncand <- sum(t$candidate %in% TRUE); nrep <- sum(t$grp == "repro")
nsc_above <- sum(log10(nsc$ext) > predict(f, newdata = nsc))
pa <- ggplot(t, aes(x, ext)) + theme_house(legend = "none") +
  geom_abline(intercept = coef(f)[1], slope = coef(f)[2], colour = INK, linewidth = 0.4) +
  geom_point(data = filter(t, grp == "other"), colour = CM, size = 0.6, alpha = 0.55, stroke = 0, shape = 16) +
  geom_point(data = filter(t, grp == "candidate"), colour = CAND, size = 0.9, alpha = 0.45, stroke = 0, shape = 16) +
  geom_point(data = filter(t, grp == "repro"), colour = CAND, size = 1.1, stroke = 0, shape = 16) +
  geom_point(data = ex, shape = 23, size = 1.4, colour = INK, fill = "white", stroke = 0.35) +
  geom_point(data = lab_a, shape = 21, size = 1.6, colour = INK, fill = NA, stroke = 0.35) +
  ggrepel::geom_text_repel(data = bind_rows(lab_a |> select(x, ext, lab), sifa_lab), aes(label = lab), size = TXT,
                           family = "Helvetica", colour = INK, min.segment.length = 0, segment.size = 0.2,
                           box.padding = 0.3, point.padding = 0.15, force = 2, max.overlaps = 50, seed = 3) +
  geom_text(data = nsc_lab, aes(label = lab), size = TXT, family = "Helvetica", colour = INK, vjust = 0) +
  scale_x_log10(labels = log_labels_house) + scale_y_log10(labels = log_labels_house) + logticks_paper() +
  stat_note(.pm(sprintf("%d types", nrow(t)), rho_a$estimate, rho_a$p.value), parse = TRUE, x = 0.97, y = 0.03,
            hjust = 1, vjust = 0, drawn_pt = HOUSE_PT$text) +
  labs(title = "Extrasynaptic against presynaptic NP-DCV load, by cell type (FAFB)",
       subtitle = sprintf(paste("Type medians (soma DCV-rich brain-intrinsic types, >= 3 neurons, %d types). y: NP-DCVs > 1 um",
         "from every own presynapse per um of that cable; x: NP-DCVs <= 1 um per um of presynaptic cable; soma excluded.",
         "Line: robust MM fit, slope %.2f. Gold: residual CI above 0, top decile (%d types), solid if also in BANC's top",
         "quartile (%d). Diamonds, not fitted: neurosecretory types and SIFa (DNc01, DNc02). Circles: clock types, EL."),
         nrow(t), coef(f)[2], ncand, nrep),
       x = "NP-DCVs per \u00b5m, presynaptic cable", y = "extrasynaptic NP-DCVs per \u00b5m") + NOGRID
nm_a <- "cell_dcv_s12v2_two_pools_by_type_fafb"
save_panel(pa, nm_a, sw(6), hm(ROW_IN[["r1"]]) + 1.4, fig = FIG, h_main = hm(ROW_IN[["r1"]]))
pc <- function(ct) { r <- t[t$cell_type == ct, ]; if (nrow(r)) sprintf("%s %.1f", ct, r$resid_pct) else sprintf("%s absent", ct) }
pcx <- function(ct) { r <- ex[ex$cell_type == ct, ]; if (nrow(r)) sprintf("%s resid_pct %.1f", ct, r$resid_pct) else sprintf("%s absent", ct) }
write_stat_sidecar_asc(stub(nm_a), "S11v2 a: extrasynaptic vs presynaptic NP-DCV load by cell type, FAFB", c(
  "Source table: data/derived/presynapse/presyn_pools_by_type.csv (dataset fafb, x_metric pre_um); check against data/derived/presynapse/presyn_pools_stats.txt",
  sprintf("core types plotted: %d; Spearman rho (log x, log y) = %+.3f, P = %s", nrow(t), rho_a$estimate, .fp(rho_a$p.value)),
  sprintf("robust MM fit (lmrob KS2014) on core types: intercept %.3f, slope %.3f", coef(f)[1], coef(f)[2]),
  sprintf("candidates (residual CI > 0, top decile, >= 2/3 neurons above): %d; of them reproducible in BANC top quartile: %d", ncand, nrep),
  sprintf("not fitted: %d neurosecretory types (%d above the line) and SIFa DNc01, DNc02", nrow(nsc), nsc_above),
  paste("residual percentile among core types (resid_pct):", paste(vapply(names(NAMED), pc, ""), collapse = "; ")),
  paste("not fitted, percentile placed against the line:", paste(vapply(c("DNc01", "DNc02"), pcx, ""), collapse = "; ")),
  "Labels: clock types (s-LNv, l-LNv, DN1a, DN1pA), EL, SIFa (one label for the DNc01/DNc02 pair), neurosecretory (group label over the diamonds)."))

# ---- b: left vs right residual -----------------------------------------------------------------------------------
lr <- t |> filter(!is.na(resid_left), !is.na(resid_right)) |>
  mutate(lab = ifelse(cell_type %in% names(CLOCK), CLOCK[cell_type], NA_character_))
rlr <- cor.test(lr$resid_left, lr$resid_right, method = "spearman", exact = FALSE)
lim <- range(c(lr$resid_left, lr$resid_right))
pb <- ggplot(lr, aes(resid_left, resid_right)) + theme_house(legend = "none") +
  geom_hline(yintercept = 0, colour = CL, linewidth = 0.25) + geom_vline(xintercept = 0, colour = CL, linewidth = 0.25) +
  geom_abline(slope = 1, intercept = 0, colour = REF, linewidth = 0.3, linetype = "dashed") +
  geom_point(aes(colour = candidate %in% TRUE), size = 0.6, alpha = 0.8, stroke = 0, shape = 16) +
  # labels pushed into the empty upper-left half, off the identity line, with leaders (aesthetic review 2026-11-09)
  ggrepel::geom_text_repel(data = filter(lr, !is.na(lab)), aes(label = lab), size = TXT, family = "Helvetica",
                           colour = INK, min.segment.length = 0, segment.size = 0.2, segment.colour = INK,
                           box.padding = 0.25, point.padding = 0.1, nudge_x = -0.45, nudge_y = 0.12,
                           direction = "y", hjust = 1, force = 2, max.overlaps = 50, seed = 2) +
  scale_colour_manual(values = c(`TRUE` = CAND, `FALSE` = CM)) + coord_equal(xlim = lim, ylim = lim) +
  scale_x_continuous(labels = house_minus) + scale_y_continuous(labels = house_minus) +
  # aesthetic review 2026-11-09 (ASB rule): n and rho go to the legend, not the panel
  labs(title = "Left and right residuals from the line (FAFB)",
       subtitle = "Types with >= 2 neurons per side; residual (log10) of each side's median from the type-level line of (a). Dashed: identity.",
       x = "residual, left (log10)", y = "residual, right (log10)") + NOGRID
nm_b <- "cell_dcv_s12v2_two_pools_resid_lr_fafb"
save_panel(pb, nm_b, sw(3), hm(ROW_IN[["r1"]]) + 1.2, fig = FIG, h_main = hm(ROW_IN[["r1"]]))
write_stat_sidecar_asc(stub(nm_b), "S11v2 b: left vs right two-pool residual, FAFB", c(
  "Source: data/derived/presynapse/presyn_pools_by_type.csv (fafb, pre_um, core, resid_left and resid_right both present)",
  sprintf("types: %d; Spearman rho = %+.3f, P = %s (presyn_pools_REPORT.md: +0.82 over 610)", nrow(lr), rlr$estimate, .fp(rlr$p.value)),
  sprintf("candidates among them (gold): %d", sum(lr$candidate %in% TRUE)),
  sprintf("labelled: %s", paste(na.omit(lr$lab), collapse = ", "))))

# ---- c: FAFB vs BANC residual ------------------------------------------------------------------------------------
cx <- cx_all |> filter(x_metric == X) |> mutate(lab = ifelse(cell_type %in% names(CLOCK), CLOCK[cell_type], NA_character_))
rcx <- cor.test(cx$resid, cx$resid_banc, method = "spearman", exact = FALSE)
pcc <- ggplot(cx, aes(resid, resid_banc)) + theme_house(legend = "none") +
  geom_hline(yintercept = 0, colour = CL, linewidth = 0.25) + geom_vline(xintercept = 0, colour = CL, linewidth = 0.25) +
  geom_point(aes(colour = candidate %in% TRUE), size = 0.6, alpha = 0.8, stroke = 0, shape = 16) +
  ggrepel::geom_text_repel(data = filter(cx, !is.na(lab)), aes(label = lab), size = TXT, family = "Helvetica",
                           colour = INK, min.segment.length = 0, segment.size = 0.2, box.padding = 0.3, force = 3,
                           seed = 2) +
  scale_colour_manual(values = c(`TRUE` = CAND, `FALSE` = CM)) +
  scale_x_continuous(labels = house_minus) + scale_y_continuous(labels = house_minus) +
  # aesthetic review 2026-11-09 (ASB rule): n and rho go to the legend, not the panel
  labs(title = "FAFB and BANC residuals from each dataset's own line",
       subtitle = "Types DCV-rich with >= 3 neurons in both datasets (BANC joined on fafb_cell_type). Gold: FAFB candidates.",
       x = "residual, FAFB (log10)", y = "residual, BANC (log10)") + NOGRID
nm_c <- "cell_dcv_s12v2_two_pools_resid_banc_fafb"
save_panel(pcc, nm_c, sw(3), hm(ROW_IN[["r1"]]) + 1.2, fig = FIG, h_main = hm(ROW_IN[["r1"]]))
write_stat_sidecar_asc(stub(nm_c), "S11v2 c: FAFB vs BANC two-pool residual, shared types", c(
  "Source: data/derived/presynapse/presyn_pools_cross_dataset.csv (x_metric pre_um)",
  sprintf("shared types: %d; Spearman rho = %+.3f, P = %s (presyn_pools_REPORT.md: +0.60 over 379)", nrow(cx), rcx$estimate, .fp(rcx$p.value)),
  sprintf("FAFB candidates among them (gold): %d; reproducible_candidate TRUE: %d", sum(cx$candidate %in% TRUE),
          sum(cx$reproducible_candidate %in% TRUE)),
  sprintf("labelled: %s", paste(na.omit(cx$lab), collapse = ", "))))

# ============================================================== r2: d (ER by band), f (s-LNv fusion) ===============
# d: per-neuron calibre-matched ER of AXONAL NP-DCVs by band, FAFB and BANC side by side; across datasets only the
# type RANKS compare (BANC 3-4x presynapse rows per um), so each band carries the FAFB-BANC Spearman of type medians.
BANDS_ER <- c(ER_az = "active zone\n\u2264 0.2 \u00b5m", ER_peri = "perisynaptic\n0.2\u20131 \u00b5m", ER_near = "both\n\u2264 1 \u00b5m")
pn_er <- utils::read.csv(gzfile("data/derived/presynapse/presyn_pools_er_per_neuron.csv.gz"), stringsAsFactors = FALSE,
                         colClasses = c(id = "character"))
ax <- pn_er |> filter(group == "core", comp == "axon")
bd_all <- ax |> select(dataset, cell_type, fafb_cell_type, all_of(names(BANDS_ER))) |>
  pivot_longer(all_of(names(BANDS_ER)), names_to = "band", values_to = "ER") |> filter(is.finite(ER)) |>
  mutate(ds = factor(DSL[dataset], levels = DSL), bandf = factor(BANDS_ER[band], levels = BANDS_ER))
med_d <- bd_all |> group_by(ds, band, bandf) |>
  summarise(n = n(), m = median(ER), q1 = quantile(ER, 0.25), q3 = quantile(ER, 0.75), n0 = sum(ER <= 0), .groups = "drop")
# FAFB-BANC type-rank agreement, the presyn_pools_enhancement.R rule (types >= 3 neurons in each dataset, BANC grouped
# by fafb_cell_type, core only)
ert <- utils::read.csv("data/derived/presynapse/presyn_pools_er_by_type.csv", stringsAsFactors = FALSE)
rk <- bind_rows(lapply(names(BANDS_ER), function(m) {
  fa <- ert |> filter(dataset == "fafb", comp == "axon", metric == m, group == "core", n >= 3)
  bn <- ax |> filter(dataset == "banc", is.finite(.data[[m]]), !is.na(fafb_cell_type), fafb_cell_type != "") |>
    group_by(cell_type = fafb_cell_type) |> summarise(n_b = n(), ER_b = median(.data[[m]]), .groups = "drop") |> filter(n_b >= 3)
  j <- inner_join(fa, bn, by = "cell_type")
  r <- cor.test(j$ER, j$ER_b, method = "spearman", exact = FALSE)
  data.frame(band = m, n_types = nrow(j), rho = unname(r$estimate), p = r$p.value)
})) |> mutate(bandf = factor(BANDS_ER[band], levels = BANDS_ER))
bd <- bd_all |> filter(ER > 0)
pd <- ggplot(bd, aes(bandf, ER, fill = ds)) + theme_house(legend = "bottom") +
  geom_hline(yintercept = 1, colour = REF, linewidth = 0.3, linetype = "dashed") +
  geom_violin(scale = "width", colour = NA, alpha = 0.6, width = 0.85, position = position_dodge(0.85)) +
  geom_point(data = med_d, aes(bandf, m, group = ds), position = position_dodge(0.85), size = 0.8, colour = INK,
             inherit.aes = FALSE) +
  # the per-band FAFB-BANC rho moved to the legend (aesthetic review 2026-11-09)
  scale_fill_manual(values = DSCOL, name = NULL) +
  scale_y_log10(labels = log_labels_house, breaks = c(0.01, 0.1, 1, 10, 100)) + logticks_paper(sides = "l") +
  coord_cartesian(ylim = c(0.01, 400)) +
  labs(title = "Axonal NP-DCV enhancement ratio by band from the own presynaptic point",
       subtitle = paste("Per neuron (core, >= 5 own presynapses in the axon): calibre-matched ER, band DCVs per um of presynaptic",
         "cable over NP-DCVs > 1 um away per um of eligible cable. Dots: medians. rho: FAFB-BANC Spearman of type medians",
         "(types >= 3 neurons in both). Absolute values differ between datasets with synapse-detection density."),
       x = NULL, y = "NP-DCV enrichment ratio") + NOGRID
nm_d <- "cell_dcv_s12v2_er_bands_combined"
save_panel(pd, nm_d, sw(5), hm(ROW_IN[["r2"]]) + 1.3, fig = FIG, h_main = hm(ROW_IN[["r2"]]))
write_stat_sidecar_asc(stub(nm_d), "S11v2 d: axonal calibre-matched enhancement ratio by band, FAFB and BANC", c(
  "Source: data/derived/presynapse/presyn_pools_er_per_neuron.csv.gz (group core, comp axon); type medians data/derived/presynapse/presyn_pools_er_by_type.csv",
  "Check against data/derived/presynapse/presyn_pools_er_stats.txt (PER NEURON, axon; FAFB vs BANC, axon).",
  sprintf("%s axons scored (core): %d; with a defined ER (finite; NA where the ratio is undefined): %d",
          DSL, vapply(c("fafb", "banc"), function(d) sum(ax$dataset == d), 0L),
          vapply(c("fafb", "banc"), function(d) sum(ax$dataset == d & is.finite(ax$ER_near)), 0L)),
  sprintf("%s %s: n = %d neurons, median %.2f [IQR %.2f-%.2f], zero (not drawn on log axis) %d",
          med_d$ds, gsub("\n", " ", med_d$bandf), med_d$n, med_d$m, med_d$q1, med_d$q3, med_d$n0),
  sprintf("FAFB-BANC Spearman of type medians, %s: rho = %+.3f, P = %s, %d shared core types",
          gsub("\n", " ", rk$bandf), rk$rho, vapply(rk$p, .fp, ""), rk$n_types)))

# f: s-LNv_b fusion sites, docked DCVs and model NP-DCVs by band, against calibre-matched cable on the same neuron
FLOOR <- 1 / 8
BANDS_F <- c(az = "\u2264 0.2", peri = "0.2\u20131", extra = "> 1")
ARMS <- c(omega = "fusion", docked = "docked", model_np_dcv = "detected DCV")
PRIMARY <- c(omega = "matched_omega", docked = "matched_docked", model_np_dcv = "matched_model_np_dcv")
COLS_F <- c(fusion = INK, docked = CM, `detected DCV` = unname(paper_col("dcv_em")))
SHAPES_F <- c(fusion = 21, docked = 24, `detected DCV` = 22)
po_f <- readr::read_csv("data/derived/presynapse/slnv_fusion_bands_pooled.csv", show_col_types = FALSE)
pn_f <- readr::read_csv("data/derived/presynapse/slnv_fusion_bands_per_neuron.csv", show_col_types = FALSE,
                        col_types = readr::cols(root_783 = "c"))
pick_f <- function(d) {
  d <- d[d$az_cut_um == 0.2 & d$null_geom == PRIMARY[d$arm], ]
  d$armf <- factor(ARMS[d$arm], levels = ARMS); d$bandf <- factor(BANDS_F[d$band], levels = BANDS_F); d
}
P <- pick_f(po_f); N <- pick_f(pn_f); P0 <- P
# ASB/coordinator 2026-11-09: omega and docked tags are CATMAID skeleton-node tags (~0.3 um from the vesicle), so the
# <= 0.2 um band cannot be resolved for them; drop those two points (NP-DCV kept). P0 keeps them for the stats.
P <- P[!(P$arm %in% c("omega", "docked") & P$band == "az"), ]
OFF <- c(-0.25, 0, 0.25); names(OFF) <- ARMS
P$xpos <- as.numeric(P$bandf) + OFF[as.character(P$armf)]
N$xpos <- as.numeric(N$bandf) + OFF[as.character(N$armf)] + runif(nrow(N), -0.05, 0.05)
P$lowE <- P$E < 2
P$y <- ifelse(P$O == 0, FLOOR, P$OE); P$lo <- pmax(P$lo, FLOOR); P$hi <- pmax(P$hi, FLOOR)
N <- N[is.finite(N$OE) & N$E > 0.5, ]; N$y <- pmax(N$OE, FLOOR)
# the untestable fusion band, explained beside its own symbol (aesthetic review 2026-11-09)
P$lab <- NA_character_   # no explanatory text on the panel (aesthetic review 2026-11-09)
pf <- ggplot(P, aes(xpos, y, colour = armf, fill = armf, shape = armf)) + theme_house(legend = "bottom") +
  geom_hline(yintercept = 1, linetype = "dashed", colour = REF, linewidth = 0.3) +
  geom_point(data = N, size = 0.5, alpha = 0.45, stroke = 0.2, show.legend = FALSE) +
  geom_errorbar(data = P[!P$lowE, ], aes(ymin = lo, ymax = hi), width = 0.12, linewidth = 0.35) +
  geom_point(data = P[!P$lowE, ], size = 1.4, stroke = 0.3) +
  geom_point(data = P[P$lowE, ], size = 1.4, fill = "white", stroke = 0.3, show.legend = FALSE) +
  geom_text(data = P[!is.na(P$lab), ], aes(label = lab), size = TXT, family = "Helvetica", hjust = 0, nudge_x = 0.12,
            vjust = 0.35, lineheight = 0.9, show.legend = FALSE) +
  guides(colour = guide_house_keys(nrow = 2), fill = guide_house_keys(nrow = 2), shape = guide_house_keys(nrow = 2)) +
  scale_x_continuous(breaks = seq_along(BANDS_F), labels = BANDS_F, limits = c(0.6, 3.4)) +
  scale_colour_manual(values = COLS_F, name = NULL) + scale_fill_manual(values = COLS_F, name = NULL) +
  scale_shape_manual(values = SHAPES_F, name = NULL) +
  # log10, not log2, so the house log ticks (base 10) sit at true positions; same breaks as before
  scale_y_log10(breaks = c(0.125, 0.25, 0.5, 1, 2, 4, 8),
                labels = c("\u2264 0.125", "0.25", "0.5", "1", "2", "4", "8"), limits = c(FLOOR, 10)) +
  logticks_paper(sides = "l") +
  labs(title = "s-LNv_b fusion sites by band, against calibre-matched cable (FAFB)",
       subtitle = paste("7 neurons; 59 fusion sites, 89 docked DCVs, 14,543 detected DCVs. Obs./exp. against positions on the same",
         "neuron in the same SWC-label x calibre-decile stratum with the arm's radial geometry; pooled sum O / sum E, 95%",
         "bootstrap over neurons; small points: neurons. Open: expectation < 2, count printed (fusion)."),
       x = "\u00b5m from presynapse", y = "observed / expected") + NOGRID
nm_f <- "cell_dcv_s12v2_slnv_fusion_bands_fafb"
save_panel(pf, nm_f, sw(3), hm(ROW_IN[["r2"]]) + 1.3, fig = FIG, h_main = hm(ROW_IN[["r2"]]))
fl <- P0 |> mutate(lowE = E < 2) |> arrange(armf, bandf)
write_stat_sidecar_asc(stub(nm_f), "S11v2 f: s-LNv_b fusion sites, docked DCVs and NP-DCVs by band vs calibre-matched cable", c(
  "Source: data/derived/presynapse/slnv_fusion_bands_pooled.csv, _per_neuron.csv (az_cut_um 0.2; null_geom matched_<arm>)",
  sprintf("%s, %s um: n points %d, O %d, E %.2f, O/E %.2f [%.2f, %.2f], P(enrich) %.3f, P(deplete) %.3f, neurons O/E > 1: %s of %s%s",
          fl$armf, fl$bandf, fl$n_points, as.integer(fl$O), fl$E, fl$OE, fl$lo, fl$hi, fl$p_enrich, fl$p_deplete,
          fl$neurons_OE_gt1, fl$neurons_defined, ifelse(fl$lowE, " (E < 2: not testable, drawn open)", "")),
  sprintf("neurons drawn (E > 0.5): %d points over %d neurons", nrow(N), length(unique(N$root_783)))))

# ============================================================== r3: g, h (partner-type load) ======================
IN_CNS <- "data/derived/cns_partner_load"
nd <- utils::read.csv(file.path(IN_CNS, "cns_partner_load_neuron_dispersion.csv"), colClasses = c(pre = "character"),
                      stringsAsFactors = FALSE)
ARMS_G <- c(b1 = "band 1", b1_single = "band 1,\n1 partner", b2 = "band 2")
s2 <- nd |> filter(arm %in% names(ARMS_G), is.finite(.data$F)) |> group_by(dataset, arm, comp) |>
  summarise(n = n(), n_sig = sum(q < 0.05), share = mean(q < 0.05), .groups = "drop") |>
  mutate(ds = factor(DSL[dataset], levels = DSL), armf = factor(ARMS_G[arm], levels = ARMS_G),
         comp = factor(comp, c("axon", "dendrite")))
pg <- ggplot(s2, aes(armf, share, fill = ds)) + theme_house(legend = "inside") +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(aes(label = sprintf("%.0f", 100 * share)), position = position_dodge(width = 0.8), vjust = -0.35,
            size = TXT, family = "Helvetica", colour = INK) +
  facet_wrap(~comp, nrow = 1) + scale_fill_manual(values = DSCOL, name = NULL) +
  scale_y_continuous(labels = function(x) 100 * x, expand = expansion(mult = c(0, 0.12))) +
  house_legend("inside", pos = c(0.02, 0.98)) +
  labs(title = "Share of neuron x compartments whose partner types differ in NP-DCV load",
       subtitle = paste("Neuron x compartments with >= 3 identified partner cell types of >= 10 T-bar sites each: one-way ANOVA",
         "of site NP-DCV counts on partner cell type within the neuron, BH q < 0.05 over neuron x compartments. Band 1:",
         "own NP-DCVs <= 0.2 um of the site; band 2: 0.2-1 um; 1 partner: band 1 at single-partner sites. Values: %."),
       x = NULL, y = "neuron \u00d7 compartments (%)") + NOGRID
nm_g <- "cell_dcv_s12v2_partner_load_bands_combined"
save_panel(pg, nm_g, sw(6), hm(ROW_IN[["r3"]]) + 1.2, fig = FIG, h_main = hm(ROW_IN[["r3"]]))
s2o <- s2 |> arrange(ds, comp, armf)
write_stat_sidecar_asc(stub(nm_g), "S11v2 g: partner-type differences in NP-DCV load, band 1 vs band 2", c(
  "Source: data/derived/cns_partner_load/cns_partner_load_neuron_dispersion.csv (finite F); check against data/derived/cns_partner_load/cns_partner_load_stats.txt section (1)",
  sprintf("%s %s %s: %d of %d neuron x compartments at BH q < 0.05 (%.1f%%)", s2o$ds, s2o$comp, gsub("\n", " ", s2o$armf),
          s2o$n_sig, s2o$n, 100 * s2o$share)))

tt <- utils::read.csv(file.path(IN_CNS, "cns_partner_load_type_targeting.csv"), stringsAsFactors = FALSE) |>
  filter(type_key == "native", arm %in% c("b1", "b2"), is.finite(rho_lr))
WHAT <- c(null_mean_rho = "flat\nnull", rho_lr = "observed", ceiling_eb_rho = "EB\nceiling", ceiling_rho = "pooled\nceiling")
long_h <- tt |> select(dataset, arm, cell_type, all_of(names(WHAT))) |>
  pivot_longer(all_of(names(WHAT)), names_to = "what", values_to = "rho") |> filter(is.finite(rho)) |>
  mutate(ds = factor(DSL[dataset], levels = DSL), armf = factor(c(b1 = "band 1, \u2264 0.2 \u00b5m", b2 = "band 2, 0.2\u20131 \u00b5m")[arm]),
         whatf = factor(WHAT[what], levels = WHAT))
ph <- ggplot(long_h, aes(whatf, rho, fill = ds, colour = ds)) + theme_house(legend = "inside") +
  geom_hline(yintercept = 0, colour = CL, linewidth = 0.3) +
  geom_boxplot(outlier.shape = NA, width = 0.7, linewidth = 0.3, alpha = 0.35, position = position_dodge(0.8)) +
  facet_wrap(~armf, nrow = 1) + scale_fill_manual(values = DSCOL, name = NULL) +
  scale_colour_manual(values = DSCOL, name = NULL) + coord_cartesian(ylim = c(-1, 1)) +
  scale_y_continuous(labels = house_minus, breaks = c(-1, -0.5, 0, 0.5, 1)) +
  house_legend("inside", pos = c(0.02, 0.02)) +
  labs(title = "Left-right agreement of cell types' partner-load profiles, against null and ceilings",
       subtitle = paste("Per DCV-rich cell type with >= 5 partner levels (compartment x partner type, >= 10 T-bar sites) reached",
         "from both sides: Spearman rho of left and right profiles (log2 load per site over the neuron's mean). Null: flat",
         "profile, same site counts; ceilings: every copy given the type's pooled profile, or that profile shrunk by empirical",
         "Bayes (EB); 200 draws each. Boxes: median, IQR, 1.5 IQR whiskers."),
       x = NULL, y = "left-right Spearman \u03c1") + NOGRID
nm_h <- "cell_dcv_s12v2_partner_load_lr_combined"
save_panel(ph, nm_h, sw(6), hm(ROW_IN[["r3"]]) + 1.3, fig = FIG, h_main = hm(ROW_IN[["r3"]]))
hs <- tt |> group_by(dataset, arm) |>
  summarise(n = n(), obs = median(rho_lr), null = median(null_mean_rho), eb = median(ceiling_eb_rho, na.rm = TRUE),
            pooled = median(ceiling_rho, na.rm = TRUE), excess = mean(rho_lr - null_mean_rho),
            pos = mean(rho_lr - null_mean_rho > 0),
            p = suppressWarnings(wilcox.test(rho_lr - null_mean_rho)$p.value), .groups = "drop") |>
  mutate(ds = DSL[dataset]) |> arrange(arm, ds)
write_stat_sidecar_asc(stub(nm_h), "S11v2 h: left-right partner-profile agreement vs null and ceilings, band 1 vs band 2", c(
  "Source: data/derived/cns_partner_load/cns_partner_load_type_targeting.csv (type_key native, finite rho_lr); check against cns_partner_load_stats.txt section (2)",
  sprintf("%s %s: %d types; median rho observed %.3f, flat null %.3f, EB ceiling %.3f, pooled ceiling %.3f; mean excess over null %+.3f, > 0 in %.1f%%, Wilcoxon signed-rank P = %s",
          hs$ds, hs$arm, hs$n, hs$obs, hs$null, hs$eb, hs$pooled, hs$excess, 100 * hs$pos, vapply(hs$p, .fp, ""))))

# ============================================================== r4: i (loading definitions), j (point convention) ==
D_LOAD <- "data/derived/synapse_load"; CACHE <- "data/cache/synapse_load"
LAB_I <- c(`pre-post pair|b1_occupancy` = "occupancy \u2264 200 nm",
           `pre-post pair|b1_mean` = "mean count \u2264 200 nm",
           `T-bar site (200 nm)|b1_occupancy` = "occupancy, T-bar sites",
           `T-bar site (200 nm)|b1_mean` = "mean count, T-bar sites",
           `pre-post pair|b1_occupancy_100` = "occupancy \u2264 100 nm",
           `pre-post pair|b1_occupancy_300` = "occupancy \u2264 300 nm",
           `pre-post pair|b1_occupancy_thin50` = "occupancy, half the DCVs",
           `pre-post pair|b1_mean_thin50` = "mean count, half the DCVs",
           `pre-post pair|b1_occupancy_ratematched` = "occupancy, rate-matched radius",
           `pre-post pair|b1_occupancy_alldet` = "occupancy, all DCVs",
           `pre-post pair|geo_and_3d_b1_mean` = "mean count, same cable stretch",
           `pre-post pair|geo_b1_mean` = "along-cable \u2264 200 nm, mean",
           `pre-post pair|load250` = "graded, \u03a3 exp(\u2212d / 250 nm)",
           `pre-post pair|b2_occupancy` = "band 2: occupancy",
           `pre-post pair|b2_mean` = "band 2: mean count")
SRC_I <- c("FAFB", "BANC pre point", "BANC post point")
PAGE_DEF <- "T-bar site (200 nm)|b1_mean"   # the definition figure 3(k) uses (coordinator, 2026-11-09): drawn in bold
# bold for the page row via vectorised element_text(), as panels_appearance_cluster_identity.R does (ggtext::element_markdown is not
# honoured by ggplot2 4.0 here); faces in break order, bottom to top = levels(def) = rev(LAB_I)
FACE_I <- ifelse(rev(names(LAB_I)) == PAGE_DEF, "bold", "plain")
fv <- utils::read.csv(file.path(D_LOAD, "synapse_load_al_fold_variants.csv")) |>
  mutate(k = paste(unit, definition, sep = "|")) |> filter(k %in% names(LAB_I)) |>
  mutate(def = factor(LAB_I[k], rev(LAB_I)),
         src = case_when(dataset == "fafb" ~ "FAFB", point == "pre" ~ "BANC pre point",
                         point == "post" ~ "BANC post point", TRUE ~ "BANC row point")) |>
  filter(src %in% SRC_I, !(src == "BANC post point" & grepl("100", definition))) |>
  mutate(src = factor(src, SRC_I))
pi_ <- ggplot(fv, aes(fold, def, colour = src, shape = src)) + theme_house(legend = "bottom") +
  geom_vline(xintercept = 1, colour = REF, linewidth = 0.3, linetype = "dashed") +
  geom_linerange(aes(xmin = lo, xmax = hi), linewidth = 0.3, position = position_dodge(width = 0.7)) +
  geom_point(size = 0.9, stroke = 0.35, fill = "white", position = position_dodge(width = 0.7)) +
  scale_x_log10(breaks = c(0.8, 1, 1.5, 2, 3), labels = log_labels_house) + logticks_paper(sides = "b") +
  scale_colour_manual(values = c(CF, CB, CB), name = NULL) + scale_shape_manual(values = c(16, 16, 21), name = NULL) +
  labs(title = "Antennal-lobe PN-to-receptor-neuron fold under each loading definition",
       subtitle = paste("Band-1 (<= 200 nm unless stated) or band-2 NP-DCV load of PN presynapses onto receptor neurons over",
         "onto PNs and LNs, pooled over PNs; 95% bootstrap CI over PNs. BANC measured from the presynaptic and the",
         "postsynaptic point; FAFB's single point is presynaptic (j). Bold: the definition figure 3(k) uses."),
       x = "PN \u2192 RN fold", y = NULL) + NOGRID +
  theme(axis.text.y = element_text(face = FACE_I))
nm_i <- "cell_dcv_s12v2_load_fold_definitions_combined"
save_panel(pi_, nm_i, sw(6), hm(ROW_IN[["r4"]]) + 1.2, fig = FIG, h_main = hm(ROW_IN[["r4"]]))
fvo <- fv |> arrange(desc(def), src)
write_stat_sidecar_asc(stub(nm_i), "S11v2 i: AL PN -> receptor-neuron fold under each loading definition", c(
  "Source: data/derived/synapse_load/synapse_load_al_fold_variants.csv (b1_occupancy: 1.925 / 1.484)",
  sprintf("bold row (definition used on figure 3k): %s = %s", PAGE_DEF, LAB_I[[PAGE_DEF]]),
  sprintf("%s | %s: fold %.3f [%.3f, %.3f], PNs %d, units %d (onto RN %d)", fvo$def, fvo$src, fvo$fold, fvo$lo, fvo$hi,
          fvo$n_pn, fvo$n_units, fvo$n_units_onto_rn)))

pts <- bind_rows(lapply(c("fafb", "banc"), function(d)
  readr::read_csv(file.path(CACHE, sprintf("synapse_load_audit_%s_pn_al_synapses.csv.gz", d)),
                  col_types = readr::cols(.default = "?"), col_select = c(dataset, point, dnn_np))))
SRC_J <- c("FAFB point", "BANC pre", "BANC row", "BANC post")
pts <- pts |> filter(is.finite(dnn_np)) |>
  mutate(src = case_when(dataset == "fafb" ~ "FAFB point", point == "pre" ~ "BANC pre",
                         point == "post" ~ "BANC post", TRUE ~ "BANC row"), src = factor(src, SRC_J))
js <- pts |> group_by(src) |> summarise(n = n(), q10 = quantile(dnn_np, 0.1), q50 = median(dnn_np),
                                        occ200 = mean(dnn_np <= 200), .groups = "drop")
pj <- ggplot(pts, aes(dnn_np, colour = src, linetype = src)) + theme_house(legend = "bottom") +
  geom_vline(xintercept = 200, colour = REF, linewidth = 0.3, linetype = "dashed") +
  stat_ecdf(linewidth = 0.45, pad = FALSE) +
  scale_x_log10(breaks = c(50, 100, 200, 500, 1000, 5000), labels = log_labels_house) +
  coord_cartesian(xlim = c(30, 1e4)) +                  # zoom, not a scale limit: the ECDF keeps every row
  logticks_paper(sides = "b") + scale_y_continuous(breaks = c(0, 0.5, 1)) +
  scale_colour_manual(values = c(CF, CB, CB, CB), name = NULL) +
  scale_linetype_manual(values = c("solid", "solid", "dotted", "dashed"), name = NULL) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(linewidth = 0.45)),
         linetype = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(legend.key.width = grid::unit(12 / S, "pt")) +
  labs(title = "Distance from AL PN presynapses to the nearest own NP-DCV, by synapse point",
       subtitle = paste("Antennal-lobe PN presynapse rows; FAFB's one synapse point against BANC's presynaptic, row (X, Y, Z) and",
         "postsynaptic points. Dashed: the 200 nm band-1 radius."),
       x = "nearest own NP-DCV (nm)", y = "cumulative share") + NOGRID
nm_j <- "cell_dcv_s12v2_load_point_convention_combined"
save_panel(pj, nm_j, sw(6), hm(ROW_IN[["r4"]]) + 1.1, fig = FIG, h_main = hm(ROW_IN[["r4"]]))
qf <- bind_rows(lapply(c("fafb", "banc"), function(d)
  utils::read.csv(file.path(D_LOAD, sprintf("synapse_load_audit_%s_dnn_quantiles.csv", d))))) |>
  filter(class == "PN", set == "np")
write_stat_sidecar_asc(stub(nm_j), "S11v2 j: AL PN presynapse -> nearest own NP-DCV, by synapse point convention", c(
  "Source: data/cache/synapse_load/synapse_load_audit_{fafb,banc}_pn_al_synapses.csv.gz (dnn_np, nm; finite rows)",
  sprintf("%s: %d presynapse rows; 10th percentile %.0f nm; median %.0f nm; share <= 200 nm %.3f", js$src, js$n, js$q10, js$q50, js$occ200),
  "Cross-check, data/derived/synapse_load/synapse_load_audit_*_dnn_quantiles.csv (class PN, set np):",
  sprintf("  %s %s: n_syn %d, q10 %.0f nm, q50 %.0f nm, band1_occupancy %.3f", qf$dataset, qf$point, qf$n_syn, qf$q10, qf$q50,
          qf$band1_occupancy)))
message("panels_presyn_loading: 9 panels written to ", OUTDIR)
