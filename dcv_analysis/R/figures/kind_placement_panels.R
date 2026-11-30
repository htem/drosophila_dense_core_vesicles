# =============================================================================
# kind_placement_panels.R -- supplement row (S12, "along the arbour"): does DCV appearance change where NP-DCVs sit, and do
# two kinds made by one neuron go to different places? ON NO PAGE: R/figures/assemble_manuscript.R does not draw it.
#
#   Rscript R/figures/kind_placement_panels.R      (from the repo root; system R; < 1 min)
#
# ROW (12 columns over PAGE_W; saved width house_w(cols / 12 * PAGE_W); printed height ROW_IN)
#   a cell_dcv_kinds_er_halves_combined (4)       calibre-matched ER (bands 1-2, axon) of the neuron's upper vs lower
#                                                 half of each appearance variable, per neuron; random half = floor
#   b cell_dcv_kinds_pair_similarity_combined (4) appearance similarity to the nearest OWN DCV vs the nearest OTHER-
#                                                 neuron DCV at the same distance (amendment A2), surround-adjusted
#   c cell_dcv_kinds_twokind_shares_combined (4)  two-kind neurons: share of kind A in axon vs dendrite, and within
#                                                 1 um of an own presynapse vs beyond
# DATA data/derived/kind_placement/ kind_placement_q1_per_neuron.csv.gz, kind_placement_q1_summary.csv, kind_placement_pairs_summary.csv,
#      kind_placement_twokind_shares.csv, kind_placement_twokind.csv (R/analysis/kind_placement.R)
# HOUSE STYLE: theme_house(), 6 pt text via pt_size(HOUSE_PT$text), colours by name, FAFB vermillion / BANC slate.
# Charts are ggplot2 + theme_house (dodged horizontal boxes and faceted line pairs are not covered by the house chart
# functions), as in R/figures/panels_presyn_loading.R. Positional framing only.
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"))
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
source("R/startup/stats_sidecar.R")
FIG <- "figure_3"; OUTDIR <- file.path("figures", FIG, "links"); D <- "data/derived/kind_placement"
S <- 0.625
sw <- function(cols) house_w(cols / 12 * PAGE_W)
hm <- function(printed_in) printed_in / S
ROW_IN <- 2.0
TXT <- pt_size(HOUSE_PT$text)
CF <- paper_col("fafb"); CB <- paper_col("banc"); DSCOL <- c(FAFB = CF, BANC = CB)
INK <- house_col("ink"); REF <- house_col("ref"); CM <- house_col("mark")
NOGRID <- theme(panel.grid = element_blank())
DSL <- c(fafb = "FAFB", banc = "BANC")
stub <- function(name) file.path(OUTDIR, name)
asc <- function(x) { for (k in list(c("\u2264", "<="), c("\u00b5", "u"), c("\u2013", "-"), c("\u2212", "-"), c("\u00d7", "x"),
                                     c("\u2265", ">="), c("|", "|"), c("\n", " ")))
                       x <- gsub(k[1], k[2], x, fixed = TRUE); x }
write_stat_sidecar_asc <- function(stub, title, lines = character(), ...) write_stat_sidecar(stub, asc(title), asc(lines), ...)
fold_lab <- function(x) paste0(format(signif(2^x, 2), trim = TRUE, drop0trailing = TRUE), "\u00d7")

# ============================================================== a: ER of upper vs lower half ======================
VA <- c(size = "size", size_radj = "size | surround", dark = "darkness", con = "contrast", ecc = "eccentricity",
        random = "random half")
q1 <- data.table::fread(file.path(D, "kind_placement_q1_per_neuron.csv.gz"), colClasses = c(id = "character"))
a <- as.data.frame(q1) |> filter(comp == "axon", var %in% names(VA), is.finite(lr_near)) |>
  mutate(ds = factor(DSL[dataset], levels = rev(DSL)), v = factor(VA[var], levels = rev(VA)))
ma <- a |> group_by(ds, v, var, dataset) |> summarise(n = n(), m = median(lr_near), q1 = quantile(lr_near, .25),
                                                      q3 = quantile(lr_near, .75), pos = mean(lr_near > 0), .groups = "drop")
LIM <- c(-2, 2)
pa <- ggplot(a, aes(v, pmin(pmax(lr_near, LIM[1]), LIM[2]), fill = ds)) + theme_house(legend = "bottom") +
  geom_hline(yintercept = 0, colour = REF, linewidth = 0.3, linetype = "dashed") +
  geom_boxplot(outlier.shape = NA, width = 0.7, linewidth = 0.25, colour = INK, alpha = 0.75,
               position = position_dodge(0.8), coef = 1.5) +
  scale_fill_manual(values = DSCOL, name = NULL, breaks = unname(DSL)) +
  scale_y_continuous(breaks = c(-2, -1, 0, 1, 2), labels = fold_lab, limits = LIM) +
  coord_flip() +
  labs(title = "Smaller, paler NP-DCVs sit nearer own release sites",
       subtitle = paste("Per neuron (axon): calibre-matched enhancement ratio (DCVs <= 1 um of an own presynapse vs",
                        "> 1 um) of the upper half of each appearance variable over that of the lower half. Random half:",
                        "the same DCVs split at random."),
       x = NULL, y = "ER, upper / lower half") + NOGRID
nm_a <- "cell_dcv_kinds_er_halves_combined"
save_panel(pa, nm_a, sw(4), hm(ROW_IN) + 1.3, fig = FIG, h_main = hm(ROW_IN))
sm <- data.table::fread(file.path(D, "kind_placement_q1_summary.csv"))
write_stat_sidecar_asc(stub(nm_a), "kind_placement a: ER of the upper vs lower half of each appearance variable (axon, bands 1-2)", c(
  "Source: data/derived/kind_placement/kind_placement_q1_per_neuron.csv.gz (comp axon, lr_near = log2(er_near_hi / er_near_lo)); check against kind_placement_stats.txt (Q1 PER NEURON)",
  "Scored set: core neurons passing presyn_pools_er_per_neuron filters (>= 5 own presynapses in the axon, >= 2 um presynaptic and >= 10 um eligible cable). Values beyond 0.25x-4x drawn at the axis limit.",
  sprintf("%s %-15s n %5d: fold median %.2f [IQR %.2f-%.2f]; log2 median %+.3f; upper half higher in %.0f%% of neurons",
          ma$ds, as.character(ma$v), ma$n, 2^ma$m, 2^ma$q1, 2^ma$q3, ma$m, 100 * ma$pos),
  "Residualised on the 6 um other-neuron local term (imaging), same statistic:",
  with(sm[comp == "axon" & stat == "lr_near" & var %in% c("size_res", "dark_res", "con_res")],
       sprintf("%s %-9s n %5d: log2 median %+.3f (fold %.2f), upper half higher in %.0f%%", toupper(dataset), var, n, median, 2^median, 100 * share_pos))))

# ============================================================== b: own vs other-neuron neighbour similarity ========
VB <- c(size_radj = "size", dark_radj = "darkness")
ps <- data.table::fread(file.path(D, "kind_placement_pairs_summary.csv"))
b <- as.data.frame(ps) |> filter(var %in% names(VB), !two_kind, bin_um != "2-4") |>
  tidyr::pivot_longer(c(r_own, r_other), names_to = "pair", values_to = "r") |>
  mutate(ds = factor(DSL[dataset], levels = DSL), v = factor(VB[var], levels = VB),
         pair = factor(ifelse(pair == "r_own", "own neighbour", "other neuron's"), levels = c("own neighbour", "other neuron's")),
         bin = c(`0-0.5` = 0.25, `0.5-1` = 0.75, `1-2` = 1.5)[bin_um])   # bin centres (um)
pb <- ggplot(b, aes(bin, r, colour = ds, linetype = pair, group = interaction(ds, pair))) + theme_house(legend = "bottom") +
  geom_hline(yintercept = 0, colour = REF, linewidth = 0.3, linetype = "dashed") +
  geom_line(linewidth = 0.4) + geom_point(size = 0.8, shape = 16) +
  facet_wrap(~v, nrow = 1) +
  scale_colour_manual(values = DSCOL, name = NULL, breaks = unname(DSL)) +
  scale_linetype_manual(values = c(`own neighbour` = "solid", `other neuron's` = "22"), guide = "none") +
  geom_text(data = b |> filter(v == VB[["dark_radj"]], bin == 1.5, ds == "BANC"),
            aes(label = ifelse(pair == "own neighbour", "own", "other")), hjust = 0, nudge_x = 0.1, vjust = 0.5,
            size = TXT, family = "Helvetica", show.legend = FALSE) +
  scale_x_continuous(breaks = c(0.25, 0.75, 1.5), labels = c("0.25", "0.75", "1.5"), limits = c(0.1, 2.1)) +
  labs(title = "Neighbouring DCVs of one neuron look alike",
       subtitle = paste("Correlation of a DCV's appearance with its nearest DCV of the same neuron (solid) or of another",
                        "neuron (dashed) at the same distance; within-neuron z, surround darkness regressed out; median",
                        "over 500 random neurons per dataset."),
       x = "neighbour distance, bin centre (\u00b5m)", y = "correlation (r)") + NOGRID +
  theme(strip.text = element_text(hjust = 0))
nm_b <- "cell_dcv_kinds_pair_similarity_combined"
save_panel(pb, nm_b, sw(4), hm(ROW_IN) + 1.3, fig = FIG, h_main = hm(ROW_IN))
write_stat_sidecar_asc(stub(nm_b), "kind_placement b: similarity to nearest own vs other-neuron DCV at matched distance (amendment A2)", c(
  "Source: data/derived/kind_placement/kind_placement_pairs_summary.csv (R/analysis/kind_placement.R from data/cache/kind_placement/kind_placement_pairs_{fafb,banc}.csv.gz, R/process/kind_placement_measure.R pairs)",
  "Arbour DCVs > 10 um from the SWC root; Pearson r per neuron and neighbour-distance bin, median over neurons; paired own - other per neuron with Wilcoxon P.",
  with(ps[bin_um != "2-4"], sprintf("%s %s %-9s %-7s um: r own %.3f (n %d) vs other %.3f (n %d); paired diff %+.3f, own > other in %.0f%%, P %s",
       toupper(dataset), ifelse(two_kind, "two-kind", "random  "), var, bin_um, r_own, n_own, r_other, n_other, d_med, 100 * share_own_gt,
       formatC(p, format = "g", digits = 2)))))

# ============================================================== c: where the two kinds go ==========================
sh <- data.table::fread(file.path(D, "kind_placement_twokind_shares.csv"), colClasses = c(id = "character"))
cc <- dplyr::bind_rows(
  as.data.frame(sh) |> transmute(dataset, ipc = cell_type == "m_NSC_DILP", x = shareA_dend, y = shareA_axon, what = "axon vs dendrite"),
  as.data.frame(sh) |> transmute(dataset, ipc = cell_type == "m_NSC_DILP", x = shareA_far, y = shareA_near,
                                 what = "\u2264 1 \u00b5m vs > 1 \u00b5m")) |>
  filter(is.finite(x), is.finite(y)) |>
  mutate(ds = factor(DSL[dataset], levels = DSL), what = factor(what, levels = c("axon vs dendrite", "\u2264 1 \u00b5m vs > 1 \u00b5m")))
mc <- cc |> group_by(ds, what) |> summarise(n = n(), d = median(y - x), big = sum(abs(y - x) > 0.2), .groups = "drop")
pc <- ggplot(cc, aes(x, y, colour = ds)) + theme_house(legend = "bottom") +
  geom_abline(slope = 1, intercept = 0, colour = REF, linewidth = 0.3, linetype = "dashed") +
  geom_point(data = function(d) filter(d, !ipc), size = 0.5, shape = 16, alpha = 0.5) +
  geom_point(data = function(d) filter(d, ipc), aes(fill = ds), size = 1.3, shape = 21, colour = INK, stroke = 0.35,
             show.legend = FALSE) +
  scale_fill_manual(values = DSCOL, guide = "none") +
  geom_text(data = function(d) filter(d, ipc, what == "\u2264 1 \u00b5m vs > 1 \u00b5m") |> slice_min(x, n = 1), aes(label = "IPC"),
            colour = INK, size = TXT, family = "Helvetica", hjust = 1, nudge_x = -0.05, show.legend = FALSE) +
  facet_wrap(~what, nrow = 1) +
  scale_colour_manual(values = DSCOL, name = NULL, breaks = unname(DSL)) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) + scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
  coord_fixed() +
  labs(title = "Two kinds in one neuron go to the same places",
       subtitle = paste("Neurons whose DCVs split into two appearance groups (planned rule): share of the larger",
                        "group in the axon (y) vs dendrite (x), and within 1 um of an own presynapse (y) vs beyond (x).",
                        "Outlined: insulin-producing cells (IPC), two-kind in both connectomes (IPCs have no axon label)."),
       x = "kind-A share: dendrite | > 1 \u00b5m", y = "axon | \u2264 1 \u00b5m") + NOGRID +
  theme(strip.text = element_text(hjust = 0))
nm_c <- "cell_dcv_kinds_twokind_shares_combined"
save_panel(pc, nm_c, sw(4), hm(ROW_IN) + 1.3, fig = FIG, h_main = hm(ROW_IN))
tk <- data.table::fread(file.path(D, "kind_placement_twokind.csv"), colClasses = c(id = "character"))
tkr <- tk[tk_res_two %in% TRUE & is.finite(tk_res_coloc)]
write_stat_sidecar_asc(stub(nm_c), "kind_placement c: where the two appearance groups of a two-kind neuron sit", c(
  "Source: data/derived/kind_placement/kind_placement_twokind_shares.csv; tests data/derived/kind_placement/kind_placement_twokind.csv (R/analysis/kind_placement.R)",
  "Two-kind rule (planned): >= 300 arbour NP-DCVs; 2-D Gaussian mixture (VVV) on residualised z size and z darkness; dBIC >= 10, minor weight >= 0.15, Ashman D >= 2; labels at posterior >= 0.9; kind A = larger.",
  sprintf("%s %s: %d neurons; median (y - x) %+.3f; |y - x| > 0.2 in %d", mc$ds, as.character(mc$what), mc$n, mc$d, mc$big),
  sprintf("%s co-location (8 nearest own labelled DCVs, same-kind share vs 500 shuffles within compartment x geodesic decile x calibre decile): %d neurons, observed median %.3f vs null %.3f, BH q < 0.05 in %d",
          toupper(unique(tkr$dataset)), vapply(unique(tkr$dataset), function(d) nrow(tkr[dataset == d]), 0L),
          vapply(unique(tkr$dataset), function(d) median(tkr[dataset == d]$tk_res_coloc), 0),
          vapply(unique(tkr$dataset), function(d) median(tkr[dataset == d]$tk_res_coloc_null), 0),
          vapply(unique(tkr$dataset), function(d) sum(tkr[dataset == d]$q_coloc_res < 0.05, na.rm = TRUE), 0L)),
  "IPC (m_NSC_DILP) rows, outlined: see kind_placement_stats.txt section 'Q2, IPCs' for counts, kind diameters and placement."))
message("kind_placement panels written to ", OUTDIR)
