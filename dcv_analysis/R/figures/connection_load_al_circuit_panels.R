#!/usr/bin/env Rscript
invisible(Sys.setlocale("LC_CTYPE", "en_US.UTF-8"))
# =============================================================================
# Figure 3j (ASB 2026-11-09): class-level look at active-zone vs other kinds of NP-DCV enrichment in the antennal-lobe circuit.
#   MAIN j (8/28; h_main = 3i's)  cell_dcv_v4_al_circuit_bands_combined
# Rows: AL class-level connections (presynaptic class + compartment -> partner class) whose fold excludes 1 in the SAME
# direction in BOTH connectomes in at least one band, grouped by where the excess sits (active zone first). Columns: NP-DCV
# distance band, FAFB | BANC. Fill: fold (log2, diverging at 1). Dot: that cell's 95% CI excludes 1.
# Input: data/derived/connection_load/connection_load_al_circuit_summary.csv (R/analysis/connection_load_class_pair.R alanalyse).
#   /usr/local/bin/Rscript R/figures/connection_load_al_circuit_panels.R
# =============================================================================
suppressPackageStartupMessages({ library(ggplot2); library(data.table); library(jsonlite) })
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
source("R/startup/theme.R")
if (!exists("theme_house")) source("R/startup/house_plots.R")
if (!exists("write_stat_sidecar")) source("R/startup/stats_sidecar.R")
FIG <- "figure_3"; PAGE_W <- 6.85; slot_w <- function(cols) house_w(cols / 28 * PAGE_W)
STUB <- function(n) file.path("figures", FIG, "links", n)
D <- "data/derived/connection_load"
# S12 (2026-11-11 aesthetic review): its own height, 1.95 in drawn; it no longer shares a row with the class fold (was that
# panel's h_in, 3.44 saved = 2.15 drawn, when both sat in figure 3's row 4)
H_MAIN <- 1.95 / 0.625
S <- fread(file.path(D, "connection_load_al_circuit_summary.csv"))
AB <- c("olfactory RNs" = "ORN", "thermo-/hygrosensory RNs" = "thermo/hygro RN", "uniglomerular PNs" = "uPN", "multiglomerular PNs" = "mPN",
        "local neurons" = "LN", "centrifugal neurons" = "CN")
BND <- c(b1 = "\u22640.2", b2 = "0.2\u20131", b3 = ">1")
L <- rbindlist(lapply(names(BND), function(r) S[, .(dataset, pre_class, comp, class, n_neurons, n_sites, band = r,
                                                     fold = get(paste0("fold_", r)), lo = get(paste0("lo_", r)), hi = get(paste0("hi_", r)))]))
L[, sig := fifelse(lo > 1, 1L, fifelse(hi < 1, -1L, 0L))]
L[is.na(sig), sig := 0L]          # descriptive pairs (< 3 neurons, no CI; connection_load_class_pair.R alanalyse) are never called
W <- dcast(L, pre_class + comp + class + band ~ dataset, value.var = c("fold", "sig"))
both <- W[!is.na(fold_fafb) & !is.na(fold_banc)]
both[, rep := fifelse(sig_fafb == sig_banc & sig_fafb != 0L, sig_fafb, 0L)]
pr <- both[, .(az = rep[band == "b1"], peri = rep[band == "b2"], extra = rep[band == "b3"],
               m1 = mean(log2(c(fold_fafb[band == "b1"], fold_banc[band == "b1"]))), m2 = mean(log2(c(fold_fafb[band == "b2"], fold_banc[band == "b2"]))),
               m3 = mean(log2(c(fold_fafb[band == "b3"], fold_banc[band == "b3"])))), by = .(pre_class, comp, class)]
pr[, group := fcase(az == 1L, "active zone", peri == 1L, "perisynaptic", extra == 1L, "extrasynaptic",
                    az == -1L | peri == -1L | extra == -1L, "deficit only", default = NA_character_)]
pr[, key := fcase(group == "active zone", m1, group == "perisynaptic", m2, group == "extrasynaptic", m3, default = pmin(m1, m2, m3))]
shown <- pr[!is.na(group)]
GL <- c("active zone", "perisynaptic", "extrasynaptic", "deficit only")
# 2026-11-11 (ASB, S12 move; al_glom_lr report section 18): FAFB's and BANC's synapse points differ by ~0.1-0.2 um, so the <= 0.2 um band
# is labelled by distance, not as "active zone" (group keys unchanged).
GLAB <- c("active zone" = "within 0.2 \u00b5m\nof the T-bar", "perisynaptic" = "perisynaptic", "extrasynaptic" = "extrasynaptic", "deficit only" = "deficit only")
shown[, group := factor(group, GL)]
setorder(shown, group, -key)
CP <- c(axon = "a.", dendrite = "d.")   # 8/28 slot (coordinator 2026-11-09): legend explains a. / d.   # compartment abbreviations keep the six band columns wide enough for horizontal labels
# no neuron floor (ASB 2026-11-11; was >= 10 neurons per pair and dataset): rows resting on < 10 neurons in either
# connectome are marked with a dagger (their n in the sidecar; a written n widened the names and crushed the band labels)
NN <- dcast(S, pre_class + comp + class ~ dataset, value.var = "n_neurons")
shown <- NN[shown, on = .(pre_class, comp, class)]
# "to", not an arrow (aesthetic review 2026-11-20): the cairo PDF's Helvetica has no U+2192 and plotmath's %->% (Symbol)
# drew as an empty box on the assembled page, which rasterises the _main.pdf
shown[, row := sprintf("%s %s to %s%s", AB[pre_class], CP[comp], AB[class], fifelse(pmin(fafb, banc) < 10L, "\u2020", ""))]
HL <- shown[pre_class == "uniglomerular PNs" & comp == "dendrite" & class == "olfactory RNs"]$row
P <- L[shown[, .(pre_class, comp, class, row, group)], on = .(pre_class, comp, class)]
P[, `:=`(row = factor(row, rev(shown$row)), ds = factor(c(fafb = "FAFB", banc = "BANC")[dataset], c("FAFB", "BANC")),
         bandl = factor(BND[band], BND), lf = log2(fold))]
CAP <- log2(1.6)
# S12 aesthetic review (ASB 2026-11-11: "i's legend sits far from its panel"): the key moves from below the x title (bottom-right,
# beside the next panel) onto the panel itself; horizontal bar.
# Placed top-left, over the row names and level with the FAFB / BANC headers (the only free corner: under "deficit only" it
# read as one phrase with the group label; per-group vjust duplicates strip text). Title "load fold" above the bar,
# one line (the legend text names the quantity).
# The 28-pt bottom margin that held it goes. On S12 this panel no longer shares a row with (h), so nothing aligns to it.
KEY_PAD <- as.numeric(Sys.getenv("F3R_J_PAD", "2")); KEY_X <- as.numeric(Sys.getenv("F3R_J_KX", "-0.08")); KEY_Y <- as.numeric(Sys.getenv("F3R_J_KY", "1.005"))
# the highlighted row in bold via plotmath
ylab_fun <- function(x) as.expression(lapply(x, function(s) if (s %in% HL) {
  bquote(bold(.(s))) } else s))
pj <- ggplot(P, aes(bandl, row)) +
  geom_tile(aes(fill = lf), colour = "white", linewidth = 0.3) +
  geom_tile(data = P[row %in% HL], fill = NA, colour = house_col("ink"), linewidth = 0.45) +
  geom_point(data = P[sig != 0L], size = 0.45, colour = house_col("ink")) +
  facet_grid(group ~ ds, scales = "free_y", space = "free_y", labeller = labeller(group = GLAB)) +
  scale_fill_paper_div(midpoint = 0, limits = c(-CAP, CAP), breaks = log2(c(0.7, 1, 1.4)), labels = c("0.7", "1", "1.4"),
                       name = "load fold",
                       guide = guide_colourbar(direction = "horizontal", barwidth = grid::unit(0.42, "in"), barheight = grid::unit(.pu(4), "pt"),
                                               ticks.colour = "white", frame.colour = NA, title.position = "top", title.hjust = 0)) +
  scale_y_discrete(labels = ylab_fun, expand = c(0, 0)) + scale_x_discrete(expand = c(0, 0)) +
  theme_house(legend = "bottom", dense = TRUE) +
  # key in the empty corner under the row-group strips (coordinator 2026-11-09: the row height must equal 3i's)
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        legend.position = "inside", legend.position.inside = c(KEY_X, KEY_Y), legend.justification.inside = c(1, 0), legend.direction = "horizontal",
        legend.title = element_text(size = pt_theme(5), lineheight = 0.9, vjust = 0, margin = margin(0, 0, 1, 0)), legend.text = element_text(size = pt_theme(5)),
        legend.background = element_blank(), plot.margin = margin(14, 2, KEY_PAD, 2),   # 14 pt top: room for the key over the row names
        # final aesthetic pass 2026-11-14: the three band labels are as wide as their 0.13-in columns, so horizontal they ran
        # together (">1" into the next facet's "<=0.2"); vertical, at the same 5 pt, inside the same panel height
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = pt_theme(5)),
        panel.spacing.y = unit(2, "pt"), panel.spacing.x = unit(4, "pt"),
        # plain strips (ASB 2026-11-12: no bold plot titles or strips)
        strip.text.y = element_text(angle = 0, hjust = 0, size = pt_theme(5), face = "plain", lineheight = 0.8, margin = margin(0, 0, 0, 2)), strip.clip = "off", strip.text.x = element_text(size = pt_theme(HOUSE_PT$title), face = "plain")) +
  labs(title = "In the antennal lobe, only PN dendrites onto olfactory receptor neurons carry their DCV excess within 0.2 \u00b5m of the T-bar",
       # S12 fix (coordinator 2026-11-12): the dagger and the a. / d. abbreviations get their legend sentence here (auto-collected)
       subtitle = paste0("Class-level AL connections with a fold excluding 1 in both connectomes in at least one band; dot = 95% CI excludes 1 in that connectome; ",
                         "a. / d., presynaptic axon / dendrite; \u2020, fewer than 10 presynaptic neurons in at least one connectome",
                         if (any(pmin(shown$fafb, shown$banc) < 10L))
                           sprintf(" (%s)", paste(shown[pmin(fafb, banc) < 10L, sprintf("%s %s: %d FAFB, %d BANC", AB[pre_class], CP[comp], fafb, banc)], collapse = "; ")) else ""),
       x = expression("DCV distance from T-bar (\u00b5m)"), y = NULL)   # an expression: save_panel's wrapper leaves it on one line (it fits)
save_panel(pj, "cell_dcv_v4_al_circuit_bands_combined", slot_w(8), H_MAIN, fig = FIG, h_main = H_MAIN, axis_one_line = TRUE)
st <- readLines(file.path(D, "connection_load_al_circuit_stats.txt"))
full <- L[, .(dataset, pre = AB[pre_class], comp, partner = AB[class], band = BND[band], fold = round(fold, 3), lo = round(lo, 3), hi = round(hi, 3), n_neurons, n_sites)]
fwrite(full, STUB("cell_dcv_v4_al_circuit_bands_combined_table.csv"))
rn <- L[pre_class == "uniglomerular PNs" & comp == "dendrite" & class == "olfactory RNs"]
write_stat_sidecar(STUB("cell_dcv_v4_al_circuit_bands_combined"), "S12 (was figure 3j): AL circuit class-level connections, NP-DCV load fold by distance band; group 'active zone' drawn as 'within 0.2 um of the T-bar' (2026-11-11)", c(
  "Cohort: every AL-circuit neuron (cell_class / cell_sub_class): olfactory RNs, thermo-/hygrosensory RNs, uniglomerular PNs, multiglomerular PNs, AL local neurons, AL centrifugal neurons -- DCV-rich or not. Partner classes: the same set.",
  "Sites: T-bar sites (medoid) of these neurons whose majority synapse neuropil label is AL and that contact >= 1 partner of an AL-circuit class (any partner id, typed or not). NP-DCVs only (cut033 core3 flags).",
  "Fold per (pre class, compartment, partner class) and band (<= 0.2, 0.2-1, > 1 um from the T-bar): paired ratio of sums over presynaptic neurons, load at sites onto the class / n x mean at the neuron's other AL-circuit sites in that compartment; polyadic sites count in every class they contact; 95% CI over 2,000 neuron resamples.",
  "Thresholds: >= 5 sites onto the class and >= 5 other sites per neuron x compartment; NO neuron floor per pair (ASB 2026-11-11; was >= 10 per pair and dataset). Pairs with < 3 neurons are descriptive (fold only, no CI, never called). Rows resting on < 10 neurons in either connectome are marked with a dagger.",
  sprintf("Dagger rows (n neurons FAFB, BANC): %s.", paste(shown[pmin(fafb, banc) < 10L, sprintf("%s %s -> %s (%d, %d)", AB[pre_class], comp, AB[class], fafb, banc)], collapse = "; ")),
  st,
  sprintf("Pairs passing in both connectomes: %d; shown (fold excludes 1 in the same direction in both connectomes in >= 1 band): %d; groups: %s.",
          nrow(pr), nrow(shown), paste(shown[, .N, by = group][, sprintf("%s %d", group, N)], collapse = ", ")),
  sprintf("Not shown (no band with a same-direction CI in both connectomes): %s.", paste(pr[is.na(group), sprintf("%s %s -> %s", AB[pre_class], comp, AB[class])], collapse = "; ")),
  sprintf("uPN dendrite -> ORN: %s.", paste(rn[, sprintf("%s %s um %.2f [%.2f-%.2f] (%d PNs)", toupper(dataset), BND[band], fold, lo, hi, n_neurons)], collapse = "; ")),
  "Abbreviations: ORN olfactory receptor neuron; RN receptor neuron; uPN / mPN uni- / multiglomerular projection neuron; LN AL local neuron; CN AL centrifugal neuron; a. / d. the presynaptic axon / dendrite. Key: NP-DCV load fold = load at synapses onto the class / at the neuron's other AL synapses.",
  sprintf("Layout (coordinator 2026-11-09): saved %.2f in high like 3i, plot-area bottom at %.3f in from the top (between 3i's 2.477 and the glom heatmap's 2.660, so the row adds no alignment pad beyond 3i's); key under the group labels.", H_MAIN, 3.44 - 0.821),
  sprintf("Full table (all pairs, bands, datasets): %s", STUB("cell_dcv_v4_al_circuit_bands_combined_table.csv"))),
  table = as.data.frame(shown[, .(group, row, m1 = round(2^m1, 3), m2 = round(2^m2, 3), m3 = round(2^m3, 3))]))
message(sprintf("j: %d pairs in both, %d shown; groups %s", nrow(pr), nrow(shown), paste(shown[, .N, by = group][, sprintf("%s %d", group, N)], collapse = ", ")))
