# =============================================================================
# Where a neuron puts its DCVs: at its own release sites, in non-synaptic
# clusters, and onto selected partners
# -----------------------------------------------------------------------------
# WHY THIS IS A SECOND PRODUCER FOR THE SAME TOPIC AS panels_within_neuron_dcv.R
#
# That file runs the geodesic pipeline itself -- L2 skeletons, flywire_partners,
# the 142M-row cell-level detection feather, igraph geodesics, per-neuron
# relocation nulls -- and owns `cell_dcv_geodesic_enrichment_fafb`,
# `cell_dcv_geodesic_signed_fafb` and `cell_dcv_enrichment_vs_scale_fafb`.
# It cannot run outside O2.
#
# This file draws the panels whose statistics are already COMPUTED and committed
# as derived tables under `data/derived/` (see DATA below). It needs nothing but those
# CSVs, ggplot2 and R/startup/theme.R, so the page can be rebuilt on a laptop.
# No stem is owned by both files -- checked against every `cell_dcv_*` asset in
# figures/*/links on 2026-09-16.
#
# ASSET STEMS (all fig = "figure_3"; `.save()` derives the directory from the
# tag prefix, so the supplement assets live beside their parent page):
#   cell_dcv_enrichment_decay_fafb            vesicles vs cable by distance band
#   cell_dcv_transit_excess_fafb              is the leftover pool in transit?
#   cell_dcv_demand_scaling_fafb              does the pool scale with presynaptic demand?
#   cell_dcv_cluster_share_by_type_fafb       share of off-synapse DCVs in packets, ranked by type
#   cell_dcv_cargo_location_exemplars_fafb    seven named types (SUPPLEMENT, ASB 2026-09-17)
#   cell_dcv_partner_contrasts_fafb           named partner pairs, one compartment
#   cell_dcv_placement_axes_fafb              calibre vs branch order vs distance
#   cell_dcv_partner_mechanism_counts_fafb    how types separate partners
#
# NOT A PANEL HERE: the page opens with a three-view strip of ONE neuron, which
# is three EXISTING assets -- cell_dcv_example_neuron_fafb,
# cell_dcv_detection_scatter_fafb, cell_dcv_example_neuron_density_fafb -- and is
# composed by the assembler, not re-saved as a fourth asset.
#
# CUT, ASB 2026-09-16: store-vs-ship (how much cargo a type keeps in clusters
# against how unevenly it loads its partners) was a null -- Spearman -0.02 over
# 315 types -- and re-drew the ranked panel's x-axis at a fifth the width. It is
# one sentence of Results. `data/derived/fig4_two_axes.csv` keeps the numbers.
#
# TITLES ARE DELIBERATELY PRESENT on every ggplot here, which is what ASB's
# "no titles on panels" instruction of 2026-09-16 actually requires under this
# repo's mechanism: save_panel() writes a TITLED draft asset for reviewing the
# panel on its own, a `_main` asset with the text STRIPPED for the page, and a
# `.labs.tsv` carrying that text so the legend can be seeded from it. The page
# takes `_main`. Removing the titles at source would produce a page that looks
# right and a legend with a "[no .labs.tsv]" stub (assemble_manuscript.R:63).
#
# GEOMETRY: w = slot_in / PANEL_SCALE and h_main = placed_h_in / PANEL_SCALE,
# the house contract. h_main is PINNED on every panel rather than derived, for
# the reason panels_within_neuron_dcv.R:574 records -- a derived stripped height
# stretches the data when the label block is long.
#
# DATA (committed derived tables, produced by the analysis lanes):
#   data/derived/presynapse/arbour_enrichment_decay.csv
#   data/derived/presynapse/fafb_783_transit_excess_by_compartment.csv  (through-traffic excess
#       and per-arm cable/presynapse counts)
#   data/derived/presynapse/packet_shares_{by_type,per_neuron}.csv (R/process/build_packet_shares.R; packets, 2026-11-08)
#   data/derived/presynapse/offsyn_cluster_shares_by_type.csv (python/presynapse/offsyn_cluster_shares.py; type truncation flags only)
#   data/derived/named_contrasts.csv
#   data/derived/presynapse/axis_rel_rate.csv
#   data/derived/presynapse/fafb_783_partner_targeting_by_celltype.csv  (python/presynapse/partner_load_contrast.py, type stage;
#       REPLACES data/derived/fig4_type_targeting.csv + fig4_partner_contrasts_by_type.csv, which had no
#       producer and carried the spatial null ASB retired, D3 2026-10-15)
# =============================================================================

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
})
# `get_colours.R` cannot be sourced whole off O2: ONE expression in it (line 6, `match.cols`)
# reaches into `hemibrainr:::hemibrain_bright_colors`, and that package is not installable here.
# Everything this producer needs -- `paper.cols` read from settings/paper_colours.csv, and the
# `paper_col()` accessor WITH its duplicate-label guard -- is in the other expressions. So
# evaluate them one at a time and let the hemibrainr one fail, rather than reimplementing the
# accessor and losing the guard (six labels in the CSV carry two different hexes; a hand-rolled
# lookup returns whichever sorts first, silently).
for (.e in parse("R/startup/get_colours.R")) try(eval(.e, globalenv()), silent = TRUE)
stopifnot(exists("paper_col"), exists("paper.cols"), length(paper.cols) > 0)
source("R/startup/theme.R")
# DCV-RICH NAMES BOLD (figure 3 review 2026-11-04): (f) and (g) mark a DCV-rich cell-type name bold black, by the rule
# 3(d) uses. That test, .cxm_dcv_rich() (median FAFB soma DCV density over the type's neurons above
# data/thresholds/peptidergic_threshold.rds), is read out of panels_cluster_exemplar_mesh.R rather than copied: one definition.
# It needs fafb.meta, so run this file after source("R/startup/load_light.R"); without it the test warns and the
# names draw plain.
for (.e in parse("R/figures/panels_cluster_exemplar_mesh.R"))
  if (is.call(.e) && identical(.e[[1]], as.name("<-")) && identical(.e[[2]], as.name(".cxm_dcv_rich"))) eval(.e, globalenv())
stopifnot(exists(".cxm_dcv_rich"))

RV <- "data/derived"   # was "review" until the 2026-11-02 prune moved review/ -> data/derived/ (aeac5733b missed this line)
FIG <- "figure_3"

# PAGE_W and PANEL_SCALE live in assemble_manuscript.R (lines 20 and 208), NOT in R/startup/.
# Sourcing that file would define every figure builder as a side effect, so read the two constant
# definitions out of it and evaluate just those: one source of truth, no second copy to drift, and
# it fails loudly if either is renamed or moved.
#
# This block exists because the first version of this producer used `PANEL_SCALE` without defining
# it and appeared to work -- a variable of that name was left in the session by the scratch
# preamble this file replaced. On a clean kernel it failed with "object 'PANEL_SCALE' not found".
# A constant inherited from the caller's session is not a dependency, it is a coincidence.
.assembler <- readLines("R/figures/assemble_manuscript.R", warn = FALSE)
.consts <- grep("(^|\\) *)(PAGE_W|PANEL_SCALE) *<- *[0-9.]+", .assembler, value = TRUE)
# THE `(^|\\) *)` ALTERNATION IS LOAD-BEARING, not defensive tidying. `PAGE_W` was anchored at the
# start of its line when this guard was written and is now `if (!exists('PAGE_W')) PAGE_W <- 6.85`,
# so a `^`-anchored pattern matched PANEL_SCALE only, found 1 of 2, and stopped this file and
# panels_efferent_cns_output.R from being sourced AT ALL (found 2026-10-04). The guard did its job --
# it failed loudly rather than saving every panel at the wrong width -- but it was reading for one
# spelling of a constant it does not own. Evaluating the guarded form is still correct: it is a no-op
# when the caller already defines PAGE_W.
if (length(.consts) != 2L) stop("panels_within_neuron_placement: expected PAGE_W and PANEL_SCALE ",
  "definitions in assemble_manuscript.R, found ", length(.consts),
  " -- the geometry contract cannot be read, so every panel would be saved at the wrong width.")
eval(parse(text = .consts))
S <- PANEL_SCALE
slot <- function(cols) cols / 12 * PAGE_W
# width to SAVE at, LESS the 8 pt panel-letter gutter every cell gives up (aesthetic pass 2026-11-02:
# without it four panels drew at 0.618-0.619 -- PANEL SHRUNK on figure 3 and S11)
sw   <- function(cols) (slot(cols) - 8 / 72) / S
hm   <- function(placed_in) placed_in / S      # stripped height to SAVE at

CA <- paper_col("axon"); CD <- paper_col("dendrite"); CT <- paper_col("linker")
CV <- paper_col("dcv");  CM <- paper_col("mid_grey")
CL <- paper_col("line_grey"); CK <- paper_col("dark_grey")

# No gridlines (house criterion 7); theme_paper() ships them on.
NOGRID <- theme(panel.grid = element_blank())
# HOUSE STYLE: every plot below opens with theme_house() so its type is on the printed ladder;
# text geoms use house_text() at HOUSE_PT sizes. `.hx_pm()` writes a rho / P pair as
# plotmath, P as "2 \u00d7 10^-88" with a true superscript (never 2e-88); a candidate for house_plots.R.
# the same as a plotmath string: '"axon" ~ rho == -0.307 * "," ~ P == 2 %*% 10^-88'
.hx_pm <- function(what, rho, p) {
  e <- floor(log10(p)); m <- round(p / 10^e); if (m == 10) { m <- 1; e <- e + 1 }
  sprintf('"%s" ~ rho == %s * "," ~ P == %s', what, sprintf("%+.3f", rho),   # plotmath draws "-" as a true minus
          if (p >= 1e-3) sprintf('"%s"', formatC(p, format = "fg", digits = 2)) else sprintf("%d %%*%% 10^textstyle(%d)", m, e)) }   # textstyle(): the exponent at full size -- a plotmath superscript prints at 70%, under the 5 pt floor

BANDS <- c("0","0-1","1-2","2-5","5-10","10-20","20-50",">50")

# ---- cell_dcv_enrichment_decay_fafb -------------------------------------------------------
dec <- read.csv(file.path(RV, "presynapse/arbour_enrichment_decay.csv"), stringsAsFactors = FALSE) |>
  filter(comp %in% c("axon","dendrite")) |>
  mutate(band = factor(band, levels = BANDS),
         comp = factor(comp, levels = c("axon","dendrite")),
         dcv = 100*obs_pooled, cable = 100*cab_pooled)
d0 <- dec |> filter(band == "0")
# THE THREE POSITIONAL BANDS, drawn as brackets ABOVE the plot area (ASB 2026-11-09: "show our thresholds for active zone,
# perisynaptic and extrasynaptic"; the bands are those of the figure 3 taxonomy, active zone <= 0.2 um, perisynaptic
# 0.2-1 um, extrasynaptic > 1 um). Brackets, not shading: shading under three narrow bins competed with the ribbons. The
# '0' bin is a presynapse-bearing SKELETON NODE, which cannot resolve 0.2 um, so its bracket is dashed and paler: an
# approximate match, explained in the sidecar, not on the panel. Two tiers because the bins are narrower than their
# labels (the upper one is one line). In data units above the 0-60 window (clip off; the top margin holds them).
DEC_BR <- data.frame(
  # final aesthetic pass 2026-11-14: the upper-tier label sat ABOVE its bracket, jammed between the panel letter and the
  # perisynaptic label; it now runs to the RIGHT of its bracket on the bracket's own line (vertically centred), and the
  # tier is raised clear of the two-line perisynaptic label below it
  x0 = c(0.62, 1.62, 2.62), x1 = c(1.38, 2.38, 8.38), y = c(75, 62, 62), approx = c(TRUE, FALSE, FALSE),
  lx = c(1.55, 2.38, 2.75), hj = c(0, 1, 0), beside = c(TRUE, FALSE, FALSE),   # 8/28 (Figure 3h, 2026-11-28): perisynaptic right-aligned to its bracket end, extrasynaptic from its bracket start, so the two do not touch   # extrasynaptic centred on its bracket at 12/28 (2026-11-12)   # extrasynaptic label right of centre on its bracket (8/28)   # 2026-11-10 (c at 9/28): perisynaptic label centred on its bracket, clear of extrasynaptic
  # first label: house rule (ASB 2026-11-11) -- "within 0.2 um of the T-bar" or "<= 0.2 um", never "active zone"
  lab = c("\u2264 0.2 \u00b5m of T-bar", "perisynaptic\n0.2\u20131 \u00b5m", "extrasynaptic\n> 1 \u00b5m"))
DEC_BR_TICK <- 1.6
DEC_BR_MARGIN_PT <- 46   # saved pt; 36 -> 46 (aesthetic review 2026-11-09: the active-zone label was clipped at the top edge)
.dec_brackets <- function() {
  col <- house_col("ink"); col_ap <- house_col("ink")   # ASB 2026-11-10: "grey text in 3c should be black" (brackets too; the AZ one stays dashed)
  seg <- function(d, ...) list(
    geom_segment(data = d, aes(x = x0, xend = x1, y = y, yend = y), inherit.aes = FALSE, linewidth = 0.3, ...),
    geom_segment(data = rbind(transform(d, xe = x0), transform(d, xe = x1)),
                 aes(x = xe, xend = xe, y = y, yend = y - DEC_BR_TICK), inherit.aes = FALSE, linewidth = 0.3, ...))
  c(seg(DEC_BR[DEC_BR$approx, ], colour = col_ap, linetype = "22"), seg(DEC_BR[!DEC_BR$approx, ], colour = col),
    list(house_text(data = DEC_BR[!DEC_BR$beside, ], aes(x = lx, y = y + 0.9, label = lab, hjust = hj), vjust = 0, lineheight = 0.85,
                    colour = col, inherit.aes = FALSE),
         house_text(data = DEC_BR[DEC_BR$beside, ], aes(x = lx, y = y - DEC_BR_TICK / 2, label = lab, hjust = hj), vjust = 0.5,
                    colour = col, inherit.aes = FALSE)))
}
# Direct labels at the RIGHT END of each vesicle line, clear of the other curve; the solid / dashed meaning is a
# one-line key inside the panel (aesthetic review 2026-10-21, 3c: "dendrite" sat on the blue line and "cable"
# named the dashed lines in grey text).
p_decay <- ggplot(dec, aes(as.integer(band))) + theme_house(legend = "inside") +
  geom_ribbon(aes(ymin = pmin(dcv, cable), ymax = dcv, fill = comp, group = comp),
              alpha = 0.16, colour = NA) +
  geom_line(aes(y = cable, colour = comp, group = comp, linetype = "cable"), linewidth = 0.35) +
  geom_line(aes(y = dcv, colour = comp, group = comp, linetype = "DCVs"), linewidth = 0.55) +
  geom_point(aes(y = dcv, colour = comp), size = 0.85) +
  house_text(data = dec |> filter(band == ">50"),
             aes(y = dcv, label = as.character(comp), colour = comp),
             hjust = -0.15, vjust = 0.5, pt = HOUSE_PT$title, show.legend = FALSE) +
  scale_colour_manual(values = c(axon = CA, dendrite = CD), guide = "none") +
  scale_fill_manual(values = c(axon = CA, dendrite = CD), guide = "none") +
  scale_linetype_manual(values = c(DCVs = "solid", cable = "22"), breaks = c("DCVs", "cable"), name = NULL,
                        guide = guide_house_keys(nrow = 1, override.aes = list(colour = CK))) +
  house_legend("inside", pos = c(0.98, 0.88)) +   # 0.98 -> 0.88: clear of the extrasynaptic bracket above
  # ranges with an en dash (house notation; aesthetic pass 2026-11-11: "0-1" etc. were hyphens)
  scale_x_continuous(breaks = seq_along(BANDS), labels = gsub("-", "\u2013", BANDS), expand = expansion(add = c(0.3, 3.1))) +   # room for the "dendrite" end label: 1.9 at 12/28 (2026-11-12), 3.1 at 8/28 (Figure 3h, 2026-11-28; 1.9 clipped it)
  .dec_brackets() +
  coord_cartesian(ylim = c(0, 60), clip = "off") +
  labs(title = "Vesicles pile at a neuron's own release sites",
       subtitle = sprintf(paste("Share of a compartment's own DCVs (solid) and of its own cable (dashed)",
         "against distance along the arbor from that neuron's nearest OWN presynapse, pooled over the FAFB v2",
         "cohort. At a presynapse-bearing node the axon holds %.0f%% of its DCVs on %.0f%% of its cable and",
         "the dendrite %.0f%% on %.1f%% -- proportionally the sharper pile-up is dendritic. Past two micrometres",
         "the compartments diverge: %.1f%% of axonal DCVs lie beyond 50 um against %.1f%% of dendritic ones.",
         "Efferent neurons (motor, neurosecretory, other efferent) are excluded: their axons leave the dataset, so their own",
         "presynapses are incomplete (this cohort, central-brain intrinsic and descending types, contains none)."),
         d0$dcv[d0$comp=="axon"], d0$cable[d0$comp=="axon"],
         d0$dcv[d0$comp=="dendrite"], d0$cable[d0$comp=="dendrite"],
         dec$dcv[dec$band==">50" & dec$comp=="axon"], dec$dcv[dec$band==">50" & dec$comp=="dendrite"]),
       x = "\u00b5m from own presynapse",   # one line at 9/28 (2026-11-10)
       # AESTHETIC REVIEW 2026-09-17: this authored TWO lines and RENDERED three, because the
       # second segment wraps again at this panel's width -- a defect under criterion 1 (one line
       # if possible, two at the most). "the compartment's" is dropped rather than the (solid)/
       # (dashed) cue: the inline axon/dendrite labels already say whose compartment it is, and
       # the cue is what makes the panel readable on its own.
       y = "DCVs or cable (%)") +   # solid/dashed is in the legend (criterion 1, 2026-10-07); NP-DCV in titles (ASB 2026-11-09)
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.margin = margin(DEC_BR_MARGIN_PT, 4, 4, 4)) + NOGRID   # top margin holds the band brackets
# `sw()` is in twelfths, so 8/28 of the page is sw(8 * 12 / 28).
save_panel(p_decay, "cell_dcv_enrichment_decay_fafb", sw(8 * 12 / 28), 5.0, fig = FIG, h_main = hm(2.11))   # 8/28 (the compartment-share bar beside it needs 4/28; ASB)

# ---- cell_dcv_transit_excess_fafb ---------------------------------------------------------
# FIVE ARMS, NOT THREE (trunk split into soma, primary neurite and linker). A pooled `trunk` arm
# hides a real difference rather than summarising one: the LINKER sits at +0.399 with 94.4% of neurons above zero, the primary neurite
# at +0.214 / 85.7%, and perisomatic cable is near-null at +0.058 / 61.6%. Pooling averaged a strong
# arm with a weak one and then explained the result by "every path from the soma passes through it"
# -- which is true of the primary neurite above all, and the primary neurite is the WEAKER of the
# two. The away-pool gathers on the cable BETWEEN compartments.
#
# THE SOURCE is `python/presynapse/transit_excess_by_compartment.py`, which writes the per-arm counts the split
# needs (4,111 of 4,174 cached SWCs).
#
# `perisomatic` IS NOT THE SWC SOMA LABEL. It is any node within 5 um geodesic of the root, and it
# OVERRIDES the compartment label, because the soma blob is not skeletonised and its cable carries a
# neurite label. The arm is named for what it measures, and the subtitle says so -- calling it
# "soma" would claim a compartment the skeleton does not contain.
TP_SRC  <- file.path("data", "derived", "presynapse", "fafb_783_transit_excess_by_compartment.csv")
# Anatomical order, soma outwards, so the rise and fall reads straight down the panel.
ARMS    <- c("perisomatic", "primary neurite", "linker", "axon", "dendrite")
ARM_COL <- c("df_ext_peri", "df_ext_pn", "df_ext_li", "df_ext_ax", "df_ext_de")
if (!file.exists(TP_SRC))
  stop("panels_within_neuron_placement: ", TP_SRC, " ABSENT -- build it with\n",
       "  uv run --with pyarrow --with numpy --with scipy ",
       "python/presynapse/transit_excess_by_compartment.py --stage compute")
tp <- read.csv(TP_SRC, stringsAsFactors = FALSE)
stopifnot(all(ARM_COL %in% names(tp)))
tr <- bind_rows(lapply(seq_along(ARMS), function(i)
         data.frame(arm = ARMS[i], v = tp[[ARM_COL[i]]]))) |>
  filter(!is.na(v)) |> mutate(arm = factor(arm, levels = rev(ARMS)))
sm <- tr |> group_by(arm) |> summarise(med = median(v), pos = 100*mean(v > 0), n = n(), .groups = "drop")
g <- function(a, f) sm[[f]][sm$arm == a]
# Colour is REDUNDANT here -- the arm is also the y category -- which is what makes a five-colour
# key safe under the project's secondary-encoding rule. `perisomatic` was added to
# settings/paper_colours.csv rather than reusing `soma`, which shares #C70E7B with
# `primary_neurite` and would have drawn two of these five arms in one colour.
ARM_COL_HEX <- setNames(c(paper_col("perisomatic"), paper_col("primary_neurite"),
                          paper_col("linker"), CA, CD), ARMS)
# COLOUR (ASB: "removed way too much color"): the arms are compartments, a
# palette category the reader identifies across the page, so each keeps its paper-wide hue even
# though the y axis also names it.
p_transit <- ggplot(tr, aes(v, arm, fill = arm, colour = arm)) + theme_house(legend = "none") +
  geom_vline(xintercept = 0, colour = house_col("ink"), linewidth = 0.3) +
  # per-neuron points under the violins (S13 aesthetic review 2026-11-04: the flat violins alone left the shapes hard
  # to read); rasterised, ~6,800 per arm would otherwise bloat the vector PDF
  ggrastr::rasterise(geom_point(position = position_jitter(width = 0, height = 0.28, seed = 1), size = 0.3, alpha = 0.22, stroke = 0, shape = 16),
                     dpi = 600) +
  geom_violin(alpha = 0.35, linewidth = 0.4, width = 0.9, trim = TRUE) +
  geom_boxplot(width = 0.10, outlier.shape = NA, linewidth = 0.25, fill = "white",
               alpha = 0.9, colour = CK) +
  scale_fill_manual(values = ARM_COL_HEX, guide = "none") +
  scale_colour_manual(values = ARM_COL_HEX, guide = "none") +
  # 0.85 -> 1.0: the perisomatic and primary-neurite violins ran off the right limit (aesthetic review 3e)
  coord_cartesian(xlim = c(-0.5, 1.0)) +
  scale_x_continuous(labels = house_minus) +
  # DESCRIPTIVE ONLY (review criterion 9): the conclusion this panel used to carry in its own
  # subtitle -- "the leftover pool is therefore not cargo in transit" -- belongs in the legend, and
  # on this panel it was doing double duty as the result AND the caption.
  labs(title = "Where the away-from-presynapse pool sits on traffic-bearing cable",
       subtitle = sprintf(paste(
         "Per neuron, whether the NP-DCVs sitting AWAY from that neuron's own presynapses lie on cable carrying traffic",
         "from the soma out to the release sites, as an excess over what the cable's own volume and its distance from",
         "the soma predict. Points are neurons, violins their distribution, boxes the interquartile range; arms are ordered",
         "from the soma outwards. `Perisomatic` is cable within 5 \u00b5m of the skeleton root, not an SWC soma label --",
         "the soma blob is not skeletonized. Median excess, with the percentage of neurons above zero: perisomatic",
         "%+.3f (%.1f%%), primary neurite %+.3f (%.1f%%), linker %+.3f (%.1f%%), axon %+.3f (%.1f%%), dendrite %+.3f",
         "(%.1f%%). Arms have different cohorts, between %s and %s neurons; missing values are dropped, not counted",
         "as negatives."),
         g("perisomatic","med"), g("perisomatic","pos"),
         g("primary neurite","med"), g("primary neurite","pos"),
         g("linker","med"), g("linker","pos"),
         g("axon","med"), g("axon","pos"),
         g("dendrite","med"), g("dendrite","pos"),
         format(min(sm$n), big.mark = ","), format(max(sm$n), big.mark = ",")),
       x = "DCV excess on traffic cable", y = NULL) + NOGRID   # NP-DCV in titles (ASB 2026-11-09); the unit is a fraction (sidecar)
# Half width (6 of 12): the panel fills its row, which also lets the x title sit on one line.
save_panel(p_transit, "cell_dcv_transit_excess_fafb", axis_one_line = TRUE, sw(6), 5.0, fig = FIG, h_main = hm(2.05))

# ---- cell_dcv_demand_scaling_fafb ---------------------------------------------------------
# REPLACES cell_dcv_route_distance_fafb (ASB 2026-10-04, who read the Results sentence that panel
# supported and said: "I can't understand the conclusion that DCVs are not mostly trafficking, is
# well supported. Neural skeletons are not exact. The effect size and correlation, ~0.052 seem
# small?"). He was right, and the review found worse than a small effect: THE PROSE ASSERTED THE
# REVERSE OF THE PANEL'S OWN DATA.
#
# What the route panel measured, and why it could not answer the question:
#   - the share of the off-presynapse pool lying ON a soma-to-presynapse route is 0.816 (median per
#     neuron) and the median geodesic distance to a route is 0.00 um. The pool IS on the routes, so
#     "it would lie along the routes ... and it does not" was false as written.
#   - the panel drew the EXCESS over a null instead, which has almost no dynamic range: the route
#     covers a median 49.8% of the skeleton and a volume-matched point is already on-route 77.4% of
#     the time, leaving 0.226 between chance and saturation. 38% of neurons came out NEGATIVE.
#   - the volume null absorbs the hypothesis it tests, because cargo in transit must be IN
#     cytoplasm. ASB's skeleton-inexactness point bites hardest here: on/off-route is binary,
#     assigned by nearest node, and the producer's own header records a 301 nm median
#     synapse-to-node distance -- registration error pushes assignments on-route in a test with
#     0.226 of headroom.
#
# POSITION CANNOT SETTLE IT AT ALL, which is why the panel changed rather than being re-nulled:
# transit and storage make the SAME positional prediction. (e) shares that limitation -- cargo
# moving soma -> trunk -> axon would pile on the shared trunk and be scarce in dendrites, which is
# exactly what (e) draws -- so (e) stays, as DESCRIPTION of where the pool sits, not as evidence.
#
# THIS PANEL ASKS ABOUT AMOUNT, which transit and storage answer differently: a neuron merely
# supplying its release sites should carry MORE cargo when it has MORE sites to supply. It carries
# less.
#
# THE HEADLINE STATISTIC IS A PARTIAL CORRELATION, NOT THE PLOTTED RATIO, and the distinction is
# load-bearing. Plotting per-um against per-um puts `cable_um` in BOTH denominators, and a shared
# denominator induces a correlation of its own. Measured here by permuting the two counts against
# paired cable, that artefact is rho = +0.323 -- POSITIVE, so it cannot manufacture the negative we
# report; it works against it. The quoted rho residualises log10(count) and log10(n_pre) on
# log10(cable) separately and correlates the residuals, so no denominator is shared.
#
# AND THE PLAIN VERSION OF THIS TEST IS NULL, which is worth knowing before anyone re-derives it:
# on ALL DCVs the partial rho is -0.023 (P = 0.28). The effect is specific to the OFF-PRESYNAPSE
# pool (-0.288), which is the pool the passage is about. A first pass quoted the all-DCV RATIO at
# -0.100 and read it as the result; it is the denominator artefact above, and it is not significant
# once the denominator is unshared.
# SPLIT INTO AXON AND DENDRITE, trunk and soma omitted. Two things follow from the split, and
# neither is cosmetic:
#
#   1. THE SOURCE. A whole-neuron table cannot be split by compartment; the per-arm counts come
#      from `python/presynapse/transit_excess_by_compartment.py`, which emits `n_ext_*`, `n_pre_*` and
#      `cable_um_*` for each arm.
#   2. THE COHORT is the transit table's 4,111 neurons.
#
# Omitting trunk and soma is the right call for THIS test and worth saying why: the question is
# whether cargo scales with the release sites it would be supplying, and the trunk and the soma
# hold almost no presynapses, so their `pre_per_um` is a ratio of a near-zero numerator that adds
# noise rather than signal. (e) is where the trunk belongs; it asks a different question.
#
# COLOUR: axon red and dendrite cyan, the same keys (a), (d) and (i) use, so the reader meets one
# compartment vocabulary across the page. Colour is redundant here -- the two decile tracks are
# also separated by position and are directly labelled.
KARMS <- c("axon", "dendrite")
KSUF  <- c(axon = "ax", dendrite = "de")
kk <- bind_rows(lapply(KARMS, function(a) {
         sfx <- KSUF[[a]]
         data.frame(comp        = a,
                    side        = tp$side,
                    cell_type   = tp$cell_type,
                    n_off       = tp[[paste0("n_ext_",    sfx)]],
                    n_pre_total = tp[[paste0("n_pre_",    sfx)]],
                    cable_um    = tp[[paste0("cable_um_", sfx)]])
       })) |>
  filter(is.finite(cable_um), cable_um > 0, is.finite(n_pre_total), n_pre_total > 0,
         is.finite(n_off), n_off > 0) |>
  mutate(off_per_um = n_off / cable_um, pre_per_um = n_pre_total / cable_um,
         comp = factor(comp, levels = KARMS))

#' Spearman rho between an off-presynapse count and the presynapse count, with cable length
#' partialled out of BOTH -- see the note above on why the plotted ratio is not the statistic.
.pcor <- function(x, min_n = 30L) {
  # `min_n` IS A PARAMETER BECAUSE A FIXED FLOOR OF 30 SILENTLY EMPTIED THE PER-CELL-TYPE ARM
  # (2026-10-04). Cell types here hold 8-20 neurons, so every one returned NA, `filter(is.finite)`
  # dropped them all, and the sidecar reported "0 of 0 cell types" -- a clean run, no warning, and
  # a reproducibility check that had silently tested nothing. The arm passes min_n = 8 and accepts
  # that each rho is weak; that weakness is the finding it reports, not a reason to hide it.
  if (nrow(x) < min_n) return(c(rho = NA_real_, p = NA_real_, n = nrow(x)))
  ry <- residuals(stats::lm(log10(x$n_off) ~ log10(x$cable_um)))
  rx <- residuals(stats::lm(log10(x$n_pre_total) ~ log10(x$cable_um)))
  ct <- suppressWarnings(stats::cor.test(rx, ry, method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value, n = nrow(x))
}
PCK    <- lapply(split(kk, kk$comp), .pcor)
PCK_LR <- lapply(split(kk, kk$comp), function(d) {
            r <- lapply(split(d, d$side), .pcor)
            r[vapply(r, function(v) is.finite(v[["rho"]]), logical(1))]
          })
# THE RATIO rho, which is what the eye reads off the panel. Quoted beside the partial, never
# instead of it.
RHO_RATIO <- vapply(split(kk, kk$comp),
                    function(d) suppressWarnings(stats::cor(d$pre_per_um, d$off_per_um,
                                                            method = "spearman")), 0)

# WITHIN-CELL-TYPE REPRODUCIBILITY, per compartment -- reported because this project's
# reproducibility tenet asks for three levels and a caveat you write yourself is a to-do, not a
# disclaimer.
CTR <- bind_rows(lapply(KARMS, function(a)
         kk |> filter(comp == a) |> group_by(cell_type) |> filter(n() >= 8) |>
           group_modify(~ as.data.frame(as.list(.pcor(.x, min_n = 8L)))) |> ungroup() |>
           filter(is.finite(rho)) |> mutate(comp = a)))
CT_SUM <- CTR |> group_by(comp) |>
  summarise(neg = sum(rho < 0), n = dplyr::n(),
            p = if (dplyr::n() > 0) stats::binom.test(sum(rho < 0), dplyr::n(), 0.5)$p.value
                else NA_real_, .groups = "drop")

# DECILE MEDIANS, drawn over the cloud, ONE TRACK PER COMPARTMENT.
# NB the deciles are assigned on a PLAIN VECTOR inside each split, not in the data mask.
# `mutate(.d = dplyr::ntile(pre_per_um, 10))` fails here with "object 'pre_per_um' not found"
# raised from vec_rank: ntile holds its argument as a promise and forces it inside row_number(),
# by which point the mask is gone. It is a masking quirk, not a missing column.
kk <- do.call(rbind, lapply(split(kk, kk$comp), function(d) {
        d$.dec <- dplyr::ntile(d$pre_per_um, 10); d }))
DEC <- kk |> group_by(comp, .dec) |>
  summarise(pre = median(pre_per_um), off = median(off_per_um), n = dplyr::n(), .groups = "drop")
KFILL <- setNames(c(CA, CD), KARMS)

# HOUSE STYLE: each compartment is named on its own decile line -- axon past the right end
# of its line, dendrite under the left end of its own -- so the bottom key is gone; the statistic
# is a stat_note() bottom-left, where the cloud leaves room.
DEC_LAB <- DEC |> filter((comp == "axon" & .dec == max(.dec)) | (comp == "dendrite" & .dec == min(.dec))) |>
  mutate(hj = ifelse(comp == "axon", -0.15, 0.2), vj = ifelse(comp == "axon", 0.5, 2.0))
p_demand <- ggplot(kk, aes(pre_per_um, off_per_um, colour = comp)) + theme_house(legend = "none") +
  geom_point(size = 0.3, alpha = 0.10) +
  geom_line(data = DEC, aes(pre, off, colour = comp), linewidth = 0.55) +
  geom_point(data = DEC, aes(pre, off, colour = comp), size = 1.0) +
  house_text(data = DEC_LAB, aes(pre, off, label = as.character(comp), colour = comp,
                                 hjust = hj, vjust = vj), pt = HOUSE_PT$title, show.legend = FALSE) +
  scale_colour_manual(values = KFILL, guide = "none") +
  scale_x_log10(labels = log_labels_plain) + scale_y_log10(labels = log_labels_plain) +
  # LOG AXES CARRY LOG TICKS (ASB, standing instruction).
  logticks_paper() +
  # rho, true minus and 10^n (aesthetic review S11a); top-left, where the log-log cloud leaves the corner empty
  # (plotmath, one line each: Helvetica has no superscript minus or digits 4-9, so "10\u207b\u2078\u2078" drew as "10")
  # black, two lines (S12 aesthetic review 2026-11-04): the third line "(cable partialled)" is legend material -- the
  # subtitle (-> legend) says the rho is a partial on log10 cable length
  stat_note(.hx_pm("axon", PCK[["axon"]][["rho"]], PCK[["axon"]][["p"]]), parse = TRUE,
            x = 0.03, y = 0.97, vjust = 1, drawn_pt = HOUSE_PT$text) +
  stat_note(.hx_pm("dendrite", PCK[["dendrite"]][["rho"]], PCK[["dendrite"]][["p"]]), parse = TRUE,
            x = 0.03, y = 0.89, vjust = 1, drawn_pt = HOUSE_PT$text) +
  # DESCRIPTIVE TITLE, not the conclusion (house criterion 9: the conclusion belongs in the
  # legend). It reads "against", not "falls with", because the panel's job is to show the
  # relation and the legend's is to say what it rules out.
  labs(title = "Extrasynaptic DCV load against presynaptic density, by compartment",
       subtitle = sprintf(paste("One point per FAFB neuron per compartment (axon %s, dendrite %s), both measured per",
         "micrometre of that compartment's own cable, so neuron size is divided out; lines join the median of each",
         "decile of presynaptic density. Trunk and soma are omitted -- they carry almost no presynapses, so their",
         "ratio is a near-zero numerator over cable. The quoted rho partials log10(cable) out of BOTH counts",
         "separately, because plotting per um against per um shares a denominator and induces a correlation of its",
         "own. Axon %+.3f, dendrite %+.3f."),
         format(sum(kk$comp == "axon"), big.mark = ","),
         format(sum(kk$comp == "dendrite"), big.mark = ","),
         PCK[["axon"]][["rho"]], PCK[["dendrite"]][["rho"]]),
       x = "presynapses per \u00b5m cable",
       y = "extrasynaptic DCV/\u00b5m") +
  NOGRID + theme(plot.margin = margin(5.5, 9, 5.5, 5.5))   # right margin: the last x tick "10" was clipped (S12 review 2026-11-04)

# ONE-LINE TITLES (design review 2026-10-07; criterion 1 allows no two-line axis title since
# 2026-09-21). "extrasynaptic DCV/um" (ASB's one term, 2026-10-30; was "off-synapse") keeps the word that matters -- on ALL DCVs this test is null.
#
# h_main 1.45 -> 1.85 ON 2026-10-07, AND IT IS A CLIPPING FIX, NOT A RESIZE. The note that used to
# sit on the `y =` line above said 18 characters fit this run; they do not. On the assembled page
# the title rendered as "off-synapse DCV/un" with the final `m` cut off at the canvas edge --
# visible only by opening the PNG, which is why the character count was believed for a day.
# A y-axis title runs along the PLOT HEIGHT, so the fix is run, not wording, and the two-line
# escape is closed by the design review above.
#
# IT COSTS THE PAGE NOTHING. This panel shares figure 3's row 2 with cell_dcv_transit_excess_fafb
# at h_main 2.05, and `row_h()` takes the TALLER of a pair -- so anything up to 2.05 is free.
save_panel(p_demand, "cell_dcv_demand_scaling_fafb", sw(4), 4.9, fig = FIG, h_main = hm(2.065),   # S12 row 1 in thirds (ASB); 2.065: x axis level with (b) and (c) in the ALIGN REPORT
           axis_one_line = TRUE)

# Packets sit at local swellings of the cable more often than matched cable (dcv_packets_summary.csv, varicosity
# rows), but mesh swellings are largely mitochondria, so that is one cautious sentence, not a panel.

# ---- packets: the figure 3(f, g) tables ---------------------------------------------------
# PACKETS: a stretch of cable (geodesic ball, 0.5-4 um path
# radius) holding >= 5 off-synapse NP-DCVs and significantly more than uniform placement on the neuron's eligible cable
# predicts (python/presynapse/dcv_packets.py). Per neuron (R/process/build_packet_shares.R):
#   share       share of its off-synapse NP-DCVs in packets (the headline)
#   share_null  the same rule on random uniform placements of the same DCVs: chance, about 0
#   share_cal   in packets when the expectation keeps the neuron's own calibre dependence: packets calibre does not explain
# Ranked and drawn as shares, not as an excess: chance is about 0 for every type, so an excess would only restate the share.
pkN <- read.csv(file.path(RV, "presynapse/packet_shares_per_neuron.csv"), colClasses = c(root_783 = "character"),
                stringsAsFactors = FALSE)
pkT <- read.csv(file.path(RV, "presynapse/packet_shares_by_type.csv"), stringsAsFactors = FALSE)

# ---- cell_dcv_cluster_share_by_type_fafb --------------------------------------------------
# RANKED BY PAIR CORRELATION g0, NOT BY PACKET SHARE. The packet share is a significance-test output: it rises with a
# neuron's DCV count (Spearman 0.69 per neuron, 0.22 for g0), so ranking types on it would rank DCV count. g0 is an effect size:
# off-synapse NP-DCV pairs within 0.5 um along the cable over the exact uniform expectation (1 = uniform placement).
# Packets stay the unit for the exemplars (3d, e) and the shares in 3(f).
# LABELS, by rule: the 3(e) exemplar (FB1A) and every named type of 3(f) that is in this ranking.
ph <- pkT |> filter(!(truncation_risk %in% c("True","TRUE",TRUE)), !is.na(g0)) |>
  arrange(desc(g0)) |>
  mutate(rank = row_number(), pp = 100*share, pc = 100*share_cal, pn = 100*share_null,
         pep = known_peptidergic %in% c("True","TRUE",TRUE))
F3F_NAMED <- c("l_NSC_CRZ", "l-LNv", "s-LNv", "SMP588", "lLN2P", "EPG", "FS4A")   # 3(f), cell_dcv_cargo_location_exemplars_fafb
nm_e <- ph |> filter(cell_type %in% c("FB1A", F3F_NAMED))
nm_face <- c(ifelse(vapply(nm_e$cell_type, .cxm_dcv_rich, logical(1)), "bold", "plain"), rep("plain", nrow(ph)))
top10 <- sum(head(ph$pep, 10))
mwu <- suppressWarnings(wilcox.test(ph$g0[ph$pep], ph$g0[!ph$pep], alternative = "two.sided")$p.value)
rho_n <- suppressWarnings(stats::cor(pkN$g0, pkN$n_off, method = "spearman", use = "complete.obs"))
rho_n_share <- suppressWarnings(stats::cor(pkN$share, pkN$n_off, method = "spearman"))
CP <- paper_col("known_peptidergic")
lab_up <- nm_e$rank < nrow(ph) / 2          # labels above the curve on the left half, below it on the right half
p_rank <- ggplot(ph, aes(rank, g0)) + theme_house() +
  # 1 = the pair count expected if the same DCVs lay uniformly along the same eligible cable
  geom_hline(yintercept = 1, colour = CK, linewidth = 0.3) +
  house_text(data = data.frame(x = 1, y = 1), aes(x, y, label = "uniform placement"),
             hjust = 0, vjust = -0.6, colour = house_col("ink")) +
  geom_point(data = ~ filter(.x, !pep), aes(colour = "no reported neuropeptide"), size = 0.35) +
  geom_point(data = ~ filter(.x, pep), aes(colour = "neuropeptide reported"), size = 1.1) +
  house_labels(data = dplyr::bind_rows(nm_e, dplyr::mutate(ph, cell_type = "")), aes(label = cell_type),
               segment.colour = CM, min.segment.length = 0, box.padding = 0.4, point.padding = 0.3,
               fontface = nm_face, colour = "black",
               # left half: right and slightly up (an upward nudge past the axis limit makes ggrepel drop the label,
               # which lost FB1A on the first build); right half: left and down. nudge_y in log10 units.
               nudge_x = c(ifelse(lab_up, 140, -90), rep(0, nrow(ph))),
               nudge_y = c(ifelse(lab_up, 0.08, -0.25), rep(0, nrow(ph))), max.overlaps = Inf) +
  scale_colour_manual(values = setNames(c(CP, CK), c("neuropeptide reported","no reported neuropeptide")), name = NULL,
                      breaks = c("neuropeptide reported","no reported neuropeptide")) +
  scale_y_log10(limits = c(0.8, 20), breaks = c(1, 2, 5, 10, 20), labels = c("1", "2", "5", "10", "20")) +
  logticks_paper(sides = "l") +
  coord_cartesian(clip = "off") +
  labs(title = "Off-synapse DCVs bunch along the cable in every cell type",
       subtitle = sprintf(paste("Every FAFB cell type with three or more DCV-rich neurons and an axon that stays inside",
         "the volume (%d types), ranked by pair correlation: off-synapse NP-DCV pairs within 0.5 \u00b5m of each other along",
         "the cable, over the count expected if the same DCVs lay uniformly on the same cable (median over neurons;",
         "median type %.1f; all %d types above 1). Unlike the share in packets, it barely rises with a neuron's DCV",
         "count (Spearman %.2f per neuron, against %.2f). Bunching that follows swellings of the cable is included.",
         "Violet, the %d types with a reported neuropeptide."),
         nrow(ph), median(ph$g0), sum(ph$g0 > 1), rho_n, rho_n_share, sum(ph$pep)),
       x = "cell types, ranked", y = "pair correlation") +
  guides(colour = guide_house_keys(nrow = 1, override.aes = list(size = 1.4))) +
  house_legend("bottom") + theme(legend.title = element_blank(), plot.margin = margin(5.5, 2, 5.5, 5.5)) + NOGRID
save_panel(p_rank, "cell_dcv_cluster_share_by_type_fafb", axis_one_line = TRUE, sw(6), 4.4, fig = FIG, h_main = hm(2.15))

# ---- cell_dcv_cargo_location_exemplars_fafb -----------------------------------------------
# CELL TYPES, NOT CONNECTIVITY TYPES (house rule, ASB 2026-09-28): s-LNv = s-LNv_a + s-LNv_b, lLN2P = lLN2P_b + lLN2P_c,
# pooled over the members' neurons. Per named type: the share of off-synapse NP-DCVs in packets (median over neurons),
# beyond calibre, and chance. Above them every cell type with a neuron in the cohort, by super class (median over its
# types of each type's median; super classes with >= 5 types). Truncation flag: TRUE if any member has it.
.ex_pat <- c(l_NSC_CRZ = "^l_NSC_CRZ$", `l-LNv` = "^l-LNv$", `s-LNv` = "^s-LNv_[a-z]$", SMP588 = "^SMP588$",
             lLN2P = "^lLN2P_[a-z]$", EPG = "^EPG$", FS4A = "^FS4A$")
.trunc_all <- read.csv(file.path(RV, "presynapse/offsyn_cluster_shares_by_type.csv"), stringsAsFactors = FALSE)
ON <- do.call(rbind, lapply(names(.ex_pat), function(k) {
  g <- pkN[grepl(.ex_pat[[k]], pkN$cell_type), ]
  if (!nrow(g)) stop("cargo exemplars: no neurons in the packet table for ", k)
  mem <- sort(unique(g$cell_type))
  if (length(mem) > 1) message(sprintf("  cargo exemplars: %s pooled from %s (%d neurons)", k, paste(mem, collapse = " + "), nrow(g)))
  data.frame(cell_type = k, n = nrow(g), obs = 100*median(g$share), cal = 100*median(g$share_cal),
             null = 100*median(g$share_null), pos = sum(g$share > g$share_null),
             trunc = any(.trunc_all$truncation_risk[.trunc_all$cell_type %in% mem] %in% c("True", "TRUE", TRUE)),
             rich = .cxm_dcv_rich(mem), stringsAsFactors = FALSE)
}))
ON$lab <- sprintf("%s (%d)%s", ON$cell_type, ON$n, ifelse(ON$trunc, "*", ""))
ON$grp <- "cell type"
SC_TYPES <- dplyr::n_distinct(pkN$cell_type[!is.na(pkN$super_class) & pkN$super_class != ""])
SC_NEURONS <- sum(!is.na(pkN$super_class) & pkN$super_class != "")
if (mean(is.na(pkN$super_class) | pkN$super_class == "") > 0.05)
  stop("cargo exemplars: more than 5% of packet-table neurons have no super class", call. = FALSE)
SC <- pkN |> dplyr::filter(!is.na(super_class), super_class != "") |>
  dplyr::group_by(super_class, cell_type) |>
  dplyr::summarise(o = median(share), cl = median(share_cal), nl = median(share_null), .groups = "drop") |>
  dplyr::group_by(super_class) |>
  dplyr::summarise(n = dplyr::n(), obs = 100 * median(o), cal = 100 * median(cl), null = 100 * median(nl), .groups = "drop") |>
  dplyr::filter(n >= 5) |> dplyr::arrange(dplyr::desc(n)) |>
  dplyr::mutate(cell_type = super_class, grp = "super class", pos = NA_integer_, trunc = FALSE, rich = FALSE,
                lab = sprintf("%s (%s types)", sub(" intrinsic$", "", gsub("_", " ", super_class)), format(n, big.mark = ",", trim = TRUE)))
ON <- dplyr::bind_rows(SC[, c("cell_type", "n", "obs", "cal", "null", "pos", "trunc", "rich", "lab", "grp")], ON)
ON$lab <- factor(ON$lab, levels = rev(ON$lab))
# y labels as plotmath so a DCV-rich type's NAME (not its count) is bold
.ex_rich <- setNames(ON$rich, as.character(ON$lab)); .ex_name <- setNames(ON$cell_type, as.character(ON$lab))
.ex_ylab <- function(b) parse(text = vapply(b, function(l) {
  q <- function(x) deparse(x)
  if (!isTRUE(.ex_rich[[l]])) return(q(l))
  sprintf("bold(%s)*%s", q(.ex_name[[l]]), q(substring(l, nchar(.ex_name[[l]]) + 1)))
}, ""))
ON$grp <- factor(ON$grp, levels = c("super class", "cell type"))
K_OBS <- "in packets"; K_CAL <- "beyond caliber"; K_NUL <- "chance (same DCVs, random placement)"
p_exem <- ggplot(ON, aes(y = lab)) + theme_house() +
  facet_grid(grp ~ ., scales = "free_y", space = "free_y") +
  geom_segment(aes(x = null, xend = obs, yend = lab), colour = CL, linewidth = 0.5) +
  geom_point(aes(x = null, colour = K_NUL), size = 1.6) +
  geom_point(aes(x = cal, colour = K_CAL), size = 1.6, shape = 21, fill = "white", stroke = 0.6) +
  geom_point(aes(x = obs, colour = K_OBS), size = 1.6) +
  scale_y_discrete(labels = .ex_ylab) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 25, 50, 75, 100)) +
  scale_colour_manual(values = setNames(c(CV, CV, CM), c(K_OBS, K_CAL, K_NUL)), breaks = c(K_OBS, K_CAL, K_NUL), name = NULL,
                      guide = guide_house_keys(nrow = 1, override.aes = list(shape = c(16, 21, 16), fill = "white"))) +
  labs(title = "Neurons of every class gather their off-synapse DCVs in packets",
       subtitle = sprintf(paste("Top: every cell type with a DCV-rich neuron in the cohort (%s types, %s neurons), by super",
         "class (median over its types; super classes with at least five types). Below: seven named cell types. Filled, the",
         "share of off-synapse NP-DCVs (more than 1 um from the neuron's own presynaptic sites) in packets; open, the share",
         "in packets when the expectation keeps the neuron's caliber dependence; grey, chance; medians over neurons, neuron",
         "counts in parentheses. l-LNv %.0f%%, EPG %.0f%%. Asterisk, axon leaves the volume."),
         format(SC_TYPES, big.mark = ","), format(SC_NEURONS, big.mark = ","),
         ON$obs[ON$cell_type == "l-LNv"], ON$obs[ON$cell_type == "EPG"]),
       x = "off-synapse DCVs in packets (%)", y = NULL) +
  house_legend("bottom") +
  theme(legend.location = "plot", strip.text = element_blank(), panel.spacing.y = unit(4, "pt"),
        plot.margin = margin(t = 5.5, r = 18, b = 5.5, l = 5.5)) + NOGRID
save_panel(p_exem, "cell_dcv_cargo_location_exemplars_fafb", axis_one_line = TRUE, sw(6), 4.6, fig = FIG, h_main = hm(2.15))

# ---- cell_dcv_partner_contrasts_fafb ------------------------------------------------------
# MANY CELL TYPES, NOT FIVE CONTRASTS (ASB, 2026-09-17: *"In i, seems like we should have more
# cell types"*). The old panel drew five hand-picked contrasts from three types (EPG, EL, Pm09),
# which is an existence proof rather than a survey. This draws one row per CELL TYPE for the
# strongest FDR-passing partner contrasts in the census, so the reader sees how widespread the
# effect is and which types carry it.
#
# NO SPATIAL NULL: partner identity is not tested against positionally permuted labels. This panel
# and S11(e) read data/derived/presynapse/fafb_783_partner_targeting_by_celltype.csv, written by the type stage of
# python/presynapse/partner_load_contrast.py on (g)'s own unit: one presynaptic neuron, one partner CELL type
# (connectivity types pooled), one compartment, >= 10 synapses, mean load per synapse.
#
# THE TEST is a Kruskal-Wallis across partner types of each connection's load against its own
# neuron's median connection, over the type's neurons; a partner is tested only if >= 2 member
# neurons reach it, so a significant type is one whose COPIES load the same partners high and the
# same partners low. BH over types. Nothing is permuted and no position enters.
#
# SELECTION, stated because a top-versus-bottom span is a maximum over many partners and so is
# optimistically selected by construction: types with >= 5 DCV-rich neurons whose targeting clears
# BH q < 0.05, ranked by the p10-p90 fold across their own partner types (not max/min). The 14 with
# the largest fold are drawn (all of them when fewer qualify); the full list is in the sidecar.
#
# THE MARKER: filled = the partner effect ALSO clears BH q < 0.05 within a single compartment
# (axon or dendrite alone, centred within neuron x compartment), so it is not the axon/dendrite
# split relabelled.
TT_FILE <- "data/derived/presynapse/fafb_783_partner_targeting_by_celltype.csv"
if (!file.exists(TT_FILE)) stop(TT_FILE, " is absent -- run python/presynapse/partner_load_contrast.py first.")
# DCV-RICH here is the producer's call: type median soma NP-DCV density above the FAFB NP cut.
# EFFERENT RULE (rule 17b): the producer drops flow == efferent presynaptic neurons before the type stage and records the
# count in its summary JSON (written by the same run); the line is carried into both sidecars below.
.pl_json <- "data/fafb/fafb_783_partner_load_summary.json"
.pl_eff <- if (file.exists(.pl_json)) jsonlite::fromJSON(.pl_json)$efferent_excluded else NULL
if (is.null(.pl_eff)) stop(.pl_json, " is absent or has no `efferent_excluded`: rerun python/presynapse/partner_load_contrast.py ",
                           "(it writes ", TT_FILE, " in the same run) before stating the efferent rule in the sidecars.")
PL_EFF_LINE <- sprintf(paste("Efferent rule (ASB 2026-11-19; python/common/presyn_flow_rule.py): excluded FAFB %d neurons, %d types (%s)",
                             "before the type stage. Efferent neurons (motor, neurosecretory, other efferent) are excluded: their",
                             "axons leave the dataset, so their own presynapses are incomplete."),
                       .pl_eff$n_neurons, .pl_eff$n_types, paste(.pl_eff$types, collapse = ", "))
.tt <- read.csv(TT_FILE, stringsAsFactors = FALSE)
# pandas writes booleans as "True"/"False", which read.csv leaves as CHARACTER -- and `"True" %in%
# TRUE` is FALSE, so an unconverted column silently counts zero (it did, on the first build).
.as_lgl <- function(x) { if (is.logical(x)) return(x)
  if (!all(x %in% c("True", "False", NA))) stop("not a pandas boolean column: ", paste(unique(x), collapse = ","))
  x == "True" }
for (.b in c("within_one_compartment", "compartment_route_available", "compartment_route"))
  .tt[[.b]] <- .as_lgl(.tt[[.b]])
.q <- subset(.tt, targeting_q_bh < 0.05 & n_neurons >= 5)
N_QUALIFY <- nrow(.q)
if (N_QUALIFY == 0) stop("cell_dcv_partner_contrasts_fafb: no type qualifies -- nothing to draw.")
N_WITHIN  <- sum(.q$within_one_compartment %in% TRUE)
# pcf is the FULL qualifying ranking that the sidecar carries -- built from the census so it
# cannot drift from the selection rule above. Column order is load-bearing: numbers.R parses
# the first five columns of each printed row.
pcf <- .q[order(-.q$fold_p10_p90),
          c("cell_type","n_neurons","n_partner_types_tested","fold_p10_p90",
            "top_partner_type","bottom_partner_type","targeting_kw_H","targeting_epsilon2",
            "targeting_q_bh","axon_q_bh","dend_q_bh","within_one_compartment","rho_xhemi")]
rownames(pcf) <- NULL
N_DRAW <- min(14L, N_QUALIFY)
.hx_grp <- function(x) vapply(strsplit(x, ",\\s*"), function(v) if (length(v) > 1) sprintf("%s +%d", v[1], length(v) - 1) else v, "")
pc <- head(pcf, N_DRAW) |>
  transmute(cell_type, n = n_neurons, n_partners = n_partner_types_tested, fold = fold_p10_p90,
            top = top_partner_type, bottom = bottom_partner_type,
            within = within_one_compartment %in% TRUE) |>
  # grouped connectivity types ("SMP292,SMP293,SMP584") are abbreviated to the first name + the count of the
  # rest; the full list is in the stats sidecar (aesthetic review S11d)
  mutate(lab = sprintf("%s: %s / %s", .hx_grp(cell_type), .hx_grp(top), .hx_grp(bottom))) |>
  arrange(fold) |>
  mutate(lab = factor(lab, levels = lab))
p_part <- ggplot(pc, aes(fold, lab)) + theme_house() +
  geom_vline(xintercept = 1, colour = "black", linewidth = 0.3) +
  geom_segment(aes(x = 1, xend = fold, yend = lab), colour = CL, linewidth = 0.4) +
  geom_point(aes(fill = within), shape = 21, colour = CK, stroke = 0.3, size = 1.9) +
  # "%.1f\u00d7", not fmt_fold(): fmt_fold(3) prints "3.000\u00d7" (library request filed)
  # no per-point fold labels (S12 aesthetic review 2026-11-04): they repeated the x axis; the folds are in the sidecar
  # HOUSE STYLE: "also clears FDR within one compartment" is a second, binary channel on a
  # lollipop -- filled dark grey vs hollow (recipe step 4), not a hue.
  # filled vs hollow is keyed on the panel (aesthetic review S11d)
  scale_fill_manual(values = c(`TRUE` = house_col("mark_dark"), `FALSE` = "white"), name = NULL,
                    breaks = c("TRUE", "FALSE"),
                    labels = c(`TRUE` = "also within one compartment", `FALSE` = "pooled only"),
                    guide = guide_house_keys(nrow = 1)) +
  house_legend("bottom") +
  scale_x_continuous(breaks = seq_len(ceiling(max(pc$fold))), expand = expansion(mult = c(0.02, 0.06))) +   # from the data: on NP-DCVs the top type reaches 7.7-fold
    # 0.24 held the fold labels
  labs(title = sprintf("In %d cell types, copies of the type load the same partners heavily and the same partners lightly", N_QUALIFY),
       subtitle = sprintf(paste("One row per presynaptic CELL TYPE (connectivity types pooled): the fold difference in DCV load across",
         "the partner types it contacts, as the p10-p90 range of each partner's median load relative to the presynaptic neuron's",
         "own median connection (not max/min, which would be the extreme order statistic). A connection is one neuron, one partner",
         "cell type, one compartment, >= 10 synapses. Drawn are the %d largest of the %d types with >= 5 DCV-rich neurons whose",
         "partner targeting clears BH q < 0.05 (Kruskal-Wallis across partner types, each partner reached by >= 2 member neurons;",
         "nothing permuted, no position); %d of the %d, and %d of those drawn, ALSO clear FDR within a single compartment (filled",
         "circles). %s spans %.1f-fold from %s to %s over %d partner types. Full ranking in the sidecar."),
         N_DRAW, N_QUALIFY, N_WITHIN, N_QUALIFY, sum(pc$within),
         pc$cell_type[nrow(pc)], pc$fold[nrow(pc)], pc$top[nrow(pc)], pc$bottom[nrow(pc)],
         pc$n_partners[nrow(pc)]),
       x = "fold difference in DCV load", y = NULL) + NOGRID
  # (the 8.5-pt axis.text.y override is retired: theme_house() sets ticks at 6 pt printed, above the floor)
# h_main IS SET BY THE PAGE, NOT BY TASTE, and it took three tries because the obvious
# arithmetic is wrong twice over. (i) shares the last two design rows with (h) while (j) spans
# both, so rows 4+5 must sum to at least (j)'s own allocation or patchwork scales (j) down and
# its text with it -- figure_3()'s .span_ok guard refuses to build in that case.
#   1. A row's ALLOCATION is rows_in(row_h()), i.e. the ink MINUS the tag margin, so asking for
#      a 1.715 in allocation needs more than 1.715 in of ink.
#   2. asp() is NOT the saved width/height ratio. Measured: this panel at 5.48 x 2.88 in
#      reports asp 2.116, not 1.903 -- a factor of 1.112, which is the tag margin panel() adds
#      to the height before taking the ratio. A closed form built on w/h undershoots by 11%.
# Solving the measured relation alloc = 0.5623 * h_saved - 0.0694 for the 1.715 in that
# (j)'s 3.110 in leaves after (h)'s 1.395 in gives h_saved >= 3.173 in; hm(2.00) is that plus
# 0.015 in. Re-saving (h) or (j) invalidates this -- the guard will say so.
# 2.00 -> 1.972 (S12 review 2026-11-04): x axis level with (e), cell_dcv_axon_dendrite_channel_fafb, without growing the row
save_panel(p_part, "cell_dcv_partner_contrasts_fafb", axis_one_line = TRUE, sw(6), 4.6, fig = FIG, h_main = hm(1.972))

# =============================================================================
# SUPPLEMENT (same figure_3 directory, beside its parent page)
# =============================================================================

# ---- cell_dcv_placement_axes_fafb ---------------------------------------------------------
RRt <- read.csv(file.path(RV, "presynapse/axis_rel_rate.csv"), stringsAsFactors = FALSE)
# NUMERIC AXES (ASB 2026-10-16: "in figure 3d, we do need numeric X axes"; chose numeric ticks on the same
# bins). O2's O12 (data/derived/presynapse/placement_axes_numeric.csv) recovered the producer and gave each bin's median
# value per compartment. It also found the bins are NOT per-neuron fifths, as this panel used to say:
# radius and distance are equal-cable quintiles of the POOLED cohort, Strahler is raw orders 1-5+, and
# normalised order is fixed 0.2 steps of (S-1)/(S_max-1). Radius is the SWC node radius; its absolute
# calibration is unverified (O12 caveat 3), so the facet says so.
nm_ax <- c(log_r = "cable radius (nm, uncalibrated)", strahler = "branch order (Strahler)",
           norm_str = "branch order, normalized", geo_um = "distance from the soma (\u00b5m)")
O12N <- read.csv(file.path(RV, "presynapse/placement_axes_numeric.csv"), stringsAsFactors = FALSE)
ends_lab <- c(log_r = "thinnest|thickest", strahler = "lowest|highest",
              norm_str = "lowest|highest", geo_um = "nearest|furthest")
rr <- RRt |> filter(pool == "n_syn", predictor %in% names(nm_ax)) |>
  mutate(pred = factor(nm_ax[predictor], levels = unname(nm_ax)),
         comp = factor(comp, levels = c("axon","dendrite")))
fmt_x <- function(pr, v) ifelse(pr == "strahler", ifelse(v >= 5, "5+", as.character(round(v))),
                         ifelse(pr == "norm_str", sub("^0\\.", ".", formatC(v, format = "f", digits = 2)),
                                as.character(round(v))))
xlab <- O12N |> filter(predictor %in% names(nm_ax)) |>
  mutate(pred = factor(nm_ax[predictor], levels = unname(nm_ax)), comp = factor(comp, levels = c("axon","dendrite")),
         lab = fmt_x(predictor, x_median),
         y = ifelse(predictor == "strahler", 0.040, ifelse(comp == "axon", 0.040, 0.026)))
xlab <- xlab[!(xlab$predictor == "strahler" & xlab$comp == "dendrite"), ]   # orders are shared: one row
xlab$comp_col <- ifelse(xlab$predictor == "strahler", "both", as.character(xlab$comp))
dlab <- rr |> filter(predictor == "strahler", quintile == 5)
sg <- function(pr, cm) { v <- rr$rel_rate[rr$predictor == pr & rr$comp == cm]; max(v)/min(v) }
p_axes <- ggplot(rr, aes(quintile, rel_rate, colour = comp, group = comp)) + theme_house(legend = "none") +
  ref_hline(1, "guide") +
  geom_line(linewidth = 0.55) + geom_point(size = 0.9) +
  house_text(data = dlab, aes(label = as.character(comp)), hjust = -0.22, pt = HOUSE_PT$title, show.legend = FALSE) +
  house_text(data = xlab, aes(x = quintile, y = y, label = lab, colour = comp_col), inherit.aes = FALSE,
             show.legend = FALSE) +
  # log ticks on the FIRST facet only, beside the one drawn y axis (S13 review 2026-11-04); a tick stack in every
  # facet of the strip read as data marks
  (function() { lt <- logticks_paper("l"); lt$data <- data.frame(pred = factor(nm_ax[["log_r"]], levels = unname(nm_ax))); lt })() +
  facet_wrap(~ pred, nrow = 1) +
  scale_colour_manual(values = c(axon = CA, dendrite = CD, both = CM), guide = "none") +
  scale_y_log10(breaks = c(0.1,0.25,0.5,1,2,4), labels = c("0.1","0.25","0.5","1","2","4"),
                expand = expansion(mult = c(0.04, 0.10))) +   # 0.30 -> 0.04 (S13 review 2026-11-04): a 0.3 in dead band sat under the bin numbers
  scale_x_continuous(breaks = NULL, expand = expansion(c(0.10, 0.45))) +
  labs(title = "DCV placement follows cable caliber, not branch order or distance from the soma",
       subtitle = sprintf(paste("Rate of DCVs AT the neuron's own presynapses in five bins of each axis (radius and distance:",
         "equal-cable quintiles of the cohort; Strahler: orders 1 to 5+; normalized order: steps of 0.2), relative to each",
         "neuron's average. Numbers under the curves are each bin's median value, axon and dendrite. Caliber dominates:",
         "%.0f-fold across caliber bins in the axon and %.0f-fold in the dendrite, against %.1f- and %.1f-fold for branch",
         "order and %.1f- and %.1f-fold for distance from the soma. Normalizing branch order per neuron changes nothing",
         "(%.1f- and %.1f-fold) because WITHIN a neuron the normalized and raw orders are a monotone transform of each",
         "other. Only the pool at the neuron's own presynapses is drawn; the leftover pool behaves the same on this axis.",
         "Trunk cable is excluded. Efferent neurons (motor, neurosecretory, other efferent) are excluded: their axons leave",
         "the dataset, so their own presynapses are incomplete."),
         sg("log_r","axon"), sg("log_r","dendrite"), sg("strahler","axon"), sg("strahler","dendrite"),
         sg("geo_um","axon"), sg("geo_um","dendrite"), sg("norm_str","axon"), sg("norm_str","dendrite")),
       x = "bin (median value)",
       # 36 characters where ~21 fit this 2.75 in run -- and the embedded newline does NOT help,
       # because `axis_one_line = TRUE` collapses it. Shortened rather than grown: the subtitle
       # already says "relative to that neuron's average" in full, so the axis loses no meaning,
       # and the alternative (36/21 x 2.75 = 4.7 in of run) would have nearly doubled a
       # four-facet strip's height to carry a label the subtitle already carries.
       y = "relative DCV rate (\u00d7 neuron mean)") +   # NP-DCV in titles (ASB 2026-11-09)
  # facet titles plain, not bold (ASB 2026-11-03, S13a)
  theme(panel.spacing.x = unit(.pu(5), "pt"), strip.text = element_text(face = "plain")) + NOGRID
save_panel(p_axes, "cell_dcv_placement_axes_fafb", axis_one_line = TRUE, sw(12), 4.6, fig = FIG, h_main = hm(1.60))   # 1.72 -> 1.60 with the smaller lower expansion (S13 review 2026-11-04)


# ---- cell_dcv_partner_mechanism_counts_fafb -----------------------------------------------
# Same table as (h), same test, rebuilt without the spatial null (ASB D3, 2026-10-15). ONE
# classification now: the old permissive/strict pair existed because the old compartment call
# had two non-equivalent versions. Here the compartment route is a Mann-Whitney of axonal vs
# dendritic connections (each against its neuron's median), BH over types, and it is only
# AVAILABLE when the type uses both compartments (>= 50 synapses each) and >= half its partner
# types are compartment-exclusive -- otherwise the split cannot be what separates partners.
tg <- .tt
cls <- c("within_compartment_only","both","compartment_only","neither")
cl_lab <- c("partner identity only,\nwithin one compartment","both routes",
            "the axon/dendrite\nsplit only","no detectable\npartner preference")   # not first person (S12 review 2026-11-04)
v <- table(factor(tg$mech_class, levels = cls))
N_AVAIL <- sum(tg$compartment_route_available %in% TRUE)
md <- data.frame(cls = factor(cl_lab, levels = rev(cl_lab)), n = as.integer(v))
p_mech <- ggplot(md, aes(n, cls)) + theme_house(legend = "none") +
  geom_col(width = 0.62, fill = CL) +
  house_text(aes(label = n), hjust = -0.25, colour = "black") +   # black: the short bars (9, 4) cannot be read off the axis
  scale_x_continuous(limits = c(0, 1.15 * max(md$n)), expand = expansion(0)) +
  labs(title = "Where a cell type separates its partners reproducibly, it is mostly by the axon/dendrite split",
       subtitle = sprintf(paste("How each of the %d testable DCV-rich presynaptic cell types separates its partners, tested on",
         "connections (one neuron, one partner cell type, one compartment, >= 10 synapses), nothing permuted and no position.",
         "Within one compartment: Kruskal-Wallis across partner types reached by >= 2 member neurons, BH q < 0.05 in the axon or",
         "the dendrite. The split: Mann-Whitney of axonal vs dendritic connections, BH q < 0.05, available only in the %d types",
         "using both compartments with >= half their partner types compartment-exclusive. %d types use the split ALONE, %d",
         "separate partners within a compartment alone, %d do both and %d show no partner preference detectable at this depth."),
         nrow(tg), N_AVAIL, v[["compartment_only"]], v[["within_compartment_only"]], v[["both"]], v[["neither"]]),
       x = "number of DCV-rich presynaptic cell types", y = NULL) + NOGRID
# This is the CONTROL for figure 3(i)/(j). The first objection to "one presynaptic type loads
# one named partner and starves another" is that it is the axon/dendrite difference relabelled,
# and this panel is the answer. Half width: it shares (k)'s row.
save_panel(p_mech, "cell_dcv_partner_mechanism_counts_fafb", axis_one_line = TRUE, sw(6), 4.4, fig = FIG, h_main = hm(1.57))

# =============================================================================
# `_stats.txt` sidecars
# -----------------------------------------------------------------------------
# No checker requires these, but this is where the repo puts the numbers a legend quotes (49 of
# them under figures/*/links), and these legends quote about forty. Writing them here means the
# legend text and the checkable numbers come from ONE run over the same tables, so they cannot
# drift apart the way a hand-maintained legend does.
# =============================================================================
# NP-DCVs ONLY (ASB 2026-11-09: every figure 3 analysis is on NP-DCVs). The three tables these sidecars describe
# (decay, transit, axes) were written by O2 run fig3_np_rebuild/run_final_20261107, whose detection table IS the NP-only
# table; they were reproduced with an explicit is_np filter.
NP_LINE <- "NP-DCVs only (is_np, cut033)"
NP_SRC <- paste("NP-DCVs: the 161,219,790 is_np detections of the FAFB 10-27 pin under the final call (flags",
                "detection_np_flag_fig3final_fafbcellcore3.parquet, log2 cut 0.33); O2 run fig3_np_rebuild/run_final_20261107;",
                "reproduced with an explicit is_np filter.")
.stats <- function(stem, header, lines, table = NULL) {
  p <- file.path("figures", FIG, "links", paste0(stem, "_stats.txt"))
  # `table` appends a full ranking beneath the prose. A panel that draws a SUBSET and says so in
  # its subtitle owes the reader the whole list here -- the contrast panel promised "full ranking
  # in the sidecar" while the sidecar still carried the five retired hand-picked contrasts.
  tab <- character()
  if (!is.null(table))
    tab <- c("", strrep("-", 60), sprintf("FULL RANKING (%d rows)", nrow(table)), "",
             utils::capture.output(print(table, row.names = FALSE, digits = 4)))
  writeLines(c(header, strrep("-", nchar(header)), "",
               paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
               paste("Producer: R/figures/panels_within_neuron_placement.R"), "", lines, tab), p)
}

.stats("cell_dcv_enrichment_decay_fafb",
  paste(NP_LINE, "-- NP-DCVs against distance from the neuron's own nearest presynapse (FAFB v2)"),
  c(NP_SRC,
    sprintf("At a presynapse-bearing node: axon %.1f%% of its NP-DCVs on %.1f%% of its cable; dendrite %.1f%% on %.2f%%.",
            d0$dcv[d0$comp=="axon"], d0$cable[d0$comp=="axon"], d0$dcv[d0$comp=="dendrite"], d0$cable[d0$comp=="dendrite"]),
    sprintf("Beyond 50 um: axon %.2f%% of its NP-DCVs, dendrite %.2f%%.",
            dec$dcv[dec$band==">50" & dec$comp=="axon"], dec$dcv[dec$band==">50" & dec$comp=="dendrite"]),
    "Ratio of vesicle share to cable share at the node is the enrichment; bands are geodesic along the arbor.",
    sprintf("Beyond 1 um GEODESIC (bands 1-2 to >50, i.e. 1 - bands 0 and 0-1): axon %.1f%% of its NP-DCVs, dendrite %.1f%%.",
            100 * (1 - sum(dec$obs_pooled[dec$comp == "axon" & dec$band %in% c("0", "0-1")])),
            100 * (1 - sum(dec$obs_pooled[dec$comp == "dendrite" & dec$band %in% c("0", "0-1")]))),
    local({ ex <- read.csv(file.path("data", "derived", "presynapse", "cell_dcv_extrasynaptic_pooled.csv"))
      w <- ex[ex$compartment == "whole cell", ]
      sprintf(paste("The Results' \"%.0f%% of DCVs were more than 1 um from any of the neuron's presynaptic sites\" is NOT this panel's",
                    "geodesic band: it is cell_dcv_extrasynaptic_frac, the EUCLIDEAN distance from each NP-DCV to the nearest own",
                    "presynaptic point, > 1 um, pooled over the whole cell: %s of %s NP-DCVs = %.1f%% in %s neurons",
                    "(data/derived/presynapse/cell_dcv_extrasynaptic_pooled.csv; same cohort as this panel before its gates)."),
              100 * w$n_extra / w$n_dcv, format(w$n_extra, big.mark = ","), format(w$n_dcv, big.mark = ","),
              100 * w$n_extra / w$n_dcv, format(w$n_neurons, big.mark = ",")) }),
    paste("Brackets above the plot: the figure 3 positional bands, within 0.2 um of the T-bar, perisynaptic 0.2-1 um, extrasynaptic",
          "> 1 um from the neuron's own nearest presynapse. The <= 0.2 um bracket is dashed because the '0' bin is",
          "NOT a 0.2 um band: it is an NP-DCV whose nearest SWC node (snap limit 3 um) carries at least one own presynapse, so",
          "it holds everything within roughly one node spacing (and the skeleton's radius) of a release site. The '0-1' bin",
          "(geodesic, node to node) therefore stands for the perisynaptic band and '1-2' to '>50' for the extrasynaptic band",
          "only approximately; the bands themselves are Euclidean distances to the presynaptic point elsewhere in figure 3."),
    paste("Efferent rule (ASB 2026-11-19; python/common/presyn_flow_rule.py): excluded FAFB 0 neurons. The cohort rule",
          "(python/presynapse/arbour_enrichment_decay.py cohort_lane1: super_class central_brain_intrinsic or descending) admits no flow",
          "efferent neuron (checked by python/checks/check_presyn_efferent.py); the producer now also filters flow explicitly."),
    "Source: data/derived/presynapse/arbour_enrichment_decay.csv (columns obs_pooled, cab_pooled)."))

.stats("cell_dcv_transit_excess_fafb",
  paste(NP_LINE, "-- is the away-from-presynapse NP-DCV pool on soma-to-presynapse transit cable? (FAFB v2)"),
  # NO PADDING IN THESE LINES, deliberately. figure_3()'s `lead` PARSES this sidecar with
  # `^dendrite median [+-][0-9.]+, ([0-9.]+)% of .*$` rather than carrying a typed literal, so a
  # cosmetic "%-16s" column alignment here makes the whole page refuse to assemble. The parse is
  # the contract between this panel and its legend; alignment is not worth breaking it for.
  c(paste(sprintf("%s median %+.4f, %.1f%% of %s neurons above zero",
                  as.character(sm$arm), sm$med, sm$pos, format(sm$n, big.mark = ",")),
          collapse = "\n"),
    "",
    "FIVE ARMS SINCE 2026-10-06 (ASB asked for the trunk split into soma, primary neurite and",
    "linker). The pooled trunk arm this replaces read +0.3336 / 93.3%, which averaged the LINKER",
    "(+0.399, 94.4% above zero) with the weaker PRIMARY NEURITE (+0.214, 85.7%). The away-pool",
    "gathers on the cable BETWEEN compartments, not on the soma -- perisomatic cable is near-null.",
    "",
    "Excess (a fraction: the NP-DCV's edge traffic share minus the volume-weighted expectation) is over a per-neuron model in cable volume and geodesic distance from the soma",
    "(8 equal-cable strata). `perisomatic` = within 5 um geodesic of the SWC root, which OVERRIDES",
    "the compartment label because the soma blob is not skeletonised.",
    "Missing values are DROPPED per arm, not counted as negatives -- the arms have different cohorts.",
    "Source: data/derived/presynapse/fafb_783_transit_excess_by_compartment.csv",
    "  (df_ext_peri, df_ext_pn, df_ext_li, df_ext_ax, df_ext_de), produced by",
    "  python/presynapse/transit_excess_by_compartment.py. It REPLACES data/derived/fig4_transit_per_neuron.csv,",
    "  which was committed with no producer and carries only a pooled trunk arm; the rebuild",
    "  reproduces that table's cohort (4,111) and columns at r = 0.97-1.00.", NP_SRC))

# This sidecar puts the panel's numbers where a checker and numbers.R can read them, not only in
# the drawn subtitle. Everything below is computed.
.stats("cell_dcv_demand_scaling_fafb",
  "Does the off-presynapse pool scale with the demand it would be serving? (FAFB v2, by compartment)",
  c("SPLIT INTO AXON AND DENDRITE 2026-10-06 (ASB); trunk and soma omitted, because they carry",
    "almost no presynapses and their per-um ratio is a near-zero numerator over cable.",
    "The cohort also grew from 2,251 to the transit table's neurons, so these numbers do not",
    "match the pre-split panel's and are not meant to.",
    "",
    "THE STATISTIC: Spearman rho between the off-presynapse DCV count and the presynapse count,",
    "with log10(cable length) partialled out of BOTH by residualising each on it separately.",
    paste(sprintf("  %-9s rho %+.3f  P = %.2g  (n = %s neurons)", names(PCK),
                  vapply(PCK, `[[`, 0, "rho"), vapply(PCK, `[[`, 0, "p"),
                  format(as.integer(vapply(PCK, `[[`, 0, "n")), big.mark = ",")),
          collapse = "\n"),
    "",
    "BETWEEN HEMISPHERES, within each compartment:",
    paste(unlist(lapply(names(PCK_LR), function(a)
            sprintf("  %-9s %-6s rho %+.3f  (n = %s)", a, names(PCK_LR[[a]]),
                    vapply(PCK_LR[[a]], `[[`, 0, "rho"),
                    format(as.integer(vapply(PCK_LR[[a]], `[[`, 0, "n")), big.mark = ",")))),
          collapse = "\n"),
    "",
    "TRANSIT PREDICTS A POSITIVE SIGN -- more release sites to supply, more cargo in the supply",
    "line.",
    "",
    paste(sprintf("The plotted RATIO rho (per um against per um) is %+.3f for %s.",
                  RHO_RATIO, names(RHO_RATIO)), collapse = "\n"),
    "It is NOT the headline, because cable length sits in both denominators. Permuting the two",
    "counts against paired cable gives rho = +0.323 from the shared denominator ALONE -- positive,",
    "so the artefact works against a negative result rather than producing it.",
    "",
    "WITHIN-CELL-TYPE REPRODUCIBILITY (cell types with >= 8 scored neurons in that compartment):",
    paste(sprintf("  %-9s %d of %d give rho < 0 (sign test P = %.2g)",
                  CT_SUM$comp, CT_SUM$neg, CT_SUM$n, CT_SUM$p), collapse = "\n"),
    "  Likely power -- about 8 neurons per type, and presynaptic density barely varies within a",
    "  type -- but the honest statement is that this is a BETWEEN-type effect and is undetectable",
    "  within a type.",
    "",
    "Source: data/derived/presynapse/fafb_783_transit_excess_by_compartment.csv (n_ext_ax/de, n_pre_ax/de,",
    "  cable_um_ax/de), produced by python/presynapse/transit_excess_by_compartment.py."))

.stats("cell_dcv_cluster_share_by_type_fafb",
  "Pair correlation of off-synapse NP-DCVs along the cable, ranked by cell type (FAFB)",
  c(sprintf("%d cell types: 3 or more DCV-rich neurons AND no truncation risk AND a g0.", nrow(ph)),
    "g0: off-synapse NP-DCV pairs at path distance 0-0.5 um along the cable over the exact expectation for uniform placement per um of eligible cable (> 1 um from own presynapses), per compartment (python/presynapse/dcv_packets.py part (b)); per neuron the DCV-weighted geometric mean over compartments with >= 10 off-synapse NP-DCVs and g0 > 0; per type the median over neurons (R/process/build_packet_shares.R).",
    "WHY NOT THE PACKET SHARE: it is a significance-test output and rises with DCV count.",
    sprintf("Spearman with off-synapse DCV count, per neuron: g0 %.2f, packet share %.2f (n = %d).", rho_n, rho_n_share, sum(!is.na(pkN$g0))),
    sprintf("Median type g0 %.2f (IQR %.2f-%.2f); types with g0 > 1: %d of %d. Top: %s %.1f. Bottom: %s %.1f.",
            median(ph$g0), quantile(ph$g0, .25), quantile(ph$g0, .75), sum(ph$g0 > 1), nrow(ph),
            ph$cell_type[1], ph$g0[1], ph$cell_type[nrow(ph)], ph$g0[nrow(ph)]),
    sprintf("Labelled (rule: the 3e exemplar and every 3f named type in the ranking): %s.",
            paste(sprintf("%s rank %d (g0 %.1f, packet share %.0f%%)", nm_e$cell_type, nm_e$rank, nm_e$g0, nm_e$pp), collapse = "; ")),
    sprintf("Literature-neuropeptide types: n = %d, %d of the top 10; median g0 %.2f vs %.2f (rest), two-sided Mann-Whitney P = %.3f. Not a claim: the set is literature-conditioned.",
            sum(ph$pep), top10, median(ph$g0[ph$pep]), median(ph$g0[!ph$pep]), mwu),
    sprintf("Packet shares of the same types, for reference: median type %.1f%% (uniform), %.1f%% (calibre expectation).", median(ph$pp), median(ph$pc)),
    "Caveat: the expectation is uniform per um, so bunching that follows swellings of the cable is part of g0.",
    "Source: data/derived/presynapse/packet_shares_by_type.csv + _per_neuron.csv (R/process/build_packet_shares.R, from data/derived/presynapse/dcv_packets_per_compartment.csv.gz)."))

.stats("cell_dcv_cargo_location_exemplars_fafb",
  "Share of off-synapse NP-DCVs in packets, by super class and for seven named cell types (FAFB)",
  c(sprintf("Super-class rows: %s cell types, %s neurons; super classes with >= 5 types.", format(SC_TYPES, big.mark = ","),
            format(SC_NEURONS, big.mark = ",")),
    apply(ON, 1, function(r) sprintf("%-28s n = %-5s in packets %5.1f%%  beyond calibre %5.1f%%  chance %4.2f%%%s",
      r[["lab"]], trimws(r[["n"]]), as.numeric(r[["obs"]]), as.numeric(r[["cal"]]), as.numeric(r[["null"]]),
      if (is.na(r[["pos"]])) "" else sprintf("  neurons above chance %s of %s", trimws(r[["pos"]]), trimws(r[["n"]])))),
    "l_NSC_CRZ is asterisked: its axon leaves the volume, so its share is a lower bound.",
    "Source: data/derived/presynapse/packet_shares_per_neuron.csv (R/process/build_packet_shares.R)."))

.stats("cell_dcv_partner_contrasts_fafb",
  "Partner contrasts by presynaptic cell type (FAFB v2)",
  c(sprintf("%d cell types qualify: >= 5 DCV-rich neurons and partner targeting clearing BH q < 0.05.", N_QUALIFY),
    sprintf("%d of them ALSO clear FDR within a single compartment (axon or dendrite alone), so the effect", N_WITHIN),
    sprintf("is not the axon/dendrite split relabelled. The panel draws the %d with the largest fold; the", N_DRAW),
    "FULL ranking of all qualifying types is the table below.",
    "",
    sprintf("Testable types: %d (>= 2 member neurons, >= 3 partner types each reached by >= 2 of them).", nrow(.tt)),
    sprintf("Clearing BH q < 0.05 at any size: %d.", sum(.tt$targeting_q_bh < 0.05, na.rm = TRUE)),
    "",
    "TEST (rebuilt 2026-10-15, ASB decision D3 -- the spatial-null version is retired): per connection",
    "(one presynaptic neuron, one partner CELL type, one compartment, >= 10 synapses), log2 of its mean",
    "DCV load per synapse over the neuron's own median connection; Kruskal-Wallis across the type's",
    "partner types, each partner reached by >= 2 member neurons, so a pass means different copies of",
    "the type load the same partners high and low. BH over types. Nothing permuted, no position.",
    "Connectivity types (`_` + one lower-case letter) are pooled into cell types on both sides.",
    "",
    "The fold is the p10-p90 range of each partner's median centred load, NOT max/min: a",
    "top-versus-bottom span is an extreme order statistic and would be selected upward by the number",
    "of partners tested. It is still a SELECTED quantity; the test is the per-type statistic.",
    "",
    sprintf("Largest fold: %s at %.2f-fold (%s vs %s) over %d partner types.",
            pcf$cell_type[1], pcf$fold_p10_p90[1], pcf$top_partner_type[1],
            pcf$bottom_partner_type[1], pcf$n_partner_types_tested[1]),
    sprintf("Median fold across the %d qualifying types: %.2f-fold.", N_QUALIFY, stats::median(pcf$fold_p10_p90)),
    sprintf("Largest population: %s at %d DCV-rich neurons, %.2f-fold.",
            pcf$cell_type[which.max(pcf$n_neurons)], max(pcf$n_neurons),
            pcf$fold_p10_p90[which.max(pcf$n_neurons)]),
    "DCV-rich presynaptic type: type median soma NP-DCV density above the FAFB NP cut (data/thresholds/peptidergic_threshold.json).",
    PL_EFF_LINE,
    paste("Source:", TT_FILE, "(python/presynapse/partner_load_contrast.py, type stage).")),
  table = pcf)

.stats("cell_dcv_placement_axes_fafb",
  paste(NP_LINE, "-- which axis predicts where a neuron puts its NP-DCVs (FAFB v2)"),
  c(sprintf("%-26s axon %5.1f-fold   dendrite %5.1f-fold",
            c("local cable caliber","branch order (Strahler)","branch order, normalized","distance from the soma"),
            c(sg("log_r","axon"), sg("strahler","axon"), sg("norm_str","axon"), sg("geo_um","axon")),
            c(sg("log_r","dendrite"), sg("strahler","dendrite"), sg("norm_str","dendrite"), sg("geo_um","dendrite"))),
    "",
    "Swing is max/min of the rate across the five bins, relative to the neuron's own average.",
    "Bins (O12): radius and distance are equal-cable quintiles of the pooled cohort; Strahler orders 1-5+;",
    "normalised order in fixed 0.2 steps. Tick values: median per bin (data/derived/presynapse/placement_axes_numeric.csv).",
    "Radius is the SWC node radius; absolute calibration unverified.",
    "Raw and per-neuron-normalized branch order agree because within one neuron they are a",
    "monotone transform of each other -- the normalization cannot separate them.",
    "Caliber is the L2-chunk radius proxy, so it is monotone-only and not absolutely scaled.",
    "Drawn for the pool AT the neuron's own presynapses; the leftover pool behaves the same.",
    "Source: data/derived/presynapse/axis_rel_rate.csv (pool = n_syn), from O2 script placement_axes_numeric.py fit --regenerate.",
    paste("Efferent rule (their axons leave the volume): 33 of the 6,975 cohort neurons are flow == efferent and are excluded",
          "(O2 2026-11-20: fit --regenerate --reuse-work --efferent-ids, run_final_20261107 o12 segments with the 33 neurons' 358,166",
          "segments dropped; 6,942 neurons with segments). Largest change against the full cohort: dendrite leftover pool,",
          "distance bin 1, 2.11 -> 1.94; the drawn n_syn rows move by <= 0.02."), NP_SRC))


.stats("cell_dcv_partner_mechanism_counts_fafb",
  "How each DCV-rich presynaptic type separates its partners (FAFB v2)",
  c(sprintf("%d testable types.", nrow(tg)), "",
    # 'permissive' is kept as a TOKEN ONLY: numbers.R's s12e_* parser matches "<label> permissive N".
    # There is ONE criterion; there is no strict/permissive pair.
    sprintf("%-28s permissive %4d   (one criterion; the word is kept for numbers.R's parser)",
            c("partner identity only","both routes","axon/dendrite split only","no detectable preference"),
            as.integer(v)),
    "",
    sprintf("Compartment route available in %d types (>= 50 synapses in each compartment and >= half the", N_AVAIL),
    "tested partner types compartment-exclusive, >= 95% of the type's synapses onto them in one).",
    "Within one compartment: Kruskal-Wallis across partner types (each reached by >= 2 member neurons),",
    "loads centerd within neuron x compartment, BH q < 0.05 in the axon or the dendrite arm.",
    "Split: Mann-Whitney of axonal vs dendritic connections (centerd within neuron), BH over available types.",
    "Rebuilt 2026-10-15 without the spatial null (ASB decision D3); the old permissive/strict pair is retired.",
    PL_EFF_LINE,
    paste("Source:", TT_FILE, "(mech_class).")))

cat("\nwrote 9 panels x {png,pdf,_main.png,_main.pdf,.labs.tsv,_stats.txt} to figures/", FIG, "/links\n", sep = "")
