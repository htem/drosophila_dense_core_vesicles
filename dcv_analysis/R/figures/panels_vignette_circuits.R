# ---------------------------------------------------------------------------
# Circuit diagrams for the nine figure-6 vignette candidates, in the style
# of the connectome primer's hygrostat diagram (2026_connectome_primer/R/hygrostat_circuit.R):
# named cell types as nodes in rows from sensor (top) to effector (bottom), edges curved,
# coloured by the PRESYNAPTIC type's predicted transmitter and sized by the share of the
# target's input, one panel per connectome (FAFB | BANC; nerve-cord vignettes BANC only).
#
# The one deliberate departure from the primer: node FILL is the cell type's SOMA DCV
# DENSITY PERCENTILE (magma: BRIGHT = HIGH, the paper's DCV convention), not flow.
# Flow moves to SHAPE (triangle afferent, circle intrinsic, diamond efferent). Afferents have
# no soma in the volume and carry no percentile (grey fill; white is never used, so a node is
# never invisible on the page). The focus type(s) of each
# vignette are ringed in black.
#
# Percentiles are computed HERE from the loaders (fafb.meta / banc.dcv) with exactly the
# census recipe of R/process/discovery_table.R (median soma density per type, percentile
# rank among all scored types), so every node's shade is the same number as
# supplemental_data_1. The python table-builder's own percentile column is read only as a
# cross-check and warned on if it disagrees by more than 3 points.
#
# Inputs (python/vignettes/vignette_circuit_tables.py):
#   data/derived/vignettes/vignette_circuit_nodes.csv, data/derived/vignettes/vignette_circuit_edges.csv
# Outputs (figures/figure_6/links):
#   soma_dcv_vignette_circuit_<id>_<ds>_draw.{png,pdf} (+ _main + .labs.tsv)   figure 8
#   soma_dcv_vignette_circuit_<id>_<ds>_other.{png,pdf}                       figure S13
#   soma_dcv_vignette_circuit_legend_main.{png,pdf}                            shared key
#   soma_dcv_vignette_circuits_contact_sheet.pdf  -- all nine on one page, for review
# Run (repo root): Rscript R/figures/panels_vignette_circuits.R
# ---------------------------------------------------------------------------
suppressMessages({ source("R/startup/load_light.R"); library(dplyr); library(ggplot2); library(patchwork); `%||%` <- function(a, b) if (is.null(a)) b else a })

FIG <- "figure_6"   # the vignettes are their own page (was figure 6; re-mapped to
                    # figure 8 on 2026-09-03 at ASB's request -- "figure_4 is blank for
                    # now, another collaborator is working on it". ASB 2026-08-22 set it up.)

# TWO VIGNETTES DO NOT LIVE ON THAT PAGE. EN-1 (AN05B096) is figure 5's, built for the
# neuroendocrine panels rather than for the vignette sequence, so its assets are
# written to figures/figure_4/links and it is left out of figure 4's contact sheet. It shares
# every line of drawing code with the other nine -- that is the point of putting it here rather
# than writing a tenth drawer -- but a panel's home is the page that draws it, and an asset
# sitting in another figure's links/ is how a stale panel gets mistaken for a live one.
EN_VIDS <- c("EN1_AN05B096", "EN2_ANXXX202", "EN3_DNp58")   # figure 5's vignettes
FIG_OF <- function(vid) if (vid %in% EN_VIDS) "figure_4" else FIG

# AND ITS SLOT IS WIDER THAN THE OTHER NINE. They sit in 4/12 slots on figure 6, so they are
# saved at 3.653 = (4/12 * PAGE_W) / PANEL_SCALE. EN-1 takes a 6/12 slot on figure 5, and the
# save width is a CONTRACT with the slot: save at 3.653 into a 6/12 slot and the panel is padded
# to 1.5x, so its 7 pt type draws at 10.5 pt beside neighbours at 7 pt. Nothing errors and the
# page fits its budget either way -- the only symptom is that one panel looks like a different
# paper. `slot_in / PANEL_SCALE` is the rule; this records the two slots it resolves to.
# EN-1 TAKES A FULL-WIDTH FINAL ROW ON FIGURE 5 (the most compelling vignette goes last). A `.` cell
# in a patchwork design silently misassigns every plot, so a short row takes the full width instead of
# padding: a final row holding one panel is a FULL-width row, and the save width has to follow it. Measured against
# the theme's own criterion, EN-1's subject AN05B096 is the right vignette to promote: of the ten
# built vignettes it is the only one reaching endocrine efferents in BOTH ganglia in quantity
# (5 brain, 21 cord partners; DNg26 is second at 2 and 10; the other eight are zero on one side).
# AND NOW THEY ARE A ROW OF TWO (ASB, 2026-09-28: figure 5 is re-cut to lead with identification
# and END with the brain-cord shared drive, so the vignette row is the last row and EN-1 moves to
# the supplement). Two panels means a 6/12 slot, and the save width is a CONTRACT with the slot, so
# it moves with it: 6/12 * 6.85 / 0.625 = 5.48. Figure 4's nine keep 4/12 -> 3.653.
#
# `slot_in / PANEL_SCALE` is the rule and this function is the only place it is resolved. Getting it
# wrong does not error and the page still fits its budget -- the panel simply draws its 7 pt type at
# 10.5 pt beside neighbours at 7 pt, which reads as a different paper rather than as a defect.
# MEASURED PACKING (2026-09-28): the seven-panel figure 5 does NOT fit -- its floor is 10.13 in
# against PAGE_H_MAX 9.0, over every legal arrangement, because soma_dcv_visceral_control_axis_banc
# alone draws 4.213 in. That panel goes to the supplement and the page becomes
#   [a|b 6/12] + [c 12/12] + [d spanning two half-rows | e 6/12 over f 6/12].
# The vignettes were 3/12 for one build and it was wrong: 25 drawn edges in a 1.71 in panel is not a
# diagram. Letting (d) span the last two rows gives them 6/12 each and costs nothing, because (d)'s
# 2.686 in of drawn height is about what the two vignettes stacked need anyway.
# BACK TO 4/12 FOR ALL THREE (2026-09-28, second pass). The 6/12 pair was for a figure 5 that led
# with the identification panels; ASB has returned those to the supplement -- "we are going backwards
# really not forwards" -- so the vignette row is three panels again, as it was, and 4/12 is its slot.
W_SLOT <- c(EN2_ANXXX202 = 4, EN3_DNp58 = 4, EN1_AN05B096 = 4)   # twelfths of PAGE_W
W_OF <- function(vid) {
  # `[[` on a named vector ERRORS on a missing name rather than returning NULL, so this cannot be
  # written as `W_SLOT[[vid]] %||% 4` -- and it would have errored on every one of figure 4's nine.
  tw <- if (vid %in% names(W_SLOT)) W_SLOT[[vid]] else 4
  (tw / 12 * PAGE_W - 8 / 72) / 0.625   # (slot - 8 pt tag gutter) / PANEL_SCALE (lead, 2026-10-21)
}
nodes_in <- readr::read_csv("data/derived/vignettes/vignette_circuit_nodes.csv", show_col_types = FALSE)
edges_in <- readr::read_csv("data/derived/vignettes/vignette_circuit_edges.csv", show_col_types = FALSE)

# ONE EDGE-WIDTH DOMAIN FOR EVERY PANEL AND FOR THE SHARED KEY (external review C5, 2026-09-10).
# The per-panel linewidth scale had no `limits`, so each vignette rescaled to its OWN maximum
# (0.091 to 0.570 across the fifteen vignette x dataset tables) while the key was pinned to
# 0-0.2: a 10%-of-input edge drew 5x thicker in one panel than in another and the key described
# neither. Both scales now share this domain. Edges above it -- 11 of 246, 4.5%, all in five
# vignettes -- SATURATE at full width (`oob = squish`) rather than vanishing, and the key's top
# break says so. Raising the cap to the true maximum was rejected: 90% of edges are under 0.1
# and would draw hairline-thin.
EDGE_W_MAX    <- 0.2
# AND THE DOMAIN IS LOG10, from 2026-09-28 (ASB: "the BANC exemplars can drop the synapse threshold
# but log weight lines on the diagram"). The floor is what the drop makes necessary, but the log is
# what the DATA already asked for, and the paragraph above says so without drawing the conclusion:
# it records that "90% of edges are under 0.1 and would draw hairline-thin", which is the reason it
# gives for REFUSING to raise the cap. A log domain fixes that without a cap -- at the committed
# 5-synapse floor the endocrine vignettes' edges already span 0.0012 to 0.2138, two full decades, on
# a LINEAR scale whose bottom decade is visually empty.
#
# ONE DOMAIN STILL, FOR EVERY PANEL AND THE SHARED KEY (external review C5). Making figure 5's
# vignettes log while figure 4's stayed linear would give one key two meanings, which is the exact
# defect C5 was raised to fix. So every vignette changes together and every page that draws one is
# reassembled in the same commit.
EDGE_W_MIN    <- 0.002
EDGE_W_BREAKS <- c(EDGE_W_MIN, 0.02, EDGE_W_MAX)
EDGE_W_LABELS <- c("\u22640.2%", "2%", "\u226520%")
# `scale_linewidth_continuous()` takes no `oob`, so the scale is built directly; `k` is the
# panel's text-scale factor and only stretches the output range, never the domain.
# `transform`, not `trans`: ggplot2 4.0 renamed it and the old name is deprecated.
# Both ends squish, so a sub-0.2% edge draws at the minimum width rather than vanishing -- with the
# floor at one synapse an edge CAN be four decades down, and an edge that is drawn at all must be
# visible or it is worse than not drawn.
# LIGHTER GLYPHS, SAME CONTENT (ASB 2026-10-16: "They are good, but need to be more readable. At the
# moment they are too chunky and overlapping, though they have the correct level of detail."). Every
# node, edge and label is kept; what changes is how much ink each takes. At k = 1.6 the old values drew
# a plain node 6.7 pt across, a focus node 8 pt with a 1.8 pt ring, edges up to 3 mm and 3.5 mm
# arrowheads, so in a 2.3 in drawn panel the glyphs met each other and the labels. All in one place:
# REJECTED 2026-11-04 (aesthetic review asked to thin the edge-width ceiling and shorten arrowheads on figure 4h only):
# the width scale and arrow size are shared by every vignette and by both page keys, so a per-panel ceiling would give
# one key two meanings (external review C5). h was de-crowded instead by moving DNg22 onto the focus row.
EDGE_W_RANGE  <- c(0.12, 1.15)  # mm at k = 1 (was 0.1-1.9): the log domain and the key are unchanged
ARROW_MM      <- 1.35           # was 2.2
NODE_SIZE     <- 3.0            # plain node (was 4.2)
FOCUS_SIZE    <- 3.8            # focus node (was 5.0)
RING_STROKE   <- 0.75           # focus / axon-rich ring (was 1.1)
ABSENT_SIZE   <- 2.4            # hollow marker for a type absent from this connectome (was 3.2)
EDGE_ALPHA    <- 0.8            # was 0.85
# EDGES STOP AT THE NODE RIM instead of running to its centre, so every arrowhead is visible rather
# than buried under the target glyph, and edges no longer pile up inside the nodes. The rim is the
# glyph radius in data units: a point of `size` s is about s mm across, and these panels draw at
# about 0.1 data units per mm (x span ~10 units over the 3.65 in save width; y span ~7.4 over ~3 in).
DATA_PER_MM   <- 0.10
RIM_GAP_MM    <- 0.2            # clear air between an arrow tip and the rim it points at
GLYPH_MM      <- 1.3            # drawn glyph diameter in mm per unit of `size` (measured on the render: at 1.0 the labels touched the rings)
edge_width_scale <- function(k) {
  continuous_scale("linewidth", name = "input share",   # "share of the target's input"; shortened so the key is two lines
                   palette = scales::pal_rescale(EDGE_W_RANGE * k),
                   limits = c(EDGE_W_MIN, EDGE_W_MAX), oob = scales::squish,
                   transform = "log10",
                   breaks = EDGE_W_BREAKS, labels = EDGE_W_LABELS,
                   guide = guide_legend(order = 4))
}

# --- soma NP-DCV percentile per cell type, the census recipe -------------------------------
# ON SOMA NP-DCV DENSITY since 2026-11-28: the DCV-rich cut the fill steps at is fitted on that
# column (dcv_rich_density_col()), so the fill and the step are one metric.
.np_col_fafb <- dcv_rich_density_col("fafb", readRDS("data/thresholds/peptidergic_threshold.rds"))
.np_col_banc <- dcv_rich_density_col("banc", readRDS("data/thresholds/peptidergic_threshold.rds"))
pct_fafb <- fafb.meta %>% mutate(.np = .data[[.np_col_fafb]]) %>%
  filter(!is.na(cell_type), cell_type != "", !is.na(.np), .np > 0) %>%
  group_by(cell_type) %>% summarise(med = median(.np), .groups = "drop") %>%
  mutate(dcv_pct = 100 * rank(med, ties.method = "average") / n(), dataset = "fafb")
pct_banc <- banc.dcv %>%
  mutate(ct = coalesce(as.character(fafb_cell_type), as.character(cell_type))) %>%
  mutate(.np = .data[[.np_col_banc]]) %>%
  filter(!is.na(ct), ct != "", !is.na(.np), .np > 0) %>%
  group_by(cell_type = ct) %>% summarise(med = median(.np), .groups = "drop") %>%
  mutate(dcv_pct = 100 * rank(med, ties.method = "average") / n(), dataset = "banc")
pct_tbl <- bind_rows(pct_fafb, pct_banc) %>% dplyr::select(dataset, cell_type, dcv_pct)
# where the DCV-rich cut falls in the type-percentile scale, per connectome (the fill scale
# steps sharply there: ASB 2026-08-22, "a bit non linear with a sharp transition around our threshold")
th <- readRDS("data/thresholds/peptidergic_threshold.rds")
thr_pct <- c(fafb = 100 * mean(pct_fafb$med <= th$threshold),
             banc = 100 * mean(pct_banc$med <= th$banc_threshold))
message(sprintf("DCV-rich cut at the %.1f (FAFB) / %.1f (BANC) percentile of cell-type medians", thr_pct[["fafb"]], thr_pct[["banc"]]))
# Fill scale: standard magma (bright = high, the house convention) but DESATURATED and non-linear --
# below the cut the DARK end of the palette is used, above it the BRIGHT end, with the step at
# the cut. So a DCV-poor node reads as dark and a DCV-rich one as bright, and the eye is not
# asked to rank percentiles within either side.
mag <- NULL  # superseded: every use now takes theme.R's dcv_ramp() -- see dcv_fill_scale()
NA_FILL <- "grey82"   # no DCV score (afferents have no soma in the volume): grey, never white
dcv_fill_scale <- function(thr, ...) {
  # THE RAMP COMES FROM theme.R (dcv_ramp), so this panel cannot drift from the maps, galleries
  # and UMAPs. `mag` was a locally built reversed-magma vector; it is now the shared one, which
  # also flips this scale with the rest of the paper (ASB, 2026-08-28: bright = high).
  mag <- dcv_ramp(256)
  # position along the magma; it starts at 0.10, not 0, so the palest node is a
  # visible yellow rather than the near-white end of the palette (ASB: "don't allow the colour
  # scale to start at white")
  f <- c(0.10, 0.18, 0.32, 0.62, 0.82, 1.0)
  v <- c(0, thr / 2, thr - 1.5, thr + 1.5, (thr + 100) / 2, 100)
  scale_fill_gradientn(name = "soma NP-DCV percentile",   # shortened 2026-10-21 so the key's second line fits the slot
                       colours = mag[pmax(1, round(256 * f))], values = scales::rescale(v, from = c(0, 100)),
                       limits = c(0, 100), na.value = NA_FILL,
                       # LABEL THE CUT WITH ITS VALUE (design review, 2026-08-31). The bar
                       # read "0" and the word "cut", so the one number a reader needs to
                       # decode a node's fill was the one thing the key withheld. 100 is added
                       # as well, or the bar has no upper anchor at all. NB the ramp is
                       # deliberately NON-LINEAR -- it steps at the threshold, which is the
                       # point -- so the tick spacing is not proportional and the legend says so.
                       breaks = c(0, round(thr), 100),
                       labels = c("0", round(thr), "100"), ...)
}

# Afferents have no soma in the volume; the paper scores SENSORY types on the FAFB cell model
# (axonal detections per CUBIC micrometre of axon, threshold data/thresholds/cell_dcv_threshold.rds,
# Figure 2h). Those calls mark the afferent triangles on every panel, BANC included, because
# the type names are shared and the measurement exists in one connectome only.
#
# UNIT MISMATCH FIXED (scientific review, 2026-08-31). This block used to take the RDS's
# `threshold` -- whose metric is `dcv_per_um3_axon`, value 11.61 -- and compare it against
# `median(cell_dcv_density_um)`, the GCS per-MICROMETRE-OF-CABLE column, whose own cut is 1.91.
# The bar was therefore ~6x too high in a unit it did not belong to, and NO afferent was ever
# ringed on figure 6 or S15: an encoding the panel subtitle documents drew nothing at all, and
# looked exactly like "no afferent qualifies". It is the fallback tenet's failure mode with no
# fallback in sight -- nothing was missing, so nothing warned.
#
# The fix is not to convert units but to STOP RE-DERIVING THE CALL. The RDS already carries
# `sensory_types`, the per-type table the Figure 2h panel itself draws (169 types, 40 rich), so
# the ring now reads the same object the threshold panel does and the two cannot diverge again.
# dcv_rich may carry NA for a type with too few neurons; NA must read as "not rich", never
# propagate into the ring test.
isTRUE_vec <- function(x) !is.na(x) & x
.cthr_path <- "data/thresholds/cell_dcv_threshold.rds"   # read a v1 companion until the sensory arm left its v1 pin on 2026-10-21, when the reannot_v2 cell export brought the afferents
.cthr <- if (file.exists(.cthr_path)) readRDS(.cthr_path) else NULL
sens_thr <- if (is.null(.cthr)) NA_real_ else .cthr$threshold
if (is.null(.cthr) || !"sensory_types" %in% names(.cthr)) {
  warning("data/thresholds/cell_dcv_threshold.rds is absent or carries no `sensory_types` table -- NO ",
          "afferent can be marked axon-DCV-rich, and the black ring the panel subtitle ",
          "documents will be drawn nowhere. Do NOT re-derive the call from ",
          "`cell_dcv_density_um`: that column is per um of CABLE and the RDS threshold is per ",
          "um^3 of AXON, which is the ~6x mismatch this warning replaced.", call. = FALSE)
  axon_rich <- tibble::tibble(cell_type = character(), axon_rich = logical())
} else {
  axon_rich <- .cthr$sensory_types %>%
    dplyr::transmute(cell_type = as.character(cell_type), axon_rich = isTRUE_vec(dcv_rich))
}

# A node may be a GROUP of cell types (`members`, ";"-joined): its percentile is the median of
# the members' percentiles and it is axon-DCV-rich if any member is. Group labels carry a
# literal "\n" from the CSV, restored to a line break for drawing.
member_pct <- nodes_in %>% dplyr::select(vignette, dataset, cell_type, members) %>%
  mutate(member = strsplit(coalesce(members, ""), ";")) %>% tidyr::unnest(member) %>%
  filter(nzchar(member)) %>%
  left_join(pct_tbl, by = c("dataset", "member" = "cell_type")) %>%
  left_join(axon_rich %>% dplyr::select(member = cell_type, axon_rich), by = "member") %>%
  # keyed by VIGNETTE too: two vignettes may reuse a class label for different members, and a
  # label-only join pooled CB-1's ENS1/2 with CB-2's ENS3/4 and ringed the wrong triangle
  group_by(vignette, dataset, cell_type) %>%
  summarise(dcv_pct = if (all(is.na(dcv_pct))) NA_real_ else median(dcv_pct, na.rm = TRUE),
            axon_rich = any(coalesce(axon_rich, FALSE)), .groups = "drop")
nodes <- nodes_in %>% rename(pct_python = dcv_pct_meta_crosscheck) %>%
  left_join(member_pct, by = c("vignette", "dataset", "cell_type")) %>%
  mutate(dcv_pct = ifelse(flow %in% "afferent", NA_real_, dcv_pct),
         axon_rich = flow %in% "afferent" & present & coalesce(axon_rich, FALSE),
         cell_type = gsub("\\\\n", "\n", cell_type))
stopifnot(nrow(nodes) == nrow(nodes_in))
# the DRAWN node values (census-recipe percentile, axon call, transmitter) -- the file to read
readr::write_csv(nodes %>% mutate(cell_type = gsub("\n", "\\n", cell_type, fixed = TRUE)) %>%
                   dplyr::select(vignette, dataset, draw, cell_type, members, role, flow, nt, nt_source,
                          dcv_pct, dcv_rich, axon_rich, present),
                 "data/derived/vignettes/vignette_circuit_nodes_drawn.csv", na = "")
if (any(nodes$axon_rich)) message("axon-DCV-rich afferents (FAFB cell model, > ", signif(sens_thr, 3), " DCV/um^3 of axon): ",
                                  paste(unique(nodes$cell_type[nodes$axon_rich]), collapse = ", "))
bad <- nodes %>% filter(present, !is.na(dcv_pct), !is.na(pct_python), abs(dcv_pct - pct_python) > 3)
if (nrow(bad)) warning(sprintf(
  "%d node(s) where the python percentile disagrees with the loader census recipe by > 3 points (loader value drawn; the python column is still the ALL-DCV percentile, the drawn one is NP-DCV since 2026-11-28): %s",
  nrow(bad), paste(sprintf("%s/%s %.0f vs %.0f", bad$dataset, bad$cell_type, bad$dcv_pct, bad$pct_python), collapse = "; ")))
missing_pct <- nodes %>% filter(present, !flow %in% "afferent", is.na(dcv_pct))
if (nrow(missing_pct)) warning("present non-afferent nodes with NO soma percentile (drawn gray): ",
                               paste(unique(paste(missing_pct$dataset, missing_pct$cell_type)), collapse = ", "))

# --- colours: transmitter from the palette CSV (paper.cols), nothing hardcoded -------------
nt_keys <- c("acetylcholine", "gaba", "glutamate", "dopamine", "serotonin", "octopamine", "histamine")
stopifnot(all(nt_keys %in% names(paper.cols)))
nt_cols <- c(paper.cols[nt_keys], unclear = paper.cols[["matched_null"]])
# KEY TEXT: "GABA" is an abbreviation and takes capitals (review 2026-11-09); the palette key stays "gaba".
nt_key_labels <- function(x) ifelse(x == "gaba", "GABA", x)
# TRANSMITTER GETS A SECOND CHANNEL. Colour is never the sole encoding of transmitter, and
# repainting cannot fix it: the six NT hues are fixed lab-wide, and
# brown<->orange-red and purple<->blue collide under deuteranopia BY CONSTRUCTION -- measured
# dopamine<->glutamate deltaE 3.4. On figure 6 and S17 the edges carried transmitter in colour
# and nothing else, on a MAIN figure. Line width already encodes input share, so the free
# channel is dash pattern. The two pairs the palette check names as colliding are given the
# most different patterns (glutamate solid vs dopamine long-dash; gaba solid-ish vs octopamine
# dot-dash), so the two hardest pairs are separable even in greyscale.
nt_ltys <- c(acetylcholine = "solid",   gaba = "22",     glutamate = "solid",
             dopamine      = "42",      serotonin = "12", octopamine = "4212",
             histamine     = "1242",    unclear = "11")
stopifnot(setdiff(names(nt_cols), names(nt_ltys)) |> length() == 0)
flow_shapes <- c(afferent = 24, intrinsic = 21, efferent = 23)
ds_label <- c(fafb = "FAFB", banc = "BANC")

layout_vignette <- function(nd) {
  # x: evenly spaced within each layer in spec order, centred; y: layer 0 at the top
  nd %>% group_by(dataset, layer) %>%
    mutate(k = row_number(), m = n(),
           x = (k - (m + 1) / 2) * (3.6 / max(m, 3.5)) * 2,
           # a run of single-node layers would stack on one vertical line with every edge on
           # top of the next; odd single layers step right so the chain zig-zags
           x = ifelse(m == 1 & layer %% 2 == 1, 0.9, x),
           y = 5 - layer) %>% ungroup()
}

# WHERE REPEL MUST AVOID THE NODES, per vignette. The repel call below runs with `point.size = NA`
# -- it ignores the glyphs, because the hand-set `vj`/`hj` offsets already clear them. That holds for
# a plain node (size 4.2k, stroke 0.5k) and NOT for a FOCUS node (5.0k, stroke 1.1k), whose ring
# landed on its own label in S14 (a) `aMe4` and (c) `cM08b`.
#
# IT IS A PER-VIGNETTE SETTING BECAUSE A GLOBAL ONE IS NET-NEGATIVE, measured 2026-09-07: turning
# node-repulsion on everywhere fixed those two and BROKE CB-1, where `CB0823` came to overprint its
# own ring and `CB0809` ran into "proboscis / salivary MNs". These layouts are hand-tuned per panel,
# so a shared repel parameter trades a collision on one page for a collision on another. Add a vignette here only after LOOKING at its rebuilt panel.
#
# Not listed, deliberately: CB3_DNg26, whose `CB4210` and `hugin NSCs` meet across the afferent
# triangle. Node-repulsion does not fix it -- both labels sit ABOVE their nodes (afferent -1.6,
# efferent falling through to -1.35) and need a per-FLOW vertical split, which moves every efferent
# label in CB-1 and CB-2 too. That is a design pass, not a parameter.
REPEL_OFF_NODES <- c("OL1_aMe4", "OL3_cM08b")
# A WHITE HALO BEHIND THE LABELS, per vignette (aesthetic review of S17, 2026-10-09). On CB-2 and
# OL-1 the edges are dense enough that no label position clears them: "CB2506", "CB1022" and
# "other C18 types" printed across edges, and "Mi15" across the HBeyelet edge. Node repulsion was
# tried on CB-2 first and only moved the collision (labels dropped below their nodes onto the
# lower edges) -- so the label stays where it was put and gets a halo instead. Per-vignette for
# the same reason as the two lists above: on a sparse panel a halo is visual noise.
LABEL_HALO <- c("CB2_CB2506_CB1022", "OL1_aMe4")
# EN-1 WAS ADDED TO THE LINE ABOVE AND TAKEN BACK OUT, 2026-09-21, and the reason is the one the
# paragraph above gives -- node-repulsion is net-negative more often than not, and looking is the
# only way to find out which. Its focus labels did land on their own rings; turning repulsion on
# fixed that and moved BOTH effector labels off their diamonds, so "l_NSC_CRZ (brain)" floated
# clear of the glyph it names and crossed an edge on the way. That is a worse panel, not a
# different one. The lift below fixes the one real collision without touching anything else.

# PER-VIGNETTE LIFT FOR A FOCUS LABEL. A focus node is drawn larger than a plain one (5.0k against
# 4.2k, stroke 1.1k against 0.5k) but every label takes the same -1.35 line-height offset, so on a
# panel whose focus nodes carry LONG names the word prints through its own ring. It is per-vignette
# for the same reason REPEL_OFF_NODES is: the offset that clears an eight-character name is dead
# space above a four-character one. Measured by looking at the rebuilt panel, not calculated.
# EN-2 and EN-3 joined the list 2026-09-28: at six nodes both vignettes have a LONE focus node on
# its own layer, so its label has nothing to stand clear of and prints through its own ring --
# "ANXXX202_b" and "DNp58" were both drawn across their circles in the first build. Seen in the
# rendered panel, invisible in the source, which is what this mechanism keeps existing for.
FOCUS_LABEL_LIFT <- c(EN1_AN05B096 = -0.65, EN2_ANXXX202 = -0.75, EN3_DNp58 = -0.75)
# THE EFFECTOR TWIN OF FOCUS_LABEL_LIFT, per vignette, positive = push the label further below
# its node. Bottom-row two-line labels already sit at vj 1.3, which clears a triangle; an
# efferent DIAMOND is the taller glyph and on EN-2 it overprinted the first line of
# "EFFabg36/37/38 (cord)" (seen in the rendered panel 2026-09-22, invisible in the source).
# Per-vignette rather than a blanket clearance change, because EN-1's equivalent label
# ("EN27X010 (cord)") renders clean at the current value and must not move.
EFF_LABEL_DROP <- c(EN2_ANXXX202 = 0.55)
TOP_STAGGER <- c("CB1_CB0823_CB0809", "OL3_cM08b")   # see the top-row stagger in draw_vignette(); OL-3 added 2026-11-01 ("thermosensory afferents" met "photoreceptors R7 / R8", S24b)
# EN-3 joined 2026-11-04 (aesthetic review: "ABLK Lk/Dh44" nearly touched "(abdomen)" and crowded "(brain)"), dropped as i is
BOTTOM_STAGGER_EXTRA <- c(EN2_ANXXX202 = 1, EN3_DNp58 = 1,
                          CB1_CB0823_CB0809 = 1.3)   # 2026-11-04: "pump\nmotor neurons" is two lines now and met "proboscis / salivary"   # extra lines of drop for the staggered bottom label
# EN-1 left this list 2026-11-04: its side label (DNg22) is gone -- DNg22 is on the focus row, labelled above -- and
# the outward shift had set "AN05B097" far from its node.
SIDE_LABEL_OUT <- c()     # extra outward shift of right-side labels (x .kk)
# PER-NODE NUDGES, data units, applied after layout_vignette() (aesthetic review 2026-11-04). Each was set by looking
# at the rebuilt panel. VNC-2: six dashed GABA curves and their arrowheads piled up between the focus row and
# IN19A005 / IN21A022, so the two relays move down and slightly in (out was tried and ran into the divider label). OL-2: R8 -> Dm2 and BM_InOm -> CB0619 drew an arrowhead
# longer than its shaft on the sensory divider, so the afferents rise and the first relays drop.
NODE_NUDGE <- data.frame(
  vignette  = c("VNC2_IN09A092_IN09A057", "VNC2_IN09A092_IN09A057", "OL2_MTe10", "OL2_MTe10", "OL2_MTe10", "OL2_MTe10", "OL2_MTe10"),
  cell_type = c("IN19A005", "IN21A022", "R8", "BM_InOm", "ocellar_retinula_cell", "Dm2", "CB0619"),
  dx        = c(0.25, -0.25, 0, 0, 0, 0, 0),   # INWARD: outward (0.4-0.75) put the now-bold "IN19A005" on the "effector periphery" label
  dy        = c(-0.25, -0.25, 0.35, 0.35, 0.35, -0.15, -0.15))
# PER-LABEL NUDGES (aesthetic review 2026-11-09), applied last: dx in node units (x .kk), dy in label line heights
# (positive = up). VNC-2: the thick afferent edges ran through "IN09A092" and ended on "IN09A079", so the two labels
# move outward, and "IN09A079" also up (ggrepel keeps it inside the panel, so outward stops at the edge). CB-1: "MN12D" was dropped by the bottom-row stagger far below its pale diamond, so it goes back under
# it (its neighbours leave room once it moves slightly left); "proboscis / salivary motor neurons" keeps the stagger.
# CB-1 "pharyngeal mechanosensors" (verifier 2026-11-09): still touched "ENS1/2 afferents" after the top-row stagger,
# so it moves left.
LABEL_NUDGE <- data.frame(
  vignette  = c("VNC2_IN09A092_IN09A057", "VNC2_IN09A092_IN09A057", "CB1_CB0823_CB0809", "CB1_CB0823_CB0809"),
  cell_type = c("IN09A092", "IN09A079", "MN12D", "pharyngeal\nmechanosensors"),
  dx        = c(-0.34, 0.40, -0.12, -0.55),
  dy        = c(0, 0.6, 3.3, 0))
# Extra outward shift of the divider labels ("sensory periphery" ...), data units, per vignette (verifier 2026-11-09):
# VNC-2's "IN09A092", moved outward off the afferent edges above, touched "sensory periphery".
DIV_LABEL_OUT <- c(VNC2_IN09A092_IN09A057 = 0.35)
# Per-vignette edge curvature (default 0.14): VNC-2's bundle is flatter so the curves stop crossing in one band.
EDGE_CURVATURE <- c(VNC2_IN09A092_IN09A057 = 0.07)
# Per-vignette: edges under this input share get an arrowhead SMALL_ARROW_K x the house size, so the many weak
# GABA edges of VNC-2 stop stacking their heads on IN19A005 / IN21A022 (aesthetic review 2026-11-04).
SMALL_ARROW_SHARE <- c(VNC2_IN09A092_IN09A057 = 0.02)
SMALL_ARROW_K <- 0.6

#' Display name of a node: "motor neurons" in words, never "MNs" (aesthetic review 2026-11-04). The spec's
#' names (vignette_circuit_nodes.csv, generated by the python spec) are join keys, so the change is made here.
.vig_display_name <- function(n) {
  n <- sub("^proboscis /\nsalivary MNs$", "proboscis / salivary\nmotor neurons", n)
  n <- sub("\nMNs$", "\nmotor neurons", n)
  sub(" MNs$", "\nmotor neurons", n)
}

draw_vignette <- function(vid, neck_y = NA, datasets = NULL, strip = TRUE, k = 1) {
  single <- !is.null(datasets) && length(datasets) == 1
  # ISOLATED NODES ARE NOT DRAWN (aesthetic review, 2026-09-16). VNC-1 drew IN17A063 as a lone
  # glyph in the middle of the diagram with NO incident edge at all -- a reader takes a node in a
  # circuit diagram to be part of the circuit, and nothing on the page said otherwise. The cause
  # is not a drawing bug: the node table names it a relay and the edge table has no edge touching
  # it, because every one of its contacts with the drawn set is under the producer's 5-synapse
  # cut. So the honest fix is to leave it out and SAY SO, which the long subtitle already half
  # does ("edges under 5 synapses ... are not drawn").
  #
  # THE SET IS SMALL AND MEASURED, not assumed: exactly two present nodes in the whole table are
  # isolated -- VNC-1's IN17A063 (banc) and OL-2's ocellar_retinula_cell (fafb), the latter with
  # no row in the edge table at all. The drop happens BEFORE layout_vignette() so the remaining
  # row re-centres rather than leaving a hole where the node was.
  #
  # The afferent-to-afferent rule is applied here too, so a sensor kept alive only by an
  # axo-axonic contact that the drawing then removes does not count as connected.
  .inc <- edges_in %>% filter(vignette == vid) %>%
    { if (is.null(datasets)) . else filter(., dataset %in% datasets) } %>%
    mutate(pre = gsub("\\\\n", "\n", pre), post = gsub("\\\\n", "\n", post)) %>%
    # joined against `nodes`, NOT `nodes_in`: `nodes` has already put its cell_type through the
    # same "\\n" -> newline conversion as pre/post above, so the two sides use one spelling
    left_join(nodes %>% dplyr::select(vignette, dataset, pre = cell_type, pre_flow = flow),
              by = c("vignette", "dataset", "pre")) %>%
    left_join(nodes %>% dplyr::select(vignette, dataset, post = cell_type, post_flow = flow),
              by = c("vignette", "dataset", "post")) %>%
    filter(!(pre_flow %in% "afferent" & post_flow %in% "afferent"))
  .inc <- unique(paste(c(.inc$dataset, .inc$dataset), c(.inc$pre, .inc$post)))
  nd <- nodes %>% filter(vignette == vid) %>% { if (is.null(datasets)) . else filter(., dataset %in% datasets) } %>%
    # a single-connectome panel shows what that connectome has; the hollow "absent" marker is
    # for the side-by-side cross-connectome version (TRN_VP3 is a BANC name for FAFB's TRN_VP3a/b)
    { if (single) filter(., present) else . } %>%
    { .drop <- .$present & !paste(.$dataset, .$cell_type) %in% .inc & .$role != "focus"
      if (any(.drop))
        warning(sprintf("[%s] %d node(s) drawn with no incident edge are NOT drawn: %s -- every contact with the drawn set is under the producer's %s-synapse cut, or the type has no edge row at all",
                        vid, sum(.drop), paste(unique(paste0(.$dataset[.drop], "/", .$cell_type[.drop])), collapse = "; "), "5"),
                call. = FALSE)
      .[!.drop, , drop = FALSE] } %>%
    # EFFECTORS ALL ON THE BOTTOM ROW (ASB 2026-10-16: "Can the circuit plots impose an 'effector
    # periphery' at the bottom of plots, as well as the sensor one at the top?"). For that line to mean
    # one thing on every panel, an efferent type drawn in a middle row moves down to the effector row.
    # Three drawn panels had one: OL-2 CB0901, CB-1 DNg28, CB-3 hugin NSCs. Only where the bottom row
    # already holds an effector, so OL-3 (whose bottom row is intrinsic) keeps its layout and gets no line.
    group_by(dataset) %>%
    mutate(.mx = max(layer),
           .eff_bottom = any(flow %in% "efferent" & layer == .mx),
           layer = ifelse(.eff_bottom & flow %in% "efferent", .mx, layer)) %>%
    # FIGURE 4's THREE (h-j) ARE ONE ARRAY ON ONE FRAME (aesthetic review 2026-11-04): EN-1 had a fourth row (DNg22,
    # a relay between its focus pair and the effectors), so its effector band sat a row lower than i/j's and its
    # edges piled onto DNg22 under the focus pair. A relay row between the focus row and the effector row is drawn
    # ON the focus row instead, in its own column, so all three read sensor / focus / effector at one height each.
    mutate(.fl = suppressWarnings(min(layer[role %in% "focus"])),
           layer = ifelse(vid %in% EN_VIDS & is.finite(.fl) & layer > .fl & layer < max(layer), .fl, layer),
           layer = if (vid %in% EN_VIDS) 2L * (match(layer, sort(unique(layer))) - 1L) else layer) %>%
    ungroup() %>% dplyr::select(-.mx, -.fl) %>%
    # BOLD NAME = DCV-RICH TYPE, the paper-wide meaning of bold and panel 4g's rule (aesthetic review 2026-11-04):
    # the type's median soma DCV density above the dataset's threshold, i.e. its type percentile above thr_pct.
    mutate(.face = ifelse(!is.na(dcv_pct) & dcv_pct > unname(thr_pct[as.character(dataset)]), "bold", "plain")) %>%
    layout_vignette() %>%
    left_join(NODE_NUDGE %>% dplyr::filter(vignette == vid) %>% dplyr::select(cell_type, .ndx = dx, .ndy = dy),
              by = "cell_type") %>%
    mutate(x = x + dplyr::coalesce(.ndx, 0), y = y + dplyr::coalesce(.ndy, 0)) %>% dplyr::select(-.ndx, -.ndy) %>%
    mutate(dataset = factor(ds_label[dataset], levels = ds_label),
           flow = factor(coalesce(flow, "intrinsic"), levels = names(flow_shapes)),
           is_focus = role == "focus")
  ed <- edges_in %>% filter(vignette == vid) %>%
    mutate(dataset = factor(ds_label[dataset], levels = ds_label),
           pre = gsub("\\\\n", "\n", pre), post = gsub("\\\\n", "\n", post)) %>%
    inner_join(nd %>% dplyr::select(dataset, pre = cell_type, x0 = x, y0 = y), by = c("dataset", "pre")) %>%
    inner_join(nd %>% dplyr::select(dataset, post = cell_type, x1 = x, y1 = y), by = c("dataset", "post")) %>%
    # afferent -> afferent edges (photoreceptor R7 <-> R8, neighbouring proprioceptor classes)
    # are axo-axonic contacts off the sensor -> focus -> effector story and drew as large
    # loops along the top row; they are left out of the drawing, not out of the table.
    left_join(nd %>% dplyr::select(dataset, pre = cell_type, pre_flow = flow), by = c("dataset", "pre")) %>%
    left_join(nd %>% dplyr::select(dataset, post = cell_type, post_flow = flow), by = c("dataset", "post")) %>%
    filter(!(pre_flow %in% "afferent" & post_flow %in% "afferent")) %>%
    mutate(nt = tolower(coalesce(pre_nt, "unclear")),
           nt = ifelse(nt %in% nt_keys, nt, "unclear"),
           nt = factor(nt, levels = names(nt_cols)))
  # geom_curve refuses an edge whose two ends coincide; report it rather than die (it would
  # mean two node rows share a position, which the layout should make impossible)
  coincident <- ed %>% filter(abs(x0 - x1) < 1e-9, abs(y0 - y1) < 1e-9)
  if (nrow(coincident)) {
    warning(sprintf("[%s] %d edge(s) with coincident ends dropped from the drawing: %s", vid, nrow(coincident),
                    paste(sprintf("%s/%s->%s", coincident$dataset, coincident$pre, coincident$post), collapse = "; ")))
    ed <- ed %>% anti_join(coincident, by = c("dataset", "pre", "post"))
  }
  # pull both ends back to the node rims (see DATA_PER_MM above); radius by the glyph actually drawn
  .rad <- function(focus, present) GLYPH_MM * DATA_PER_MM * k * ifelse(!present, ABSENT_SIZE, ifelse(focus, FOCUS_SIZE + RING_STROKE, NODE_SIZE)) / 2
  ed <- ed %>%
    left_join(nd %>% dplyr::select(dataset, pre = cell_type, f0 = is_focus, p0 = present), by = c("dataset", "pre")) %>%
    left_join(nd %>% dplyr::select(dataset, post = cell_type, f1 = is_focus, p1 = present), by = c("dataset", "post")) %>%
    mutate(.len = sqrt((x1 - x0)^2 + (y1 - y0)^2),
           .r0 = .rad(f0, p0), .r1 = .rad(f1, p1) + DATA_PER_MM * k * RIM_GAP_MM,
           .ok = .len > 1.2 * (.r0 + .r1),
           .ux = (x1 - x0) / .len, .uy = (y1 - y0) / .len,
           x0 = ifelse(.ok, x0 + .ux * .r0, x0), y0 = ifelse(.ok, y0 + .uy * .r0, y0),
           x1 = ifelse(.ok, x1 - .ux * .r1, x1), y1 = ifelse(.ok, y1 - .uy * .r1, y1))
  one <- nd %>% filter(dataset == levels(dataset)[1] | n_distinct(dataset) == 1) %>% distinct(cell_type, .keep_all = TRUE)
  wrap_name <- function(x) {   # long names break at the underscore nearest the middle
    vapply(x, function(n) {
      if (n == "ocellar_retinula_cell") return("ocellar\nretinula")
      if (grepl("\n", n, fixed = TRUE) || nchar(n) <= 14) return(n)
      us <- gregexpr("_", n)[[1]]; if (us[1] < 0) return(n)
      k <- us[which.min(abs(us - nchar(n) / 2))]
      paste0(substr(n, 1, k), "\n", substr(n, k + 1, nchar(n)))
    }, "")
  }
  # `[[` on a named numeric with an absent name is an ERROR in R, not NULL, so the lookup is
  # single-bracket and the NA is coalesced here rather than inside the mutate.
  .lift <- unname(FOCUS_LABEL_LIFT[vid]); if (is.na(.lift)) .lift <- 0
  .kk <- k   # `k` is also a layout COLUMN (row index within a layer), which masks this argument inside mutate()
  .rad_lab <- function(focus, present) GLYPH_MM * DATA_PER_MM * .kk * ifelse(!present, ABSENT_SIZE, ifelse(focus, FOCUS_SIZE + RING_STROKE, NODE_SIZE)) / 2
  .drop <- unname(EFF_LABEL_DROP[vid]); if (is.na(.drop)) .drop <- 0
  lab <- nd %>% mutate(vj = case_when(layer == max(layer) ~ 1.8, axon_rich ~ -1.9, flow == "afferent" ~ -1.6, TRUE ~ -1.35),
                       # REJECTED 2026-11-04, TWICE (aesthetic review asked "ABLK Lk/Dh44" -> "DH44" via np_symbol()):
                       # np_symbol("DH44") returns "Dh44" (settings/peptide_display_names.csv) -- the house form, so the label already follows it.
                       hj = 0.5, label = .vig_display_name(wrap_name(cell_type)),
                       two = grepl("\n", label),
                       # two-line labels: vjust counts in line heights, so halve the offset
                       # AFFERENTS ARE TRIANGLES, and a triangle's apex reaches higher than a
                       # circle's top edge at the same `size`, so the shared two-line offset put
                       # OL-3's node glyph on top of the word "afferents" (seen in the rendered
                       # panel 2026-09-02, not in the code). Give an afferent two-line label the
                       # extra clearance the shape needs; single-line afferents already have it
                       # via the -1.6 branch above.
                       vj = case_when(layer == max(layer) & two ~ 1.3,
                                      layer == 0 & two & axon_rich ~ -1.05,
                                      two & flow == "afferent" ~ -1.55,
                                      layer == 0 & two ~ -0.9,
                                      two ~ -0.75, TRUE ~ vj),
                       # a stepped single node (m == 1, odd layer) is labelled to its right, so the
                       # label does not land on the node above it
                       stepped = m == 1 & layer %% 2 == 1 & layer != 0 & layer != max(layer),
                       hj = ifelse(stepped, -0.18, hj), vj = ifelse(stepped, 0.5, vj),
                       # applied LAST so it cannot be overwritten by a branch above, and only to
                       # the focus nodes of a vignette named in FOCUS_LABEL_LIFT
                       vj = vj + ifelse(is_focus & vj < 0, .lift, 0),
                       # effector labels on the bottom row, per EFF_LABEL_DROP above
                       vj = vj + ifelse(layer == max(layer) & flow %in% "efferent", .drop, 0),
                       # BOTTOM-ROW HORIZONTAL COLLISION. Three effectors on one row put three
                       # multi-word labels side by side and the outer two meet the middle one:
                       # measured on the rebuilt EN-2 and EN-3 panels 2026-09-28, "m_NSC_DMS" ends
                       # at exactly the pixel where "EFFabg36/37/38" and "ABLK Lk/Dh44" begin.
                       # WIDENING THE X SPREAD DOES NOT HELP -- the panel's x range widens with it,
                       # so the labels end up the same distance apart on a fixed canvas while the
                       # text stays in points. STAGGER instead: every second node on the bottom row
                       # drops one line height, so its FIRST line sits beside its neighbours'
                       # SECOND line, which is the short one ("(brain)", "MNs"). This is a rule
                       # over the ROW rather than a per-vignette hand-tune, because what drives it
                       # is how many labels share the row, not which circuit is drawn.
                       vj = vj + ifelse(layer == max(layer) & m >= 3 & k %% 2 == 0, 1.0, 0)) %>%
    # SIDE LABELS ON SPARSE MIDDLE ROWS (2026-10-16 readability pass). A label set above its node on a
    # middle row sits exactly where the edges arriving from the row above run, so "Dm2", "MTe10",
    # "DNg26" and "INXXX390" printed across edges and their own rings. On a middle row with one or two
    # nodes there is room beside the node instead, where edges seldom run: the left node is labelled
    # on its left, the right (or only) node on its right, vertically centred. Rows of three or more
    # keep the label above, because a side label would run into the neighbouring node.
    mutate(side = layer != 0 & layer != max(layer) & m <= 2,
           .r = .rad_lab(is_focus, present),
           sgn = ifelse(m == 2 & x < 0, -1, 1),
           nx = ifelse(side, sgn * (.r + 0.10 * .kk), 0),
           hj = ifelse(side, ifelse(sgn < 0, 1, 0), hj),
           vj = ifelse(side, 0.5, vj)) %>%
    # ABOVE / BELOW LABELS BY NUDGE, NOT BY VJUST (same pass). The vjust offsets above count in line
    # heights of the label's own text, so the gap to the glyph changed with the number of lines and
    # needed per-vignette patches (FOCUS_LABEL_LIFT, EFF_LABEL_DROP); and ggrepel does not keep a
    # label at a large vjust -- OL-3's bottom label "medulla columnar cells" was drawn two rows up, by
    # DN1a, in every build. Now the label's near edge is placed one glyph radius plus a fixed gap from
    # the node centre (triangles and diamonds reach further than circles), with vjust 0 or 1. The two
    # per-vignette tables are kept in the file but no longer move anything.
    mutate(.rs = .r * ifelse(flow %in% c("afferent", "efferent"), 1.2, 1) + 0.12 * .kk,
           below = !side & layer == max(layer),
           .line = 2.1 * .kk * 0.9 * 1.15 * DATA_PER_MM,
           # a bottom row of four or more (CB-3 once hugin NSCs joined it) staggers by the row's tallest
           # label, not one line, or the dropped label's first line still meets its neighbour's
           .nl = 1 + lengths(regmatches(label, gregexpr("\n", label))),
           .stag = ifelse(m >= 4, ave(.nl, layer, FUN = max), 1),
           ny = ifelse(side, 0, ifelse(below, -.rs - ifelse(m >= 3 & k %% 2 == 0, .stag * .line, 0), .rs)),
           nx = ifelse(stepped & !side, .r + 0.10 * .kk, nx),
           hj = ifelse(side | stepped, hj, 0.5),
           vj = ifelse(side, 0.5, ifelse(below, 1, 0)),
           ny = ifelse(stepped & !side, 0, ny), vj = ifelse(stepped & !side, 0.5, vj)) %>%
    # TOP-ROW STAGGER, per vignette (2026-10-16 review of figure 4(e)): CB-1's two afferent labels,
    # "pharyngeal mechanosensors" and "ENS1/2 afferents", are both two lines wide and met in the
    # middle ("mechanosensors afferents"). Every second label on the top row of a vignette named in
    # TOP_STAGGER is raised by its own height, so the two read as separate. Per-vignette, because the
    # other vignettes' top rows render clean and must not move.
    mutate(ny = ny + ifelse(vid %in% TOP_STAGGER & layer == 0 & !side & m >= 2 & k %% 2 == 0,
                            .nl * .line, 0),
           # 5(i) (peer review, 2026-10-16): EN-2's dropped middle label "EFFabg36/37/38 (cord)"
           # still met "motor neurons" beside it -- one line of drop is not enough when the
           # neighbour is two lines. Extra lines of drop for the vignettes in BOTTOM_STAGGER_EXTRA.
           ny = ny - ifelse(vid %in% names(BOTTOM_STAGGER_EXTRA) & below & m >= 3 & k %% 2 == 0,
                            BOTTOM_STAGGER_EXTRA[vid] * .line, 0),
           # 5(h) (same review): EN-1's side label "DNg22" sat over the arrows arriving at it.
           # Pushed further out, right-side labels only, for the vignettes in SIDE_LABEL_OUT.
           nx = nx + ifelse(vid %in% names(SIDE_LABEL_OUT) & side & sgn > 0,
                            SIDE_LABEL_OUT[vid] * .kk, 0))
  .ln <- LABEL_NUDGE[LABEL_NUDGE$vignette == vid, ]
  if (nrow(.ln)) {
    miss <- setdiff(.ln$cell_type, lab$cell_type)
    if (length(miss)) warning("draw_vignette(", vid, "): LABEL_NUDGE names no node ", paste(miss, collapse = ", "), call. = FALSE)
    i <- match(lab$cell_type, .ln$cell_type)
    lab$nx <- lab$nx + ifelse(is.na(i), 0, .ln$dx[i] * .kk)
    lab$ny <- lab$ny + ifelse(is.na(i), 0, .ln$dy[i] * lab$.line)
  }
  title <- nodes_in %>% filter(vignette == vid) %>% pull(vignette) %>% unique()
  spec_title <- VTITLES[[vid]]
  xr <- range(nd$x); xpad <- 0.9
  # the shared frame of figure 4h-j: one node span for all three (the widest row any of them draws, three nodes)
  if (vid %in% EN_VIDS) xr <- range(c(xr, -2.06, 2.06))
  # THE DIVIDER LABELS GET RESERVED MARGIN, they do not compete for space inside the diagram.
  # First attempt was to place them at whichever END of the line was emptier, then to give them a
  # white halo. Both failed on OL-3 for the same reason: the thing they collide with is a NODE
  # LABEL ("VP3+_vPN"), node labels are drawn after these, and on a crowded vignette BOTH ends of
  # the divider are occupied so there is no free end to move to. Competing for the same space
  # cannot be won by choosing better within it.
  #
  # So the panel is widened by DIV_PAD on one side and the label is drawn in that margin, outside
  # the node span entirely. It cannot overlap anything because nothing else is ever drawn there.
  # The side is the emptier one, which now only decides which margin to spend.
  # 3.1 compressed the diagram enough that OL-3's two top labels ("thermosensory afferents" and
  # "photoreceptors R7 / R8") ran into each other -- a margin paid for out of the diagram's own
  # width, which just moves the collision. 1.9 holds the label at its two-line width and leaves
  # the node span where it was.
  # THE SENSORY DIVIDER IS CONDITIONAL. Most vignettes open on an afferent layer. EN-2 (ANXXX202_b) does not -- 14 sensory synapses against 328 descending and 324
  # central-brain intrinsic -- so its first layer is central drive, and an unconditional line
  # labelled the DESCENDING neurons "sensory periphery". A guide that names the wrong thing is
  # worse than no guide. 10 of the 11 vignettes carry an afferent node and keep the line; only
  # EN-2 loses it.
  .has_aff <- any(nd$flow %in% "afferent")
  # the effector divider: half a row above the bottom row, drawn only when that row holds effectors
  .has_eff <- isTRUE(any(nd$.eff_bottom))
  .eff_y <- min(nd$y) + 0.5
  # per-edge arrowhead scale (SMALL_ARROW_SHARE above); one geom_curve layer per scale, since an arrow's length is
  # a layer parameter, not an aesthetic
  .curv <- if (vid %in% names(EDGE_CURVATURE)) EDGE_CURVATURE[[vid]] else 0.14
  .sa <- if (vid %in% names(SMALL_ARROW_SHARE)) SMALL_ARROW_SHARE[[vid]] else -Inf
  ed$.ak <- ifelse(ed$norm < .sa, SMALL_ARROW_K, 1)
  .arrow_k <- ed$.ak
  # and with neither divider there is nothing to reserve margin FOR, so the diagram is not
  # pushed into half the panel by a label that is never drawn.
  DIV_PAD <- if (.has_aff || .has_eff || !is.na(neck_y)) 1.9 else 0
  .near_n <- function(y0) nd[abs(nd$y - y0) < 1.5, , drop = FALSE]
  .side <- local({
    n <- rbind(.near_n(4.5), if (!is.na(neck_y)) .near_n(neck_y) else NULL, if (.has_eff) .near_n(.eff_y) else NULL)
    if (!nrow(n)) return("left")
    span <- diff(range(c(xr[1] - xpad, xr[2] + xpad)))
    if (min(abs(n$x - (xr[2] + xpad))) / span > min(abs(n$x - (xr[1] - xpad))) / span)
      "right" else "left"
  })
  .dl_x <- if (.side == "right") xr[2] + xpad + 0.15 else xr[1] - xpad - 0.15
  .dl_h <- if (.side == "right") 0 else 1
  # a side label pointing INTO the margin that holds a divider label, on a row within 0.6 of that
  # divider, would print over "sensory periphery" / "neck connective" (CB-3's ANXXX169, 2026-10-16):
  # the divider label is moved further out, past the side labels, and the panel widened to hold it.
  # Tried first and rejected, both seen on CB-3: the label above its node (three labels stacked on the
  # vertical edges between ANXXX169, DNg26 and IN07B090) and the label on the node's other side (it
  # ran into the row's second node, CB4210 / AN06A030).
  .dv <- c(if (.has_aff) 4.5, if (!is.na(neck_y)) neck_y, if (.has_eff) .eff_y)
  .into <- lab$side & ((lab$sgn < 0 & .side == "left") | (lab$sgn > 0 & .side == "right" & lab$m == 2))
  .near <- vapply(lab$y, function(y0) length(.dv) > 0 && min(abs(y0 - .dv)) <= 0.6, TRUE)
  .fix <- .into & .near

  # ROOM FOR SIDE LABELS AT THE EDGES. ggrepel keeps every label inside the panel, so a side label on
  # the outermost node was pushed back over its own glyph (AN05B097, IN17A097, s-LNv / LNd). The
  # panel is widened by the measured overhang instead (character width ~0.55 of the text size).
  .w <- vapply(strsplit(lab$label, "\n"), function(l) max(nchar(l)), 1) * 2.1 * .kk * 0.55 * DATA_PER_MM
  .sd <- lab$side | (lab$stepped & lab$nx > 0)
  .ovr <- max(c(0, (lab$x + lab$nx + .w)[.sd & lab$nx > 0] - (xr[2] + xpad)))
  .ovl <- max(c(0, (xr[1] - xpad) - (lab$x + lab$nx - .w)[.sd & lab$nx < 0]))
  .shift <- if (!any(.fix)) 0 else if (.side == "left") .ovl + 0.15 else .ovr + 0.15
  if (vid %in% names(DIV_LABEL_OUT)) .shift <- .shift + DIV_LABEL_OUT[[vid]]
  .dl_x <- .dl_x + ifelse(.side == "left", -1, 1) * .shift
  if (.shift > 0) { if (.side == "left") .ovl <- 0 else .ovr <- 0 }   # the divider pad now covers it
  DIV_PAD <- DIV_PAD + .shift
  # ROOM FOR A TWO-LINE LABEL ON THE BOTTOM ROW. clip = "off" lets text draw outside the panel
  # but NOT outside the device, so "medulla columnar cells" lost its second line to the page
  # edge. Reserve from the data rather than from a constant that was right for one vignette.
  .bottom_two <- any(lab$two[lab$layer == max(lab$layer)], na.rm = TRUE)
  .ylo <- (if (isTRUE(.bottom_two)) -1.25 else -0.75) - if (any(lab$below & lab$m >= 4)) 0.45 else 0
  p <- ggplot() +
    { if (.has_aff) annotate("segment", x = xr[1] - xpad, xend = xr[2] + xpad, y = 4.5,
                             yend = 4.5, linetype = "dotted", colour = "grey70",
                             linewidth = 0.3) } +
    # WHITE-BACKED, because on a crowded vignette BOTH ends of the divider can be occupied and
    # there is then no free position to choose. The halo is furniture, not data: it says this
    # text annotates the diagram rather than belonging to it, and it keeps both strings legible
    # when they do meet. label.size = 0 so no box is drawn.
    { if (.has_aff) annotate("text", x = .dl_x, y = 4.5, label = "sensory\nperiphery",
                             hjust = .dl_h, vjust = 0.5, size = pt_size(HOUSE_PT$text), family = "Helvetica", fontface = "italic",
                             colour = "black", lineheight = 0.9) } +
    { if (!is.na(neck_y)) list(
        annotate("segment", x = xr[1] - xpad, xend = xr[2] + xpad, y = neck_y, yend = neck_y,
                 linetype = "dashed", colour = "grey62", linewidth = 0.3),
        annotate("text", x = .dl_x, y = neck_y, label = "neck\nconnective", hjust = .dl_h,
                 vjust = 0.5, size = pt_size(HOUSE_PT$text), family = "Helvetica", fontface = "italic", colour = "black",
                 lineheight = 0.9)) } +
    { if (.has_eff) list(
        annotate("segment", x = xr[1] - xpad, xend = xr[2] + xpad, y = .eff_y, yend = .eff_y,
                 linetype = "dotted", colour = "grey70", linewidth = 0.3),
        annotate("text", x = .dl_x, y = .eff_y, label = "effector\nperiphery", hjust = .dl_h,
                 vjust = 0.5, size = pt_size(HOUSE_PT$text), family = "Helvetica", fontface = "italic", colour = "black", lineheight = 0.9)) } +
    lapply(split(ed, factor(.arrow_k, levels = sort(unique(.arrow_k)))), function(e)
      geom_curve(data = e, aes(x = x0, y = y0, xend = x1, yend = y1, linewidth = norm,
                               colour = nt, linetype = nt),
                 curvature = .curv, alpha = EDGE_ALPHA, lineend = "butt",
                 arrow = arrow(length = unit(ARROW_MM * k * e$.ak[1], "mm"), type = "closed", angle = 24))) +
    geom_point(data = nd %>% filter(!present), aes(x, y, shape = flow), size = ABSENT_SIZE * k,
               fill = "grey96", colour = "grey75", stroke = 0.35) +
    # A DARK-GRAY RIM, NOT WHITE (Wei-Chung Lee, Doc comment 2026-11-03: "the bright high-DCV fill is hard
    # to see on white"). The top of the ramp is a pale yellow, and with a white rim a DCV-rich node had no
    # edge at all against the page. A thin dark-gray rim keeps it a shape; the black rings (focus type,
    # DCV-rich afferent axon) stay heavier, so they still read as marks of their own.
    geom_point(data = nd %>% filter(present, !is_focus, !axon_rich), aes(x, y, fill = dcv_pct, shape = flow),
               size = NODE_SIZE * k, colour = house_col("mark_dark"), stroke = 0.4) +
    # afferent types the FAFB cell model calls DCV-rich along the axon: black-ringed triangle
    geom_point(data = nd %>% filter(present, axon_rich), aes(x, y, shape = flow),
               size = NODE_SIZE * k, fill = NA_FILL, colour = "black", stroke = RING_STROKE * k) +
    geom_point(data = nd %>% filter(present, is_focus), aes(x, y, fill = dcv_pct, shape = flow),
               size = FOCUS_SIZE * k, colour = "black", stroke = RING_STROKE * k) +
    # REPELLED, minimally (design review: figure 6(c) rendered "thermosensory afferents" and
    # "photoreceptors R7 / R8" as "thermosensorphotoreceptors"). These labels sit at hand-set
    # `vj`/`hj` offsets from their nodes, so the goal is to preserve those placements and move
    # a label ONLY where it would otherwise overlap another:
    #   * `force` is low and `max.iter` small, so an uncrowded label stays where it was put;
    #   * `direction = "both"` because collisions here are horizontal, unlike the y-only case
    #     in panel_threshold_separation where a sideways nudge would cross into another group;
    #   * `point.size = NA` ignores the NODES entirely -- they are already avoided by the
    #     hand-set offsets, and letting repel push off them would undo that work;
    #   * `min.segment.length = Inf` draws no leader lines, so a label that does move stays
    #     visually attached by proximity rather than gaining a line the other panels lack;
    #   * `seed` fixed, so the layout is reproducible build to build.
    ggrepel::geom_text_repel(data = lab, aes(x, y, label = label, vjust = vj, hjust = hj), nudge_x = lab$nx, nudge_y = lab$ny,
              fontface = lab$.face,
              size = pt_size(HOUSE_PT$text), family = "Helvetica", lineheight = 0.9, colour = "black",   # house ladder (was 2.1 * k mm = 5.98 pt)
              force = 0.25, force_pull = 2, max.iter = 2000, max.overlaps = Inf,
              point.size = if (vid %in% REPEL_OFF_NODES) FOCUS_SIZE * k else NA,
              min.segment.length = Inf, box.padding = 0.05,
              # HALO ON EVERY VIGNETTE: without it labels cross edges (e.g. "VP3+_vPN", "IN17A085",
              # "IN17A097"), including outside LABEL_HALO. A white halo
              # on a white page is invisible except where it parts an edge, so it costs a sparse
              # panel nothing; LABEL_HALO now only selects the wider radius for the densest two.
              bg.colour = "white",
              bg.r = if (vid %in% LABEL_HALO) 0.18 else 0.12,
              direction = "both", seed = 7) +
    { if (strip) facet_wrap(~dataset, nrow = 1, drop = TRUE) } +
    dcv_fill_scale(thr = if (single) thr_pct[[datasets]] else thr_pct[["fafb"]],
                   guide = guide_colourbar(order = 3, barheight = unit(2.5, "mm"),
                                           barwidth = unit(28, "mm"), title.position = "top")) +
    scale_shape_manual(name = NULL, values = flow_shapes, drop = FALSE,
                       guide = guide_legend(order = 2, override.aes = list(fill = "grey80", size = 3))) +
    scale_colour_manual(name = NULL, values = nt_cols, labels = nt_key_labels, drop = TRUE, guide = guide_legend(order = 1, nrow = 2)) +
    # ONE guide for the two channels: same name and same breaks, so ggplot merges them and the
    # key shows each transmitter's colour AND its dash together rather than twice.
    scale_linetype_manual(name = NULL, values = nt_ltys, labels = nt_key_labels, drop = TRUE,
                          guide = guide_legend(order = 1, nrow = 2)) +
    edge_width_scale(k) +
    coord_cartesian(xlim = c(xr[1] - xpad - 0.1 - max((.side == "left") * DIV_PAD, .ovl),
                             xr[2] + xpad + 0.1 + max((.side == "right") * DIV_PAD, .ovr)), ylim = c(.ylo, 5.4 + 1.6 * (k - 1)), clip = "off") +
    labs(title = spec_title,
         subtitle = paste0("Nodes are cell types, rows run from sensor (top) to effector (bottom); fill is the type's soma NP-DCV density ",
                           "percentile (bright = high, with a sharp step at the NP-DCV threshold; afferents have no soma in the volume and are gray); the focus type is ringed in black; ",
                           "shape is flow (triangle afferent, circle intrinsic, diamond efferent). Edges are summed synapses between the two types, ",
                           "both hemispheres, colored by the presynaptic type's predicted transmitter and sized by the share of the target type's ",
                           "total input; edges under 5 synapses and afferent-to-afferent contacts are not drawn, and a type left with no edge at all is not drawn either; hollow gray nodes are types absent from that connectome. ",
                           "A black-ringed triangle is an afferent type the FAFB cell model scores DCV-rich along its axon (the sensory measure of Figure 2h; FAFB names, applied to BANC panels by type name).")) +
    # HOUSE STYLE (2026-10-21): the ladder in printed points (7 titles / strips, 6 legend text); the
    # diagram itself keeps its geometry. No literal sizes.
    theme_void(base_family = "Helvetica") +
    theme(legend.position = "bottom", legend.box = "horizontal", legend.box.spacing = unit(1, "mm"),
          legend.title = element_text(size = pt_theme(HOUSE_PT$text)), legend.text = element_text(size = pt_theme(HOUSE_PT$text)),
          legend.key.height = unit(3, "mm"),
          strip.text = element_text(face = "bold", size = pt_theme(HOUSE_PT$title), margin = margin(b = 3)),
          plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold"), plot.subtitle = element_text(size = pt_theme(HOUSE_PT$text)),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.spacing = unit(6, "pt"), plot.margin = margin(4, 6, 2, 6))
  p
}

VTITLES <- c(
  OL1_aMe4 = "OL-1 aMe4: retina to the PDF clock, inside the optic lobe",
  OL2_MTe10 = "OL-2 MTe10: a visual sensor to neck-motor arc",
  OL3_cM08b = "OL-3 cM08b: a cold-sensitive centrifugal neuron writing into the medulla",
  CB1_CB0823_CB0809 = "CB-1 CB0823 / CB0809: pharyngeal taste and touch onto the pump",
  CB2_CB2506_CB1022 = "CB-2 CB2506 / CB1022: the gut onto DH44",
  CB3_DNg26 = "CB-3 DNg26: a descending neuron (AstC/hugin reported) between abdomen and wing",
  # VNC1_IN17A085 was cut from the MAIN sequence on 2026-09-15 (ASB delegated the choice
  # between it and VNC2; the reasoning is in figure_6()). RESTORED here 2026-09-16: ASB,
  # "in S16 we can home the excess vignettes we just removed from the main sequence", so the
  # three cut circuits -- aMe4, CB2506/CB1022 and this one -- are S16's subject rather than
  # being retired. It still must not appear on figure 6.
  VNC1_IN17A085 = "VNC-1 IN17A085: wing proprioception to the steering muscles",
  VNC2_IN09A092_IN09A057 = "VNC-2 IN09A092 / IN09A057: an unstudied DCV-rich leg premotor module",
  VNC3_INXXX390 = "VNC-3 INXXX390: abdominal touch and taste onto the abdominal motor pool",
  # figure 5's, not figure 4's -- see FIG_OF above.
  # THE ROSTER LIVES IN TWO PLACES AND BOTH MUST BE EDITED. The node/edge SPEC is in
  # python/vignettes/vignette_circuit_tables.py; this list supplies the drawn TITLES, and the
  # build loop iterates `names(VTITLES)`, not the tables. So a vignette added to the python spec
  # alone regenerates its rows in vignette_circuit_{nodes,edges}.csv and is then SILENTLY SKIPPED
  # here -- no error, no warning, just a missing asset. That is exactly what EN-2 did on its first
  # build (2026-09-22). If you add one, add it to both.
  EN1_AN05B096 = "EN-1 AN05B096 / AN05B097: two ascending neurons onto endocrine output in both ganglia",
  EN2_ANXXX202 = "EN-2 ANXXX202: a descending-driven ascending cell type onto endocrine output in both ganglia",
  EN3_DNp58 = "EN-3 DNp58: a descending neuron onto endocrine output in both ganglia")
NECK <- c(CB3_DNg26 = 2.5)
# FIGURE 6's THREE are saved 0.15 in shorter (2026-11-04): the page's new one-line key (Wei-Chung Lee's Doc
# comment) put it 0.06 in over the 9 in budget, and these diagrams' rows have the vertical air to give.
FIG6_VIDS <- c("VNC2_IN09A092_IN09A057", "CB1_CB0823_CB0809", "OL2_MTe10")

DRAW <- nodes_in %>% distinct(vignette, draw) %>% { setNames(.$draw, .$vignette) }
drawn <- list()
# DCV_VIGNETTE_ONLY="<vid>[,<vid>]" rebuilds just those vignettes (2026-10-16): the panels are shared
# by three pages owned by different builders, so a one-vignette fix should not rewrite the rest.
.only <- strsplit(Sys.getenv("DCV_VIGNETTE_ONLY", ""), ",")[[1]]
for (vid in if (length(.only)) intersect(names(VTITLES), .only) else names(VTITLES)) {
  nds <- unique(nodes$dataset[nodes$vignette == vid])
  neck <- ifelse(vid %in% names(NECK), NECK[[vid]], NA)
  # the side-by-side (two-facet) version was dropped: at the 4/12 slot its facets are
  # illegible, and the cross-connectome check is Figure S18's single-connectome "_other" panels
  # (ii) the figure 8 panel: ONE connectome (ASB: BANC, except FAFB for the optic lobe), no
  # strip, no legend (the page carries one shared legend), 4/12 slot => saved at 3.653 in
  ds1 <- DRAW[[vid]]
  # Short subtitle here: at 3.65 in the full one wraps to ~12 lines and save_panel's reclaimed
  # `_main` height collapses to nothing (grid then refuses the curves: "end points must not be
  # identical"). The reading key is the page's shared legend; h_main is pinned explicitly.
  q <- draw_vignette(vid, neck_y = neck, datasets = ds1, strip = FALSE, k = 1.6) +
    labs(title = sprintf("%s (%s)", VTITLES[[vid]], ds_label[[ds1]]),
         subtitle = "Fill = soma NP-DCV percentile of the cell type (bright = high); see the shared key.") +
    theme(legend.position = "none")
  save_panel(q, sprintf("soma_dcv_vignette_circuit_%s_%s_draw", vid, ds1), w = W_OF(vid),
             h = if (vid %in% EN_VIDS) 4.8 else 3.3, fig = FIG_OF(vid),
             # figure 4's three at 4.3 since the 2026-11-09 style pass (figure 4 had 2.35 in unused; the bottom effector
             # labels get the vertical room); 2.85 from 2026-11-04 to then
             # figure 6 at 2.5: its page key went to two lines as well, and the page had 0.01 in to spare
             h_main = if (vid %in% FIG6_VIDS) 2.5 else if (vid %in% EN_VIDS) 4.3 else 3.0)
  if (identical(FIG_OF(vid), FIG)) drawn[[vid]] <- q + theme(plot.subtitle = element_blank())
  # (iii) the OTHER connectome, same idiom and slot: the cross-dataset check of Figure S18
  # (the single-connectome panels are legible at the 4/12 slot; the side-by-side facets are not)
  other <- setdiff(nds, ds1)
  if (length(other) == 1) {
    r <- draw_vignette(vid, neck_y = neck, datasets = other, strip = FALSE, k = 1.6) +
      labs(title = sprintf("%s (%s)", VTITLES[[vid]], ds_label[[other]]),
           subtitle = "The same circuit in the other connectome; conventions as the main-figure panel.") +
      theme(legend.position = "none")
    save_panel(r, sprintf("soma_dcv_vignette_circuit_%s_%s_other", vid, other), w = W_OF(vid), h = 3.3, fig = FIG_OF(vid), h_main = 3.0)
  }
}

# the shared legend, as its own asset (figure 6's legend strip). Built from SYNTHETIC data, not
# from a real panel: a carrier panel only draws the transmitters it happens to use, and the first
# key shipped with octopamine and serotonin as label-only entries (reviewer 2026-08-22). Every
# transmitter used by any drawn edge gets a coloured arrow; "unclear" is the grey of a type whose
# transmitter is not established (see vignette_circuit_tables.py::type_transmitter).
nt_used <- edges_in %>% mutate(nt = tolower(coalesce(pre_nt, "unclear")), nt = ifelse(nt %in% nt_keys, nt, "unclear")) %>%
  pull(nt) %>% unique()
nt_used <- names(nt_cols)[names(nt_cols) %in% nt_used]
key_edges <- data.frame(nt = factor(nt_used, levels = names(nt_cols)), y = seq_along(nt_used), w = 0.05)
key_nodes <- data.frame(flow = factor(names(flow_shapes), levels = names(flow_shapes)), y = 1:3, pct = c(NA, 50, 95))
leg_p <- ggplot() +
  geom_segment(data = key_edges, aes(x = 0, xend = 1, y = y, yend = y, colour = nt,
                                     linetype = nt, linewidth = w),
               arrow = arrow(length = unit(ARROW_MM * 1.6, "mm"), type = "closed", angle = 24)) +
  geom_point(data = key_nodes, aes(x = 0, y = y, shape = flow, fill = pct), size = NODE_SIZE * 1.6, colour = "black") +
  # THE KEY MUST SHOW THE DASH PATTERN, NOT JUST THE COLOUR. The NT palette fails the
  # colourblind check by construction (dopamine/glutamate deltaE 3.4 under
  # deuteranopia), so the panels encode transmitter a second time as linetype -- and this guide
  # was set to "none", leaving every arrow in the key solid. A redundant channel a reader
  # cannot decode is not redundancy. Both scales map the same variable with the same limits and
  # the same NULL title, so ggplot MERGES them into one guide; the grob count is asserted below,
  # because a failed merge would silently add a fifth guide and re-widen the key.
  # ONE LINE of transmitters (house style 2026-10-21): the key is two lines in all, transmitters on the
  # first and the node / fill / width guides on the second.
  scale_linetype_manual(name = NULL, values = nt_ltys, labels = nt_key_labels, limits = nt_used, drop = FALSE,
                        guide = guide_house_keys(nrow = 1, order = 1)) +
  scale_colour_manual(name = NULL, values = nt_cols, labels = nt_key_labels, limits = nt_used, drop = FALSE,
                      guide = guide_house_keys(nrow = 1, order = 1, override.aes = list(linewidth = 1.2))) +
  scale_shape_manual(name = NULL, values = flow_shapes, drop = FALSE,
                     guide = guide_legend(order = 2, override.aes = list(fill = "grey80", size = 3))) +
  # one key, two cuts: the FAFB panels step at thr_pct$fafb and the BANC panels at thr_pct$banc;
  # the bar is drawn on the FAFB scale and the tick reads "cut"; the figure legend gives both numbers
  # THE SHARED KEY IS DRAWN ON THE FAFB CUT, and that is safe only because the two agree.
  # Measured 2026-09-03: FAFB 75.8, BANC 76.5 -- 0.7 percentile points apart, and both render
  # as "76th" at the precision the bar prints, so drawing on the FAFB cut while six of nine panels
  # are BANC is immaterial, NOT wrong. The individual panels already use their own dataset's cut (see the `single`
  # branch above), so only this one shared bar is affected.
  # IT IS A COINCIDENCE, THOUGH, AND WORTH RE-CHECKING WHEN EITHER THRESHOLD MOVES. The
  # thresholds are refit whenever the ground truth changes, and the two connectomes' scales
  # differ several-fold, so nothing guarantees the percentiles stay within rounding of each
  # other. The builder already prints both at line 52 -- read that message after a refit, and
  # if they diverge, label the bar with both cuts rather than picking one.
  dcv_fill_scale(thr = thr_pct[["fafb"]],
                 # 46 mm, not 28: the bar's three breaks are 0, the cut (76th) and 100, and the
                 # upper two sit only 24% of the bar apart -- at 28 mm their labels touched and
                 # the one number a reader needs to decode a node's fill read as "76th100".
                 # The per-panel bar at line ~315 keeps 28 mm: it is drawn only on the review
                 # contact sheet, where widening it would reflow every panel.
                 # a house bar, title to its LEFT on the same line; 1.1 in printed so 0 / cut / 100 clear
                 guide = guide_house_bar(width_in = 1.1, order = 3)) +
  # THE RINGS ARE KEYED (aesthetic review 2026-10-21: the thick black ring and the black-ringed
  # triangle were defined only in the caption). A fifth guide, on the alpha channel, draws both glyphs.
  geom_point(data = data.frame(ring = factor(c("focus type", "DCV-rich afferent axon"),
                                             c("focus type", "DCV-rich afferent axon")), y = 1:2),
             aes(x = 0, y = y, alpha = ring), size = NODE_SIZE * 1.6) +
  scale_alpha_manual(name = NULL, values = c(1, 1),
                     guide = guide_house_keys(nrow = 1, order = 5,
                                              override.aes = list(shape = c(21, 24), fill = c("grey80", NA_FILL),
                                                                  colour = "black", stroke = RING_STROKE * 1.6,
                                                                  size = c(FOCUS_SIZE, NODE_SIZE) * 1.1))) +
  edge_width_scale(1.6) +
  # HOUSE STYLE (2026-10-21): key text at 6 pt printed (was 7 pt, larger than the 6 pt node labels it
  # decodes -- an inverted hierarchy), titles beside their keys (house_legend).
  theme_void(base_family = "Helvetica") + house_legend("bottom") +
  theme(legend.spacing.x = unit(.pu(10), "pt"),
        legend.title = element_text(size = pt_theme(HOUSE_PT$text)), legend.text = element_text(size = pt_theme(HOUSE_PT$text)),
        legend.key.height = unit(.pu(8), "pt"), legend.key.width = unit(.pu(14), "pt"),
        legend.margin = margin(2, 8, 2, 8))
# ggplot2 >= 3.5 names the legend grob by position, and cowplot::get_legend() then returns an
# empty grob (the first legend asset saved as a blank white image and magick refused to trim it).
# Taken straight from the plot's gtable by name. cowplot::get_plot_component(return_all = TRUE) returns
# the gtable ITSELF, not a list of one, when a single component matches (ggplot2 4.0.3 / cowplot 1.2.0,
# 2026-10-16), and filtering that iterated over the gtable's fields ("$ operator is invalid for atomic
# vectors"). The bottom guide box is the only one this theme draws.
.lg <- ggplotGrob(leg_p)
legs <- list(.lg$grobs[[which(.lg$layout$name == "guide-box-bottom")]])
legs <- Filter(function(g) !inherits(g, "zeroGrob") && length(g$grobs %||% list()) > 0, legs)
if (!length(legs)) stop("no legend grob found on the legend carrier plot")
# THE KEY MUST BE LEGIBLE, AND ITS SAVED WIDTH IS WHAT DECIDES THAT. The four guides laid
# out in ONE row measure 13.5 in. A 13.5 in asset in the full-width 6.85 in slot draws at
# 6.85/13.5 = 0.507, not PANEL_SCALE's 0.625, so the one element a reader MUST decode to read
# any vignette ended up the smallest type on the page -- 10.4 pt specified, ~5.3 pt drawn.
# Widening the save was the old fix for a different problem (the key CLIPPED at 10.96), and it
# traded clipping for illegibility. Re-packing the SAME four guides into TWO rows fits 10.96,
# so the key draws at page scale like every other panel. The guides are untouched; only their
# arrangement changes. The vignette page (called Figure 6 when this was written; it is Figure 8
# since the 2026-09-03 re-map) stood at 4.28 in against a 9.0 in budget, so the second row's
# ~0.9 in of drawn height is free.
KEY_W <- (PAGE_W - 8 / 72) / 0.625   # the full-width slot's save width, less the 8 pt tag gutter (lead 2026-10-21)
inner <- Filter(function(g) !inherits(g, "zeroGrob"), legs[[1]]$grobs)
# FIVE guides are expected: transmitter (colour AND linetype, merged), flow shape, the DCV
# percentile bar, edge width, and the two rings (2026-10-21). A sixth means the colour/linetype merge
# did not happen, so the key carries the transmitter twice -- wider, and it reads as two things.
if (length(inner) != 5)
  warning("vignette key: ", length(inner), " guides, expected 5. If it is 6, the color and ",
          "linetype scales stopped merging -- transmitter is drawn as two separate guides. ",
          "Check that both still carry name = NULL, the same `limits`, and the same order.")
gw <- vapply(inner, function(g)
  tryCatch(sum(as.numeric(grid::convertWidth(sum(g$widths), "in"))), error = function(e) NA_real_),
  numeric(1))
if (length(inner) < 2 || anyNA(gw)) {
  warning("vignette key: measured ", sum(!is.na(gw)), " of ", length(inner), " guide grob(s) -- ",
          "FALLING BACK to the single-row 13.5 in layout. That layout is not wrong, it is SMALL: ",
          "it draws at ~0.51 scale instead of 0.625, making the key the smallest type on the page.")
  leg_plot <- cowplot::ggdraw(legs[[1]]) +
    theme(plot.background = element_rect(fill = "white", colour = NA))
  key_w <- 13.5; key_h <- 1.4
} else {
  # Split in declared guide order (order = 1..4 above), at whichever cut balances the two rows.
  cuts  <- seq_len(length(inner) - 1)
  worst <- vapply(cuts, function(k) max(sum(gw[seq_len(k)]), sum(gw[-seq_len(k)])), numeric(1))
  k     <- cuts[which.min(worst)]
  gh <- vapply(inner, function(g)
    tryCatch(sum(as.numeric(grid::convertHeight(sum(g$heights), "in"))), error = function(e) 0.4),
    numeric(1))
  # Each row is padded to the full canvas width so its guides sit as one centred group; without
  # the spacers plot_grid gives every guide a proportional CELL and centres it inside, which
  # spreads two guides to opposite edges with a hand's width of nothing between them.
  i1 <- seq_len(k); i2 <- seq_along(inner)[-i1]
  mkrow <- function(i) {
    pad <- max((KEY_W - sum(gw[i])) / 2, 1e-3)
    cowplot::plot_grid(plotlist = c(list(NULL), inner[i], list(NULL)),
                       nrow = 1, rel_widths = c(pad, gw[i], pad))
  }
  # Rows sized to their MEASURED content, not equally: the first row carries a two-deep
  # transmitter key and the second a colour bar, so equal heights opened a dead band between
  # them and left the page taller than the key needed.
  h1 <- max(gh[i1]); h2 <- max(gh[i2])
  leg_plot <- cowplot::plot_grid(mkrow(i1), mkrow(i2), ncol = 1, rel_heights = c(h1, h2)) +
    theme(plot.background = element_rect(fill = "white", colour = NA))
  # Saved at the slot's full width whatever the content measures: the contract is
  # slot_in / PANEL_SCALE, and leftover whitespace in a slot is correct, not a defect.
  # height from the two measured lines (was floored at 1.4 in, which left a dead band under the key)
  key_w <- KEY_W; key_h <- (h1 + h2) * 1.15
  if (min(worst) > KEY_W)
    warning("vignette key: the best two-row split is still ", round(min(worst), 2), " in wide, ",
            "over the ", KEY_W, " in slot -- the key will clip or draw below page scale. ",
            "Shorten a guide's labels or split it across three rows.")
}
ggsave(file.path("figures", FIG, "links", "soma_dcv_vignette_circuit_legend_main.png"), leg_plot,
       width = key_w, height = key_h, dpi = 300, bg = "white")
ggsave(file.path("figures", FIG, "links", "soma_dcv_vignette_circuit_legend_main.pdf"), leg_plot,
       width = key_w, height = key_h, device = cairo_pdf, bg = "white")

# ---- PAGE KEYS FOR THE PAGES THAT DRAW VIGNETTES WITHOUT THE FULL KEY (2026-11-04) ----------------------
# Wei-Chung Lee (Doc comments 2026-11-03, figure 4h-j and figure 6d-f): add a key for the transmitter colors
# and a scale for edge width, and explain the thick black outline on some sensory triangles. The first cut
# (same day) keyed only those three; review 2026-11-04 then found node FILL (soma DCV percentile -- the bright
# fill Wei asked about) and node SHAPE (afferent / intrinsic / efferent) undecodable on both pages, so the page
# key now carries all five guides of the S19 key, restricted to what that page draws: its transmitters, its
# rings, and the DCV cut of the connectome(s) it draws. Shape and ring glyphs are WHITE-filled where the
# fill is not the point (a gray "focus type" glyph read as a fill category); the afferent-axon ring keeps the
# gray an unscored afferent is drawn in. Same scales, same synthetic-carrier recipe as the full key.
# Written through save_panel(), so the page key has a DRAFT asset and a .labs.tsv like every other panel
# (the first cut wrote only _main, and figure_4.txt carried a "no .labs.tsv" placeholder line).
build_vignette_page_key <- function(vids, name, fig, na_swatch = FALSE) {
  nt_pg <- edges_in %>% filter(paste(vignette, dataset) %in% paste(vids, DRAW[vids])) %>%   # the connectome each is DRAWN in
    mutate(nt = tolower(coalesce(pre_nt, "unclear")), nt = ifelse(nt %in% nt_keys, nt, "unclear")) %>% pull(nt) %>% unique()
  nt_pg <- names(nt_cols)[names(nt_cols) %in% nt_pg]
  ke <- data.frame(nt = factor(nt_pg, levels = names(nt_cols)), y = seq_along(nt_pg), w = 0.05)
  # the rings keyed are those the page draws: a DCV-rich afferent triangle only where one is drawn
  .drawn <- nodes %>% filter(paste(vignette, dataset) %in% paste(vids, DRAW[vids]), present)
  # THE GRAY FILL IS KEYED where asked (figure 4, aesthetic review 2026-11-04: gray nodes -- unscored types and every
  # afferent triangle -- were explained nowhere on the page). It rides first in the ring guide, beside the DCV bar
  # it qualifies, drawn as a plain node: gray fill, the thin dark rim, no ring.
  rings <- c(if (na_swatch) "no soma score", if (any(.drawn$axon_rich)) "DCV-rich afferent axon", "focus type")
  rs <- c(`no soma score` = 21, `DCV-rich afferent axon` = 24, `focus type` = 21)[rings]
  rf <- c(`no soma score` = NA_FILL, `DCV-rich afferent axon` = NA_FILL, `focus type` = "white")[rings]
  rz <- c(`no soma score` = NODE_SIZE, `DCV-rich afferent axon` = NODE_SIZE, `focus type` = FOCUS_SIZE)[rings] * 1.1
  rc <- c(`no soma score` = house_col("mark_dark"), `DCV-rich afferent axon` = "black", `focus type` = "black")[rings]
  rk <- c(`no soma score` = 0.4, `DCV-rich afferent axon` = RING_STROKE * 1.6, `focus type` = RING_STROKE * 1.6)[rings]
  # the DCV cut on the bar is the drawn connectome's; a page drawing both uses FAFB's, as the S23 key does
  # (they agree to within a percentile point -- see the note on the full key above)
  ds_pg <- unique(unname(DRAW[vids]))
  thr_pg <- if (length(ds_pg) == 1) thr_pct[[ds_pg]] else thr_pct[["fafb"]]
  kn <- data.frame(flow = factor(names(flow_shapes), levels = names(flow_shapes)), y = 1:3, pct = c(10, 50, 95))
  kp <- ggplot() +
    geom_segment(data = ke, aes(x = 0, xend = 1, y = y, yend = y, colour = nt, linetype = nt, linewidth = w),
                 arrow = arrow(length = unit(ARROW_MM * 1.6, "mm"), type = "closed", angle = 24)) +
    scale_linetype_manual(name = "transmitter", values = nt_ltys, labels = nt_key_labels, limits = nt_pg, drop = FALSE,
                          guide = guide_house_keys(nrow = 1, order = 1)) +
    scale_colour_manual(name = "transmitter", values = nt_cols, labels = nt_key_labels, limits = nt_pg, drop = FALSE,
                        guide = guide_house_keys(nrow = 1, order = 1, override.aes = list(linewidth = 1.2))) +
    geom_point(data = kn, aes(x = 0, y = y, shape = flow, fill = pct), size = NODE_SIZE * 1.6, colour = "black") +
    scale_shape_manual(name = NULL, values = flow_shapes, drop = FALSE,
                       guide = guide_house_keys(nrow = 1, order = 3, override.aes = list(fill = "white", size = 3))) +
    dcv_fill_scale(thr = thr_pg, guide = guide_house_bar(width_in = 1.0, order = 4)) +
    geom_point(data = data.frame(ring = factor(rings, rings), y = seq_along(rings)),
               aes(x = 0, y = y, alpha = ring), size = NODE_SIZE * 1.6) +
    scale_alpha_manual(name = NULL, values = rep(1, length(rings)),
                       guide = guide_house_keys(nrow = 1, order = 5,
                                                override.aes = list(shape = unname(rs), fill = unname(rf),
                                                                    colour = unname(rc), stroke = unname(rk),
                                                                    size = unname(rz)))) +
    edge_width_scale(1.6) +
    guides(linewidth = guide_legend(order = 2, nrow = 1)) +
    theme_void(base_family = "Helvetica") + house_legend("bottom") +
    theme(legend.box = "horizontal", legend.spacing.x = unit(.pu(6), "pt"),
          legend.title = element_text(size = pt_theme(HOUSE_PT$text), vjust = 0.5),   # on the keys' line, not above it
          legend.text = element_text(size = pt_theme(HOUSE_PT$text)),
          legend.key.height = unit(.pu(8), "pt"), legend.key.width = unit(.pu(14), "pt"),
          legend.margin = margin(1, 4, 1, 4))
  g <- ggplotGrob(kp); gb <- g$grobs[[which(g$layout$name == "guide-box-bottom")]]
  inner <- Filter(function(x) !inherits(x, "zeroGrob"), gb$grobs)
  if (length(inner) != 5)
    warning(sprintf("vignette page key %s: %d guides, expected 5 (transmitter, input share, shape, DCV percentile, rings)",
                    name, length(inner)))
  gw <- vapply(inner, function(x) sum(as.numeric(grid::convertWidth(sum(x$widths), "in"))), numeric(1))
  gh <- vapply(inner, function(x) sum(as.numeric(grid::convertHeight(sum(x$heights), "in"))), numeric(1))
  sp <- .pu(6) / 72
  one_w <- sum(gw) + sp * (length(gw) - 1)
  if (one_w <= KEY_W) {
    # one line: every guide side by side, centred, as ggplot laid them out
    body <- cowplot::ggdraw(gb); kh <- max(gh) * 1.3; nl <- 1
  } else {
    # two lines, split in declared guide order at the cut that balances the rows (the full key's recipe)
    cuts <- seq_len(length(inner) - 1)
    worst <- vapply(cuts, function(k) max(sum(gw[seq_len(k)]), sum(gw[-seq_len(k)])), numeric(1))
    k <- cuts[which.min(worst)]; i1 <- seq_len(k); i2 <- seq_along(inner)[-i1]
    mkrow <- function(i) {
      pad <- max((KEY_W - sum(gw[i]) - sp * (length(i) - 1)) / 2, 1e-3)
      cowplot::plot_grid(plotlist = c(list(NULL), inner[i], list(NULL)), nrow = 1,
                         rel_widths = c(pad, gw[i] + sp, pad))
    }
    h1 <- max(gh[i1]); h2 <- max(gh[i2])
    body <- cowplot::plot_grid(mkrow(i1), mkrow(i2), ncol = 1, rel_heights = c(h1, h2))
    kh <- (h1 + h2) * 1.02; nl <- 2   # ink-tight: the rows are measured, and every 0.01 in counts on figure 4
    if (min(worst) > KEY_W) warning(sprintf("vignette page key %s: the best two-line split is %.2f in, over the %.2f in slot",
                                            name, min(worst), KEY_W))
  }
  out <- body + theme(plot.background = element_rect(fill = "white", colour = NA)) +
    labs(title = "Key to the circuit diagrams",
         subtitle = paste("Edge color and dash: the presynaptic type's transmitter. Edge width: the share of the",
                          "target's input, log scale. Node shape: afferent, intrinsic or efferent. Node fill: the",
                          paste0("type's soma NP-DCV percentile, stepping at the NP-DCV threshold", if (na_swatch) " (gray: no soma score)",
                                 ". Black rings: the focus type,"),
                          "and a sensory type whose axon is DCV-rich in the FAFB cell model."))
  save_panel(out, name, w = KEY_W, h = kh + label_block_height(plot_label_text(out), KEY_W), fig = fig, h_main = kh)
  message(sprintf("wrote %s (%s; %d line(s), one-line width %.2f of %.2f in)", name, paste(nt_pg, collapse = ", "),
                  nl, one_w, KEY_W))
}
build_vignette_page_key(EN_VIDS, "soma_dcv_vignette_circuit_key_figure_4", "figure_4", na_swatch = TRUE)
build_vignette_page_key(FIG6_VIDS,
                        "soma_dcv_vignette_circuit_key_figure_6", FIG)

# contact sheets: the drawn (single-connectome) versions and the cross-connectome versions
# (skipped on a DCV_VIGNETTE_ONLY run, which would otherwise overwrite the sheet with a subset)
if (!length(.only)) {
sheet <- wrap_plots(drawn, ncol = 3) +
  plot_annotation(title = "Figure-7 vignette circuits as drawn (FAFB for the optic lobe, BANC elsewhere); fill = soma NP-DCV percentile, bright = high",
                  theme = theme(plot.title = element_text(size = pt_theme(HOUSE_PT$title), face = "bold")))   # review contact sheet only
ggsave(file.path("figures", FIG, "links", "soma_dcv_vignette_circuits_contact_sheet.pdf"), sheet,
       width = 12, height = 11, device = cairo_pdf, bg = "white")
ggsave(file.path("figures", FIG, "links", "soma_dcv_vignette_circuits_contact_sheet.png"), sheet,
       width = 12, height = 11, dpi = 150, bg = "white")
}
message("wrote the nine circuit panels, the six other-connectome panels, the legend asset and the contact sheet to figures/", FIG, "/links/")
